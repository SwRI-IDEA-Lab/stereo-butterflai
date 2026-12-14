"""The config hash is split: whole-file for provenance, per-section for resume.

WHY THIS TEST EXISTS.  W1 found, the hard way, that a surviving ledger let the
pipeline skip all 2928 frames and rebuild the manifest from statistics
computed under different pre-registered constants, with nothing raised (the W1
report, section 4).  The fix was to key resumption on the config hash.

That fix was right in spirit and too wide in scope: ``config_hash`` covers the
WHOLE file, so adding W2's unrelated ``geometry:`` block marked every ingested
frame stale.  At W1 scale that is 76 seconds.  After W4 it is a full detection
re-run; after W7 a catalogue rebuild.

So each stage now declares the sections it depends on.  These tests pin BOTH
halves of that: an unrelated edit must not invalidate a stage, and a relevant
one still must.
"""

from __future__ import annotations

import copy

import pytest

from stereo_butterflai.config import (GEOMETRY_SECTIONS, INGEST_SECTIONS,
                                      config_hash, load_config, section_hash)
from stereo_butterflai.runstate import append_ledger, ledger_hash_of, read_ledger


@pytest.fixture()
def raw():
    return copy.deepcopy(load_config().raw)


def test_an_unrelated_block_does_not_invalidate_the_ingest(raw):
    """The whole point.  Touching geometry must not re-ingest 2928 frames."""
    before = section_hash(raw, INGEST_SECTIONS)
    whole_before = config_hash(raw)
    raw["geometry"]["seam_sample"] = int(raw["geometry"]["seam_sample"]) + 1
    assert section_hash(raw, INGEST_SECTIONS) == before
    assert config_hash(raw) != whole_before          # provenance still notices


def test_a_relevant_change_still_invalidates_the_ingest(raw):
    """And the W1 lesson is not lost: a pre-registered change IS a new job."""
    before = section_hash(raw, INGEST_SECTIONS)
    raw["preregistered"]["low_signal_floor"] = 11.0
    assert section_hash(raw, INGEST_SECTIONS) != before


def test_a_grid_change_invalidates_both_stages(raw):
    """Both read the grid, so both must notice."""
    i0 = section_hash(raw, INGEST_SECTIONS)
    g0 = section_hash(raw, GEOMETRY_SECTIONS)
    raw["grid"]["analysis_lat_limit"] = 55.0
    assert section_hash(raw, INGEST_SECTIONS) != i0
    assert section_hash(raw, GEOMETRY_SECTIONS) != g0


def test_section_hash_is_insensitive_to_key_order(raw):
    a = section_hash(raw, INGEST_SECTIONS)
    b = section_hash(raw, tuple(reversed(INGEST_SECTIONS)))
    assert a == b


def test_an_unknown_section_raises_rather_than_widening_done(raw):
    """A typo here would silently make 'done' mean 'anything'."""
    with pytest.raises(KeyError):
        section_hash(raw, ("gemoetry",))


def test_the_whole_file_hash_is_still_what_manifests_record():
    from stereo_butterflai.provenance import build_manifest
    man = build_manifest(step="W2")
    cfg = load_config()
    assert man["config_hash"] == config_hash(cfg.raw)
    assert man["section_hashes"]["ingest"] == section_hash(cfg.raw, INGEST_SECTIONS)
    assert man["section_hashes"]["geometry"] == section_hash(cfg.raw, GEOMETRY_SECTIONS)


# --------------------------------------------------------------- the ledger

def test_a_ledger_row_under_a_different_work_hash_is_not_done(tmp_path):
    led = tmp_path / "ledger.jsonl"
    append_ledger(led, {"ok": True, "path": "a", "work_hash": "OLD"})
    append_ledger(led, {"ok": True, "path": "b", "work_hash": "NEW"})
    assert set(read_ledger(led)) == {"a", "b"}
    assert set(read_ledger(led, "NEW")) == {"b"}
    assert read_ledger(led, "OTHER") == {}


def test_a_w1_era_row_naming_config_hash_is_still_understood(tmp_path):
    """Backwards compatible: W1 wrote the same idea under the old name."""
    led = tmp_path / "ledger.jsonl"
    append_ledger(led, {"ok": True, "path": "a", "config_hash": "OLD"})
    assert ledger_hash_of({"config_hash": "OLD"}) == "OLD"
    assert set(read_ledger(led, "OLD")) == {"a"}
    assert read_ledger(led, "NEW") == {}


def test_a_failed_row_is_never_a_completion(tmp_path):
    led = tmp_path / "ledger.jsonl"
    append_ledger(led, {"ok": False, "path": "a", "work_hash": "H", "error": "boom"})
    assert read_ledger(led, "H") == {}


def test_a_torn_final_line_is_ignored(tmp_path):
    led = tmp_path / "ledger.jsonl"
    append_ledger(led, {"ok": True, "path": "a", "work_hash": "H"})
    with open(led, "a") as fh:
        fh.write('{"ok": true, "path": "b", "wo')
    assert set(read_ledger(led, "H")) == {"a"}


# ---------------------------------------------------------------------------
# The writer and the reader of the ingest ledger must agree on the hash.
#
# They did not: build_tasks wrote rows under the INGEST SECTION hash while
# ingest_cube.py filtered them back out under the WHOLE-FILE hash.  Nothing
# raised.  The ingest rewrote all 2928 frames and then wrote a frame manifest
# with ZERO rows -- the exact class of silent staleness the split was meant to
# prevent, reintroduced at the call site.
# ---------------------------------------------------------------------------

def _ledger_row(i: int, work_hash: str) -> dict:
    """A ledger row carrying every column the frame manifest requires."""
    from stereo_butterflai.io import naming
    row = {c: None for c in naming.FRAME_MANIFEST_COLUMNS}
    row.update({"ok": True, "path": f"f{i}", "frame_index": i,
                "t_obs": f"2012-03-{i + 1:02d}T00:06:15+00:00",
                "work_hash": work_hash})
    return row


def test_the_ingest_ledger_writer_and_reader_agree_on_one_hash(tmp_path):
    from stereo_butterflai.harvest import ingest
    from stereo_butterflai.runstate import append_ledger, ledger_hash_of

    led = tmp_path / "ledger.jsonl"
    written = ingest.ingest_work_hash()
    append_ledger(led, _ledger_row(0, written))

    # the reader must use the same definition, not the whole-file hash
    man = ingest.assemble_manifest(led, ingest.ingest_work_hash())
    assert len(man) == 1, "the manifest lost a row the ingest had just written"

    from stereo_butterflai.config import config_hash, load_config
    whole = config_hash(load_config().raw)
    assert written != whole, "the section hash must differ from the whole-file hash"
    assert len(ingest.assemble_manifest(led, whole)) == 0, (
        "filtering on the whole-file hash is what produced the empty manifest")


def test_a_populated_ingest_ledger_yields_a_populated_manifest(tmp_path):
    """The end-to-end shape of the bug: rows in, rows out."""
    from stereo_butterflai.harvest import ingest
    from stereo_butterflai.runstate import append_ledger

    led = tmp_path / "ledger.jsonl"
    h = ingest.ingest_work_hash()
    for i in range(5):
        append_ledger(led, _ledger_row(i, h))
    man = ingest.assemble_manifest(led, ingest.ingest_work_hash())
    assert len(man) == 5
    assert list(man["frame_index"]) == [0, 1, 2, 3, 4]


def test_assemble_manifest_defaults_to_the_hash_the_ingest_writes(tmp_path):
    """The default is the guard: a caller that says nothing gets it right.

    The empty-manifest defect happened because the CALL SITE picked a hash,
    and picked the wrong one.  Testing ``assemble_manifest`` with an explicit
    correct hash does not catch that -- it passes either way.  So the default
    must be correct on its own.
    """
    from stereo_butterflai.harvest import ingest
    from stereo_butterflai.runstate import append_ledger

    led = tmp_path / "ledger.jsonl"
    for i in range(4):
        append_ledger(led, _ledger_row(i, ingest.ingest_work_hash()))

    assert len(ingest.assemble_manifest(led)) == 4, (
        "assemble_manifest's DEFAULT dropped rows the ingest had just written")
    assert len(ingest.assemble_manifest(led, None)) == 4, "None must not filter"


def test_the_ingest_pipeline_does_not_choose_its_own_hash():
    """The call site in pipelines/ingest_cube.py must not pass a hash at all.

    This reads the source on purpose.  The defect was invisible at runtime --
    the ingest reported 2928 done, 0 failed, and wrote an empty manifest -- so
    the only cheap place to catch a relapse is the call itself.  If this test
    is ever in the way, the right move is to delete the parameter, not the test.
    """
    import re
    from stereo_butterflai.config import repo_root

    src = (repo_root() / "pipelines" / "ingest_cube.py").read_text()
    calls = re.findall(r"assemble_manifest\(([^)]*)\)", src)
    assert calls, "no assemble_manifest call found in ingest_cube.py"
    for args in calls:
        extra = [a.strip() for a in args.split(",")[1:] if a.strip()]
        assert not extra, (
            f"ingest_cube.py passes {extra!r} to assemble_manifest. The call "
            f"site must not choose a hash: passing the whole-file hash against "
            f"section-hashed rows silently produced an EMPTY frame manifest. "
            f"Call assemble_manifest(ledger) and let it use ingest_work_hash().")
