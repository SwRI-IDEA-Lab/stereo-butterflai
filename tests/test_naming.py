"""Filename parsing -- the ONLY source of observation time (defect D2)."""

from __future__ import annotations

import datetime as dt

import pytest

from stereo_butterflai.io import naming


def test_roundtrip():
    t, w = naming.parse_frame_name("20120601_000615_304.fts")
    assert t == dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    assert w == 304
    assert naming.format_frame_name(t, w) == "20120601_000615_304.fts"


def test_parses_a_full_path():
    t, _ = naming.parse_frame_name("/a/b/20140930_120000_304.fts")
    assert t.year == 2014 and t.month == 9 and t.day == 30


@pytest.mark.parametrize("bad", [
    "20120601_000615_304.fits",   # wrong extension
    "2012061_000615_304.fts",     # short date
    "20120601-000615-304.fts",    # wrong separators
    "m360_20120601_000615_304.png",
])
def test_rejects_rather_than_guesses(bad):
    """A mis-parsed timestamp would corrupt every cadence, drift and lifetime."""
    with pytest.raises(ValueError):
        naming.parse_frame_name(bad)


def test_off_hour_detection():
    on = dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    assert naming.is_off_hour(on)                       # near the 00 UT slot
    assert naming.is_off_hour(dt.datetime(2012, 6, 1, 12, 6, tzinfo=dt.timezone.utc))
    assert naming.is_off_hour(dt.datetime(2012, 6, 1, 23, 50, tzinfo=dt.timezone.utc))
    assert not naming.is_off_hour(dt.datetime(2012, 6, 1, 6, 0, tzinfo=dt.timezone.utc))
    assert not naming.is_off_hour(dt.datetime(2012, 6, 1, 18, 0, tzinfo=dt.timezone.utc))


def test_schema_vocabulary_is_fixed():
    """W1 populates these flags; it does not invent new ones."""
    assert "duplicate_timestamp" in naming.QC_FLAGS
    assert "post_reprocessing" in naming.QC_FLAGS
    assert "t_obs" in naming.FRAME_MANIFEST_COLUMNS
    assert "sha256" in naming.FRAME_MANIFEST_COLUMNS


def test_real_fixture_filenames_all_parse(real_frames):
    _, meta = real_frames
    for e in meta["frames"]:
        t, w = naming.parse_frame_name(e["name"])
        assert t.isoformat() == e["t_obs"]
        assert w == e["wavelength"]
