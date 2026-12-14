# stereo-butterflai — project context

## What this is

Continuous full-Sun EUV active-region **identity**, from STEREO-A + STEREO-B +
SDO 304 Å synchronic maps over 2011-02 → 2014-09 — the only window where the
whole Sun is imaged every 12 hours with no longitude gap.

Two co-equal headlines (PI direction): **far-side identity** (does an active
region survive a far-side passage? measured at population level, where the
literature has N = 1) and **active longitudes** (is there a preferred longitude
at all, against an efficiency-preserving null?).

Deliverables: a research paper, and a longitude-complete catalogue fed back into
butterflai2. The scientific plan is [OUTLINE.md](OUTLINE.md) — **read §3
(hazards) and §4 (workstreams) before writing code.**

## Read these first

| file | what it settles |
|---|---|
| [OUTLINE.md](OUTLINE.md) | the science, the twelve workstreams W0–W11, and the kill criterion |
| [docs/conventions.md](docs/conventions.md) | **normative.** Coordinates, formats, pre-registration, machine limits |
| [docs/known_dirt.md](docs/known_dirt.md) | D1–D15: every defect that can silently corrupt a result, and its guard |
| [docs/results/w0-scaffolding.md](docs/results/w0-scaffolding.md) | **the W0 results report**, with figures: what the scaffolding measured while being built |
| [docs/results/w1-harvest-ingest.md](docs/results/w1-harvest-ingest.md) | **the W1 results report**: the mirror, the cube, and what the full archive turned out to contain |
| `research_notes/STEREO EUV active region tracking/` | what was measured first-hand during scoping |

## Setup

```bash
export PIP_CACHE_DIR=/d0/$USER/.cache/pip     # /home has <10 GB free
conda env create -f environment.yml           # lands on /d0 via ~/.condarc
conda activate stereo-bfly
pip install -e .
pytest -q
```

## Hard rules

These are not style preferences. Each one has a defect behind it.

1. **Never read the FITS WCS.** It is wrong on both axes (D1). Coordinates come
   from `stereo_butterflai.grid` and nowhere else.
2. **Never use an absolute intensity threshold.** The quiet Sun falls
   373 → 215 DN/s across the series (D4 / hazard H2). Thresholds are multiples
   of a per-frame quiet-Sun statistic, from the pre-registered ladder.
3. **Longitude wraps — and so does every neighbourhood operation.** Double
   first, then morphology/convolution/labelling, then undouble (D12).
4. **Never call `os.cpu_count()`.** This is a shared machine and nothing may
   take more than 2/3 of CPU, RAM or GPU. Use `stereo_butterflai.resources`.
5. **No unconditional GPU import** (`cuml`, `cupy`, `torch`, `jax`). This
   project uses no GPU at all (D8).
6. **Nothing is written to `/home`.** Data lives under `data/`, which is on
   `/d0` and gitignored (D10).
7. **Do not fit the rotation law to the data the longitude statistic is then
   computed on.** It is pre-registered in config and used for prediction inside
   the tracker only. That is the 2003 error.
8. **Never filter the catalogue on a KMAS match or its absence.** Cross-link and
   score; the sunspot-likelihood score is a covariate, never a cut (PI
   direction, OUTLINE §7).
9. **Long jobs must survive a disconnect.** Every pipeline runs through
   `stereo_butterflai.harvest.runner`: `--detach`, `--status`, a lock, an
   atomically-written state file, and resumption from durable on-disk state
   via `stereo_butterflai.runstate`. Never depend on the editor, the SSH
   session or an agent session staying up. This is a property the code has,
   not a stopwatch: a stage that only works attached is a bug.
10. **"No data" means NaN *or* below `preregistered.low_signal_floor`.** A
    missing observer is not always written as NaN — on two science frames it
    arrived as finite near-zero noise that every guard passed (D15). Any
    statistic answering "what does this frame show" goes through
    `fits_map._mask_low`. Never test for NaN alone, and never trust a coverage
    fraction you did not compute after the floor.
11. **Carrington is defined in one place.** SPICE (or Horizons) supplies a
    position vector; `sunpy`'s `HeliographicCarrington` turns it into a
    longitude, via `grid.L0` and `geometry.ephemeris.to_carrington`, which are
    the same definition. Never use `grid.L0_closed_form` for a longitude the
    science depends on: its error is a ~1.4° **annual** oscillation (D9), and
    an annual systematic in longitude is exactly what Headline B cannot
    absorb.
12. **Resumption keys on `config.section_hash`, not `config_hash`.** The
    whole-file hash is the provenance record and goes in every manifest; a
    stage's ledger keys on the sections that stage actually reads, so an
    unrelated config edit in a later workstream cannot declare a finished
    product stale. One ledger implementation, in `runstate.py`.

## Layout

```
config/project.yaml          eras, archive, grid, storage, paths, resources,
                             preregistered  -- hashed into every manifest
stereo_butterflai/
  grid.py                    THE conventions module.  Import coordinates here.
  reduce.py                  native 0.1 -> working 0.4 deg/px, with the edge rule
  config.py                  load_config(), config_hash(), validation
  resources.py               shared-machine caps: workers, BLAS threads, memory
  provenance.py              run manifests: git sha, config hash, input sha256s
  io/  fits_map naming store tables
  harvest/ index mirror runner qc cadence ingest                    (W1)
  runstate.py                the shared resume ledger (fsync'd JSONL)
  geometry/ kernels ephemeris emission seams png_markers           (W2)
  photometry/ detect/ track/ crosslink/ catalog/ stats/            (W3..W9)
pipelines/
  check_conventions.py       print every convention for eyeball check
  harvest_fits.py            W1 stage 1: mirror the archive (--detach/--status)
  ingest_cube.py             W1 stage 2: FITS -> cube, manifest, slot table
  run_w1.sh                  the whole W1 chain, detachable
  make_w1_figures.py         the W1 figure set
  verify_w1.py               cross-check the cube against things W1 did not write
  fetch_kernels.py           W2 stage 1: the SPICE mirror (--detach/--status)
  build_geometry.py          W2 stage 2: ephemeris table + geometry cube
  fetch_png_sample.py        W2 stage 3: PNGs for the burned-in marker check
  measure_seams.py           W2 stage 4: seams and the Carrington convention
  run_w2.sh                  the whole W2 chain, detachable
  make_w2_figures.py         the W2 figure set
  verify_w2.py               cross-check the geometry against Horizons and pixels
  make_fixtures.py           synthetic fixture (--check verifies reproducibility)
  make_real_fixture.py       reduce downloaded FITS into the committed fixture
  make_kmas_fixture.py       extract the KMAS excerpt incl. its F2 defect
tests/                       pytest; see tests/fixtures/README.md
docs/                        conventions.md, known_dirt.md
data/ output/                gitignored, on /d0
```

## Status

**W0 (scaffolding), W1 (harvest and ingest) and W2 (geometry) are complete** —
see the reports, [w0-scaffolding.md](docs/results/w0-scaffolding.md),
[w1-harvest-ingest.md](docs/results/w1-harvest-ingest.md) and
[w2-geometry.md](docs/results/w2-geometry.md). **W3 (photometric conditioning)
is next, and it is the project's one gate**: measure the centre-to-limb curve
against the emission angles W2 now supplies, re-derive hazard H1 on the FITS,
and decide whether Headline B survives.

W0 delivered: repo layout, the `stereo-bfly` env, the hashed config with the
pre-registered ladder and rotation laws, the grid/reduce/store/resources/
provenance modules, three fixtures (synthetic with ground truth, 3 real reduced
frames with verbatim headers, a KMAS excerpt carrying its F2 defect), both docs,
and 60-odd tests including an end-to-end smoke test that detects, wrap-handles
and links the synthetic cube against ground truth without touching the archive.

W1 delivered: the verified 76 GB mirror of the harvest window, the 0.4°/px Zarr
cube with its coverage variable, the populated frame manifest, the observing-slot
table, the detached-run machinery, and three findings:

- **The FITS science window ends 2014-08-18, not 2014-09-30** (D13). The next
  frame is 441 days later; `era.science.end` is now the measured value.
- **A missing observer does not always arrive as NaN** (D15). On two science
  frames a 125° and 103° wedge of longitude arrived as near-zero *finite* noise,
  so every guard reported 0.00% longitude gap and 99.99% coverage while a third
  of the map was unobserved — and the zeros set those frames' thresholds 25–34%
  too low. `preregistered.low_signal_floor` now defines no-data as NaN **or**
  sub-floor, in one place every statistic routes through.
- **One frame does lose an observer honestly** (D14, as NaN). Three of 2446
  science frames are affected in total; all three are flagged, none dropped.
  **W3 and W9 must say what they do with them.**

Not done in W1, deliberately: SPICE and the D9 `L0` discrepancy (W2), the PNG
mirror and decode (W2 for the ephemeris cross-check, W8 for the burned-in NOAA
labels), the 195/284 channels, detection/tracking/catalogue (W4/W5/W7).

W2 delivered: the verified SPICE kernel mirror, the per-frame observer
ephemeris, the `mu`/`winner` geometry cube, the PNG marker cross-check, the
seam measurement, and these findings:

- **Defect D9 is resolved, and it was never a disagreement about convention.**
  The closed form advances L0 at a *uniform* synodic rate; Earth's orbital
  angular velocity is not uniform. `sunpy − closed form` is a smooth **annual**
  curve of ~1.4° amplitude. `grid.L0` is confirmed authoritative, and the
  closed form must never be used for a longitude the science depends on.
- **The three one-observer frames name their missing observer from geometry
  alone** — SDO on 2013-03-11 and 2011-10-27, STEREO-B on 2012-03-25 — and
  measure the compositor's effective limb cutoff, which is *not* the same on
  all three.
- **The PNG sub-observer markers are small 2–3 px dots, not the ring-and-cross**,
  settling the scoping note's open question; they agree with SPICE to ~0.6°.
- **The inter-instrument seam is a tilted curve, sweeping a median 10.8° of
  longitude across |lat| ≤ 45 (p90 14.8°)** — comparable to or wider than the
  window one would search in, so any column-wise seam statistic measures noise.
  Seams must be de-tilted before they are stacked.
- **The compositor did not use the closed form.** The measured-minus-predicted
  seam longitude carries an annual term of **0.085 ± 0.085°** — consistent
  with zero, and excluding the closed form's 1.914° at 22σ. The cube's
  longitudes carry **no annual systematic**, which is the risk Headline B
  could not have absorbed. Note the per-frame seam itself is **not** detectable
  at 304 Å (seam/control gradient ratio 0.814); the bound comes from the
  de-tilted stack over 400 frames.

## Verification

```bash
conda env list | grep stereo-bfly            # must be under /d0
df -h /home                                  # must be unchanged by a build
grep -rn "import cuml\|import cupy\|import torch\|import jax" stereo_butterflai/
grep -rn "cpu_count()" stereo_butterflai/ pipelines/
python pipelines/check_conventions.py
python pipelines/make_fixtures.py --check
python pipelines/verify_w1.py                # 44 independent cross-checks
pytest -q
python pipelines/make_w0_figures.py --native <dir-with-one-native-frame>

# W1, unattended: start it, then disconnect anything you like
bash   pipelines/run_w1.sh --detach
bash   pipelines/run_w1.sh --status      # from any later shell, any day
tail -f output/logs/w1_chain_latest.log
python pipelines/harvest_fits.py --verify   # re-hash the mirror; must be 0 bad
```

## Related repos

- `/d0/amunozj/git_repos/sunspot-homogenization` — produces the KMAS near-side
  reference (`output/groups/kmas/kmas_12_final_all_1954-2026.csv`). Its findings
  F1 and F5 are our D8 and D7; its F2 is our D6.
- `/d0/amunozj/git_repos/butterflai2` — the project this feeds back into (W11).
