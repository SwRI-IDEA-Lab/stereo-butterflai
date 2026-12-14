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
| [docs/known_dirt.md](docs/known_dirt.md) | D1–D12: every defect that can silently corrupt a result, and its guard |
| [docs/results/w0-scaffolding.md](docs/results/w0-scaffolding.md) | **the W0 results report**, with figures: what the scaffolding measured while being built |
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
  geometry/ photometry/ detect/ track/ crosslink/ catalog/ stats/   (W2..W9)
pipelines/
  check_conventions.py       print every convention for eyeball check
  make_fixtures.py           synthetic fixture (--check verifies reproducibility)
  make_real_fixture.py       reduce downloaded FITS into the committed fixture
  make_kmas_fixture.py       extract the KMAS excerpt incl. its F2 defect
tests/                       pytest; see tests/fixtures/README.md
docs/                        conventions.md, known_dirt.md
data/ output/                gitignored, on /d0
```

## Status

**W0 (scaffolding) is complete** — see the report,
[docs/results/w0-scaffolding.md](docs/results/w0-scaffolding.md). W1 (harvest
and ingest) is next and should
start by calling `grid`, `reduce`, `io.naming` and `io.store` rather than by
inventing them.

W0 delivered: repo layout, the `stereo-bfly` env, the hashed config with the
pre-registered ladder and rotation laws, the grid/reduce/store/resources/
provenance modules, three fixtures (synthetic with ground truth, 3 real reduced
frames with verbatim headers, a KMAS excerpt carrying its F2 defect), both docs,
and 60-odd tests including an end-to-end smoke test that detects, wrap-handles
and links the synthetic cube against ground truth without touching the archive.

Not done in W0, deliberately: the ~70 GB mirror (W1), a populated frame manifest
(W1), SPICE and the D9 `L0` discrepancy (W2), detection/tracking/catalogue
(W4/W5/W7).

## Verification

```bash
conda env list | grep stereo-bfly            # must be under /d0
df -h /home                                  # must be unchanged by a build
grep -rn "import cuml\|import cupy\|import torch\|import jax" stereo_butterflai/
grep -rn "cpu_count()" stereo_butterflai/ pipelines/
python pipelines/check_conventions.py
python pipelines/make_fixtures.py --check
pytest -q
python pipelines/make_w0_figures.py --native <dir-with-one-native-frame>
```

## Related repos

- `/d0/amunozj/git_repos/sunspot-homogenization` — produces the KMAS near-side
  reference (`output/groups/kmas/kmas_12_final_all_1954-2026.csv`). Its findings
  F1 and F5 are our D8 and D7; its F2 is our D6.
- `/d0/amunozj/git_repos/butterflai2` — the project this feeds back into (W11).
