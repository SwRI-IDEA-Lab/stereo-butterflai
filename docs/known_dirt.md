# Known dirt

Every defect in the inputs or the environment that can silently corrupt a
result, with the guard that catches it. Add a row here *and* a test before
relying on anything new.

Normative conventions: [conventions.md](conventions.md). Scientific context:
[../OUTLINE.md](../OUTLINE.md) §3 (hazards) and §6 (failure modes).

| # | Defect | Guard |
|---|---|---|
| **D1** | **FITS WCS wrong on both axes.** `CTYPE='CRLN-CEA'/'CRLT-CEA'` with `CDELT=0.1` would span ±57.3° over 1801 px. `CRPIX1=1801` puts the longitude origin 180° from where it is. Verified against the PNG for the same timestamp: correlation 0.843 linear-latitude vs 0.12 sin-latitude vs 0.095 flipped. | `grid.py` hard-codes the mapping; `io/fits_map.py` never calls `astropy.wcs`; `config._validate` rejects `trust_header_wcs: true`; `test_fits_and_wcs.py` asserts the bad cards are **still present** on the committed real headers, so a reprocessed archive fails a test instead of silently shifting every longitude by 180°. |
| **D2** | **No `DATE-OBS`.** The observation time exists only in the filename. The header has no `BUNIT` and no ephemeris either. | `io/naming.parse_frame_name` is the single source of truth and raises rather than guessing; `test_naming.py`. |
| **D3** | **`DATE = '2016-01-26'` on pre-2016 files** — a bulk reprocessing boundary, not an observation time. | `archive.reprocessing_date` in config; `post_reprocessing` QC flag; `test_fits_and_wcs.py`. |
| **D4** | **Quiet-Sun median drifts 373 → 215 DN/s** (p99 1500 → 645) across the series, part detector degradation and part the non-photospheric component of the emission — **so a degradation correction alone will not fix it.** No primary source for STEREO/EUVI degradation rates could be found anywhere. This is hazard **H2**. | All thresholds are multiples of `io/fits_map.quiet_sun_level` (a per-frame statistic); the synthetic fixture carries the full drift; `test_hazards.py` shows a fixed threshold drifting (CV 0.51, area 1186 → 169 deg²) where the relative one holds (CV 0.14, 1186 → 1302) — see figure `f03`. |
| **D5** | **Cross-instrument scalings are hard-coded and disclaimed** by the compositing routine's own docstring ("should not be interpreted as an actual cross-calibration factor"); **EUVI-A is never normalised against EUVI-B at all**; seams are joined winner-takes-all with no blending. The array is a cross-instrument *relative* intensity, not a radiometric one. | Recorded in the cube's `units` attribute; W3's business. Caplan, Downs & Linker (2016) publish correction coefficients at `predsci.com/chd`. |
| **D6** | **KMAS reuses a `group_id` for physically distinct groups** — 414 group-days across 289 ids, 1.30% (the sibling repo's finding F2). Daily counts are unaffected; **lifetimes are** (median `obs_duration` 11 d vs 5 d). Since this project is about identity and lifetime, the defect sits directly on the comparison axis. | `tests/fixtures/kmas_2012.csv` deliberately includes 13 such ids (e.g. `KMAS_2012_354`, seen in 2012-01 and again in 2012-12, a 345-day gap); `test_kmas_fixture.py` pins them. **W6(b) must repair or exclude these ids before building the recurrence linkage table, not after.** |
| **D7** | Sibling repo's F5: `setuptools.backends.legacy:build` does not exist, so `pip install -e .` cannot work there. | Our `pyproject.toml` uses `setuptools.build_meta`; the editable install is in the verification block in `CLAUDE.md`. |
| **D8** | Sibling repo's F1: an unconditional `cuml` import blocks every run in an environment without it. | **No unconditional GPU import anywhere** (`cuml`, `cupy`, `torch`, `jax`); `use_gpu: false` and config rejects `true`; grep in the verification block. |
| **D9** | **`L0` disagrees across three sources** at 2012-03-01T00:06:15: sunpy 47.57°, closed form 46.61°, burned-in PNG marker 48.4° — a 1.8° spread where the notes recorded "agreement to 1.2 deg". | `test_ephemeris.py` pins all three and the spread. `grid.L0` (sunpy) is authoritative meanwhile. **Resolve in W2**, which is where SPICE arrives; do not adjudicate earlier. |
| **D10** | **pip caches to `/home/<user>/.cache/pip`** (already 15 GB) on a partition with under 10 GB free. Conda's dirs already resolve to `/d0`. | `export PIP_CACHE_DIR=/d0/$USER/.cache/pip`; the env is all conda-forge so the `pip:` section is empty; `test_config_and_resources.py` asserts no data path resolves under `/home/`. |
| **D11** | **Shared machine.** `os.cpu_count()` reports 64, and an unconstrained BLAS multiplies that inside every worker. | `resources.worker_count()` / `thread_env()` / `memory_guard()`; config rejects `max_workers` above 2/3 of the cores; grep for `cpu_count()` in the verification block; the test suite runs single-process. |
| **D12** | **Morphology breaks the longitude seam.** `binary_erosion` treats outside-the-array as background, so an opening run on the single-period array eats the boundary columns and disconnects a seam-straddling object *before* labelling sees it. Wrap-aware labelling cannot then recover it. | Double **first**, then every neighbourhood op, then label, then undouble — documented in `grid.double_longitude`; `test_smoke_end_to_end.py` asserts the seam object is one object in every frame and occupies columns at both ends. Found by that test. |

## Still open, deliberately

Three loose ends from scoping, each worth about one command, none blocking W1:

- Does HEK hold *any* pre-2010 or STEREO AR events?
  `Fido.search(a.Time('1997-01-01','1997-02-01'), a.hek.EventType('AR'))`.
- Which FITS component is the sub-Earth symbol in the PNGs — two candidates
  6.5° apart on one frame. Feeds D9.
- `ssc_aia_304_factor.dat` and `scc_bytscl.pro` were 404 on the SSW web mirror;
  both are in the SolarSoft tarball and would pin down the PNG→DN/s inverse
  exactly. Feeds D5.
