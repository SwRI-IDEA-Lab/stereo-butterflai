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
| **D9** — **RESOLVED in W2** | **`L0` appeared to disagree across three sources** at 2012-03-01T00:06:15: sunpy 47.57°, closed form 46.61°, burned-in PNG marker 48.4°. It is not a disagreement about convention. The closed form `360(1 − frac((JD − 2398167.4)/27.2753))` advances the sub-Earth longitude at a **uniform synodic rate**, and Earth's orbital angular velocity is not uniform (e ≈ 0.0167). Measured over the **science window** (2444 frames, 2011-02 → 2014-08), `sunpy − closed form` is a smooth **annual** oscillation — mean −0.468°, range −2.388° → +1.527°, σ 1.370°, with a fitted annual term of **measured amplitude 1.936°** and a residual about it of only 0.155° (8% of the amplitude — structure, not scatter). Over the full harvest window (2928 frames) the same fit gives mean −0.637°, σ 1.340°, amplitude **1.914°**, residual 0.157°. Earth's eccentricity predicts an annual term of **order** 1.4°, which is the right size and sign but is a first-order estimate, not the measurement — do not quote the two as the same number. The 0.96° gap W0 pinned is one sample of that curve. The PNG marker sits within its own ~1° reading error (the PNG pixel is 0.36°). | **`grid.L0` (sunpy) is authoritative, confirmed.** `grid.L0_closed_form` stays as a cross-check with its error now documented and computable: `geometry.ephemeris.l0_closed_form_error`. `tests/test_geometry.py` pins the annual amplitude and that the residual about it is structure, not scatter; `tests/test_ephemeris.py` still pins the three W0 values so a silent sunpy change is caught. **Consequence for W3:** the closed form must never be used for a longitude the science depends on — its error is annual, and an annual systematic in longitude is exactly what Headline B cannot absorb. |
| **D10** | **pip caches to `/home/<user>/.cache/pip`** (already 15 GB) on a partition with under 10 GB free. Conda's dirs already resolve to `/d0`. | `export PIP_CACHE_DIR=/d0/$USER/.cache/pip`; the env is all conda-forge so the `pip:` section is empty; `test_config_and_resources.py` asserts no data path resolves under `/home/`. |
| **D11** | **Shared machine.** `os.cpu_count()` reports 64, and an unconstrained BLAS multiplies that inside every worker. | `resources.worker_count()` / `thread_env()` / `memory_guard()`; config rejects `max_workers` above 2/3 of the cores; grep for `cpu_count()` in the verification block; the test suite runs single-process. |
| **D12** | **Morphology breaks the longitude seam.** `binary_erosion` treats outside-the-array as background, so an opening run on the single-period array eats the boundary columns and disconnects a seam-straddling object *before* labelling sees it. Wrap-aware labelling cannot then recover it. | Double **first**, then every neighbourhood op, then label, then undouble — documented in `grid.double_longitude`; `test_smoke_end_to_end.py` asserts the seam object is one object in every frame and occupies columns at both ends. Found by that test. |
| **D13** | **The FITS product stops 2014-08-18; the PNG product does not.** The archive listing has no file between 2014-08-18 and 2015-11-03 (442 days), while `euvi_aia/304` PNGs run continuously through 2014-08-19 → 2014-10-04 and on. So the last ~6 weeks of the zero-longitude-gap window exist, but **not as FITS**. The scoping note's "2011-02 → 2014-09" came from the PNG coverage measurement and is 43 days optimistic for this project's actual input. | `config/project.yaml` `era.science.end` is **2014-08-18**, measured from the listing, and `test_config_and_resources.py` pins it; `tests/fixtures/archive_index_excerpt.html` carries the discontinuity and `test_harvest.py` asserts no frame falls inside it. Back-filling from the PNGs was considered and **rejected** — an 8-bit byte-scaled product spliced into the series mid-window is the kind of silent systematic this project exists to avoid. Asking JHU/APL to produce the missing FITS is one email and would recover ~1.6 rotations. |
| **D14** | **One science frame is missing an observer's whole wedge.** `2013-03-11T12:06:15Z` is 38.5% NaN, with a single contiguous **121.6° longitude band (69.0° → 190.2°)** empty at every latitude — almost exactly one of three observers' share of the map. The frames 12 h either side are complete (0.000% gap, 0.004% NaN). It is the **only** frame in the 2446-frame science window with any longitude gap at all, so a statistic computed over "the science era" silently mixes one 61%-covered map in with 2445 complete ones. | `qc_flags` carries `partial_coverage` on it and the `coverage` cube variable records the hole cell by cell, so any area or rate can weight it correctly rather than treat NaN as zero. `pipelines/verify_w1.py` asserts that this frame — and no other science frame — has a gap, so a second such frame appearing in a future harvest fails the check instead of passing unnoticed. **Never drop it silently**: W3 and W9 should either exclude it explicitly or weight by `coverage`, and say which. This is the *honest* encoding of a missing observer; see **D15** for the same physical event written as near-zero noise, which no guard caught. |
| **D15** | **A missing observer can arrive as near-zero noise instead of NaN, and nothing caught it.** On `2012-03-25T00:06:15Z` and `2011-10-27T00:16:15Z` a contiguous **125.2°** and **103.2°** band of longitude carries values scattered around zero (median −0.4 DN/s, running to −8), *finite in every pixel*. Both frames therefore reported a normal NaN fraction (0.012%, 0.014%), a **0.00% longitude gap**, and a 99.99% coverage fraction — while a quarter to a third of the map was not observed. The zeros dragged the quiet-Sun median down to 300.0 and 346.1 DN/s against a local trend of ~400 and ~422, so **every pre-registered threshold on those two frames was set 25–34% too low**, and the unobserved wedge — 125° of longitude, inside the science window, in a project whose headline is active longitudes — would have contributed no detections while the coverage mask declared it fine. Found only because the frames showed up as −55σ and −37σ outliers in the f02 quiet-Sun series. | `preregistered.low_signal_floor: 10.0` DN/s now defines no-data as NaN **or** sub-floor, applied in one place (`fits_map._mask_low`) that `quiet_sun_level`, `p99` and `longitude_gap_fraction` all go through, so no statistic can forget it. The floor is not tuned: across all 2928 frames the 2921 healthy ones have a minimum in-band pixel of **21.6 DN/s and not one pixel below it**, while the affected frames reach −210, so any value in (0, 20) is the same classifier — `config._validate` refuses one outside that range. `low_signal_frac` and `low_signal_wedge_deg` are manifest columns (covariates, never cuts), the `low_signal_wedge` QC flag fires on exactly these two frames, and `pipelines/verify_w1.py` pins both the frames and their widths so a third fails the check. `tests/test_harvest.py` covers the wedge, the plain-zero variant, the seam-straddling wedge (D12) and the speck-vs-wedge distinction. |

## Dogs that did not bark (W1, measured on the full archive listing)

Three defects that scoping expected, looked for in W1, and **did not find**.
Recorded because "we checked and it is clean" is worth as much as a defect, and
because the guards stay in place to catch it if the archive changes.

- **No duplicate timestamps.** Not one, in all 8866 files — not even two frames
  inside the same half-day. The `duplicate_timestamp` QC flag was inherited
  from the PNG index, where duplicates are real. It stays, and it fires on
  nothing.
- **No reprocessing boundary inside the science window.** All 2787 pre-2015
  files carry the same 2016-01 archive `Last-Modified` batch; only 2015-11
  onward were reprocessed later (2016-02, -04, -05). Defect **D3** is therefore
  a nuisance for reading dates, not a discontinuity in the series.
- **Off-hour frames are rare, not systematic.** 4 of 2928 in the harvest window
  (00:46, 12:36), against a nominal 00/12 UT grid whose real timestamps carry a
  compositing minute of `:06` or `:16`.

One thing W1 found and could not explain: the compositing minute comes in two
families, `:06` (2073 frames) and `:16` (814) within the harvest window, with
no obvious boundary. It is recorded in the frame manifest as a covariate and
registered here as a *question*, not a defect, because nothing yet shows it
matters.

## Still open, deliberately

Three loose ends from scoping, each worth about one command, none blocking W1:

- Does HEK hold *any* pre-2010 or STEREO AR events?
  `Fido.search(a.Time('1997-01-01','1997-02-01'), a.hek.EventType('AR'))`.
- ~~Which FITS component is the sub-Earth symbol in the PNGs — two candidates
  6.5° apart on one frame. Feeds D9.~~ **Closed in W2**:
  `geometry/png_markers.py` returns every candidate with its measured
  longitude and `pipelines/verify_w2.py` scores them against an ephemeris that
  is independently validated against Horizons and against the three
  missing-observer wedges, so the marker is identified by measurement rather
  than by eye.
- `ssc_aia_304_factor.dat` and `scc_bytscl.pro` were 404 on the SSW web mirror;
  both are in the SolarSoft tarball and would pin down the PNG→DN/s inverse
  exactly. Feeds D5.
