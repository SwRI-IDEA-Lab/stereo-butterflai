# Conventions — normative

This file is the single normative statement of every coordinate, format and
resource convention in this project. **Anything elsewhere that contradicts this
file is a bug in the other file.** Known defects in the inputs live in
[known_dirt.md](known_dirt.md).

Print the live values any time with:

```
python pipelines/check_conventions.py
```

---

## 1. Coordinates

The native maps are `3601 × 1801` float32 at 0.1°/px. **The FITS WCS is wrong on
both axes (defect D1) and is never read.** The mapping is hard-coded in
[`stereo_butterflai/grid.py`](../stereo_butterflai/grid.py):

```
lat = (row - 900) * 0.1      # row 0 = -90°, row 1800 = +90°
lon = col * 0.1              # col 0 = 0° Carrington  (NOT what CRPIX1=1801 implies)
```

Every module imports its coordinates from `grid.py` and defines none of its own.

### The working grid and its edge rule

`3601` and `1801` are not divisible by 4, so the reduction to 0.4°/px must say
what it drops:

1. drop native column 3600 — the same physical meridian as column 0;
2. drop native row 1800 — the `+90°` pole point;
3. NaN-aware block-mean 4×4 over rows 0–1799 and columns 0–3599.

Result: `900 × 450`, cell centres at `lon = 0.15 + 0.4 j` and
`lat = -89.85 + 0.4 i`. The grid is **asymmetric by 0.1° in the topmost polar
cell**. This is deliberate and harmless — all science is `|lat| < 60` and
cos(lat) weighting drives the polar cells to ~zero weight. The exact cell-centre
arrays are written into every store as coordinate variables, so nothing
downstream recomputes them.

Working at 0.4°/px costs nothing at region scale: object counts agree to ±1 and
areas to within ~8% against native, for a 16× saving.

### Area

`cell_area_deg2(lat) = dlon · dlat · cos(lat)` — the weighting the outline and
the notes specify. Summed over the working grid it closes on the sphere to a
**relative 1.6e-6**; that residual is the finite-cell quadrature error and is
expected. Do not "fix" it — doing so would make our areas differ from the
notes' measured numbers for no scientific gain. `cell_area_deg2_exact` exists
if an exact spherical area is ever genuinely needed.

`deg2_to_uhem` converts to millionths of a hemisphere, the unit the sunspot
catalogues use. Every comparison against KMAS goes through it.

### Longitude wraps — and so must every neighbourhood operation

Wrap-around is unaddressed across the entire published literature on this
problem; handling it is a small genuine contribution of this project.

Use `wrap_lon` and `lon_delta` instead of raw arithmetic. For anything with a
neighbourhood, **double first, then operate, then label, then undouble**:

```python
doubled = grid.double_longitude(mask)
doubled = binary_opening(binary_closing(doubled, se), se)
labels  = grid.undouble_labels(ndimage.label(doubled)[0], mask.shape[-1])
```

Running morphology on the single-period array first silently breaks the seam:
scipy's `binary_erosion` treats outside-the-array as background, so an opening
eats the boundary columns and leaves a 1–2 px gap at lon 0/360. The object is
then genuinely disconnected before labelling ever sees it. This was found by
the W0 smoke test, which is why that test exists.

### Spacecraft sign — easy to get backwards

**STEREO-A leads Earth**, so the sub-A point crossed Earth's central meridian in
the past and sits at **higher** Carrington longitude than `L0` (which decreases
with time). Sub-B sits **lower**. See `grid.SUB_SPACECRAFT_SIGN`. The notes
record getting this backwards once already.

### Sub-Earth longitude

`grid.L0()` wraps `sunpy.coordinates.sun.L0` and is **authoritative**.
`grid.L0_closed_form()` is a cross-check only. They disagree, along with the
burned-in PNG marker, by ~1.8° — defect D9, to be resolved in W2.

---

## 2. Formats

| product | format |
|---|---|
| cubes, working | **Zarr v3** via xarray, one chunk per frame `(1, 450, 900)` |
| cubes, release | **HDF5**, exported at W7; round-trip proven bitwise in W0 |
| tables | **Parquet** |
| lineage | **Parquet** node table + Parquet edge list — never a pickled graph |
| manifests | **JSON**, written beside every product |

One chunk per frame is what makes W1's harvest safely parallel: concurrent
writes to independent chunks are safe in Zarr and are not in HDF5.

Lineage is never pickled because W7 releases under a DOI and the graph must be
language-neutral.

---

## 3. Pre-registration

`config/project.yaml` holds a `preregistered:` block, and the whole config is
hashed into every product manifest. Changing the block changes the hash, which
is what makes the pre-registration checkable after the fact.

- **Thresholds are always multiples of the per-frame quiet-Sun median**, never
  absolute DN/s. The quiet-Sun median falls 373 → 215 DN/s across the series
  (hazard H2 / defect D4). Ladder: `[1.6, 1.9, 2.2]`.
- **Rotation laws are used for prediction inside the tracker only, never fitted
  to the data the longitude statistic is then computed on** — that is the 2003
  error, and a 2025 review states flatly that nest identification "is sensitive
  to the rotation rate assumed". Report sensitivity across ≥3 laws.

Coefficients are **not transcribed into this repo**. They are taken by name
from `sunpy.sun.models.differential_rotation`, so there is nothing to mistype,
and `tests/test_config_and_resources.py` pins the resulting deg/day values:

| model | source | deg/day at the equator (sidereal) |
|---|---|---|
| `howard` | Howard et al. (1990), small magnetic features — [doi:10.1007/BF00156795](https://doi.org/10.1007/BF00156795) | 14.3263 |
| `snodgrass` | Snodgrass (1983), via Beck (2000) — [doi:10.1023/A:1005226402796](https://doi.org/10.1023/A:1005226402796) | 14.1135 |
| `allen` | Allen's *Astrophysical Quantities* | 14.4400 |
| `rigid` | sidereal Carrington rate | 14.1844 |

Reference law: `howard`, because it is fitted to **small magnetic features**,
which is the closest available analogue to EUV plage.

---

## 4. Machine constraints

**This is a shared machine. Nothing may take more than 2/3 of any resource.**

Enforced in [`stereo_butterflai/resources.py`](../stereo_butterflai/resources.py)
and validated in `config.py`, not left to discipline:

- `resources.worker_count()` — **never** `os.cpu_count()`. Capped at 40 of 64.
- `resources.thread_env()` / `apply_thread_limits()` — bounds `OMP`, `OPENBLAS`,
  `MKL`, `NUMEXPR` and `VECLIB` threads. This matters more than the pool size:
  an unconstrained BLAS runs 64 threads *inside each* worker.
- `resources.memory_guard()` — refuses rather than triggering the OOM killer on
  someone else's job. Cap 600 GB of ~1007 GB.
- **No GPU.** `use_gpu` is `false` and config rejects `true`. Nothing in W0–W11
  as scoped needs one. If the W4 CNN upgrades are ever pursued, that is a
  separate decision that starts by checking who else is on the GPUs.
- **No unconditional GPU import** anywhere (`cuml`, `cupy`, `torch`, `jax`) —
  defect D8, inherited as a lesson from the sibling repo.

### Disk

`/home` has **under 10 GB free**; `/d0` has terabytes. Data and products live
under the repo (which is on `/d0`) and are gitignored. Override with
`$STEREO_BFLY_DATA`.

Conda's `envs_dirs` and `pkgs_dirs` already resolve to `/d0` via `~/.condarc`.
**pip does not** — its cache defaults to `/home/<user>/.cache/pip`, already
15 GB. Always:

```
export PIP_CACHE_DIR=/d0/$USER/.cache/pip
```

The environment is deliberately all conda-forge (including `spiceypy`) so the
`pip:` section is empty and this rarely bites.

### `aiapy`

Listed in the outline's W0 line, but it exists for **raw** AIA preparation (PSF
deconvolution, degradation correction). This project consumes **already
composited** JHU/APL maps and never touches raw AIA, so it is an optional extra
(`pip install -e '.[aia]'`), not a core dependency.
