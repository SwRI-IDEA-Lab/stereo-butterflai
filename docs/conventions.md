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
| coverage | a `uint8` cube variable, 0–16 native pixels per working cell |

One chunk per frame is what makes W1's harvest safely parallel: concurrent
writes to independent chunks are safe in Zarr and are not in HDF5.

The cube carries three variables, not two. `euv304` is the reduced intensity,
`valid` is the coverage mask, and **`coverage` counts how many of the 16 native
pixels in each working cell were finite**. The block mean is NaN-aware, so a
cell on a coverage edge is the mean of however many pixels were observed —
right, but it throws away *how many*, and at a seam or in the ramp-in era's
longitude gap that number is the difference between a cell worth full weight
and one worth a sixteenth. Recovering it later would mean re-reading 76 GB, so
it is computed once in W1 and stored. `coverage == 0` exactly where `euv304` is
NaN, and a test asserts it.

Lineage is never pickled because W7 releases under a DOI and the graph must be
language-neutral.

---

## 3. Pre-registration

`config/project.yaml` holds a `preregistered:` block, and the whole config is
hashed into every product manifest. Changing the block changes the hash, which
is what makes the pre-registration checkable after the fact.

- **Thresholds are always multiples of the per-frame quiet-Sun median**, never
  absolute DN/s (hazard H2 / defect D4). Ladder: `[1.6, 1.9, 2.2]`. Measured on
  all 2446 science frames, the reference falls **401 → 346 DN/s (−13.9%)**
  across the window, so a 1.9× threshold fixed on the first frame would sit at
  **2.21×** the last frame's own quiet Sun.
- **The quiet-Sun median is computed on the WORKING grid**, over
  `|lat| ≤ analysis_lat_limit`, and that number alone is the threshold
  reference. The same statistic on the native grid runs ~0.6% lower (measured
  over all 2928 frames: mean ratio **1.00647**, range 1.0041–1.0208, and the
  working grid reads high on every single frame) — immaterial scientifically,
  fatal reproducibly if left unpinned. Detection runs on the working grid, so
  the reference is computed there. The native value rides along in the frame
  manifest as `quiet_sun_native`, a cross-check and never a threshold.
- **Do not compare either column to the scoping table's DN/s values.** The
  one-frame-per-year table in `research_notes/` (373, 375, 354, 336 …) is a
  **whole-map** median, poles included. `pipelines/verify_w1.py` reproduces
  every one of those numbers to ±1 DN/s on the whole map, and the same frames
  read 1.8% to 9.4% *higher* over `|lat| ≤ 60`. The offset is not a constant —
  it tracks how much dim polar area the frame has — so the two series are
  different quantities, not one rescaled into the other. The scoping table's
  "373 → 215 DN/s" statement is about the whole map and about a span running to
  2024, not about this project's science window.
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

**This is a shared machine. Nothing may take more than 50% of CPU or RAM, and
the GPU ceiling is 2 — a ceiling this project does not spend.** Tightened in W4
by PI instruction, from the 2/3 the project ran under through W3b.

Enforced in [`stereo_butterflai/resources.py`](../stereo_butterflai/resources.py)
and validated in `config.py`, not left to discipline:

- `resources.worker_count()` — **never** `os.cpu_count()`. Capped at 32 of 64.
- `resources.thread_env()` / `apply_thread_limits()` — bounds `OMP`, `OPENBLAS`,
  `MKL`, `NUMEXPR` and `VECLIB` threads. This matters more than the pool size:
  an unconstrained BLAS runs 64 threads *inside each* worker.
- `resources.memory_guard()` — refuses rather than triggering the OOM killer on
  someone else's job. Cap 500 GB of ~1007 GB.
- **No GPU.** `use_gpu` is `false` and config rejects `true`. Nothing in W0–W11
  as scoped needs one. `max_gpus: 2` records the PI's ceiling; it is **not** a
  permission, and `resources.use_gpu()` still returns False with it set. If the
  W4 CNN upgrades are ever pursued, that is a separate decision that starts by
  checking who else is on the GPUs.
- **No unconditional GPU import** anywhere (`cuml`, `cupy`, `torch`, `jax`) —
  defect D8, inherited as a lesson from the sibling repo.

### Long jobs must outlive the session that started them

W1 mirrors 76 GB over a public host — about two hours — and the full chain is
longer than one sitting. No pipeline may depend on an editor window, an SSH
connection or an agent session staying alive.

`stereo_butterflai.harvest.runner` supplies the machinery: `--detach` (a new
session, so the job is reparented to init), `--status` (readable from any later
shell), an exclusive `flock` so two runs cannot race, a JSON state file written
atomically, and SIGTERM handling that finishes the item in flight and flushes.
`systemd --user` is deliberately **not** used — `Linger=no` on this machine, so
such units die at logout, which is the opposite of what is wanted.

**The guarantee is restartability, not detachment.** Every stage is idempotent
and resumes from durable on-disk state: a mirrored file counts as done only at
exactly `harvest.expected_bytes`, and an ingested frame counts as done only
once its row is in the fsync'd ledger. A hard kill costs the item in flight and
nothing else.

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

---

## 5. Geometry (W2)

### SPICE supplies positions; sunpy supplies the Carrington convention

**Nothing in this repository defines Carrington except
[`grid.L0`](../stereo_butterflai/grid.py) and
[`geometry/ephemeris.to_carrington`](../stereo_butterflai/geometry/ephemeris.py),
which are the same definition.** SPICE returns a position vector; the
conversion to Carrington longitude is sunpy's
`HeliographicCarrington(observer='self')`. `heliospheric.tf` defines HCI and
HEEQ but no Carrington frame, and SPICE's `IAU_SUN` is a different convention
entirely.

That division is what makes the SPICE-vs-Horizons cross-check mean anything:
both ephemerides go through the *same* conversion, so a disagreement is about
**where the spacecraft was** and never about what Carrington means.

The chain is checked rather than asserted — Earth's barycentric position put
through it reproduces `sunpy.sun.L0` and `B0` to **1e-4 deg**, pinned by
`tests/test_geometry.py`.

### The emission angle is exact at finite distance

For an observer at Carrington `(L_o, B_o)` and heliocentric distance `D` in
**solar radii**, and a surface point at `(lon, lat)`:

```
rho = sin(lat) sin(B_o) + cos(lat) cos(B_o) cos(lon - L_o)   # cos(heliocentric angle)
mu  = (D rho - 1) / sqrt(D^2 + 1 - 2 D rho)                  # cos(emission angle)
visible  <=>  mu > 0  <=>  rho > 1/D
```

`mu = rho` is the infinite-distance limit and puts the limb at 90°, where it
actually sits at **89.73° at 1 AU**. STEREO-A and B are at ~0.956 and
~1.043 AU, so the correction **differs between observers** — precisely where
it matters, at the seams.

### Two winner rules, because the compositor's is not known to be either

The JHU/APL routine joins winner-takes-all "by apparent distance from disk
centre". Because A and B are at different distances, *apparent distance*,
*heliocentric angle* and *mu* choose different owners in a narrow band around
each seam. `emission.winner_map` computes both candidate rules; the measured
seams adjudicate. The winner map carries a **`nobody` state (0)** — the
ramp-in and two-observer eras have longitudes nobody images, and so do the
three one-observer frames.

`mu` is **NaN where no observer sees the pixel**, never 0. "Unobserved" and
"seen edge-on" are different statements, and conflating them is defect D15 in
miniature.

### The geometry product of record is the table, not the cube

`data/geometry/observers.parquet` holds nine numbers per frame and everything
else follows from it: `emission.nearest_mu` rebuilds any frame's map in about
a millisecond. `geom_0p4.zarr` (`mu`, `winner`, ~5.5 GB) is a **derived
convenience** so W3 can regress intensity on emission angle as an aligned
xarray operation. A test asserts the stored copy is bitwise what the function
returns, so the two cannot drift.

---

## 6. The config hash is split

`config_hash` covers the **whole** `project.yaml` and is the provenance
record stamped into every manifest. It is **not** what a resumable stage keys
its ledger on.

W1 keyed its ingest ledger on the whole-file hash, which was right in spirit —
"resumption must mean *this work is already done*" — and too wide in scope:
adding W2's unrelated `geometry:` block marked all 2928 ingested frames stale.
At W1 scale that is 76 seconds; after W4 it is a full detection re-run.

So each stage declares the sections it depends on, and
`config.section_hash(raw, sections)` hashes only those:

| stage | sections |
|---|---|
| ingest (W1) | `archive`, `grid`, `preregistered.low_signal_floor` |
| geometry (W2) | `geometry`, `grid` |
| photometry (W3) | `photometry`, `geometry`, `grid`, and seven `preregistered` leaves |

A section may be a whole block or a **single dotted leaf**, as ingest's entry
shows. W3 forced this: `preregistered:` is where every workstream adds its own
pre-registered constants, so a stage naming the whole block goes stale every
time a *later* workstream registers anything — exactly the failure the split
was built to prevent, one level down. Ingest in fact reads one value from that
block, `low_signal_floor` (hard rule 10), so it names that value.

`section_hash` nests each leaf under its own block, so a leaf spec and a
whole-block spec can never collide, and it **raises** on an unknown section, an
unknown leaf, or a spec that names both a block and one of its leaves. Narrow
a stage's sections to what it reads; do not name a block for convenience.

Both hashes go into every manifest. Provenance answers *what was the entire
config*; the section hash answers *is this work still valid*. The ledger
itself lives in [`runstate.py`](../stereo_butterflai/runstate.py), shared by
every stage, because a second copy of a resume mechanism is a second place for
"already done" to drift.


## 7. Photometric conditioning (W3)

### Thresholds are multiples of the field's own quiet-Sun level

Hard rule 2 says a threshold is a multiple of a per-frame quiet-Sun statistic.
That **policy** transfers from the raw field to the conditioned one; the
**level does not**. Because ε is normalised to 1 at disk centre, the
conditioned contrast has a band median of ≈0.78 over |lat| ≤ 50, not 1.0. Every
threshold is therefore computed from the field's own per-frame band median —
`detect.baseline.threshold_level(..., reference=None)` — for raw and
conditioned fields alike. Never hard-code 1.0 for a conditioned field (defect
D17).

### ε is normalised at μ = 1, fitted by NNLS, and never extrapolated downward

- **ε ≡ 1 at μ = 1**, exactly, on every latitude band. This is a convention
  chosen so the threshold policy carries over, not a physical claim.
- **Non-negative least squares**, on the basis `ε = c(1 + Σ aₖ(1 − μ)ᵏ)`. Every
  basis function is non-negative, so ε is monotone in μ and bounded below by 1
  **by construction**. An unconstrained fit was non-monotone in 8 of 12 bands
  and dipped to 0.874, inventing a darkening near disk centre out of an
  extrapolation.
- **The fit is capped, not the data.** Each band is fitted only where the stack
  is well sampled, held **flat** below that edge, and every pixel conditioned
  by the flat extension carries `eps_extrapolated`. No hard μ floor is applied
  anywhere in the primary analysis: the region a floor would cut is locked to
  the observers and rotates at the Carrington rate, which is hazard H1's
  morphology as a hard aperture (W3 report §6).

### The AFT coefficient is only defined for an AFT-form fit

`efficiency.aft_a()` raises unless the model was fitted as `ε = 1 + a(1 − μ)`.
For any higher-order model the first coefficient is the slope at disk centre —
a different quantity, and on this product a flatteringly wrong one (defect
D18). Use `slope_at_disk_centre()` when that is what is meant.

### The low-signal floor is in DN/s

`preregistered.low_signal_floor` is a threshold on raw intensity. A derived
dimensionless field has already had the no-data question answered upstream:
`conditioned_frame()` propagates NaN from `_mask_low`, so the mask is
**carried, not recomputed**. Applying the floor to a contrast deletes almost
all of it (defect D16).

### The three one-observer frames get their own geometry

W2's geometry cube computes μ and `winner` from all three observers on every
frame. On the three frames where an observer is absent, that μ is the angle to
an observer that was not looking. Any statistic that conditions those frames
must recompute μ from the observers that were actually there
(`condition.frame_geometry`), and mask the predicted-unobserved wedge with that
frame's **own** measured limb cutoff — there is no single cutoff (W2 §5).

## 8. The brightness-dependent efficiency (W3b)

### ε may depend on brightness, but only monotonically

The 304 Å centre-to-limb curve depends on brightness and reverses sign (defect
D20), so a single quiet-Sun ε is the wrong correction for an active region.
W3b's model is the **minimal** extension of the one that failed: the published
AFT form with its single coefficient allowed to depend on the pixel's quantile
within its own (μ, |lat|) cell,

```
eps(mu, lat, q) = 1 + a(lat, q) * (1 - mu)
```

with three properties that are conventions, not fit outcomes:

- **`a` is non-increasing in q**, enforced by isotonic regression. This is what
  guarantees the correction is a monotone map, so conditioning can **never
  reorder two pixels**. A non-monotone ε would let a dimmer pixel be mapped
  above a brighter one, and a detector run on the result would be measuring the
  correction rather than the Sun. `quantile_eps` asserts zero reordering.
- **ε ≡ 1 at μ = 1 for every q**, so §7's normalisation and the pre-registered
  threshold ladder carry over untouched.
- **`a` may be negative**, because the bright tail genuinely limb-darkens.
  Clipping it at zero would silently restore the defect.

**Full quantile mapping is forbidden as a conditioning method.** Equalising the
pixel distribution at every μ would flatten the observer-locked term *by
construction*, so the gate would pass while measuring nothing. If a future
workstream wants it, it needs its own pre-registration and its own gate.

### A second attempt is fitted out of sample and must preserve a known signal

Any correction fitted after a gate has already been run and failed carries two
obligations, both pre-registered in `preregistered.second_attempt`:

- **Out of sample.** `split_sample: carrington_rotation_parity` — a frame in an
  even Carrington rotation is conditioned with the model fitted on the **odd**
  rotations, and vice versa. A correction that only flattens the rotations it
  was fitted on is fitting noise. Both directions are reported, not just the
  better one.
- **Signal recovery.** A Carrington-fixed Gaussian at a fixed longitude is
  injected into the raw frames and **the whole chain is re-fitted on the
  injected data**, because that is what the real analysis does: the law is
  fitted on data that already contains the solar signal. The detected-object
  excess must survive at `signal_recovery_min` of the raw field's excess. A
  correction that passes the gate by eating the science has failed.

The verdict is the **AND** of the gate and the recovery, at every rung and area
floor. `gate_max_sigma` is **never** relaxed for a second attempt.

### σ_Poisson is the pre-registered floor, and it is the tight one

The gate is scored against `√(N / n_bins)`, which treats every detection as
independent. At 12 h cadence one object is re-detected on roughly ten frames,
so the true floor is wider and the pre-registered statistic **errs toward
killing Headline B**. `gate_statistic` also returns `sigma_empirical`, scored
against the rotation-to-rotation scatter, which absorbs that correlation.
Report both; decide on `sigma_poisson`. Never substitute the looser one.

## 9. Detection and the catalogue (W4)

### The ladder is restricted, and the restriction lives in the product

W3b's gate passed 5 of 6 cells. The PI licensed the **restricted** ladder:
1.6×/15, 1.9×/4, 1.9×/15, 2.2×/4, 2.2×/15 deg². **1.6× / 4 deg² is excluded**
(1.60σ against a pre-registered 1.0σ).

The excluded cell is **detected and kept**, written with `licensed = False`.
It is not deleted: deleting it would make the restriction invisible in the
product and unauditable in W8. No statistic may default to it, and
`catalog/schema.py` refuses a table whose `licensed` column disagrees with
the pre-registered ladder.

**The primary cell is 1.9× / 15 deg², baseline detector, parity ε**, fixed in
config before any per-cell number was looked at. `primary` must select
exactly one (rung, floor, detector, split).

### The catalogue is validated on write

Validating on read is the wrong end: a catalogue that is wrong on disk has
already been copied, cited and tracked by the time anyone reads it strictly.

### A stage keys on the sections THAT STAGE reads — the stage, not the workstream

Hard rule 12, stated at the granularity defect D23 showed it needs. The
conditioned cubes key on `work_hash_q()` because they read only photometry;
detection and the benchmark key on `work_hash_w4()` because they read the
ladder. Editing the ladder must not rebuild a cube.

### A second detector is gated, never merely compared

W4 implements one pre-registered alternative detector and scores it through
the **same unchanged criterion** the baseline passed (`gate_max_sigma = 1.0`).
Three rules keep that honest, and all three are enforced rather than promised:

- **The threshold policy is the only thing that changes.** The upgrade calls
  `baseline.detect(..., absolute=level)`, so the morphology, the wrap
  doubling, the labelling and the cos(lat) area floor are the same code. A
  difference in the two verdicts is then attributable to the threshold and to
  nothing else; `verify_w4.py` check 15 recomputes it from the cube.
- **One statistic decides.** Where a reimplementation and its pre-registration
  disagree, both are run and the **pre-registered** one decides; the other is
  written with `decides = False` and labelled a diagnostic wherever it appears.
  Running two statistics and quoting the one that passed is a second bite at a
  pre-registered criterion. `verify_w4.py` check 16 recomputes the verdict
  from the deciding rows alone.
- **The promotion rule is committed before the run.** `promote_if` is in
  config, so the manifest's config hash is the evidence. Either outcome is a
  result: a detector that is not promoted is still a measured comparison.

### A reimplemented method is re-read before it is implemented, and cited to the paper it is in

Defect **D24**: a rule can be attributed to the wrong paper through a plan, a
config pre-registration and a project instruction without any number being
wrong, and no numeric check can catch it. The module implementing a published
rule names the **sentence** each constant comes from, and names the paper it
is **not** when a nearby paper is the likely confusion. Where the
reimplementation departs from its source — a different statistic, a different
area floor, a channel the project does not have — the report says so in those
words rather than describing itself as the published method.

### What KMAS may and may not be used for

**Recall, yes. Precision, never.** A KMAS sunspot group is a region that was
definitely there, so asking whether the detector found it has a right answer.
An EUV 304 Å detection with **no** KMAS group is spotless plage, **not** a
false positive. No precision number may be computed from the benchmark or
derived from its outputs, and the EUV-to-sunspot ratio is quoted only with
the published 2–5× beside it.

**It selects nothing** (hard rule 8). The operating point is pre-registered by
gate margin before any recall number exists. Low recall is a measured property
for W9's selection function to carry, never grounds to re-pick a cell. The
benchmark reads the **cube**, not the catalogue, and a test fails if any
catalogue-writing module names the KMAS config key.

**Recall is reported against emission angle to the winning observer**, never
against distance from the sub-Earth point and never against longitude: the
near side rotates in Carrington longitude at exactly the Carrington rate —
hazard H1's period — so that axis is confounded by construction.

**Near-side-ness comes from our own geometry** (`grid.L0`, W2's ephemeris),
never from KMAS's `dist_center`, which spans 0–177 and cannot be an on-disk
angle. **Matching keys on (epoch, lon, lat), never on `group_id`**, which
defect D6 corrupts.

**Recall belongs to a detector, never to the data.** Every catalogue carries
its own completeness curve, measured with the detector that wrote it
(`benchmark_kmas.py --detector …`, one table per detector, never written over
another's). Pairing one catalogue's completeness with another's objects is an
error of the size of the difference between them — at the W4 promotion, about
40 percentage points. A selection function states which catalogue its curve
came from.

**A recall number that disfavours the promoted detector changes nothing.**
This is when hard rule 8 earns its keep rather than when it is convenient:
W4's promotion was pre-registered on the gate and on signal recovery, the
near-side benchmark then measured the promoted detector as markedly *less*
complete, and the operating point did not move. What a measurement like that
licenses is an explicit, recorded decision for the PI — not a quiet
re-selection.

### A choice of catalogue is not a revocation of a verdict

When two products have each been licensed by a rule of their own, choosing
between them is a **third** decision and is recorded as its own constant. It
never edits either rule's record.

W4 is the worked example. A pre-registered gate promoted the adaptive
detector on an observer-locked systematic (6 of 6 cells against 5 of 6). The
PI then chose the **baseline** for W5's tracks, on completeness (0.9265
against 0.5292). Both records stand: `preregistered.promotion` still reads
`promoted: true` with `primary.detector: adaptive`, and
`preregistered.tracking` separately names what W5 tracks, with
`revokes_promotion` **validated false**.

The failure this guards against looks like tidying up — someone notices the
two blocks disagree, concludes one is stale, and reconciles them. That would
delete a pre-registered verdict using a measurement taken afterwards, which
is decision D4 wearing a different hat. The guard is a validator, a verifier
check and three tests, not a paragraph.

**Each such choice carries its own resume key**, so re-deciding it restamps
only what depends on it. W4 ends with five: `work_hash_w4` (baseline
detection), `work_hash_upgrade` (the gate), `work_hash_promoted` (the
promoted catalogue), `work_hash_track` (W5's tracks), and the photometry
keys upstream.

**And the direction of the choice is stated.** A selection that moves toward
the *larger* measured systematic cannot manufacture the detection the project
is testing for; one that moves away from it must be argued much harder. W4's
did the former, and the report says so where the choice is recorded.

### Containment means containment

A group is recovered if it falls **inside** an object's footprint, tested
against the label map. Not a bounding box — a box is not a footprint. Not a
radius, and never a nearest-object fallback, which would turn containment
into proximity: the rule OUTLINE §6(a) explicitly rejected.

## 10. Tracking and identity (W5)

**Normative.** These are the rules a later workstream must not quietly break.

### 10.1 The graph is the product; tracks are views of it

The lineage is stored **once**, as a Parquet node table and a Parquet edge
list (§2: never a pickled graph). Both identity policies are deterministic
reductions over that one graph, computed on read:

```
dominant_parent :  edge.mutual
strict          :  edge.mutual and n_parents == 1 and n_children == 1
```

Because `mutual` already means *each endpoint is the other's largest overlap*,
the two policies differ by exactly the merge/split clause. **`strict` is
primary** (DeForest et al. 2007, the canonical solar rule); both are reported
for every track statistic, so the policy is a covariate and never a hidden
assumption. Identity edges form a matching, so a track is a simple chain, and
`tracks.assign_tracks` **asserts** it: a duplicated in- or out-edge would fuse
two physically distinct regions into one lifetime, silently.

**Store measurements, derive labels.** Every edge carries `inter_deg2`, both
overlap fractions and IoU; `kind` is a pure function of those plus
`merge_split_min_fraction`. A reader can reclassify without re-associating.

### 10.2 Overlap is pointwise. Prediction is not.

D12's doubling rule exists for **neighbourhood** operations. An intersection
of two undoubled label arrays is elementwise and already correct at the seam,
so association needs no doubling. What must wrap is the **gap-closing shift**
(`np.roll` on the longitude axis) and **every longitude difference**, which
goes through `grid.lon_delta`. A raw subtraction puts a seam-straddling object
360° away.

### 10.3 Prediction is gap-closing only, and the measured drift never feeds back

The rotation law is a **prediction term for bridging gaps**, never an input to
frame-to-frame association — over 12 h the four laws disagree by well under an
object's own size, and consecutive-frame edges are identical under all four.

The per-track measured drift is an **output**. Fitting a rotation law to the
data a longitude statistic is then computed on is the 2003 error (hard rule
7), and the separation is structural, not promised: **`track/rotation.py` must
never import `track/drift.py`**, asserted by both `tests/test_track.py` and
`verify_w5.py` check 14 by parsing the source.

**No rate in the ladder is a sunspot rate.** sunpy documents `allen` as
Allen's *Astrophysical Quantities*. Registering a fifth law is a
pre-registration, not an edit (defect D24).

### 10.4 An empty label is not an object

`detect.baseline.detect` numbers its output `1..n` with no gaps. Any code path
that **clips** a stored label map rather than re-detecting it — the
near-side-blinded control does — breaks that invariant and leaves holes.
Anything enumerating `1..max(label)` must skip labels with no pixels, or it
creates nodes with NaN centroids and zero area that track as themselves
(defect D27).

### 10.5 A survival statistic needs failures in its denominator

`survived_transit` is **vacuous by construction** and is reported as such
(defect D26, W5 report §6). A transit is defined as a far-side run inside one
track, so it cannot exist unless identity already carried across it. Never
quote it as a result. The same caution applies to `n_far_side_entries` and
`n_far_side_returns`: an entry requires a near-side node followed by a
far-side node *in the same track*, so they bound the tracker's **continuity**,
not a region's survival. Changing `preregistered.tracker.survival_definition`
is a pre-registration decision.

### 10.6 An estimator may be corrected; a pre-registered constant may not

The drift profile quotes the **median** with `1.4826·MAD/sqrt(n)`, not an
inverse-variance mean: on three-point fits the formal OLS error is unreliable
in a direction that manufactures false precision (defect D28). Choosing a
robust estimator is a method correction, because the estimator was never
pre-registered. Changing `merge_split_min_fraction`, the ladder, the gap
horizon or the rotation law to make a result come out better is not.

### 10.7 Tracking the series backwards must give the same edges

Mutual maximum overlap is symmetric, so a correct implementation is
time-reversible up to gap closing, which looks forward only. The forward-only
edge count is a **measured defect rate**, reported, not a target.

---

## 11. Cross-linking an external catalogue (W6)

**Normative.** W6 is the first workstream that makes an assertion *about
somebody else's catalogue*. These rules are what keep the assertion smaller
than the evidence.

### 11.1 A cross-link is additive. It selects nothing.

`preregistered.crosslink.may_select` and `.score.may_select` are both
validated **false**, and `config._validate` refuses the file otherwise. An EUV
detection with no sunspot group is **spotless plage, not a false positive**;
an EUV object the score ranks low is a low-scoring object, not a rejected one.
This is hard rule 8 and PI decision D4, and W4's reasoning transfers verbatim:
the near-side statistic is allowed to *describe* the catalogue and never to
*re-pick an operating point* in it. The rule earns its keep precisely when the
external catalogue disagrees with a choice already made.

### 11.2 Matching is containment, at the group's own pixel

`match_rule: footprint_containment` — the group's own (lon, lat) cell must
carry a non-zero label. No radius, no bounding box, no nearest-object
fallback, and the same rule W4's benchmark uses, so recall and the cross-link
cannot describe different data while appearing to describe the same.

**Geometry is read at the group's position, never at the matched object's.**
Reading μ at the object's centroid means unmatched groups have no μ, so the
recall-versus-μ curve is computed over recovered rows only and returns 1.0000
in every bin. A covariate for a *miss* must be computable for a miss.

### 11.3 Emission angle is to the winning observer

`condition_on: mu_to_winner`, validated. A far-side object at STEREO-A disk
centre is seen under **better** geometry than a near-side object at Earth's
limb; conditioning on the Earth angle mixes the two and is the shape of defect
D22. The two near-side definitions — the tracker's and the cross-link's — must
be **equal**, and `_validate` compares them.

Carrington longitude comes from `grid.L0` and SPICE and nowhere else (hard
rule 11). An external catalogue's own distance or longitude column is **not**
ours: `verify_w6.py` and a test **parse** the W6 sources to prove none reads
`dist_center`. Naming a banned column inside a guard is not a use, which is
why both check the AST and not the text — the same distinction `verify_w5.py`
draws for the core-count call.

### 11.4 A sentinel row is not a null

Any "no data" marker written as valid-looking values must be identified by the
**conjunction of its fields**, and that conjunction must be shown to be unique
in the real data before it is used. Defect D29 is the instance: a KMAS day
with no groups arrives as a group at (0, 0) with zero area and a midnight
timestamp, and each of those alone is a legitimate measurement. The marker is
a **column**; the rows are kept; the counts are reported either way.

An external catalogue that records one row per observing day needs an
**exposure record** before any absence can be read as a measurement — without
it, "no group" and "not observed" are the same row. The verdict
(`observed` / `not_observed` / `ambiguous`) is derived from physics (a group
lives days to weeks, so a flanked empty day was not observed), is **reported,
and is never a cut**.

### 11.5 Repairing an external identifier may not read our own data

Where an external id is repaired so it can carry identity (defect D6), the
repair reads **only that catalogue's own fields** —
`kmas_id_repair.uses_euv` is validated false and a test parses the module. Our
continuity is the *evidence* for a recurrence assertion; letting it also decide
which external ids to split would make the assertion circular.

The gap constant is a **structural separator, not a tuned cut**, in the sense
§3 gives `low_signal_floor`: the band between the largest within-run gap and
the smallest reuse gap is measured **before** the value is registered, the
value sits strictly inside it, and the band is re-measured every run so a
future release that narrows it fails a check instead of passing quietly.

### 11.6 A recurrence link is not a survival statistic

A link exists **only where identity already carried**. The failures produce no
link, exactly as they produce no transit — §10.5 and defect D26, one
workstream later and in a product other people will cite.
`catalog/recurrence_schema.py` **raises** on a column named `survived` or
`is_survival_statistic`, `recurrence.is_survival_statistic` is validated
false, and a test asserts each. Three places, deliberately.

**Purity is a column, never a cut**, and it is measured as **concurrency**:
the most distinct external identities one track held *at one epoch*. A
lifetime total would score 2 for the very recurrence being asserted. The
published subset (`published_subset: clean`, purity = 1) is named **before**
the run; `keep_full_table` is validated true and the schema **refuses a table
in which every row is clean**, because that would mean the restriction was
applied by deletion and became invisible.

**Both identity policies are mandatory in the table.** Publishing one alone
puts a free parameter under a cited data product.

### 11.7 A score is a covariate, fitted out of sample, with exposure in it

Granularity is the **track**, because W6 runs after tracking and a judgement
about a region is a judgement about its whole life (OUTLINE §7).

`split_sample: carrington_rotation_parity` — never a random row split. Rows
inside one track are not independent, so a random split leaks the answer
across the fold boundary (W3b's precedent, same reason).

**Exposure is a registered feature.** Without it, a track that was briefly on
the near side is scored spotless for lack of chances. The consequence must be
stated wherever the score's separation is quoted: in this fit the exposure
term carries the largest standardised coefficient under both policies, so
**the score is substantially an exposure detector** and its quintile
separation is not purely physical.

### 11.8 Before reusing a significance estimator, check what its bin value counts

A Poisson floor is the standard deviation of a **count**. Applied to a mean,
a fraction or a probability it is the square root of a probability, which is
not an uncertainty in anything — and it fails **quietly, in the reassuring
direction** (defect D30: 0.015σ for a 7% modulation). Where the profiled
quantity is not a count, significance comes from a **shuffle null** that
preserves everything except the pairing being tested.

### 11.9 Removing a systematic is not measuring a rate

W6 removes the emission-angle systematic from the drift profile by a **per-μ
median lookup**, with no functional form imposed: nothing in the literature
says what shape a centroid-erosion bias should have, and inventing one would
be fitting a story. The median, not an inverse-variance mean (§10.6, D28).

A track in a bin with no measurement **keeps its raw value and is flagged**;
dropping it would make the corrected profile a different population from the
raw one, and the two are published side by side so they can be compared.

The corrected profile is **not a rotation-rate measurement** and must not be
quoted as one. `drift_mu.publishes_rotation_rate` and `.compares_spot_vs_plage`
are validated false, `track/rotation.py` may import neither `drift.py` nor
`drift_mu.py`, and both a verify group and a test parse the source. Hard rules
7 and 15 extend to every new module that touches drift.

### 11.10 A mitigation that is not a gate says so in its own output

The pre-registered gate was stated on detection counts and its verdict is
settled. Any later statistic that *resembles* it — an m = 3 in observer-frame
longitude on some other quantity — is a **selection effect**, carried to W9.
`leakage.decides` is validated false and **every row of the output carries
`decides = False`**, so a reader who finds the table without the report cannot
mistake it for a verdict. §9's rule, one workstream later.
