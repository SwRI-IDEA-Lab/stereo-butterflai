# Results: W2 — geometry

- Plan: `~/.claude/plans/plan-step-w2-and-shimmering-bee.md` (approved 2026-12-14)
- Spec: [`OUTLINE.md`](../../OUTLINE.md) §4, the W2 line
- Branch: `w0-scaffolding`
- Previous report: [`w1-harvest-ingest.md`](w1-harvest-ingest.md)
- Decisions taken in session by the PI, 2026-12-14: build **table *and* function
  *and* materialised cube**, with a bitwise-equality test binding them; run the
  **full** seam test against a shuffled-longitude control rather than the three
  wedge frames alone; **decode ~10–20 PNGs** rather than mirror them; and
  **split the config hash now**, keeping the whole-file hash as the provenance
  record. Carried over from W1: everything must run disconnected.

> **Every number below is printed by `pipelines/w2_report_numbers.py` or
> `pipelines/verify_w2.py`, both committed, both runnable against the products.**
> Figures are referred to by code (`f01`–`f05`), which is also their filename
> under [`figures/w2/`](figures/w2/); each is rendered light and dark, and the
> light variant is embedded because it renders everywhere.
>
> W2 was planned as "mostly engineering with known answers", and unlike W1 it
> mostly was. The two things worth the PI's attention are that **the risk named
> in the plan did not materialise, and is now bounded rather than assumed**
> (§7), and that **the config-hash split introduced a silent defect of its own
> before the session ended** (§8) — the same class of defect it was meant to
> prevent, caught by its own verification.

## Summary

| Question | Answer |
|---|---|
| Is defect **D9** resolved? | **Yes, and it was never a disagreement about convention.** The closed form advances `L0` at a *uniform* synodic rate; Earth's orbital angular velocity is not uniform. `sunpy − closed form` is a smooth **annual curve**, amplitude **1.914°**, with a residual about it of only **0.157°** — 8% of the amplitude, so structure, not scatter (§3, `f02`) |
| Is the ephemeris independently right? | **Yes, to 10⁻⁶ degrees.** SPICE and JPL Horizons, through the identical Carrington conversion, agree to **max 0.000009°** in longitude over 365 sampled epochs — four orders of magnitude inside the 0.01° tolerance (§4) |
| Does the geometry match the pixels? | **Yes.** On the three one-observer frames the predicted unobserved region reproduces the measured hole at Jaccard **0.968 / 0.948 / 0.667**, naming the absent observer from geometry alone (§5, `f04`) |
| Which observer is missing on each? | **SDO** on 2013-03-11 and 2011-10-27; **STEREO-B** on 2012-03-25 (§5) |
| What is the compositor's limb cutoff? | **Not one number: 69.5°, 63.5° and 58.0°** on the three frames. Reported as measured; W3 must not assume a single cutoff (§5) |
| Is the W0 PNG-marker reading explained? | **Yes.** The sub-observer markers are small **2–3 px dots**, not the ring-and-cross, settling the scoping note's open question. They sit a median **0.58–0.64°** from SPICE, **10–11× closer** than a random-longitude control. The W0-pinned 48.4° is **0.83°** from sunpy, inside the measured marker-reading error (median 0.58°, p90 2.43°) (§6) |
| **The risk: does the cube's own longitude wobble annually?** | **No, and this is now a bound rather than a hope.** The measured-minus-predicted seam residual carries an annual term of **0.085 ± 0.085°** — consistent with zero, and **excluding the closed-form convention's 1.914° at 22σ**. The compositor did not use the closed form (§7, `f05`) |
| Is the seam itself detectable at 304 Å? | **No.** Seam/control gradient ratio **0.814** per frame — *below* the control. The bound above comes from the **de-tilted stack** over 400 frames, not from a per-frame detection (§7) |
| Can W3 start? | **Yes.** `mu` and `winner` exist for all 2928 frames, verified bitwise against the function that defines them (§9) |

---

## 1. What was built

```
stereo_butterflai/geometry/
  kernels.py      mirror + sha256-verify the SPICE set; furnsh/kclear context
  ephemeris.py    SPICE positions -> ONE Carrington conversion -> lon/lat/r
  emission.py     exact finite-distance mu, the winner map, 'nobody'
  seams.py        predicted seam loci, the de-tilted stack, the wedge test
  png_markers.py  decode the burned-in annotation layer
runstate.py       the ledger, promoted out of harvest/ingest.py and shared
pipelines/
  fetch_kernels.py  build_geometry.py  fetch_png_sample.py  measure_seams.py
  run_w2.sh  verify_w2.py  make_w2_figures.py  w2_report_numbers.py
tests/test_geometry.py     30 tests
tests/test_config_hash.py  14 tests
```

**165 tests, 9.3 s, all green** (119 at the end of W1). The suite still never
touches the network: the two SPICE-dependent tests run against the mirrored
kernels and skip cleanly when they are absent.

| product | path | size |
|---|---|---|
| SPICE kernel mirror | `data/spice/` | 16 kernels, **67.5 MB**, sha256-verified, 0 bad |
| **Observer ephemeris** | `data/geometry/observers.parquet` | **8784 rows** (2928 × 3) |
| **Geometry cube** | `data/geometry/geom_0p4.zarr` | **4.11 GB**, `mu` float32 + `winner` uint8 |
| Seam measurement | `data/geometry/seams.parquet` | 400 frames, both winner rules |
| PNG marker excerpt | `data/raw/png_markers/markers.parquet` | 17 frames, 2483 components |

The ephemeris table is the **product of record**. The cube is derived, and §9's
bitwise test binds the two so the stored copy cannot drift from the function.

## 2. The ephemeris

```
2928 frames, 2010-08-01 .. 2016-01-31
Earth      2928/2928 positions   r 0.9833 .. 1.0167 AU   B0 -7.25 .. +7.25 deg
STEREO-A   2928/2928 positions   r 0.9562 .. 0.9674 AU   B0 -7.35 .. +7.35 deg
STEREO-B   2787/2928 positions   r 0.9997 .. 1.0862 AU   B0 -7.31 .. +7.31 deg
```

STEREO-B's definitive ephemeris covers **2008-01-21 → 2014-09-28**, which is
**41 days past the end of the science window** — so the science era is fully
covered for all three observers. B's 141 missing frames are all in the post-gap
tail (2015-11 → 2016-01), where there are no FITS data anyway.

A and B sit at **0.956 and 1.043 AU**. That 9% difference is why the
finite-distance emission angle is computed exactly rather than with the
`mu = rho` shortcut: the correction differs *between* observers, and it differs
precisely at the seams, which is where the winner is decided (`f01`).

![f01](figures/w2/f01_observer_geometry_light.png)

### A note on the sign convention, which fails outside the science window

`SUB_SPACECRAFT_SIGN` says A leads the sub-Earth longitude and B trails it. On
**all 2444 science frames** this holds: A runs **+86.7 … +165.7°**, B runs
**−165.0 … −92.0°**.

It fails on 141 of the 484 non-science frames — and that failure is geometry,
not a defect. A signed separation is only *defined* while |sep| < 180°, and
STEREO-A's lead grows ~22°/yr and passes 180° on **2015-11-03**, after which
the same geometry reads as a large negative number. `verify_w2.py` asserts the
convention where the science lives and reports the wrap as what it is.

## 3. Defect D9, adjudicated

W0 pinned a three-way disagreement in `L0` at 2012-03-01 — sunpy 47.57°, the
closed form 46.61°, a PNG marker reading 48.4°, a 1.79° spread — and
deliberately did not resolve it. It is now resolved, and it was never a
disagreement about what Carrington means.

```
sunpy - closed form, FULL HARVEST WINDOW (2928 frames, 2010-08 .. 2016-01):
  mean -0.637  std 1.340  range -2.388 .. +1.527 deg
  annual term amplitude 1.914 deg, residual about it 0.157 deg (8% of amplitude)

the same fit over the SCIENCE WINDOW only (2444 frames, 2011-02 .. 2014-08):
  mean -0.468  std 1.370  amplitude 1.936 deg, residual 0.155 deg
```

The closed form advances `L0` at a **uniform** synodic rate. Earth's orbital
angular velocity is not uniform — the orbit is eccentric — so the error is a
smooth annual oscillation, not scatter. A residual that is 8% of the amplitude
is the signature of a *model* that is almost right, not of noise.

Earth's eccentricity predicts an annual term of **order** 1.4°. The measured
amplitude is 1.9°: the right size and sign, from a first-order estimate that
should not be quoted as if it were the measurement. The measured value is what
§7 uses to exclude the closed-form convention.

![f02](figures/w2/f02_d9_annual_curve_light.png)

The three numbers therefore become one correct value, one approximation with a
computable error curve, and one pixel measurement with a known error bar:

- **`grid.L0` (sunpy) is authoritative.**
- `grid.L0_closed_form` stays as a cross-check with its error documented. It
  **must never** be used for a longitude the science depends on: its error is
  **annual**, with a measured amplitude of ~1.9°, and an annual systematic in
  longitude is exactly what Headline B cannot absorb over a 3.6-year window.
  This is now **hard rule 11**.
- The 48.4° PNG reading is reading error, quantified in §6.

`tests/test_ephemeris.py` is rewritten from "they disagree by 1.79° and we do
not know why" to "they disagree by a computed annual term, and here it is".

## 4. SPICE against JPL Horizons

Two independent ephemerides, through the **identical** Carrington conversion —
so a disagreement would be about *where the spacecraft was*, not about what
Carrington means. Without that separation the check would conflate the two and
prove nothing.

| observer | max \|Δlon\| | max \|Δlat\| | epochs |
|---|---|---|---|
| Earth | 0.000001° | 0.000001° | 365 |
| STEREO-A | 0.000001° | 0.000000° | 365 |
| STEREO-B | 0.000009° | 0.000014° | 347 |

Tolerance was 0.01°. The agreement is four orders of magnitude better.

> One trap worth recording: Horizons **refuses** the body name `EARTH`, because
> it matches both the Earth–Moon barycentre (3) and the geocentre (399). SPICE's
> `de405` Earth is the **geocentre**, so the cross-check asks for `399`. Asking
> for the barycentre would have compared two different points and called the
> ~4700 km offset an ephemeris disagreement.

Horizons runs **only** in `verify_w2.py`, never in the build path. A product
must not be able to stall on a web service, and a W2 product is reproducible
years from now from the mirrored kernel set alone — which is what W7's DOI
release needs regardless.

## 5. The missing-observer wedges — the decisive test

W1 found three science frames that lose an observer for a single half-day: one
honestly as NaN (**D14**) and two as near-zero *finite* noise (**D15**). A
defect becomes a calibration: the region no *remaining* observer can see is
burned into the data as a hole, so predicting it tests the entire geometry
chain against the pixels, with nothing fitted to the answer.

| frame | missing | Jaccard | cutoff | measured hole | predicted |
|---|---|---|---|---|---|
| 2013-03-11T12:06 | **Earth/SDO** | **0.968** | 69.5° | 62.2 → 197.0 (135.2°) | 58.6 → 196.2 (138.0°) |
| 2012-03-25T00:06 | **STEREO-B** | **0.948** | 63.5° | 267.4 → 31.8 (124.8°) | 260.9 → 31.4 (130.8°) |
| 2011-10-27T00:16 | **Earth/SDO** | **0.667** | 58.0° | 217.4 → 319.8 (102.8°) | 219.0 → 319.4 (100.8°) |

![f04](figures/w2/f04_missing_observer_wedges_light.png)

Two results, one of which is a genuine finding rather than a confirmation:

1. **The missing observer is named from geometry alone**, on all three frames,
   without reference to any header. The W1 scoping guess that 2013-03-11 lost
   SDO is confirmed at Jaccard 0.968.
2. **The compositor's effective limb cutoff is not the same on all three
   frames** — 69.5°, 63.5°, 58.0°. The plan predicted this test might fail to
   fit a single cutoff, and it did. This is reported as a measurement, not
   smoothed into an average. **W3 must not assume one cutoff**; the per-frame
   value is in the table and the efficiency field should use it.

The weakest match, 2011-10-27 at Jaccard 0.667, is also the narrowest hole and
the one with the smallest cutoff. It agrees on both edges to ~1.6° but
over-predicts the width slightly; the honest reading is that the compositor's
behaviour near the limb varies frame to frame rather than that the ephemeris is
worse on that date — §4 rules the latter out at 10⁻⁶ degrees.

## 6. The burned-in PNG markers

17 PNGs spanning the window were decoded (not mirrored), yielding 2483
annotation components: **2039 dots, 250 glyphs, 146 plus-markers, 48
ring-candidates**.

The scoping note left open **which component is the sub-Earth symbol**, with
two candidates 6.5° apart. It is settled, and on all 17 frames rather than one:
the sub-observer markers are the small **2–3 px dots**, not the ring-and-cross.
Across the 17 frames the nearest ring-candidate sits a median **6.10°** from
the SPICE sub-Earth longitude (p90 9.41°), while the nearest dot sits
**0.58°** away — an order of magnitude closer, consistently.

Because there are ~114 candidate dots per frame, "the nearest dot is close" is
not evidence by itself — with that many, chance alone gets close. The control
is the identical statistic at 20 random longitudes per frame:

| marker | median distance to SPICE | vs random-longitude control |
|---|---|---|
| Earth | **0.58°** | 11× closer |
| STEREO-A | **0.64°** | 10× closer |
| STEREO-B | **0.59°** | 11× closer |

The control sits at 6.32°. The PNG pixel is 0.36°, so the agreement is at the
level of reading a 2–3 px dot off the image.

This closes the W0 marker leg of D9: the pinned 48.4° is **0.83°** from sunpy's
47.57°, against a measured Earth-marker error of median 0.58° and 90th
percentile 2.43°. That is reading error, not a convention difference.

> One decoder detail that matters for W8, which reuses this code: the Earth dot
> is drawn **on the equator** rather than at B0, so it constrains longitude
> only. Also, the archive serves **RGB** PNGs, not the palette images the notes
> assumed, and the axis frame is measured per file rather than pinned — the
> detected frame `(6, 503, 48, 1044)` matched the notes exactly, but measuring
> it is what makes the decoder generalise.

## 7. The seams, and the cube's own Carrington convention

This was the risk the plan raised and nobody had named before: the JHU/APL
compositor placed every pixel at a Carrington longitude using **its own**
ephemeris. If that convention differed from sunpy's by the annual term of §3,
every longitude in the cube would carry an **annual wobble** — a systematic in
exactly the coordinate Headline B measures, over a window of only 3.6 years.

### First, an honest null: the seam is not detectable per frame at 304 Å

| rule | seam/control gradient ratio | p10 | p90 |
|---|---|---|---|
| `mu` (argmax μ) | **0.814** | 0.698 | 0.908 |
| `rho` (argmin heliocentric angle) | **0.815** | 0.700 | 0.913 |

Measured along the predicted seam locus, the brightness gradient is **not
elevated** against a shuffled-longitude control — it is slightly *below* it.
The scoping notes predicted this: they record 195 Å showing seams far more
strongly than 304 Å. The plan's risk table named the fallback in advance, and
it is taken here.

### Second, the seam is a tilted curve, so it must be de-tilted before stacking

The seam sweeps a median **10.8°** of longitude across |lat| ≤ 45 (p10 2.4°,
p90 14.8°) — comparable to or wider than the ±12° window one would search in.
**Any column-wise seam statistic measures noise.** `seams.py` therefore
computes the seam longitude at every latitude row, shifts each row onto its own
prediction, and median-stacks; the stacked profile has a median contrast of
**2.03** (p10 1.52, p90 3.53), so the seam is real in the stack even though it
is invisible per frame.

### The result

Fitting the measured-minus-predicted residual against time over 400 frames
spanning 2011-02 → 2014-08:

```
rule mu : residual mean +0.214 deg, std 1.181
          annual amplitude 0.085 +/- 0.085 deg   (1.0 sigma from zero)
rule rho: residual mean +0.219 deg, std 1.230
          annual amplitude 0.106 +/- 0.088 deg   (1.2 sigma from zero)
```

A closed-form convention would give **1.914°** (§3). It is **excluded at 22σ**.

![f05](figures/w2/f05_seam_residual_light.png)

**The compositor did not use the closed form, and the cube's longitudes carry
no annual systematic.** This is the dog that did not bark, and it is recorded
as a bound rather than an absence: the risk is retired at 22σ, not assumed away.

Two caveats stated plainly, because this result is load-bearing for Headline B:

- The bound rests on the **de-tilted stack**, not on a per-frame seam
  detection, because there is none at 304 Å. A stronger bound is available at
  195 Å if W3 ever wants one.
- The residual's **mean** is +0.214° with a std of 1.18°. The median is +0.400°,
  exactly one grid cell at 0.4°/px, so the central value is consistent with zero
  offset plus quantisation. W2 does **not** claim a measured zero-point offset;
  it claims the *annual* term is bounded.

## 8. The config-hash split — and the defect it introduced

`config_hash` was one SHA-256 over the whole `project.yaml`, and W1's ingest
ledger refused any row carrying a different one. Adding the `geometry:` block
would therefore have marked all 2928 ingested frames stale. The split:

- `config.section_hash(raw, sections)` hashes a named subset.
- `config_hash` is unchanged and remains the **whole-file provenance record**,
  stamped into every manifest alongside the section hashes.
- Each stage's ledger keys on only the sections that stage reads
  (`INGEST_SECTIONS`, `GEOMETRY_SECTIONS`). This is **hard rule 12**.

| hash | value |
|---|---|
| whole file | `52bd2a068855c44b…` (was `0c5db78978a54057…`) |
| section `ingest` | `2d8190c986bb1d06…` |
| section `geometry` | `0a62e1f6fec12c02…` |

The transition itself cost one re-ingest of 2928 frames (142 s), as planned —
W1-era rows carry the old whole-file hash under the field name `config_hash`,
which `runstate.ledger_hash_of` still reads so they are understood rather than
treated as hash-less.

> ### A defect, found by the split's own verification
>
> **The re-ingest rewrote all 2928 frames and then wrote a frame manifest with
> ZERO rows.** Nothing raised, nothing failed, no check went red: the ingest
> reported `2928 done, 0 failed` and the manifest was empty.
>
> The cause was the split applied in one place and not the other. `build_tasks`
> wrote ledger rows under the **ingest section hash**; `ingest_cube.py` filtered
> them back out under the **whole-file hash**. The two never matched, so every
> row was discarded as stale at the moment of assembly.
>
> This is the same class of silent staleness the split was designed to prevent,
> reintroduced at a call site — and it is the direct analogue of W1's "third
> defect, found while fixing the second". It matters more than it looks: the
> frame manifest is what `build_geometry.py` reads `t_obs` from, so a later W3
> run against an empty manifest would have had no frames at all.
>
> **Fix, in two steps — and the first one was not enough.**
>
> The obvious fix was `ingest.ingest_work_hash()` as the single definition,
> called by writer and reader, guarded by tests asserting that a row written
> under the writer's hash survives the reader. Those tests pass. **They also
> pass with the defect reintroduced** — checked by putting it back: 12/12
> green. They test the *mechanism*, and the defect was in the *call site*,
> which no test touched. A guard that cannot fail on the bug it was written
> for is not a guard.
>
> So the fix is structural instead: `assemble_manifest`'s `work_hash` argument
> now **defaults to `ingest_work_hash()`**, and `ingest_cube.py` passes
> nothing. A caller that cannot choose a hash cannot choose the wrong one.
> `AUTO_HASH` keeps that distinct from `None`, which still means "do not
> filter". Two further tests pin it: one asserts the *default* alone recovers
> every row, and one reads `pipelines/ingest_cube.py` and fails if the call
> site passes a hash at all. Reintroducing the defect now fails that test with
> a message naming the consequence.
>
> The manifest was rebuilt through the real pipeline and is back to **2928
> rows**; `verify_w1.py`'s 44 checks all pass against the re-ingested cube.
> **165 tests** (two added by this second pass).

## 9. The cube, and what W3 gets

`geom_0p4.zarr` holds `mu` (float32, cos emission angle to the best-placed
observer) and `winner` (uint8) on the same grid, time axis and chunking as the
data cube, so W3 can regress hazard H1 as a plain aligned-xarray operation with
no recomputation inside the loop.

```
frame 1464 winner census:
  nobody 57   Earth 139797   STEREO-A 135469   STEREO-B 129677
  unseen fraction 0.0141%
```

With three observers only **0.010%** of the sphere is unseen. The `winner` map
carries a **`nobody`** state, which is not decoration: the ramp-in and
two-observer eras, and the three one-observer frames, all have longitudes no
observer sees. `verify_w2.py` asserts `nobody` falls **exactly** where `mu` is
NaN on 40 sampled frames.

![f03](figures/w2/f03_mu_and_winner_light.png)

Both candidate winner rules are emitted, because the compositor joins "by
apparent distance from disk centre" and A and B are at different distances, so
apparent distance, heliocentric angle and μ give different winners near a seam.
The two rules turn out to differ on a median of only **0.014%** of cells
(max 0.036% over 25 sampled frames) — roughly 57 cells of 405 000, all of them
at the seams. A and B are only 9% apart in distance, so the apparent-radius
difference moves the boundary by well under a pixel almost everywhere.

The practical consequence is the reassuring one: **the choice of rule cannot
matter for H1.** §7 confirms the seam data cannot distinguish the two (ratios
0.814 vs 0.815), so the rule remains formally unresolved — but W3 should note
that any result sensitive to a 57-cell difference would be a result about the
rule, not about the Sun.

**The stored cube is bitwise identical** to `emission.nearest_mu` /
`winner_map` on 12 random frames, so the materialised copy cannot drift from
the function that defines it.

## 10. Unattended operation

Hard rule 9, inherited from W1 and made structural here: every W2 stage runs
through `harvest.runner`, and `run_w2.sh` chains them with `--detach` /
`--status`.

Proved rather than asserted, on two separate stages this session:

- `fetch_png_sample.py --detach` → `PID 800542, PPID 1, PGID 800542, SID 800542`
- `measure_seams.py --detach` → `PPID 1`, `PGID == SID == PID`, with `--status`
  answering from a brand-new shell.

**Restartability was proved by accident, which is the best way.** The geometry
cube build was killed mid-run at 31 frames to apply an optimisation, then
restarted: it read its ledger, reported `2897 remaining`, and finished without
redoing a single completed frame. Cost of a hard kill: **one frame**.

One sharp edge was closed while proving this. `run_w2.sh` honours
`STEREO_BFLY_PYTHON` and otherwise uses bare `python`; run without the env
activated it emitted **one traceback per stage** instead of one clear error —
a bad failure mode for a chain nobody is watching. Both `run_w1.sh` and
`run_w2.sh` now preflight `import stereo_butterflai.config` and exit 2 with an
actionable message. (The first version of that guard imported the bare package,
which succeeds from the repo root because `__init__.py` pulls in no
dependencies; it checks the config module now.)

One performance note for later stages: the first build ran at 0.37 frames/s
because `zarr.open_group` was being called inside the per-frame write, 2928
times. Opening the root once took the run to **2928 frames in 461 s**. The
per-frame budget is now ~37 ms — 13.7 ms geometry, 7.5 ms zarr write, 16.3 ms
**fsync'd ledger append**. The ledger is the single largest cost per frame, and
that is the right trade: it is what makes a kill cost one frame.

## 11. What W2 did not settle

- **Which winner rule the compositor actually uses.** Both are emitted; the
  seam data cannot distinguish them at 304 Å (§9).
- **A single limb cutoff.** There is not one; the three measured values span
  58.0–69.5° (§5).
- **What W3 and W9 do with the three one-observer frames.** W2 makes the choice
  *executable* — the exact unobserved region is now known per frame, so masking
  it is an option alongside excluding the frame or weighting by `coverage` —
  but the decision is W3's to state, and is still open from W1 §8.
- **Whether to ask JHU/APL for the missing 2014-08-19 → 2014-10-04 FITS.** Still
  the PI's call. W2 adds one data point: STEREO-B's definitive ephemeris runs
  to 2014-09-28, so that window would be fully covered geometrically.

## 12. Next

**W3 (photometric conditioning) is the project's one gate.** It now has what it
was blocked on: the emission-angle covariate, per frame, per pixel, verified
against two independent ephemerides and against the pixels themselves. W3
measures the centre-to-limb curve against these angles, re-derives hazard H1 on
the FITS, and decides whether Headline B survives.

Three things W2 hands it that change what W3 can assume:

1. The cube's longitudes carry **no annual systematic** (§7, 22σ). H1's
   Carrington-rate signature cannot be blamed on, or hidden by, a convention
   error in the grid.
2. The compositor's limb cutoff is **frame-dependent** (§5). The efficiency
   field must be built per frame.
3. The winner rule is formally **not settled**, but it is also nearly
   immaterial: the two rules differ on 0.014% of cells (§9). Any H1 result that
   depends on which rule is used is a result about the rule, not about the Sun.
