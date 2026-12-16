# stereo-butterflai — project outline

**Status:** scoping complete, 2026-12-14. All scoping decisions resolved (sections 0 and 7). Written to be decomposed into plans executed in separate
sessions. Every claim here is either measured (see
`research_notes/STEREO EUV active region tracking/own_data_measurements.md`) or cited in the
other notes in that folder. Nothing here is a result yet.

---

## 0. Decisions taken (2026-12-14, PI)

| Decision | Choice |
|---|---|
| **Deliverable** | A **research paper**, and a **longitude-complete catalogue fed back into butterflai2**. Not a student program; a public catalogue release is a welcome byproduct, not a goal. |
| **Headline** | **Equal parts far-side identity and active longitudes.** Both are first-class; neither is a warm-up for the other. |
| **Object definition** | Keep every EUV object. **Cross-link** to KMAS groups on the visible side, **repair KMAS recurrence** across rotations using EUV far-side continuity, and attach a **sunspot-likelihood score** used as an analysis covariate — never a filter. Source: our own `sunspot-homogenization` pipeline. See W6. |
| **Era / channel** | Start with **2011-02 → 2014-09** and **304 Å only**; evaluate extensions later on measured benefit. |
| **Hamada et al. 2024** | Read first, then decide — **done, see below**. |
| **Emergence** | **Fraction-of-own-peak** as primary, first-detection reported alongside, growth-curve breakpoint as robustness, KMAS-anchored as calibration only. See section 7. |
| **Non-negotiable requirement** | **Every object uniquely identified and tracked over its whole lifetime.** This is the project's reason to exist. |

### Hamada et al. 2024 does not track — checked, not assumed

Their released code (`github.com/Amr1001Hamada/Global_and_FarSide_AR`) is three MATLAB scripts:
`EUV_AR_01_thresholding.m`, `EUV_AR_02_edging.m`, `GONG_AR.m`. The detection path is
`bwlabel` on each frame's binary map followed by `regionprops` for centroid, bounding box,
orientation and area. **There is no temporal linking anywhere in the repository** — no previous
frame, no overlap, no association, no persistent ID, no lifetime. Labels are per-frame connected
component indices, reassigned every epoch. It is a per-epoch detection catalogue.

Two further things the code reveals, both useful:

- The threshold is **supplied per date from a lookup table** (`TH.mat`, `[yyyymmdd tt TH]`), not
  computed. That is an independent confirmation of hazard H2, and their threshold series is
  itself a valuable artifact to compare against.
- Region-of-interest coordinates are likewise supplied per date (`seg_coord.mat`), suggesting
  manual intervention. They work in sin-latitude.

**Consequence:** reuse their detection as a baseline and a cross-check, build the tracking and
identity layer ourselves. The identity layer is the contribution, and it is exactly the part that
does not exist.

### The near-side truth source is in-house and ready

Use **our own KMAS output from `/d0/amunozj/git_repos/sunspot-homogenization`**, not the upstream
Kislovodsk site (which was unreachable from this machine — may be transient, but there is no need
to depend on it).

File: `output/groups/kmas/kmas_12_final_all_1954-2026.csv`. In **2011-2014: 8224 group-day rows
carrying a `group_id`, 1587 distinct groups** — the same order as the ~10^3 EUV objects expected,
which is itself informative. Columns include `latitude`, `longitude`, `area_obs`, `area_corr`,
`area_corr_unc`, `area_umbra_obs`, `area_umbra_corr`, `group_id`, `group_id_orig`, `hemisphere`,
`dist_center`, `cycle`, and Debrecen-calibrated areas `area_corr_dbcal` with correlated and
independent uncertainty components.

**Verified, not assumed:** `longitude` is **Carrington longitude**. All 8224 rows satisfy
|lon − L0| < 90° (min −89.3°, max +86.4°, p5 −74.0°, p95 +71.7°, median **−2.4°**) against the
closed-form sub-Earth longitude. Two consequences: it joins directly onto the EUV maps with no
conversion, and — unlike the GPR/DPD composite butterflai2 uses, where 83% of first observations
are east of central meridian at a median CMD of −64.5° — **KMAS records every group present each
day, roughly symmetric about central meridian.** For matching against a 12-hour EUV cadence that
is close to ideal.

Three things to check before W6 leans on it:

- **`dist_center` is not the heliocentric angle** (median 98.2, p95 161.3, max 177.2). Whatever
  its units, compute the emission angle yourself from lat/lon, L0 and B0.
- **Known defect F2 in that repo's own `CLAUDE.md`:** KMAS reuses a `group_id` for physically
  distinct groups — 414 group-days across 289 ids, 1.30%. Daily counts are unaffected but
  **lifetimes are** (median `obs_duration` 11 d vs 5 d). Since this project is about identity and
  lifetime, that defect sits directly on the comparison axis and must be excluded or corrected,
  not inherited.
- **No exposure record.** The file carries a row per calendar day — 1461 distinct days for the
  1461 days of 2011-2014 — including zero-filled rows for days with no observation. Kislovodsk is
  a single ground station with weather gaps. Build an observing-day record before computing any
  rate.

Also note that repo's finding **F1**: `processing/cycles.py` imports `cuml` unconditionally, so no
survey processes in an environment without it. Only relevant if the pipeline is re-run; the CSVs
are already on disk.

---

## 1. The thesis

ButterflAI 2.0 established, on the composite sunspot-group catalogue, that **roughly 80% of the
one-rotation nesting signal is the rotating Earth-facing visibility aperture**, and that what
survives — a real residual at 13–60 day lags, present in 18 of 18 development hemicycles — is
**degenerate between genuine recurrent nesting and catalogue recurrence**. That degeneracy is
structural, not statistical: Greenwich and Debrecen mint a *new identifier* for a group that
survives a far-side passage, so the distinction was erased before the data existed. The Week 07
report named exactly what would break it: polarity, area continuity, a recurrence flag, or
continuous identity.

**STEREO-A + STEREO-B + SDO 304 Å synchronic maps supply continuous identity.** Over
2011-02 → 2014-09 the whole Sun is imaged every 12 hours with no longitude gap. That removes both
failure modes at once:

- **No rotating aperture.** The selection function stops being a hard truncation that sweeps the
  disk at 13.2°/day and becomes a smooth, measurable efficiency field.
- **Identity is observed, not inferred.** A region that lives five rotations is seen for five
  rotations. "Nest" versus "re-detection" becomes a question the data can answer.

A third gain, less obvious and possibly the most valuable: **emergence is observed where it
happens**. In the sunspot catalogue the median first observation is 64.5° east of central
meridian — a lag of ~4.9 days — which is why that catalogue has no power at day timescales. Here
the lag is bounded by the 12-hour cadence.

### What this project would be first to do

| Claim | Evidence |
|---|---|
| First use of STEREO for active longitudes | The full-Sun STEREO literature is entirely far-side-helioseismology validation and flux input to transport models |
| First per-region EUV AR catalogue with continuous full-Sun identity | No persistent public per-region EUV AR catalogue exists for STEREO/EUVI at all; HEK's is SPoCA on SDO/AIA only, 2010– |
| First efficiency-preserving null for a full-Sun longitude statistic | Zhao, Chen & Norton (2026) run the closest analysis on full-Sun synchronic data with **no null, no significance test, no Monte Carlo**, keeping "the three strongest" bands by their own admission arbitrarily |
| First population-level measurement of AR survival across far-side passage | Broken exactly once in the literature, N = 1 (Finley et al. 2025, Solar Orbiter, one nest) |
| **A recurrence flag for a sunspot catalogue, derived from continuous far-side tracking** | No sunspot catalogue carries one; Greenwich, Debrecen and KMAS all mint a new identifier for a far-side survivor. See W6(b) |
| First likelihood/point-process treatment of solar longitude | Still true; the ButterflAI 2.0 report established no such model exists for the Sun in any coordinate |

### Prior art that must be read before planning anything

**Hamada et al. 2024 (ApJ 977, 85)** already built a global and far-side AR catalogue from
*these exact 304 Å maps* (2010-05-13 → 2016-05-14, 4388 maps, 4-day averaging, log-and-standardize
to suppress degradation, rescaled to sin-latitude). Data `doi:10.7910/DVN/8ZKY8Z`, code at
`github.com/Amr1001Hamada/Global_and_FarSide_AR`. This is the single most important piece of
prior art and the project must either build on it or state precisely why not. **First action in
any detection plan: read that paper and run that code.**

---

## 2. The data decision

**Primary: the FITS archive.** `solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/`
— 8866 files, `YYYYMMDD_HHMMSS_304.fts`, 3601 × 1801 float32 at 0.1°/px, 12-hour cadence,
2010-05-13 → 2024-03-31, ~25 MB each (~220 GB total). No annotations, no byte-scaling.

**The WCS headers are wrong on both axes.** `CTYPE='CRLN-CEA'/'CRLT-CEA'` with `CDELT=0.1` would
span ±57.3° over 1801 px. Verified empirically against the PNG for the same timestamp
(correlation 0.843 for linear latitude vs 0.12 for sin-latitude). **Hard-code:**

```
lat = (row - 900) * 0.1      # row 0 = -90°, row 1800 = +90°
lon = col * 0.1              # col 0 = 0° Carrington  (NOT what CRPIX1=1801 implies)
```

**Secondary: the PNG archive**, kept for three things the FITS lack — (a) burned-in NOAA AR
numbers and `+` position markers as a free near-side validation set, (b) sub-spacecraft markers
as an ephemeris cross-check, (c) the 195 and 284 Å channels, which exist only as PNGs.
PNG geometry: map panel rows 7–502, cols 49–1043; `lat = 90 − (row−6)·180/497`,
`lon = (col−48)·360/996`; 256-entry monotone colour table inverts exactly; `index == 255` is
annotation only and `index == 0` is no-coverage.

**Work at 0.4°/px.** Detection at native 0.1°/px and at a 4× block-mean downsample gives object
counts agreeing to ±1 and areas to within 8%. 16× cheaper, no loss at region scale.

### The window, and why it cannot be extended

| era | longitude gap | verdict |
|---|---|---|
| 2010-08 → 2011-02 | 8% → 0% | ramp-in, usable with a mask |
| **2011-02 → 2014-09** | **0.00%** | **the science window: ~3.6 yr, ~48 Carrington rotations, Cycle 24 rise and double max** |
| 2015-12 | 3.7% | two-observer, usable with a mask |
| 2017 / 2019 / 2021 / 2023 | 12% / 24% / 36% / **48%** | degrades monotonically as STEREO-A drifts back toward Earth |

The FITS run to 2024 but **the full-Sun window does not extend past 2014-09**. Plan for 48
rotations and no more.

---

## 3. The three hazards that decide whether this works

### H1 — the m=3 observer-locked systematic *(measured, the central technical risk)*

Decomposing a 200-frame block into a Carrington-fixed term plus an observer-locked term, the
observer-locked term is **dominated by azimuthal mode m = 3** (|FFT| = 4.4, 9.1, **24.4**, 1.2,
0.8, 6.1 for m = 1…6). Its three minima sit on the sub-observer longitudes, its maxima on the
seams between them — EUV limb brightening at large emission angle. Amplitude ±6%, about **44% of
the amplitude of the real Carrington-fixed structure** in the same quantity.

**Why it is dangerous:** sub-observer Carrington longitudes circulate once per 27.2753 days, so
this pattern **rotates in the Carrington frame at exactly the Carrington rate** — the period
active-longitude studies target. A two-observer era gives m = 2 instead: *a slowly drifting
two-lobed efficiency pattern 180° apart*, which is the exact morphology of the classical
"two active longitudes 180° apart, migrating" claim.

**Why it is tractable, unlike the Earth-view aperture:** it is a smooth multiplicative modulation
with a known covariate (emission angle to the nearest sub-observer point), not a hard truncation.
Supporting evidence that it is real and correctable: Caplan, Downs & Linker (2016) measured
AIA-vs-EUVI offsets of −10.8% and −13.8% before inter-instrument correction, ~0.3% after, and
publish correction coefficients at `predsci.com/chd`. The compositing routine itself applies
hard-coded scale factors its own docstring disclaims ("should not be interpreted as an actual
cross-calibration factor"), **never normalizes EUVI-A against EUVI-B at all**, and joins at the
seams winner-takes-all with no blending.

The m=3 measurement above was made on the *byte-scaled PNGs* and **must be re-derived on the
FITS against true emission angles** before it is relied on.

### H2 — threshold non-stationarity

Quiet-Sun median falls 373 → 215 DN/s between 2011 and 2020 and p99 falls 1500 → 645. Published
work (Broock et al. 2021) found the ideal 304 Å threshold drifts linearly with date **with no
corresponding trend in sunspot number**, part detector degradation and part the non-photospheric
component of the emission — so a degradation correction alone will not fix it. No primary source
for STEREO/EUVI degradation rates could be found anywhere. **All thresholds must be relative to a
per-frame quiet-Sun statistic.**

### H3 — merge/split identity

This is the documented dominant failure mode of every EUV detector. SPoCA merges NOAA 10375/10377,
10365/10367, 10386/10388/10389; its authors resorted to manual association. A HARP "may contain
zero, one, or multiple NOAA active regions" by design. No production solar tracker stores a
lineage graph except SPoCA, whose split/merge rule, overlap threshold and rotation model are all
unpublished. The canonical solar association rule — mutual flux-weighted maximum overlap
(DeForest et al. 2007) — **terminates identity at every merge and split**, and its own authors
warn that lifetimes from such tracking "should be considered weak" and depend strongly on the code.

Since the science is a point process whose events are emergences, **an ambiguous event definition
is fatal, not cosmetic.** This project must store the lineage graph and define events on it
explicitly.

---

## 4. Workstreams — the plan

**These are the steps.** Twelve of them, W0–W11, each independently plannable and each sized to be
one session's work or a little more. Dependencies are in brackets after the title. Document order
is execution order.

```
W0 scaffolding
 └─ W1 harvest & ingest
     └─ W2 geometry
         └─ W3 photometric conditioning  ◄── GATE: H1 is tested here
             └─ W4 detection
                 └─ W5 tracking & identity
                     ├─ W6 KMAS cross-link, recurrence repair, score   [also needs W2]
                     └─ W7 catalogue  [needs W5, W6]
                         ├─ W8 validation
                         └─ W9 selection function & null  [also needs W3]
                             └─ W10 science  ── Headline A ┐
                                                Headline B ┘
                                 └─ W11 feed back into butterflai2
```

**It is a near-linear chain, deliberately.** Only two places fan out: W6 and W7 can overlap once
tracking exists, and W8 and W9 are independent of each other once the catalogue exists. Everything
else is a hard dependency, so there is little to gain from running sessions in parallel.

**One gate, and it is early.** W3 is where hazard H1 — the m=3 observer-locked systematic — gets
re-derived on the FITS against true emission angles. **If it does not separate from real structure
at the amplitude that matters, Headline B is dead and the project should be re-scoped to Headline
A alone before any effort goes into W4 onward.** Do not build on top of an unmeasured H1.

**The minimum path to each headline.** Headline A (far-side identity) needs W0–W8 and W10; it does
*not* strictly need W9, because its null is about the tracker rather than the selection function.
Headline B (active longitudes) needs all of W0–W10. So if time runs short, A is deliverable on its
own and B is not.

**Where the real work is.** W3 (the gate), W5 (lineage, not association — association is already
measured as easy), and W9 (the null *is* the scientific deliverable, not a preliminary). W1, W2
and W4 are mostly engineering with known answers.

**W0 — scaffolding.** Repo layout, environment (numpy/scipy/scikit-image/astropy/sunpy/aiapy),
config, a small committed test fixture. Decide storage: Zarr or HDF5 cube, 0.4°/px, float32.

**W1 — harvest and ingest.** Mirror the FITS for 2010-08 → 2016-01 (~2800 files, ~70 GB; full
series ~220 GB). Downsample to 0.4°/px. Hard-code the corrected WCS. Build a per-frame validity
mask from NaN. QC: duplicate timestamps, off-hour frames, the 2016-01-26 reprocessing boundary,
the 2015 conjunction gap. Deliverable: a time-indexed cube plus a frame manifest.
*Known dirt: duplicate and off-hour frames confirmed in the PNG index; instrument mix changes
silently with no per-pixel provenance.*

**W2 — geometry.** [W1] Sub-observer Carrington longitude and latitude for SDO, STEREO-A and
STEREO-B per frame, from SPICE via the STEREO Science Center, cross-checked against the
closed-form `L0 = 360(1 − frac((JD − 2398167.4)/27.2753))` (verified to 1.2° on one frame) and
against the burned-in PNG markers (verified to ~1° and ~3°). Deliverable: per-frame emission-angle
map μ(lat, lon) to the nearest observer, plus a "which observer won this pixel" map.
*Sign convention, easy to get backwards: STEREO-A leads Earth in orbit, so the sub-A point sits at
**higher** Carrington longitude than L0 (which decreases with time). Sub-B sits lower.*

**W3 — photometric conditioning.** [W2] Measure the EUV centre-to-limb curve directly from the
data as a function of μ — **no published fitted CLV curve for 304 Å usable for completeness
correction exists**; the only number in the literature is `I(μ) = I_c[1 + 0.36(1 − μ)]` from the
AFT pipeline. Re-derive H1 against true emission angles. Decide: correct the maps, or carry the
efficiency field into the null, or both. Deliverable: a conditioned cube plus an efficiency model
ε(μ, lat, t).

**W4 — detection.** [W3] Baseline: relative threshold on a per-frame quiet-Sun statistic,
morphological closing/opening, connected components **on a longitudinally doubled array so
longitude wraps**, cos(lat) area weighting. Measured baseline behaviour at 1.9× background with a
15 deg² floor: **13 objects/frame** (PNG era, 6 h cadence), 22 at native FITS resolution with the
same floor.
Candidate upgrades, in order of transferability: **Jha et al. 2026** (arXiv:2609.00225, accepted
ApJS) — the adaptive `mu + k*sigma` rule W4 stage 5 implements, k = 3 for 304 Å, §IV.1; **Hamada
et al. 2024** (same data, released MATLAB code — detection only, no tracking, per-date
lookup-table thresholds, and **no sigma multiplier**: its threshold is the interface of a bimodal
pixel distribution. Conflating the two is defect **D24**);
**Illarionov et al. 2020**, the only published CNN run on Carrington synoptic maps (CDF histogram
matching to remove limb brightening, pole-centric reprojection above 50°); **FarNet-II**, an
attention U-Net with bidirectional ConvLSTM over a temporal stack of equirectangular maps whose
training labels are binarized 304 Å STEREO+AIA Carrington maps; **SCSS-Net**, U-Net on 8-bit
Helioviewer JPEGs with an AR branch.
**Longitude wrap-around is unaddressed across the entire literature** — Illarionov tested
constant/mean/reflection padding and chose constant, never circular, with a receptive field
spanning ~50° of longitude. Circular padding here is a small, genuine contribution.

**W5 — tracking and identity.** [W4]
**Input fixed by PI decision, 2026-12-16: the BASELINE catalogue**,
`detections_w4_parity.parquet`, 1.9× / 15 deg², parity ε, read via
`_w4_common.tracking_catalogue()` and never by hard-coded filename. The reason
is completeness — Headline A asks whether a region *survives* a passage, and
near-side recall is 0.9265 for the baseline against 0.5292 for the detector
W4's gate promoted. This does **not** revoke that promotion (W4 report §11);
the two answer different questions and both records stand. Which catalogue
W9's longitude statistic runs on is **not** decided by this and stays open.
12 h cadence; in the Carrington frame a region drifts only by
differential rotation, ~0.2–0.5°/day at the equator — far under a pixel per frame. Measured at 6 h
on the PNGs: **best-overlap IoU median 0.776, and 93.2% of objects overlap something in the next
frame.** Association is easy; **lineage is the work.** Store a directed graph (nodes = detections,
edges = associations) with explicit birth / death / merge / split / gap events. Tooling that
supports lineage natively: u-track/LAP (Jaqaman et al. 2008 — explicit gap, merge and split cost
terms, globally optimal), btrack, tobac (**the only sourced tracker with built-in periodic
boundaries**). trackpy, SORT and ByteTrack do not.
**Pre-register the rotation law and use it only for prediction inside the tracker, never fit it to
the same data the longitude statistic is then computed on** — that is the 2003 error, and a 2025
review states flatly that nest identification "is sensitive to the rotation rate assumed".
Report sensitivity across ≥3 laws.

**W6 — KMAS cross-link, recurrence repair, and a sunspot-likelihood score.** [W2, W5] *PI-directed, core.*
Runs **after tracking**, so every judgement is made on a whole track rather than one frame.

Not a filter. Three outputs, all additive — nothing is ever removed from the catalogue on the
strength of a KMAS match or its absence.

**(a) Cross-link.** Every EUV object whose footprint contains a KMAS group at a matching epoch
carries that group's `kmas_group_id` (and `group_id_orig`), as a per-epoch list — an EUV object
may contain several KMAS groups, and that multiplicity is itself a measurement. Match in
(Carrington longitude, latitude) within ±12 h, with the tolerance set by the EUV object's own
extent rather than a fixed radius: EUV plage is systematically larger than its sunspot group, so
the rule is *does the group fall inside the footprint*, not *are the centroids close*.

**(b) Recurrence repair — the standalone product.** KMAS, like Greenwich and Debrecen, mints a
**new** `group_id` for a region that survives a far-side passage. Our EUV tracking watches that
passage. So for any two KMAS groups linked to the same continuously-tracked EUV object one or
more rotations apart, we can assert they are the **same physical region** — and emit a
**KMAS recurrence linkage table** for 2011-2014.

That table is a new data product, and it is precisely the thing ButterflAI 2.0's longitude report
named as missing: *"Separating the two readings needs the area record, the polarity record, an
explicit recurrence flag, or a lifetime criterion — none of which the composite carries."* This
supplies the recurrence flag. It is arguably the project's most portable single deliverable,
because it repairs a defect in the sunspot record rather than only adding a new catalogue beside it.

Two caveats to carry with it. The assertion inherits the tracker's merge/split policy, so every
link must ship with its lineage score (W8) and be reported across the threshold ladder. And KMAS's
own finding F2 — `group_id` reused for physically distinct groups, 1.30% of group-days — corrupts
exactly this field, so those ids must be repaired or excluded *before* linkage, not after.

**(c) A sunspot-likelihood score, as a covariate.** On the matched near-side population, fit
`P(has sunspot group | EUV track features)` from area, peak and integrated intensity, compactness,
latitude, lifetime so far, and growth rate. Attach the score to **every** EUV object, near side and
far. Use it in analysis as a weight or a stratification variable — "repeat the measurement in
score quintiles" — never as a cut. Expect a wide spread: EUV detectors outnumber NOAA by **2-5x**
(SPoCA 190 EUV features vs 37 NOAA over one interval; 51% of 6063 SMARP regions carry no NOAA
number), and KMAS's 1587 groups over 2011-2014 against ~10^3 expected EUV objects says the same
from the other side.

**The hazard, which the softening reduces but does not remove.** The near side *is* the
Earth-facing hemisphere, and that hemisphere **rotates in Carrington longitude at the Carrington
rate**. The score can only be *trained* where KMAS can see, so applying it everywhere is
extrapolation along a coordinate that rotates at exactly the period Headline B targets. As a
covariate rather than a cut this is testable instead of silent — but it still has to be tested.

Three mitigations, all mandatory:

1. **Condition on emission angle to the winning observer, never on distance from the sub-Earth
   point.** These are not the same: a far-side object at STEREO-A disk centre is seen under
   *better* geometry than a near-side object near Earth's limb. Getting this backwards is the
   whole failure mode.
2. **Validate on near-limb near-side objects**, the closest available proxy for far-side viewing
   conditions, and report score calibration as a function of emission angle.
3. **Test for leakage explicitly:** after conditioning on emission angle, does the score
   distribution still depend on (longitude − L0)? If it does, it is leaking. Cheap, and it belongs
   in W9's null.

Because (c) is a covariate and not a selection, a fourth check becomes available and should be the
headline robustness test: **does any W10 result change monotonically across score quintiles?** If a
longitude signal lives only in the low-score population, it is plage or noise; if it is flat in
score, it is not a sunspot-group phenomenon at all.


**W7 — the catalogue.** [W5, W6] Schema, versioning, DOI. **Three released products, not one:**
the tracked EUV active-region catalogue; the **KMAS recurrence linkage table** (W6(b)), which
stands alone and is useful to anyone working with the sunspot record; and the per-object
sunspot-likelihood score with its calibration curve against emission angle. Per object: unique ID, lineage parents and
children, birth and death times with method, per-frame centroid (lat, Carrington lon), area
(deg² and μHem), integrated and peak intensity, emission-angle covariates at every epoch,
far-side-passage count, and quality flags. Per detection and per frame likewise. **Separate
"track" from "object"** the way SHARP/SMARP do — a new track per passage, with cross-passage
identity as a separate, *measured* assertion. That separation is what makes the nest-versus-
re-detection question answerable rather than assumed.

**W8 — validation.** [W7] **KMAS from `sunspot-homogenization` is the primary near-side reference**
(see section 0); NOAA SRS (daily, `sunpy` SRSClient), the burned-in PNG NOAA numbers as a free
matched set, HMI SHARPs and Debrecen as independent cross-checks. Note W6 consumes KMAS to *build*
the filter, so validating the filter on KMAS is circular — hold out groups, or validate the filter
against SRS/SHARPs and keep KMAS for the area and lifetime comparisons. Expect **EUV to outnumber NOAA by
~2–5×** — SPoCA found 190 EUV features vs 37 NOAA over one interval; 51% of 6063 SMARP regions
carry no NOAA number. **NOAA numbers spotless Hα plage regions in SRS Section IA with no area or
class**, so whether Section IA counts as a positive will move any false-positive rate
substantially — fix that convention before quoting a number.
Hard warning: SCSS-Net reports IoU from **0.28 to 0.78 on the same images**, varying only by which
algorithm supplied the reference masks — a spread larger than any architecture effect. **Fix and
document the label definition before measuring anything.** For lineage, score with AOGM/TRA from
the Cell Tracking Challenge (the only metric that scores split errors); HOTA/IDF1 for detection
and association.

**W9 — the selection function and the null.** [W3, W7] *This is the scientific deliverable, not a
preliminary.* Build a null that preserves the efficiency field ε(μ, lat, t) and the observing
cadence while destroying longitude–longitude coupling — the direct analogue of ButterflAI 2.0's
aperture-preserving null, which turned a 3.20× raw co-location excess into 0.937 ± 0.034. Include
the zero-information control (set all longitudes constant, re-run, confirm the optimum vanishes)
and a record-value/false-alarm null that re-runs the whole search inside each realization.
**Add one control the Earth-view work could not run: the identical statistic in latitude.** No
claim of discrete preferred latitudes beyond the smooth drifting belts exists for the Sun — the
coordinate with a rotating selection function has a rich claimed phenomenology and the one without
has none. If the latitude control lights up, the pipeline is manufacturing structure.
**Add a second control the field has never run: nests + differential rotation + finite lifetimes,
forward-simulated.** That combination manufactures apparent active longitudes with zero global
organization, and it is the null the field most needs.

**W10 — science.** [W9] In ButterflAI 2.0's language: an emergence intensity over (latitude, time)
with longitude as a mark, scored by held-out likelihood with per-fold re-derivation of anything
data-dependent.

**Two co-equal headlines, per PI direction.** They share W0–W9 entirely and diverge only here, so
carrying both costs almost nothing — but they need separate nulls and should be written as
separate results.

*Headline A — far-side identity.* Measure the survival distribution of regions across far-side
passages directly, at population level. This retires a degeneracy ButterflAI 2.0 declared
structural: Greenwich and Debrecen mint a new identifier for a far-side survivor, so "recurrent
nest" and "catalogue recurrence" were indistinguishable before the data existed. The literature
has broken it exactly once, at N = 1 (Finley et al. 2025, one nest, Solar Orbiter). Lower risk,
nearly assumption-free, and it is the direct payoff of the identity layer. **Its null is about the
tracker**: show that measured survival is not an artifact of merge/split policy or threshold, by
reporting it across the threshold ladder and scoring lineage with AOGM/TRA.

*Headline B — active longitudes.* Is there a preferred longitude at all, against an
efficiency-preserving null, with the look-elsewhere cost paid honestly? Higher profile and higher
risk: 48 rotations is thin, and the m=3 systematic (H1) must be beaten first. **Its null is about
the selection function**, and it is W9.

**Two further questions that come nearly free.**
(i) *Does day-timescale clustering exist?* The sunspot catalogue has no power here because first
observation lags emergence by ~4.9 days; here the lag is ≤12 h. Cleanest new result available and
nearly assumption-free.
(ii) *Which mechanism?* The discriminator is **per-object drift rate versus per-object latitude**:
Rossby waves give a specific non-rotational latitude dependence, a dynamo wave gives latitude
independence, giant cells give a deep rotation rate, and nests give the surface
differential-rotation rate at each nest's latitude. That last doubles as the null the field most
needs, since nests plus differential rotation plus finite lifetimes manufacture apparent active
longitudes with no global organization at all.

**W11 — feed back into butterflai2.** [W10] Kept deliberately separate. The two catalogues measure
different objects (EUV plage vs sunspot groups) over different spans (3.6 yr vs 12 cycles), so this
is a cross-check and a bound, never a merge.

---

## 5. Statistical power — read before promising anything

3.6 years gives a Rayleigh resolution of ~8.8 nHz ≈ 7.5°/rotation, and ~48 rotations.

**In reach:** day-timescale clustering; AR survival across far-side passages; drift rate versus
latitude in ~3 latitude bins; m=1 versus m=2 amplitude and coherence; nest coherence time
(published at 7–15 rotations, so ~3–7 independent realizations — marginal but measurable);
testing the Zhao et al. band claim against a real null; EUV-versus-spot catalogue cross-check.

**Out of reach, and should be said so in writing:** century-scale persistence of two longitudes
180° apart; cross-cycle phase memory; flip-flop periodicity (only ~5–10 intervals); 0.6–4 yr
quasi-periodicities; few-nHz hemispheric asymmetry; polar organization.

A ±40 nHz scan over 20° bands gives ~160 independent (rate, phase) cells per hemisphere. Picking
the top three without a null — which is what the closest prior work does — is a textbook
look-elsewhere failure.

---

## 6. What would make this project fail

- **The m=3 systematic is not separable from real structure** at the amplitude that matters. Test
  early (W3), before building anything on top. This is the kill criterion.
- **The catalogue measures plage, not emergence.** 304 Å is a much lower bar than a sunspot group;
  ~95% of seismically detected regions show EUV brightening but only ~50% of EUV brightenings have
  a seismic counterpart. If "emergence" cannot be defined crisply on an EUV brightening, the point
  process has no events.
- **Merge/split ambiguity swamps the lineage**, so survival across far-side passage is a statement
  about the tracker rather than the Sun. Mitigate by scoring lineage (AOGM/TRA) and by reporting
  results across a threshold ladder.
- **48 rotations is simply not enough** for the question as posed. Mitigate by leading with the
  questions that need days and rotations, not cycles.

---

## 7. Decisions

All scoping decisions are now resolved. Section 0 records the first round; this section records
the second and the reasoning behind the emergence definition, which future sessions will need.

| | |
|---|---|
| Filter vs cross-link | **Cross-link and score, never filter.** See W6. |
| Filter before or after tracking | **After** — judge a region on its whole track. |
| Era | **Start with 2011-02 → 2014-09 only.** Evaluate extending to the ramp-in and two-observer eras later, on measured benefit. |
| Wavelength | **304 Å only** to start. |
| **Emergence** | **B primary, A alongside, C as robustness, D as calibration.** See below. |

### Emergence definition — decided

Two caveats apply to every option and must appear in the paper: the **12-hour cadence quantizes
every definition** (fine for day-timescale work with lag bins ≥ 1 day, not for anything faster),
and **EUV brightening lags photospheric flux emergence**, so none of these is emergence in the
dynamo sense — they are emergence *as 304 Å sees it*.

**The decision:**

- **Primary: B — fixed fraction of the object's own peak.** First time area or integrated
  intensity reaches X% of that track's lifetime maximum. Chosen because it is self-normalizing,
  and therefore first-order independent of both the detection threshold and the absolute
  calibration — which is what matters most given H2 (threshold non-stationarity) and the
  disclaimed cross-instrument scalings. Cost: retrospective, and undefined for tracks truncated
  by the series ends or by a data gap. Those truncated tracks must be flagged and their treatment
  stated, not quietly dropped.
- **Reported alongside: A — first detection.** The raw timestamp of the first frame in a track.
  Model-free and defined for every object. **Only meaningful after W3 conditioning**, because
  otherwise it is a threshold-crossing that depends on viewing geometry — and geometry rotates,
  which is the one path by which the m=3 systematic maps directly onto event times.
- **Robustness check: C — growth-curve breakpoint**, on the high-SNR subset. Piecewise-linear or
  logistic fit to the track's area/intensity series. Closest to a physical event and yields a
  growth rate as a free covariate for W10's mechanism discriminator. Will fail on the small objects
  that dominate by number, so it is a check, never the primary.
- **Calibration only: D — KMAS-anchored.** The matched sunspot group's first appearance. **Not a
  definition** — it is defined only on the near side, so as a primary it would reimport the
  rotating aperture wholesale.

**What makes this more than a choice.** On the near-side KMAS-matched population, measure the
distributions of **(B − A)**, **(C − B)** and **(D − B)**. That converts the definition from an
assumption into a measured offset with a spread, and publishes the conversion factors between our
convention and the literature's. The notes found at least four incompatible emergence definitions
in use across the AR literature, which is why emergence times are not comparable between studies;
measuring the offsets is a small, cheap contribution that no one has made.

**Fixing X.** Choose X by requiring the (B − A) offset distribution to be **stable across the
threshold ladder**, not by picking a round number. Record the scan.


## 8. Loose ends worth one command each

- Does HEK hold *any* pre-2010 or STEREO AR events? One `sunpy` call:
  `Fido.search(a.Time('1997-01-01','1997-02-01'), a.hek.EventType('AR'))` plus an
  `obs_observatory` facet query.
- Which FITS component is the sub-Earth symbol in the PNGs — unsettled; two candidates 6.5° apart
  on one frame.
- `ssc_aia_304_factor.dat` and `scc_bytscl.pro` were 404 on the SSW web mirror; both are in the
  SolarSoft tarball and would pin down the PNG→DN/s inverse exactly.
