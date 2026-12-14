# Own measurements on the JHU/APL EUV synchronic maps (2026-12-14)

Measured directly from the published PNGs. Everything here is reproducible from the
scripts described at the end; nothing is quoted from the literature.

## 1. The archive

Root: `https://solar.jhuapl.edu/secchi/EUV_synchronic/`

| family | observers | wavelengths | first | last | N files (304) |
|---|---|---|---|---|---|
| `euvi_aia/` | EUVI-A + EUVI-B + SDO/AIA | 195, 284, 304 | 2010-08-15 | 2016-01-04 | 6742 (195: 7224, 284: 6742) |
| `euvi_only/` | EUVI-A + EUVI-B | 195, 284, 304 | 2007-02-15 | 2014-09-27 | 10871 |

Naming differs between the two families:
`euvi_aia`: `m360_YYYYMMDD_HHMMSS_WWW.png`; `euvi_only`: `YY-MM-DD-HH-MM-SS.png`.

Sibling product directories exist and were not characterized: `/secchi/carrmaps/{a,b,synomaps}/`.

**Cadence (euvi_aia/304).** Nominal 6 h at 00/06/12/18 UT. 1776 distinct days present over a
1969-day span (90%). 1282 of those days have exactly 4 frames; the rest have 1-9. 55 gaps
longer than one day; the only large one is **2015-03-19 -> 2015-07-14** (116 missing days,
STEREO-A solar conjunction).

## 2. Longitude coverage — the usable window

Measured as the fraction of Carrington longitude with no data (`index == 0`) within |lat| < 40,
on one frame per month:

| era | dates | gap |
|---|---|---|
| ramp-in | 2010-08 -> 2011-02 | 8% -> 0%, gap closing as A/B separate |
| **full** | **2011-02 -> 2014-09** | **0.0%** (three observers, complete 360 deg) |
| post-B | 2014-10 -> 2015-03 | 2-9%, growing (STEREO-B lost) |
| conjunction | 2015-03 -> 2015-07 | no data |
| two-observer | 2015-07 -> 2016-01 | 2-5% (SDO + STEREO-A, near-antipodal) |

**The science window is 2011-02 to 2014-09: ~3.6 yr, ~48 Carrington rotations, ~5200 frames,
covering the rise and double maximum of Cycle 24.** Captions on the bottom panel name the
contributing instruments and their individual observation times, frame by frame.

## 3. Image geometry — exact

- PNG is 1060 x 720 RGB, 8-bit, non-interlaced, in every era and wavelength checked.
- Plot frame lines: **rows 6 and 503, columns 48 and 1044**. Data interior is
  **rows 7..502, cols 49..1043** (496 x 995 px).
- Grid is **equirectangular (plate carree), linear in latitude**. Left-axis ticks for
  90/60/30/0/-30/-60/-90 fall at rows 6, 89, 172, 255, 337, 420, 503 — uniform to +/-0.5 px.
- `lat = 90 - (row - 6) * 180/497`; `lon = (col - 48) * 360/996`.
- Scale 2.767 px/deg in longitude, 2.761 px/deg in latitude -> **0.3615 deg/px**, near-square.

## 4. The PNGs are losslessly invertible to an 8-bit scalar

Across seven frames spanning 2010-2016, the map region contains **exactly 256 distinct RGB
triples**, and sorting them lexicographically by (R,G,B) is a strictly monotone ordering of the
colour table. So `RGB -> index 0..255` is an exact lookup; 0 unmapped pixels in every frame
tested. The PNGs are indexed images rendered through a fixed table, not lossy renderings.

**Index 255 (pure white) is the annotation overlay, not data.** Counts per frame: 858-1338
pixels at 255, but only 3-15 pixels in the whole range 250-254. Data p99 is 142-162. So
`index == 255` is a clean annotation mask (NOAA AR numbers, "+" markers, the Earth symbol, the
"Stereo A"/"Stereo B" labels and their dots, tick-mark intrusions). A handful of genuinely
saturated flare pixels may be lost with it.

`index == 0` marks no-coverage.

Caveat not yet settled: the index is a *scaled* intensity (unknown stretch, cross-normalized
between EUVI-A, EUVI-B and AIA). It is not radiometric. The quiet-Sun median index drifts
66-72 over 2010-2014 and falls to 63-66 in 2015-16.

## 5. A geometry-locked, m=3 brightness systematic — the main hazard

This replaces the Earth-view rotating aperture as the dominant selection effect, and it sits at
exactly the period active-longitude studies target.

On a continuous 200-frame block (2012-06-01 to 2012-07-20, 6 h cadence), the median brightness
over |lat| < 50 was taken as a function of longitude and normalized by each frame's own median.
The resulting (time x longitude) array was decomposed by alternating least squares into
a **Carrington-fixed** term `f(phi)` plus an **Earth-locked** term `g(phi - L0(t))`, where
`L0(t)` is the sub-Earth Carrington longitude (synodic 27.2753 d):

| component | rms | p5-p95 amplitude |
|---|---|---|
| total | 0.113 | — |
| Carrington-fixed `f` | 0.083 | 0.290 |
| **Earth-locked `g`** | **0.039** | **0.128** |
| residual | 0.065 | — |

`g` is **dominated by azimuthal mode m = 3**: |FFT| = 4.4, 9.1, **24.4**, 1.2, 0.8, 6.1 for
m = 1..6. Its three minima sit at `phi - L0` ~= 0, 119, 258 deg and its three maxima at
~60, 185, 310 deg. In June-July 2012 the three sub-observer points were approximately Earth at 0,
STEREO-A at ~+116, STEREO-B at ~-123 (= 237), from a linear drift model anchored on the
2011-02-06 quadrature (+/-22 deg/yr); these were **not** taken from an ephemeris and are good to
perhaps 5 deg. **The minima land on the sub-observer points and the maxima on the seams midway
between them**: the A-side minimum matches to ~3 deg, the B-side minimum to ~20 deg. That is
EUV limb brightening at large emission angle, locked to the spacecraft configuration. The
B-side mismatch is within the degeneracy of a 50-day alternating-least-squares fit and should
not be read as a real asymmetry until the decomposition is redone against true emission angles.

Three consequences:

1. The background is ~6% brighter at the seams than under a sub-observer point, so a fixed
   intensity threshold has a detection efficiency that varies with the observing geometry.
2. Because sub-observer Carrington longitudes circulate once per 27.2753 d, **this pattern
   rotates in the Carrington frame at the Carrington rate**. Any active-longitude statistic
   that does not remove it is measuring the spacecraft configuration at the rotation period.
3. Its amplitude is ~44% of the real Carrington-fixed longitudinal structure in the same
   quantity, so it is large enough to matter and small enough to be correctable — unlike the
   Earth-view aperture, which is a hard truncation.

The seams drift slowly in the spacecraft frame over the mission (A and B separate at roughly
+/-22 deg/yr), so `g` must be estimated as a function of emission angle, not fixed in longitude.
`g` as estimated here is partly degenerate with the real term over a 50-day block; estimating it
properly needs either ephemeris-based emission angles or a multi-year fit.

## 6. Detection and tracking are tractable

Baseline: threshold at a multiple of the frame's own quiet-Sun median, 3x3 closing then opening,
connected components on a longitudinally doubled array (so longitude wraps), areas weighted by
cos(latitude).

| threshold | objects/frame (first frame, area >= 4 deg^2) | total area |
|---|---|---|
| 1.6 x bg | 40 | 2327 deg^2 |
| 1.9 x bg | 32 | 1067 deg^2 |
| 2.2 x bg | 18 | 446 deg^2 |

At 1.9 x bg with a 15 deg^2 floor, over 40 consecutive frames: **13.1 objects/frame (range
10-16)**, frame-to-frame best-overlap **IoU median 0.776** (p10 0.553, p90 0.857), and **93.2%
of objects have a non-zero overlap with some object in the next frame**.

Linking by overlap at 6 h cadence is therefore easy: in the Carrington frame a feature drifts
only by differential rotation, which at the equator is ~0.2-0.5 deg/day — well under one pixel
per frame. The hard parts are not association but **merging/splitting lineage**, threshold
flicker on marginal objects, and the definition of an emergence event.

Order-of-magnitude catalog size at this threshold: ~13 live objects, mean lifetime of order
weeks, 1300 days -> **~10^3 tracked objects** over the full window.

## 7. Free validation labels are burned into the images

Each frame carries NOAA active-region numbers with "+" position markers for regions on the
Earth-facing side, plus markers for the sub-Earth point and the two sub-spacecraft points, and
a bottom caption giving the contributing instruments and their exact observation times. All of
it is pure white (index 255) on a background that never reaches 255. OCR of these annotations
yields (a) a matched NOAA-AR validation set for the near side, (b) per-frame observing geometry
without an ephemeris, and (c) per-instrument timestamps. The near-side-only nature of (a) is
itself the selection effect the project exists to escape, so it is a validation set with a known
bias, not a training target.

## 8. Wavelengths

304 (He II, chromosphere/TR), 195 (Fe XII, ~1.5 MK) and 284 (Fe XV, ~2 MK) all exist for the
same timestamps. On inspection, **195 shows the inter-instrument seams far more strongly** —
the curved boundaries between EUVI-A, AIA and EUVI-B coverage are directly visible as brightness
discontinuities — while 304 appears better cross-normalized and gives more compact, higher-contrast
active-region cores. 304 is the sensible primary; 195/284 are a cross-check and a second channel.

## 9. Scripts

Written to the session scratchpad, not yet in the repo:
`probe*.py` (geometry, colour table), `decode.py` (RGB -> index), `cov.py` (coverage by month),
`track_test.py` / `link_test.py` (detection and linking), `decomp.py` (the m=3 decomposition).
They should be reimplemented properly in the repo rather than copied.

## 10. Observing geometry is recoverable from the images themselves

Within the annotation mask (`index == 255`), connected components separate cleanly by shape:

- `h >= 9, w == 1` — axis tick marks intruding into the plot frame. Discard.
- `h ~ 9, w ~ 9` — the "+" markers at NOAA active-region positions.
- 4-glyph runs of `h ~ 10, w ~ 3-8` components in a row, just up-right of a "+" — the NOAA number.
- 8-glyph runs — the "Stereo A" / "Stereo B" labels, each with a **1-2 px isolated dot immediately
  to its left at the sub-spacecraft point**.
- An `h ~ 11, w ~ 10` ring-and-cross — the sub-Earth symbol.

Worked example, 2012-03-01 00:06: sub-Earth marker at lon **48.4**, against **47.2** from the
closed-form `L0 = 360(1 - frac((JD - 2398167.4)/27.2753))` — agreement to 1.2 deg. The two
spacecraft dots sat at lon 157.4 and ~291.6, i.e. **+110 and −117 deg** from the sub-Earth point,
against **+110 and −117** from a linear drift model anchored on the 2011-02-06 quadrature. Both
match.

Sign convention, since it is easy to get backwards: STEREO-A leads Earth in orbit, so the sub-A
point crossed Earth's central meridian in the *past*, and therefore sits at **higher** Carrington
longitude than `L0` (which decreases with time). Sub-B sits at lower Carrington longitude.
On 2012-06-01 the dot I first took for "Stereo A" at lon 156.1 against `L0 = 272.4` is **B**, not
A — "Stereo A" and "Stereo B" are both 8 glyphs, so the label letter must actually be read, not
assumed from position.

Caveats before relying on this: on 2012-06-01 the ring-and-cross candidate sat 6.5 deg from the
closed-form `L0` while a nearby 3 px blob sat 1 deg from it, so **which component is the sub-Earth
symbol is not yet settled**, and the extraction has only been checked on two frames. The sub-Earth
longitude needs no extraction at all (the closed form is exact); only the two spacecraft positions
do, and those are also available from SPICE kernels via the STEREO Science Center. Use the markers
as a cross-check on the ephemeris, not as the primary source.

Why this matters: an emission-angle map per frame — the angular distance from each pixel to the
nearest sub-observer point — is the covariate the m=3 systematic in Section 5 must be regressed
against, and it is also the natural detection-efficiency covariate for the selection function.

## 11. There is a FITS archive, and it supersedes the PNGs (verified first-hand)

`https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/`

**8866 files**, named `YYYYMMDD_HHMMSS_304.fts`, **2010-05-13 to 2024-03-31**, 12-hour cadence
(2 per day on 4340 days, 1 per day on 186). 304 Angstrom only — no 195, no 284. ~25 MB each,
~220 GB in total. Per-year counts: 417, 698, 710, 686, 412, **82**, 698, 717, 719, 708, 714,
709, 706, 714, 176 for 2010..2024 — the 2015 collapse is the STEREO-A conjunction.

One file read in full (`20120301_000615_304.fts`):

- **3601 x 1801 float32** at **0.1 deg/px** — 3.6x finer than the PNGs in each axis.
- Values are continuous, not byte-scaled: min 56, p1 168, median 372, p99 1430, max 18100.
  Nothing <= 0. 0.01% NaN on this date.
- **No burned-in annotations, no axes, no NOAA labels.** The whole 1801 x 3601 array is data.
- Header is minimal: `CRPIX=(1801,901) CRVAL=(0,0) CDELT=(0.1,0.1) CTYPE='CRLN-CEA'/'CRLT-CEA'
  WAVELNTH=304`. **No DATE-OBS, no BUNIT, no ephemeris, no provenance.** `DATE='2016-01-26'`
  on this pre-2016 file, i.e. a bulk reprocessing boundary.

### The WCS header is wrong on both axes — do not trust it

`CTYPE2='CRLT-CEA'` with `CDELT2=0.1` would span only +/-57.3 deg over 1801 px, which is
impossible for a 180-degree map. Cross-correlating this FITS against the decoded PNG for the
same timestamp on a common 1-degree grid, scanning longitude shift and latitude flip:

| hypothesis | best correlation |
|---|---|
| **linear latitude, lon = 0.1 x col** | **0.843 at shift 0** |
| linear latitude, next-best shift | 0.50 at 358 deg (just the neighbouring bin) |
| sin-latitude (true CEA) | 0.12 |
| latitude flipped | 0.095 |

So the empirical mapping, which should be hard-coded rather than read from the header:

```
lat = (row - 900) * 0.1        # row 0 = -90 deg, row 1800 = +90 deg
lon = col * 0.1                # col 0 = 0 deg Carrington, col 3600 = 360 deg
```

Note the longitude origin is **180 deg away from what `CRPIX1=1801, CRVAL1=0` implies**. The
projection is plate carree mislabelled as CEA, and the reference pixel is wrong as well.
A correlation of 0.84 between the PNG's byte index and `log10` of the FITS values is consistent
with the PNG being a log byte-scaling of the same underlying array.

### Consequence for the project

Build on the FITS, not the PNGs. That removes at a stroke: the colour-table inversion, the
annotation mask, the 8-bit quantization, and the 0.36 deg/px resolution limit. It costs the
195 and 284 channels, the burned-in NOAA labels (which were a convenient free validation set),
and the 6-hour cadence — the FITS are 12-hourly.

**Keep the PNGs for three things**: (a) the burned-in NOAA active-region numbers and positions as
a near-side validation set, (b) the sub-spacecraft markers as an ephemeris cross-check, (c) the
195/284 channels for a multi-wavelength cross-check. Everything in Sections 3-6 above was measured
on the PNGs and must be re-measured on the FITS before it is relied on — in particular, **the m=3
geometry-locked systematic of Section 5 should be re-derived from the FITS**, where there is no
byte-scaling to confound it.

### Units and provenance caveat

Values are nominally EUVI DN/s. The compositing routine applies hard-coded scalings to bring AIA
onto the EUVI scale, EUVI-A and EUVI-B are reportedly never normalized to each other, and the
seam rule is winner-takes-all by apparent distance from disk centre with no blending. Treat the
array as a cross-instrument *relative* intensity, not a radiometric one, until that is checked.

## 12. The FITS archive runs to 2024, but the full-Sun window does not

The FITS series extends to 2024-03-31, which raises the obvious hope of a much longer baseline.
It does not survive measurement. One frame per year, NaN fraction over the whole map and the
fraction of Carrington longitude with no data within |lat| < 45:

| frame | NaN % | longitude gap % | median DN/s | p99 |
|---|---|---|---|---|
| 2011-06-01 | 0.03 | **0.00** | 373 | 1487 |
| 2012-06-01 | 0.01 | **0.00** | 375 | 1800 |
| 2013-06-01 | 0.01 | **0.00** | 354 | 1479 |
| 2014-06-01 | 0.03 | **0.00** | 336 | 1476 |
| 2015-12-01 | 4.97 | 3.69 | 316 | 1238 |
| 2017-06-01 | 13.77 | 12.22 | 247 | 777 |
| 2018-06-01 | 19.46 | 18.13 | 231 | 668 |
| 2019-06-01 | 25.01 | 24.13 | 217 | 643 |
| 2020-06-01 | 30.54 | 30.19 | 215 | 645 |
| 2021-06-01 | 36.17 | 36.18 | 228 | 688 |
| 2022-06-01 | 42.00 | 42.15 | 271 | 919 |
| 2023-06-01 | 48.31 | 48.18 | 306 | 1507 |
| 2024-03-01 | 48.28 | 47.90 | 280 | 1265 |

The gap grows **monotonically** after STEREO-B is lost, because STEREO-A keeps drifting and comes
back around toward Earth: by 2023-24 the two remaining observers are close enough together that
nearly half the Sun is never seen. **The full-Sun window is 2011-02 to 2014-09 and nothing
extends it.** Everything after 2015 is a two-observer map with a large, slowly-opening far-side
hole, usable for near-side work and for a partial-coverage analysis with an explicit mask, but
not for an unbiased global longitude statistic.

Second observation from the same table: the quiet-Sun median falls from ~373 DN/s (2011-13) to
~215-230 (2019-21) and partially recovers to ~280-306 (2023-24), and p99 falls from ~1500-1800 to
~645. Part of that is the solar cycle, part is detector degradation. **A fixed absolute intensity
threshold is not usable across the series**; thresholds must be relative to a per-frame
quiet-Sun statistic. This matches the published finding that the ideal 304 threshold drifts with
date with no corresponding trend in sunspot number.

## 13. Full FITS resolution buys nothing at region scale

Same frame (2012-06-01), same threshold-and-morphology detector, run at the native 0.1 deg/px
and on a 4x block-mean downsample to 0.4 deg/px, counting objects of at least 15 deg^2:

| threshold | N at 0.1 deg/px | N at 0.4 deg/px | total area 0.1 | total area 0.4 |
|---|---|---|---|---|
| 1.6 x bg | 26 | 27 | 3997 deg^2 | 4427 deg^2 |
| 1.9 x bg | 22 | 22 | 2777 | 2969 |
| 2.2 x bg | 21 | 20 | 2100 | 2245 |

Counts agree to +/-1 and areas to within ~8%. Active regions are tens of degrees across, far
above either pixel scale, so **the pipeline can work at 0.4 deg/px for a 16x speed and memory
saving with no loss at object scale**, and reserve native resolution for sub-structure work.
It also means the PNG product's 0.36 deg/px was never the binding limitation — the 8-bit
quantization and the burned-in annotations were.
