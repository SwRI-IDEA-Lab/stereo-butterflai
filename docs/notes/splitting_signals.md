# Which signal could split a blended EUV region?

**This is a diagnostic note, not a pre-registration.** Nothing here selects a
rule, a threshold or a parameter, and nothing here licenses one. KMAS is
near-side only and the near side rotates in Carrington longitude at exactly
the Carrington rate — hazard H1's period — so choosing a splitting parameter
by minimising blending would let a near-side, observer-locked statistic
define the detector. That is what hard rule 8 and PI decision D4 forbid. Any
rule adopted later must be pre-registered **on its own grounds first**, with
blending reported afterwards as an outcome.

It has the same standing as [`probe_fragmentation.py`](../../pipelines/probe_fragmentation.py)
and `measure_clv_by_brightness.py`: outside the hashed stage chain, keyed on
nothing, read by nothing. `config/project.yaml` is untouched, so no section
hash moved and no W4, W5 or W6 product went stale.

---

## 1. The question, and why now

46.79% of recovered KMAS group-days share their EUV object with another group
(W6 §4, reproducing W4's 0.4674 and W5's 46.74%). The PI wants them
separated. [`fragmentation.md`](fragmentation.md) parked this deliberately
and named the evidence that would unpark it — *does a blended region track as
one object?* — and W5 answered: blended envelopes merge/split **~2× as
often** (0.46/0.44 against 0.25/0.24), live **3 nodes against 9**, and
**72.17%** resolve into ≥ 2 tracks under the promoted detector. The envelope
is not one object with interior structure; it is two objects flickering.

Blending does not blur emergences, it **deletes** them. W10 is a point
process whose events are emergences, the pre-registered definition is
fraction-of-own-peak *per object*, and a region emerging inside an existing
envelope produces **no birth event at all**. W7 mints a DOI and W9's
selection function takes the object definition as given, so the measurement
belongs here.

This note measures **which candidate signal carries the separation
information**, on real blended pairs whose answer KMAS already knows, so that
the eventual pre-registration spends its gate re-run on the right one.

## 2. What was measured

Unit of analysis: a **blended pair-epoch** — two KMAS groups inside one EUV
object at one frame — and, for the temporal and kinematic arms, a **pair-run**
(consecutive co-occurrences of the same pair, broken at a 3-day gap).

| | n |
|---|---|
| blended pair-epochs | **3160** over two track sets |
| — product set `baseline_1.9x15_parity_howard_g2` | 2795, in 1271 objects |
| — comparison set `adaptive_k3x15_parity_howard_g2` | 365, in 273 objects |
| pair-runs | **1199** (1036 / 163) |
| frames read | **2177 of 2446** — 842 carry a blended pair and get a topology sweep, the rest supply Arm B's apertures |
| control rows | 29 928 (17 288 different-envelope, 6320 + 6320 the rest) |

The comparison set earns its place as a **partial answer key**: the promoted
detector has already split 72% of these envelopes, so a signal that is strong
in baseline blends and absent in promoted ones is measuring the split and not
noise.

Four arms (A spatial topology, B time dependence, C kinematic, D the
temperature sequence) and four controls, every one of which is reported
beside its signal or not at all:

1. **different envelopes**, matched on separation and μ — the primary
   control, and the ceiling: what two genuinely separate regions look like;
2. **group vs a random interior point** of its own envelope — separates
   *structure* from *distance across an extended envelope*;
3. **epoch-shuffled** within each run — preserves each aperture's intensity
   distribution exactly and breaks only the ordering; the null that replaced
   a misapplied Poisson floor in W6 (D30);
4. **rotated longitude** — the second point at the same latitude, 60° away.

---

## 3. The separations barely overlap, and that is the first result

A co-envelope pair is inside one footprint and a different-envelope pair is
not, so the two separation distributions sit in different places:

| | median separation |
|---|---|
| co-envelope (signal) | **15.06°** |
| different envelopes (control 1) | **58.11°** |

Matching on separation therefore throws most of both away, and **the matched
n is quoted with every number below**. A reader who skips it is reading a
comparison of 8° with 50° and calling it structure. Figure
[`s01`](../results/figures/w6b/s01_depth_vs_control_light.png) puts the two
panels on one page for exactly that reason.

Two matched comparisons are reported, never one: `same_frame`, where the
activity level, the quiet-Sun level and the observer geometry are identical
by construction but n is small; and `pooled`, where n is large and those
confounds are back.

---

## 4. Arm A — spatial topology. **This is the arm that carries the signal.**

The saddle between two groups is the highest level at which their pixels are
still connected — the minimax path value, from one descending union-find
sweep, **threshold-free** and inheriting no absolute intensity (hard rule 2).
It is reported as a within-frame **percentile** as well as in field units,
because the percentile is the only form that transfers to Arm D.

Product set, against the different-envelope control at matched separation and μ:

| statistic | matching | n | signal | control | AUC |
|---|---|---:|---:|---:|---:|
| saddle percentile | pooled | 2610 | 93.98 | 72.57 | **0.0161** |
| saddle percentile | same frame | 192 | 89.67 | 65.54 | **0.0026** |
| depth, percentile points | pooled | 2610 | 5.03 | 26.64 | **0.9835** |
| depth, percentile points | same frame | 192 | 8.96 | 33.99 | **0.9792** |
| depth, quiet-Sun units | pooled | 2610 | 5.64 | 6.55 | 0.5824 |
| persistence of the owning peak | pooled | 2610 | 8.16 | 8.76 | 0.5483 |

AUC is P(the co-envelope pair is *shallower*); 0.5 is no information.

**Read the rank columns and distrust the field-unit ones.** The saddle
percentile and the depth in percentile points separate almost completely
(0.016 and 0.984, and the same-frame comparison agrees), while the *same*
depth expressed in quiet-Sun units separates barely at all (0.582). That is
not a contradiction: the conditioned field's top percentiles are compressed,
so an equal number of DN of depth means something very different near the
peak of the distribution than in its middle. **The percentile form is the
measurement; the field-unit form is the one a reader would compute first.**

Against the **random-interior** control (n = 5590), the sign flips and that
matters: co-envelope depth in field units is **5.13 against 2.26**
(AUC 0.233) — a co-envelope saddle is *deeper* than the dip between a group
and a random point in its own envelope — while in percentile units there is
no separation at all (4.71 against 5.38, AUC 0.491). So the depth is not
merely "distance across an extended plage envelope", but the part of it that
is not distance is small in rank terms.

The comparison (promoted) set behaves the same way with smaller numbers:
depth percentile 1.05 against 2.78, AUC 0.945 over 272 matched pairs. Its
footprints are tighter, so there is less room for a saddle; the signal is in
the same direction.

**The sweep is sound.** The full-frame bottleneck and the bottleneck computed
inside the object's own footprint agree **exactly on 94.05% of 3160 pairs**
(worst |difference| 1.267), the remainder being pairs where the detector's
morphological closing and opening changed the footprint. Neither is treated
as the truth; both are in the table.

## 5. Arm B — time dependence. **Nothing at 12 hours, nothing at 6.**

Per pair-run, a 1° aperture at each group's Carrington position, μ-regressed,
over the run padded by ±2 days. Product set, complete windows with ≥ 6 epochs
(n = 1023):

| | median | IQR |
|---|---:|---|
| aperture correlation, raw | 0.1167 | [−0.300, 0.477] |
| aperture correlation, μ-regressed | **0.0607** | [−0.264, 0.335] |
| **control 3**, epoch-shuffled | 0.0002 | [−0.014, 0.016] |
| signal against its own shuffle null | **0.21 σ** | [−0.81, 1.14] |
| μ correlation, aperture a / b | 0.064 / −0.042 | |
| lag in time of peak (days) | 0.0 | [−1.5, 1.5] |
| lag in time of half rise (days) | 0.0 | [−1.0, 1.0] |
| single-frame excursions, fraction of epochs | **0.000** | [0, 0] |

The two apertures are **neither correlated nor anti-correlated** at a level
the shuffle null can see: the median run sits at 0.21 σ, and the distribution
is roughly symmetric about zero. Growth asynchrony is centred on zero with an
IQR of about one frame. **At 12 hours, the time dependence does not separate
blended regions.** The promoted set is the same (0.1333, 0.45 σ, n = 161).

Two things are worth keeping anyway.

**The PI's expectation held, and it was measured rather than assumed.**
Single-frame excursions — flares and eruptions — are a median **0.000** of
epochs in both apertures, so what the temporal arm is failing to find is a
rise, not a signal buried under transients.

**The μ correlation is a column, not a footnote.** Intensity growth is partly
a region rotating toward disc centre. The conditioned field removes only the
*mean* centre-to-limb curve, and D20 says that curve is brightness-dependent
and W3b fixed it only partially — weakest exactly over AR cores. The median
μ correlation is near zero, which is reassuring, but the IQR runs to ±0.4 and
individual runs are strongly μ-driven. Any future temporal rule must carry
this.

**Two defects were found in this arm and both are now in the register.**
[D32](../known_dirt.md): with exactly two apertures the across-aperture
median *is* their mean, so a common-mode residual correlation is **−1 by
construction** — D26's shape, a column no data could move. It is not
reported; the shuffle null runs on the μ-regressed series instead. Separately,
the first pass extracted apertures only on frames that also held a blended
object, so a run's padded window arrived with **5 epochs present against 9
expected** — a truncated rise, which looks exactly like no rise. Both were
fixed before any number above was taken.

### 5.1 At 6 hours, on the PNG series — **the answer is still no**

The 12-hour null above could have been a sampling result. EUV brightening
lags photospheric emergence by ≤ 12 h here, so a 12-hour sample puts only
2–4 frames on a rise. The 6-hourly PNG series doubles the cadence.

**The design, because the obvious comparison is the wrong one.** The 6-hourly
PNGs are the NRL composite and the 12-hourly FITS are the JPL one, so 6-h PNG
against 12-h FITS would confound **cadence** with **product**. Three
samplings are measured instead, all through the *same* estimator —
`probe_splitting_signals.arm_b`, imported rather than reimplemented, so a
difference in the answer cannot be a difference in code:

| | what it is |
|---|---|
| `fits12` | the science frames, the published sampling, re-measured |
| `png6` | every 6-hourly PNG epoch in each run's window |
| `png12` | **`png6` decimated** to the epochs nearest 00 and 12 UT |

`png6` against `png12` is the cadence effect with the product held fixed.
`png12` against `fits12` is the product effect with the cadence held fixed,
and it is the gate.

**The series is a within-frame percentile in every arm.** A PNG is
byte-scaled with an unknown per-frame mapping, so its raw index is not
comparable across epochs and no care makes it so; the aperture's rank within
the |lat| ≤ 70 band is. The FITS arm is therefore **re-measured in the same
units** rather than quoted from §5, so the units are not a fourth variable —
and what that transform costs is reported as its own row, because if the rank
transform moved Arm B's answer then the PNG arm would not be measuring the
published quantity whatever the PNG did.

**The gate passed**, on Arm D's floors, reused so that they stay floors:

| | measured | gate |
|---|---:|---|
| Spearman, pooled aperture percentile | **0.9594** | ≥ 0.60 |
| agree on which aperture is brighter | **0.9195** | ≥ 0.80 |
| matched aperture measurements | 21 820, over 10 910 epochs | ≥ 100 |

**And the re-measurement reproduces §5.** `fits12` in contrast units returns
median μ-regressed correlation **0.0607** on **n = 1023** — §5's number and
§5's n, to four decimals — with the shuffle null at 0.1989 against §5's
0.2084. The only change is a new requirement that an aperture have half its
own cells covered before it reports a level, which §5 did not impose.

| sampling | runs | median epochs | μ-regressed ρ | shuffle z | transient fraction |
|---|---:|---:|---:|---:|---:|
| FITS 12 h, contrast | 1023 | 10 | 0.0607 | 0.1989 | 0.0061 |
| FITS 12 h, percentile | 1023 | 10 | 0.0833 | 0.2778 | 0.0060 |
| PNG 12 h, percentile | 923 | 9 | 0.0545 | 0.1767 | 0.0060 |
| **PNG 6 h, percentile** | **905** | **19** | **0.0418** | **0.1821** | **0.0022** |

Paired on the **881 runs measured at both cadences**:

| | 12 h | 6 h | median Δ | Wilcoxon p |
|---|---:|---:|---:|---:|
| epochs present | 9 | **19** | +10 | 10⁻¹⁴⁶ |
| μ-regressed ρ | 0.0500 | 0.0361 | −0.0111 | 0.24 |
| **shuffle z** | **0.1693** | **0.1726** | **+0.0668** | **0.092** |
| lag in time of peak | 0.0 | 0.0 | 0.0 | 0.068 |
| lag in time of half rise | 0.0 | 0.0 | 0.0 | 0.74 |

**The cadence really doubled and the asynchrony statistic did not move.**
Epochs per run go 9 → 19 at p ≈ 10⁻¹⁴⁶, which is the manipulation working;
the signal against its own shuffle null goes 0.1693 → 0.1726, a paired shift
of +0.07 σ that does not clear p = 0.05 and is in the *wrong* direction for
asynchrony anyway. The μ-regressed correlation, if anything, falls. **At 6
hours the time dependence still does not separate blended regions.**

**One thing does change, and it is not evidence.** The share of runs beyond
|z| = 2 grows at 6 h — but on **both** sides: 2.6% → 10.8% at z < −2
(apertures moving apart) and 9.9% → 16.1% at z > +2 (moving together). That
is what a finer sample does against a null that destroys the ordering:
6-hourly samples are more autocorrelated than 12-hourly ones, so |z| inflates
symmetrically whatever the data say. Only the **asymmetry** is evidence, and
it does not change — the positive tail is the larger one at both cadences, so
the apertures of a blended pair tend to move *together*. Anyone quoting the
6-hour tail must quote both sides of it.

**The PI's expectation held more strongly at the resolving cadence.**
Single-frame excursions — flares and eruptions — fall from **0.0061 to
0.0022** of epochs (pooled over both apertures, p = 3 × 10⁻⁹), and the share
of apertures showing any at all falls from 5.5% to 4.4%. The mechanism is the
sampling: an event that filled exactly one 12-hour frame fills two or three
6-hour ones, so it is no longer a *single*-frame excursion. **The 12-hour
transient fraction was an upper bound**, and what the temporal arm fails to
find is still a rise, not a signal buried under transients.

**Coverage and refusals, which are not footnotes here.** 144 of 5276 304-PNG
epochs are refused above 10% no-coverage (§7.4), the three one-observer FITS
frames are refused as before (D14/D15), and an aperture with less than half
its own cells covered reports NaN rather than the median of whichever side
the gap left — D15's shape, in this product. The 6-hour window-completeness
bar is **stricter**, not looser: a run's padded window expects a median of 20
epochs instead of 9, so 905 runs clear it at 6 h against 923 at 12 h and 1023
on the FITS. The paired table above uses only runs that clear it at both.

[`s08`](../results/figures/w6b/s08_cadence_light.png) shows all three panels:
the statistic across samplings, the 881 runs at both cadences, and both tails.

### 5.2 The negative tail, against a null that keeps the autocorrelation

§5.1 left one thing open. At 6 hours **10.8%** of runs sat beyond z = −2
against the epoch-shuffle null where 12 hours put 2.6% there, and the
explanation offered — that finer samples are smoother, so a null that
destroys the ordering inflates |z| on both sides — was *asserted*. It is
measured here, and so is what survives it.

**The mechanism is real.** Lag-1 autocorrelation of the μ-regressed aperture
series, which nothing upstream had looked at:

| sampling | lag-1, aperture a | lag-1, aperture b |
|---|---:|---:|
| FITS 12 h, contrast | 0.2768 | 0.3452 |
| PNG 12 h, percentile | 0.2065 | 0.2508 |
| **PNG 6 h, percentile** | **0.4923** | **0.5866** |

A 6-hourly series is about **2.4× more autocorrelated** than a 12-hourly one.

**And that is enough to break the epoch shuffle.** On AR(1) pairs drawn
*independently* — built to have no relationship, so a correct null rejects
5% of the time at p < 0.05 — the published null does this (n = 20 epochs):

| lag-1 | epoch | circular | block | **ft** |
|---|---:|---:|---:|---:|
| 0.00 | 0.023 | 0.000 | 0.037 | 0.030 |
| **0.21** *(12 h)* | 0.053 | 0.000 | 0.043 | 0.040 |
| **0.59** *(6 h)* | 0.097 | 0.000 | 0.063 | **0.030** |
| 0.85 | 0.270 | 0.000 | 0.180 | 0.060 |

At the 12-hour autocorrelation the epoch shuffle is **roughly calibrated**;
at the 6-hour one it rejects at about twice its nominal rate, and it degrades
without limit as the series get smoother. **This is [D33](../known_dirt.md)**,
and it is D30's shape — an estimator whose assumption fails quietly, in the
interesting direction.

**The published 12-hour Arm B result is unaffected, and if anything
strengthened.** An over-rejecting null makes a *null* result harder to
obtain, and §5's conclusion was a null result at a lag-1 where the inflation
is small. Nothing in §5 moves.

**Three replacement nulls, because one choice of null is a choice.** Each
keeps a series' own temporal structure and destroys only the relationship
between the two: a **circular shift** (autocorrelation preserved exactly),
a **block permutation** (preserved to a measured block length), and a
**phase randomisation** (the whole spectrum, hence the whole autocorrelation
function, preserved). Significance is an **empirical p-value**, never a z —
a rank correlation from nine epochs is not Gaussian, and D30 is this
project's record of assuming otherwise.

**One of them cannot be used here, and the reason is instructive.** The
circular null has only *n* − 1 distinct surrogates, so its resolution is 1/n
— and *n* is exactly what the cadence changes. p < 0.05 is unreachable for
**67% of 12-hour runs** and 35% of 6-hour ones, so its 6 h / 12 h ratio
measures its own floor lifting. It is the strictest null and the wrong
instrument for this comparison. (Writing it the obvious way — 499 draws from
those *n* − 1 shifts — made it *anti*-conservative instead, scoring 1-in-9
evidence as p = 0.002. The calibration table above caught that, which is what
the calibration table is for.)

**The answer.** Fraction of runs in the left tail at p < 0.1, where a correct
null gives 0.1000:

| null | 12 h | 6 h | ratio | |
|---|---:|---:|---:|---|
| epoch | 0.1073 | 0.1602 | **1.49** | the published null |
| block | 0.0797 | 0.1118 | 1.40 | preserves lag 1 only |
| **ft** | **0.1149** | **0.1235** | **1.07** | spectrum preserved, no floor |

**Under the null that can be believed, the growth is 1.07, not 1.49. The
6-hour negative tail was mostly the null.**

**What survives is the other tail.** Excess over the phase-randomised null's
own rate at p < 0.05, in points of the population:

| | 12 h | 6 h |
|---|---:|---:|
| **left** (apertures moving APART) | +1.56 | +2.61 |
| **right** (apertures moving TOGETHER) | **+4.13** | **+5.70** |

The excess of pairs moving *together* is more than twice the excess moving
apart, at both cadences.

**And only the right tail looks like anything.** If an excess is real it
should have properties; a chance excess looks like the population it came
from. At 6 hours:

| | left tail (n = 74) | the rest (n = 794) | right tail (n = 104) |
|---|---:|---:|---:|
| separation, deg | 16.74 | 18.32 | **11.91** |
| μ of aperture a | 0.800 | 0.800 | 0.786 |
| lag-1 | 0.489 | 0.471 | **0.623** |

**The left-tail runs are indistinguishable from the population on every
covariate.** The right-tail runs are not: they are the **closest** pairs, and
the smoothest. Pairs that sit nearer together brighten together — which is
what one region does, and the opposite of a splitting signal.

**So the tail is answered and it answers against splitting.** There is no
population of blended pairs whose two halves evolve independently, at either
cadence, under any null that respects the data's own smoothness. What the
time axis carries is evidence that a blended envelope behaves like **one**
thing. Arm A's saddle remains the only signal that separates.

[`s09`](../results/figures/w6b/s09_autocorrelation_nulls_light.png): the
calibration, both tails, and the surviving excess.

## 6. Arm C — kinematic. **Weaker still, and mostly for want of a span.**

Relative motion only. No absolute rotation law enters and none is published;
nothing imports `track/drift.py` or `track/drift_mu.py` and `track/rotation.py`
is untouched (hard rules 7 and 15).

Product set, runs with ≥ 4 epochs (n = 261, median span **5.0 days**):

| | median | IQR |
|---|---:|---|
| separation rate between the two groups | 0.0214 deg/day | [−0.250, 0.403] |
| its own straight-line residual scatter | **0.7603 deg/day** | [0.430, 1.274] |
| EUV core rate (**tethered**, see below) | 0.0381 deg/day | [−0.311, 0.486] |
| its own scatter | 1.1092 deg/day | [0.829, 1.650] |
| fraction of runs where \|rate\| exceeds its own scatter | **0.2490** | |

There is no external control for a kinematic rate and none is invented: what
a rate has to beat is its own residual scatter, and **three runs in four do
not beat it**. The differential rotation argument is sound — 0.1–0.5 deg/day
over several days is several working cells — but a median run here lasts five
days and the scatter on a five-point slope is 0.76 deg/day. The arm is not
refuted; it is **under-powered at the span these pairs actually have**.

**The EUV column is tethered and is not the deployable measurement.** Each
"core" is the brightest pixel within 2° of its own KMAS seed, so its motion
is not independent of the sunspot position. It says whether the EUV follows
the sunspot separation, which is worth knowing, and it is **not** a far-side
measurement. A sub-blob position good enough for the far side needs sub-blob
*identity* across epochs — a tracker, not a column, and a pre-registration.
This note does not make that measurement and does not claim to.

## 7. Arm D — the temperature sequence

**171 Å does not exist in this product, and the decision to include it rested
on an error of mine.** `EUV_synchronic/euvi_aia/` serves **195, 284 and 304**
in two families (`euvi_aia` with SDO, `euvi_only` without);
`euvi_aia/171/` returns 404 and the product index lists no 171 anywhere. An
earlier reading of the product page said the page named 304/171/195/284; it
did not. The sequence therefore has **two coronal points** — 1.4 MK and
1.8 MK — against chromospheric 0.08 MK, and no 1.0 MK rung between them.

**Coverage: this section is the full mirror.** Every number below is measured
on the complete 6-hourly series — **5276 / 5160 / 5100** files at
304 / 195 / 284, 2011-02-01 to 2014-08-18, **15 536 files and 8.3 GB**. A
first pass was run on the phase-1 priority set (~23% of the grid) so the
analysis could start while the bulk loaded; §7.3 records what moved between
the two, because a number that changes when the sample grows is a different
number, not a better one.

### 7.1 The gate

304 is the only channel with both a PNG and a FITS, so Arm A's statistics were
run down both paths on the same blended pairs. This tests two things at once:
whether the palette inversion recovers the intensity order, and whether the
6-hourly NRL composite and the 12-hourly JPL composite agree at all — they are
**different products** and nothing guaranteed they would.

| | measured | gate |
|---|---:|---|
| Spearman, saddle percentile | **0.9316** | ≥ 0.60 |
| Spearman, depth percentile | 0.9292 | reported, not gated |
| agree on which core is brighter | **0.8316** | ≥ 0.80 |
| paired measurements | 285, over 335 PNG frames | ≥ 30 |

**PASS**, on the pre-stated thresholds, with the gate's criteria written into
the module before it was run. The 8-bit byte-scaled PNG recovers the 304
saddle ranking from the calibrated FITS, which is what D5's missing
`scc_bytscl.pro` had been taken to block — it blocks *calibration*, not
*inversion*.

The paired count barely grew with the mirror (282 → 285) even though the PNG
frames behind it did (195 → 335). That is the |Δt| ≤ 3 h requirement biting,
not a shortage of PNGs: **the 06 and 18 UT frames have no FITS counterpart at
all**, so doubling the cadence adds frames that the gate structurally cannot
use. Half of this product is unpairable by construction.

### 7.2 The hotter channels do not separate what 304 blends

The sequence was run on a sample stratified by the 304 saddle depth — evenly
across its range, not from one end, so this is coverage and not a selection on
the answer. 1743 rows, **401 pairs measured in all three channels**, which is
the paired comparison below.

| | median depth, percentile points | median saddle percentile |
|---|---:|---:|
| 304 Å (0.08 MK) | 4.33 | 95.55 |
| 195 Å (1.40 MK) | **5.40** | 94.15 |
| 284 Å (1.80 MK) | 4.22 | 94.96 |

Paired, on the same 401 pairs:

| | median Δ depth | fraction deeper | Wilcoxon p |
|---|---:|---:|---:|
| 195 − 304 | **+0.32** pct pts | 0.561 | 0.021 |
| 284 − 304 | **−0.20** pct pts | 0.466 | 0.0011 |
| 284 − 195 | −0.67 pct pts | 0.312 | 7.5 × 10⁻²⁰ |

**At the population level the temperature sequence buys nothing.** 195 Å is a
third of a percentile point deeper than 304; 284 Å is a fifth of a point
*shallower*. Both now clear p = 0.05, and that is what 2.2× the pairs does to
an effect of fixed, negligible size — the p-values moved and the effect sizes
did not. Set them beside Arm A's 5.03 against 26.64 percentile points and the
comparison makes itself. The one unambiguous result is between the two coronal
channels — 284 is shallower than 195 at p ≈ 10⁻²⁰ — and it says the hottest
channel is the least useful of the three, not the most. The channels also
largely agree with 304 on which pairs are separable (Spearman 0.73 for 195,
0.74 for 284), so they carry much the same structural information rather than
new information.

**One caveat in the other direction, and it is the interesting one.** For
**11.7%** of pairs, the better of the two coronal channels beats 304 by more
than 5 percentile points. So a hot channel helps a minority of blends
substantially while helping the median blend not at all. Whether that minority
is a physically distinct class — two separate coronal loop systems under one
chromospheric envelope — or the tail of a noise distribution is **not answered
here**, and it is the question a follow-up would ask.

### 7.3 What changed when the mirror finished

The first pass ran on 23% of the grid. Recording the move is the point of
having run it twice:

| | phase-1 (23%) | full mirror | |
|---|---:|---:|---|
| gate ρ, saddle percentile | 0.9122 | 0.9316 | PASS both |
| gate, core-order agreement | 0.8582 | 0.8316 | PASS both, nearer the 0.80 floor |
| gate n | 282 | 285 | the 06/18 UT frames cannot pair |
| pairs in all three channels | 182 | 401 | |
| 195 − 304, median Δ | +0.19 | +0.32 | p 0.084 → 0.021 |
| 284 − 304, median Δ | −0.20 | −0.20 | p 0.040 → 0.0011 |
| coronal beats 304 by > 5 pts | 12.6% | 11.7% | |

**No verdict moved and no sign flipped.** The gate passes on both samples;
every channel effect keeps its size and its direction while its p-value
falls, which is the signature of a real but negligible effect measured more
precisely — not of a result that was waiting for more data. The one number
worth watching is the core-order agreement, which fell from 0.8582 to 0.8316
against a floor of 0.80: the gate still passes, but a future re-run on a
different sample could land below it, and that would be a finding about the
two composites, not a licence to lower the floor.

**Only rank statistics cross, and no physical depth is quoted for 195 or 284
under any framing.** An 8-bit product byte-scaled per frame preserves the
order of intensities and nothing about their spacing.

### 7.4 The 6-hourly mirror found observer gaps the FITS never sampled

Decoding all 15 536 frames and measuring palette index 0 — **no coverage, not
darkness** — gives a median of 0.00016 / 0.00048 / 0.00027 of the panel at
195 / 284 / 304. But **377 frames (2.43%) exceed 10%**, up to **66.6%**, over
**165 distinct days** spread across the whole series. W1 and W2 found
**three** such frames in 2446 science FITS (D14, D15); only **4** of these 377
rows, on 2 of those 3 days, correspond to one of them.

The end of 2012 and mid-November 2013 each hold **multi-day runs** above 20%
in all three channels at every 6-hourly epoch — 2013-11-13 to 2013-11-17 is
15 consecutive frames near 0.309, and 2012-12-20 to 2012-12-22 is 12 near
0.209. A long single-observer stretch is a normal condition of this instrument
set, and it is invisible at a 12-hourly cadence sampled from a different
compositor.

**The two composites do not lose the same thing.** At 2011-10-27 00 UT, where
the FITS lost a 103° wedge (D15, ≈ 29% of longitude), the NRL PNG shows
**7.5%** at 195 and 304 and **0.013%** at 284 — the same epoch, three
different answers. At 2013-03-11 12 UT, where the FITS reads `nan_frac`
0.385, the PNGs read 0.48 / 0.17 / 0.16 at 195 / 304 / 284. So these numbers
are a property of the **NRL 6-hourly composite**, not evidence about any FITS
frame, and the FITS cube's own coverage still comes from `_mask_low`.

Anything reading these PNGs must apply D15's rule rather than a brightness
test: index 0 is a sentinel. `verify_pngs.py` checks the **median** and
reports the tail as a finding, because the first version of that check
asserted a maximum and failed on a real 32% frame — a guard that would have
been "fixed" by loosening it, with the finding lost.

---

## 8. What this says, and what it does not

**It says**: of the four signals, **the spatial saddle at 304 Å is the only
one that carries separation information**, and it carries it in rank units
(AUC 0.98 against the matched different-envelope control, agreeing between
the pooled and same-frame comparisons) and not in field units (0.58 for the
same quantity in quiet-Sun units). Time dependence does not
separate these pairs at 12 hours (0.21 σ against its own shuffle null), does
not at 6 hours (0.17 → 0.17 σ, paired, p = 0.09), and its apparent 6-hour
tail is a mis-calibrated null (D33) rather than asynchrony. Differential
motion does not clear its own scatter in three runs out of four at the spans
available. And the hotter channels, which were the most plausible of the
four *a priori*, buy **+0.32 percentile points at 195 Å and −0.20 at
284 Å**, measured on the complete mirror — nothing at the median, and more
than 5 points for 11.7% of pairs.

The negative results are worth as much as the positive one here, because
each was a plausible route and each is now priced: a splitting rule does not
need the time axis, does not need a kinematic model, and does not need a
second channel. It needs the saddle, measured in ranks.

**It does not say** that a saddle-based rule should be adopted, what depth it
should use, or which cell it should run in. It cannot: every number above is
measured against KMAS, KMAS is near-side only, and the near side rotates at
hazard H1's period. A rule chosen by minimising blending would be a rule
chosen by an observer-locked statistic.

**Nor does it say the blending is wrong.** 304 Å plage is genuinely more
extended than the sunspot groups inside it, and W4's 4.21 : 1 EUV-to-sunspot
excess sits inside the published 2–5×. Splitting to match KMAS would make the
EUV catalogue imitate a sunspot catalogue: a scientific choice, not a
correction.

**What it would cost.** Every candidate rule changes the detection rule, so
the W3b gate would no longer transfer verbatim (PI decision D1,
`verify_w4.py` check 7) and would have to be re-run — which is what W4
stage 5's machinery now makes cheap — and KMAS recall would have to be
re-measured for the new detector, because recall belongs to a detector and
never to the data.

## 9. Open, and recorded as open

- Would Arm C work on the **long** runs rather than the median ones? A
  5-day span cannot resolve 0.1 deg/day; a 12-day one can. The runs are in
  `pairs_kinematic.parquet` with their spans.
- What is the **11.7%** of pairs for which a coronal channel beats 304 by
  more than 5 percentile points? Two separate loop systems under one
  chromospheric envelope would look exactly like that, and so would noise.
- **Answered (sections 5.1 and 5.2): no, twice.** Doubling the cadence moves
  the shuffle z by +0.07 sigma at p = 0.09 on 881 paired runs, and the
  6-hour negative tail does not survive a null that keeps the
  autocorrelation (growth 1.49 -> 1.07; D33). What remains open is the
  **right** tail: an excess of +5.70 points of pairs moving TOGETHER,
  concentrated in the closest pairs (11.91 deg against 18.32). That is a
  measurement of blending, not of splitting, and whether it is worth a
  statistic of its own is a question for W7.
- Is the rank/field-unit split in Arm A a property of the conditioned field's
  compressed upper tail, or of the saddle? A quantile-transformed field would
  separate the two.
- The far-side-deployable sub-blob position is **not measured here** and
  needs sub-blob identity across epochs.

## 10. How to reproduce

```bash
conda activate stereo-bfly
python pipelines/probe_splitting_signals.py            # Arms A, B, C + controls
python pipelines/harvest_pngs.py --phase 1 --detach    # the PNG mirror, part 1
python pipelines/harvest_pngs.py --status
python pipelines/probe_splitting_channels.py           # the gate, then Arm D
python pipelines/harvest_pngs.py --phase 2 --detach    # the rest of the mirror
python pipelines/verify_pngs.py                        # must report 0 bad
                                                       # also writes
                                                       # png_coverage.parquet
python pipelines/probe_splitting_cadence.py            # Arm B at 6 h, gated
python pipelines/probe_splitting_nulls.py              # the tail, vs 3 nulls
python pipelines/make_splitting_figures.py             # s01-s09, light and dark
```

As published: `verify_pngs.py` **15 checks, 0 failed** over the complete
15 536-file mirror; **401 tests pass**; and `verify_w4.py` 50/0,
`verify_w5.py` 37/0 and `verify_w6.py` 41/0 still pass, with
`config/project.yaml` untouched — the probe registers nothing, so no section
hash moved and no upstream product went stale.

Figures: [`s01`](../results/figures/w6b/s01_depth_vs_control_light.png)
depth against its matched control with the separation overlap beneath ·
[`s02`](../results/figures/w6b/s02_arm_a_auc_light.png) every Arm A
statistic as an AUC against each control ·
[`s03`](../results/figures/w6b/s03_arm_c_kinematic_light.png) Arm C against
its own scatter · [`s04`](../results/figures/w6b/s04_arm_b_shuffle_light.png)
Arm B against the shuffle null ·
[`s05`](../results/figures/w6b/s05_arm_b_growth_light.png) growth
asynchrony, transients and the μ check ·
[`s06`](../results/figures/w6b/s06_png_fits_gate_light.png) the
PNG-against-FITS gate ·
[`s07`](../results/figures/w6b/s07_temperature_sequence_light.png) the
temperature sequence ·
[`s08`](../results/figures/w6b/s08_cadence_light.png) Arm B at 12 hours
against Arm B at 6 ·
[`s09`](../results/figures/w6b/s09_autocorrelation_nulls_light.png) the
nulls, calibrated and applied.
