# Results: W3 — photometric conditioning (the gate)

- Plan: `~/.claude/plans/plan-step-w3-and-dazzling-puddle.md` (approved 2026-12-14)
- Spec: [`OUTLINE.md`](../../OUTLINE.md) §4 (the W3 line), §3 (hazard H1), §6 (the kill criterion)
- Branch: `w0-scaffolding`
- Previous report: [`w2-geometry.md`](w2-geometry.md)
- Decisions taken in session by the PI, 2026-12-14: compute the gate in **both**
  brightness and object space, with **object space deciding** (D1); **mask the
  wedge, keep the frame** on the three one-observer frames (D2); **no hard μ
  floor — cap the fit, not the data** (D3, re-decided after probe P5 below);
  **measure the inter-instrument transform, report it, do not apply it** (D4).
  Carried over from W1 and W2: everything must run disconnected.

> **Every number below is printed by `pipelines/w3_report_numbers.py` or
> `pipelines/verify_w3.py`**, both committed, both runnable against the
> products. Figures are referred to by code (`f01`–`f07`), which is also their
> filename under [`figures/w3/`](figures/w3/); each is rendered light and dark,
> and the light variant is embedded.
>
> **W3 is the project's one gate, and the gate does not pass.** §8 is the
> section to read first: the pre-registered criterion fails in every field, at
> every rung of the ladder, at both area floors, and the conditioning W3 was
> built to apply makes the object-space systematic *worse* rather than better.
> §8 also measures why, which is the scientifically interesting part and was
> not anticipated anywhere in the plan: **the 304 Å centre-to-limb curve
> depends on brightness and reverses sign**, so a single quiet-Sun ε is the
> wrong correction for an active region.
>
> Three further things deserve the PI's attention: the measured quiet-Sun
> centre-to-limb curve is **roughly twice the only published number** and is a
> deliverable in its own right (§3); a planned design decision was **overturned
> by its own probe before any code was written** (§6); and the fitted model had
> to be **constrained to be monotone**, because an unconstrained one invented a
> physical absurdity out of an extrapolation (§3).

## Summary

| Question | Answer |
|---|---|
| Is there a measurable 304 Å centre-to-limb curve in this product? | **Yes, and it is large.** The quiet-Sun tracer runs **0.574 at μ = 0.988 to 1.037 at μ = 0.138** in the equatorial band — a limb **brightening** of **1.807×**, monotone in every step of the stack (§2, `f01`) |
| How does it compare with the one published number? | **It is about twice it.** Fitted in the AFT form `I = I_c[1 + a(1 − μ)]`, **a = 0.683** at the equator rising to **0.962** at \|lat\| 57.5, against the published **a = 0.36**. The AFT form also fits this product poorly (rms 0.02895 against 0.00690 for a cubic), so the comparison is a comparison, not a replacement (§3) |
| Does ε need latitude? | **Yes.** ε(0.4) runs **1.392** at the equator to **1.188** at \|lat\| 57.5. A μ-only model would over-correct the poleward bands by ~17% (§3) |
| Can a single frame measure the curve? | **No, and this is quantitative.** Per frame the limb/centre ratio scatters **0.87–2.03** — some frames read limb *darkening* — and **no** frame is monotone. The stack is monotone in **100%** of steps (§2, `f02`) |
| Does the curve's **shape** drift across 3.6 years? | **No, at this bound.** ε(μ = 0.4) over 48 Carrington rotations trends at **1.3σ** — consistent with none. The *level* drifts (defect D4); the *shape* does not (§5) |
| What is the inter-instrument offset (defect D5)? | **3.64% peak-to-peak** at disk centre: Earth **+0.47%**, STEREO-A **+1.09%**, STEREO-B **−2.55%**. Measured and reported; **not applied**, per decision D4 (§5) |
| Is hazard **H1** real on the FITS? | **Yes, and scoping was right.** The observer-locked term is m = 3 dominated at **25.24**, against scoping's **24.4** on byte-scaled PNGs over a 44× shorter baseline. Over 3.6 years the configuration moves ~80°, so the decomposition is *identified*, not assumed (§7, `f03`) |
| Does conditioning remove it in **brightness**? | **Largely, yes.** m = 3 falls **25.24 → 13.31**; observer-locked / Carrington-fixed amplitude falls **1.619 → 1.072** (§7) |
| **THE GATE: does it survive into detections?** | **No. 0 of 18 cells pass.** The closest is the **raw** field at 2.2× / 15 deg², at **1.14 σ** against a pre-registered **1.0 σ**. Conditioning makes it **worse at every rung**, raising the m = 3 share from **0.035–0.079** to **0.074–0.196** (§8, `f06`) |
| **Why does conditioning make it worse?** | **The centre-to-limb curve depends on brightness, and reverses sign.** Limb/centre ratio falls from **1.496** at p10 (quiet Sun) to **0.881** at p99 (AR cores) at \|lat\| < 15, and **1.291 → 0.603** at \|lat\| < 50. ε is fitted on the quiet Sun and applied to everything, so it over-corrects active regions (§8, `f08`) |
| **Does Headline B survive?** | **Not as pre-registered.** The gate fails in every field at every rung. What failed is the *correction*, not the dataset: a brightness-dependent ε is the obvious next model, is not pre-registered, and has not been tried. **The re-scope-or-extend call is the PI's** (OUTLINE §6) (§8) |
| What did a μ floor turn out to cost? | **It would have reintroduced H1's morphology as a hard aperture.** Pooled in the Carrington frame the cut is flat (m=3 amplitude/mean **0.002**) — but in the **observer** frame it is three-lobed at **0.704**, and it rotates at the Carrington rate. It would also have cut **5.5% of 2011 and 7.3% of 2014** while cutting **nothing** in 2012 (§6, `f07`) |
| Did anything run attached? | **No.** All four stages are detachable and resume per frame from fsync'd state (§10) |

---

## 1. What was built

```
stereo_butterflai/photometry/
  clv.py          the quiet-Sun tracer and the (mu, lat, winner, rotation) stack
  efficiency.py   the epsilon model: NNLS fit, evaluate, serialise, extrapolation flag
  decompose.py    Carrington-fixed vs observer-locked separation; m-mode spectra
  condition.py    epsilon applied -> the conditioned contrast variable
  gate.py         the object-space gate statistic
stereo_butterflai/detect/baseline.py    promoted from the smoke test
pipelines/
  measure_clv.py  fit_efficiency.py  condition_cube.py  test_h1.py
  run_w3.sh  verify_w3.py  make_w3_figures.py  w3_report_numbers.py
  measure_clv_by_brightness.py   the diagnostic that decided the gate (section 8)
```

Products, all under `data/` on `/d0`:

| product | what it is |
|---|---|
| `photometry/clv_stack.parquet` | 1265 (μ, \|lat\|, observer) cells from 2443 frames; 1117 in the fit domain |
| `photometry/efficiency.parquet` | ε(μ, lat): the model of record, 12 latitude bands |
| `photometry/efficiency_per_observer.parquet` | the D5 transform — measured, not applied |
| `photometry/efficiency_rotations.parquet` | the per-rotation fit, for the drift bound |
| `photometry/clv_by_percentile.parquet` | the centre-to-limb law at p10…p99 — the measurement in §8 |
| `photometry/h1_brightness.parquet`, `h1_gate.parquet` | the gate, in brightness and object space |
| `cubes/euv304_cond_0p4.zarr` | the conditioned cube: `contrast`, `eps_extrapolated`, `coverage`; 3.4 GB |

## 2. The centre-to-limb curve is real, and one frame cannot measure it

Stage 1 bins, for every clean science frame, the **p10 of `I / quiet_sun(frame)`**
into (μ, \|lat\|, winner, Carrington rotation) cells. The percentile is the
point: the median is contaminated by active regions at exactly the μ values
that matter, because a μ bin at a given instant is a geometric locus that
samples particular longitudes, and real activity sits at particular longitudes.

![f02](figures/w3/f02_per_frame_vs_stack_light.png)

Over μ ∈ [0.25, 1] in the equatorial band:

| | limb/centre ratio | steps in the right direction |
|---|---|---|
| one frame, median (p50) | 1.28 (p16–p84 1.08–1.52, **full range 0.69–2.06**) | 54% |
| one frame, tracer (p10) | 1.31 (p16–p84 1.13–1.56, **full range 0.87–2.03**) | 58% |
| the stack, p50 | 1.40 | 93% |
| **the stack, p10** | **1.58** | **100%** |

Some single frames report limb *darkening*. None is monotone. The stack, where
the longitudes a μ bin samples have rotated through everything, is monotone in
every step — which is why ε is fitted on a long baseline and a low percentile,
and never per frame.

Over the full fitted range (μ 0.138–0.988) the equatorial tracer runs
**0.574 → 1.037**, a ratio of **1.807**.

## 3. ε(μ, lat), and the one published number

![f01](figures/w3/f01_clv_curve_light.png)

| \|lat\| | ε(1.00) | ε(0.40) | ε(0.20) | a, AFT form | slope at disk centre |
|---|---|---|---|---|---|
| 2.5 | 1.0000 | 1.392 | 1.628 | +0.683 | +0.317 |
| 12.5 | 1.0000 | 1.427 | 1.687 | +0.780 | +0.271 |
| 27.5 | 1.0000 | 1.344 | 1.578 | +0.754 | +0.128 |
| 42.5 | 1.0000 | 1.242 | 1.443 | +0.765 | +0.000 |
| 57.5 | 1.0000 | 1.188 | 1.368 | +0.962 | +0.000 |

The published comparison point is the AFT pipeline's `I(μ) = I_c[1 + a(1 − μ)]`
with **a = 0.36**, the only fitted 304 Å centre-to-limb coefficient in the
literature usable for completeness correction. Measured here **in that same
form**, a = **0.683** at the equator and **0.962** at \|lat\| 57.5 — roughly
**2–2.7× the published value**.

Three caveats travel with that number, and must travel with it anywhere else:

1. It is **this product's** curve — STEREO/SDO 304 Å composited into synchronic
   Carrington maps by the JHU/APL compositor — not a statement about AIA 304 Å,
   and not a correction to AFT. The compositor's own processing is inside it.
2. The AFT **form** fits this product poorly: fractional residual rms **0.02895**
   against **0.00690** for the cubic actually used. A single linear coefficient
   is not a good description of this curve, so "2× the published a" compares
   two numbers, one of which is a poor fit to the data it summarises.
3. It is a **quiet-Sun tracer** (p10), not a quiet-Sun *intensity*, and the
   normalisation ε ≡ 1 at μ = 1 is a convention chosen so the pre-registered
   threshold policy carries over, not a physical claim about disk centre.

**Latitude is required.** ε(0.4) falls from 1.392 to 1.188 between the equator
and \|lat\| 57.5; a μ-only model would over-correct the poleward band by ~17%.

### The fit had to be constrained

The first cubic fit, unconstrained, came back **non-monotone in 8 of 12
latitude bands and dipped to ε = 0.874** — a *darkening* near disk centre,
invented out of an extrapolation: at \|lat\| 57.5 the largest μ the band ever
sees is ~0.663, so normalising at μ = 1 extrapolates over 0.34 in μ. Fitting
`ε = c(1 + Σ aₖ(1 − μ)ᵏ)` by **non-negative least squares** makes every basis
function non-negative, so ε is monotone in μ and bounded below by 1 by
construction. After the change: **0 of 12** bands non-monotone, and
ε(μ = 1) = 1 **exactly** on every band.

The fit is **never extrapolated downward**. Each band is fitted only where the
stack is well sampled — the edge runs μ = 0.163 (equator) to 0.062 (\|lat\|
57.5), set by the pre-registered minimum pixel and frame counts, not by eye —
and held **flat** below it. Those pixels carry a per-pixel `eps_extrapolated`
flag in the conditioned cube: **3.99%** of observed pixels in the sampled
frames, so W9 can weight or exclude them without W3 having destroyed them.

## 4. The conditioned cube

```
C(lat, lon, t) = I(lat, lon, t) / ( quiet_sun(t) · ε(μ(lat,lon,t), lat) )
```

2446 frames, 3.4 GB, written in 132 s with 0 failures. `C` is NaN wherever the
frame is no-data under hard rule 10 — NaN **or** below the low-signal floor —
never 0: "unobserved" and "seen edge-on" remain different statements. The raw
cube is untouched.

![f04](figures/w3/f04_conditioned_frame_light.png)

That conditioning works is checked against something W3 did not fit: the
quiet-Sun limb-to-centre brightness ratio moves from **1.186 to 0.928**, i.e.
\|deviation from flat\| falls from 0.186 to **0.072**, a 61% reduction.

### One convention worth stating plainly

The threshold **policy** carries over to `C` — a rung is a multiple of a
per-frame quiet-Sun statistic, exactly as hard rule 2 requires — but the
**level is not 1.0**. The band median of `C` is **≈0.78**, because ε is
normalised at disk centre and the latitude band is mostly not at disk centre.
Every threshold in W3 is therefore computed from the field's own per-frame band
median, raw and conditioned alike. An early version of stage 4 used a literal
`1.0` for the conditioned field, which silently turned the "1.6×" rung into
≈2.0× and compared two fields at two different thresholds.

## 5. Two measurements W3 got for free

**The inter-instrument transform (defect D5).** The compositor never normalises
EUVI-A against EUVI-B. Fitting ε per observer measures what that costs, at disk
centre:

| observer | offset vs the shared curve |
|---|---|
| Earth (SDO) | **+0.47%** |
| STEREO-A | **+1.09%** |
| STEREO-B | **−2.55%** |
| **spread** | **3.64%** |

This is **measured and reported, never applied** (decision D4): a per-observer
multiplicative offset is itself an observer-locked m = 3 term — hazard H1's
exact morphology — so applying it risks manufacturing or erasing the very thing
the gate tests.

**Does the shape drift?** Defect D4 / hazard H2 establishes that the quiet-Sun
*level* drifts across the series. Whether the *shape* of the centre-to-limb
curve drifts was unmeasured anywhere. Fitting per Carrington rotation and
regressing the shape-invariant ε(μ = 0.4) against time over **48 rotations**
gives a trend of **1.3σ** — consistent with none, over a range of 1.289–1.453.
ε is therefore treated as time-independent **as a measured bound**, with the
time dependence that matters entering through μ(t), which is geometry and
already exact.

## 6. The μ floor: a design decision overturned by its own probe

The plan's first draft applied a hard μ ≥ 0.3 floor, on the reasonable ground
that ε is least trustworthy where the Sun is seen most edge-on. A probe run
before any code was written killed it.

![f07](figures/w3/f07_floored_mask_light.png)

Pooled over the science window, the region such a floor would mask is
**uniform in Carrington longitude** — m = 3 amplitude/mean **0.002**. Measured
in the **observer** frame, the same cut is **three-lobed at 0.704**, and it
marches through Carrington longitude at the Carrington rate: H1's morphology
converted from a smooth multiplicative field into a hard aperture, at exactly
the period Headline B tests. A pooled check in the Carrington frame would have
waved it through.

It is also strongly non-uniform in time — it would cut

| 2011 | 2012 | 2013 | 2014 |
|---|---|---|---|
| 5.5% | 0.0% | 0.3% | 7.3% |

of the equatorial band, because the three observers are nearest to equilateral
in mid-2012 (`f05`) and the far side is seen near the limb at both ends of the
window.

![f05](figures/w3/f05_viewing_geometry_light.png)

The worst-viewed longitude's μ runs from **~0.01 in 2011Q1** to **0.447 in
2012Q3** and back to **~0.13 by 2014Q3**, as the A−B gap through the far side
opens from 182° to 326°. This variation is **secular, not at the Carrington
rate**, so it is not itself a Headline B systematic — but it modulates the
amplitude of the one that is, and it is first-order for any rate or time-series
statistic W5 and W9 compute.

**Decision D3 therefore caps the fit, not the data**: ε is fitted only where
the stack supports it, held flat below, and those pixels flagged. Every pixel
is conditioned; nothing is destroyed. The floored run is reported as a
robustness variant, with the numbers above as the stated reason it is not
primary.

## 7. Hazard H1, re-derived on the FITS

Scoping measured H1 on byte-scaled PNGs, over a 50-day block, with sub-observer
longitudes from a linear drift model good to ~5°, and said it had to be
re-derived before it was relied on. W3 re-derives it on the FITS, over 3.6
years, against W2's true emission angles, decomposing each frame's longitude
profile into a Carrington-fixed term `f(φ)` and an observer-locked term
`g(φ − L0)`.

| m | 1 | 2 | **3** | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| scoping (PNG, 50 d) | 4.4 | 9.1 | **24.4** | 1.2 | 0.8 | 6.1 | — | — |
| **raw (FITS, 3.6 yr)** | 6.02 | 8.21 | **25.24** | 5.68 | 1.97 | 3.89 | 2.69 | 1.09 |
| conditioned | 7.62 | 10.71 | **13.31** | 2.56 | 2.57 | 3.04 | 0.61 | 0.86 |

![f03](figures/w3/f03_h1_mode_spectrum_light.png)

**H1 is confirmed, and the scoping number holds up.** m = 3 dominates the raw
observer-locked term at **25.24**, against scoping's **24.4** — on a different
product (FITS, not 8-bit PNGs), over a 44× longer baseline, with exact
emission angles instead of a drift model. Two independent measurements of the
same systematic agreeing to 3% is a result in itself, and it means the scoping
note's central warning was right.

Over the science window the A−B configuration moves ~80° (§6), so the
observer-locked pattern slides bodily through the Carrington frame and the
decomposition is **identified** rather than assumed — which the 50-day block
could not do, and which is the methodological reason to trust this number.

**In brightness space, conditioning works.** m = 3 falls from 25.24 to 13.31,
and the observer-locked amplitude relative to the Carrington-fixed one falls
from **1.619 to 1.072**. Note this ratio is far above scoping's 44%: the
byte-scaled PNGs compressed the dynamic range, and a 50-day block leaves `f`
and `g` partly degenerate. The two numbers are not the same measurement and
should not be quoted as if they were.

## 8. THE GATE — and it does not pass

Brightness is not the science; detections are. The pre-registered criterion,
committed to config before `test_h1.py` was first run:

> The observer-locked longitude modulation induced in stacked object counts
> over the 48 rotations must be **≤ 1.0 σ** of that stack's Poisson floor.

![f06](figures/w3/f06_gate_light.png)

| variant | 1.6× / 4 | 1.6× / 15 | 1.9× / 4 | 1.9× / 15 | 2.2× / 4 | 2.2× / 15 |
|---|---|---|---|---|---|---|
| raw | 4.68 | 2.08 | 2.77 | 1.38 | 1.38 | **1.14** |
| conditioned | 11.95 | 4.01 | 7.74 | 2.63 | 5.44 | 1.96 |
| conditioned, μ ≥ 0.3 | 12.67 | 4.51 | 8.35 | 3.20 | 6.07 | 2.60 |

**0 of 18 cells pass.** The closest is the **raw** field at the strictest
operating point — 2.2× and 15 deg² — at **1.14 σ**, still above the gate. And
conditioning does not help: it makes the object-space systematic **worse at
every rung and both area floors**, raising the m = 3 share of the longitude
modulation from **0.035–0.079** (raw) to **0.074–0.196** (conditioned).

### Why conditioning makes it worse — the measurement that explains the gate

![f08](figures/w3/f08_brightness_clv_light.png)

ε is fitted on the **p10 quiet-Sun tracer** and stage 3 divides **every** pixel
by it. That is only correct if one centre-to-limb law describes all brightness
levels. It does not:

| percentile | p10 | p25 | p50 | p75 | p90 | p99 |
|---|---|---|---|---|---|---|
| limb/centre ratio, \|lat\| < 15 | **1.496** | 1.434 | 1.348 | 1.241 | 1.186 | **0.881** |
| limb/centre ratio, \|lat\| < 50 | **1.291** | 1.223 | 1.129 | 1.001 | 0.875 | **0.603** |

The quiet Sun brightens toward the limb. **The brightest pixels — the
active-region cores that drive detection — do not**, and at \|lat\| < 50 the
sign reverses outright: they are *dimmer* near the limb. The ordering
p10 > p25 > p50 > p75 > p90 > p99 holds in **both halves of the window and in
both latitude bands**; the sign reversal at p99 is unambiguous away from the
equator (0.603) and marginal at the equator in the window's second half
(1.024), so the robust claim is the **ordering**, with the reversal established
for \|lat\| > 15.

So dividing an active region by a quiet-Sun ε of 1.5–1.6 near the limb does not
remove an excess — it deepens a deficit. The object-count profile measured from
the sub-Earth point shows exactly that: peak-to-trough **0.38 raw → 0.71
conditioned**, with the conditioned minimum at the anti-sub-Earth longitude.
Conditioning adds an observer-locked systematic instead of removing one.

This also explains the apparent contradiction with §7. The brightness statistic
is a **median over latitude**, dominated by quiet Sun — which ε does describe,
and which it duly flattens. Detection is driven by the **upper tail**, which ε
does not describe. A conditioning that improves the former while worsening the
latter is precisely why PI decision D1 put the gate in object space.

### The verdict

**The pre-registered gate is not passed, in any field, at any rung, at either
area floor.** Under the plan's §5c decision table that is the third outcome:
**Headline B does not survive as pre-registered.**

Three things must be said alongside it, and none of them is a hedge:

1. **The systematic is real and confirmed**, independently of any correction:
   H1 reproduces scoping's m = 3 to 3% on a different product over a 44× longer
   baseline. This is not a null result about H1.
2. **What failed is the correction, not merely the data.** W3 did not find "the
   systematic is irremovable"; it found that the *pre-registered* removal — one
   quiet-Sun ε applied to all pixels — is **misspecified**, and measured why.
   A brightness-dependent ε(μ, lat, I) is the obvious next model. It was not
   pre-registered, it has not been tried, and W3 does not claim it would work.
3. **The detector is provisional** (plan §5c): `detect/baseline.py` sizes the
   systematic, it does not build a catalogue. The gate is reported across the
   whole ladder and both area floors precisely so that a different W4 detector
   changes the numbers but not the shape of the conclusion — and every cell
   fails, not a marginal one.

**This is a decision for the PI, not for W3**, and OUTLINE §6 reserves it:
re-scope to Headline A alone, or pre-register a brightness-dependent ε and
re-run the gate before any further effort. W3's job was to produce the number
that forces the choice, and the number is above.

The third outcome was always publishable, and is: the first quantification of
an observer-locked systematic in full-Sun synchronic EUV mapping, a measured
brightness-dependent 304 Å centre-to-limb curve that reverses sign, and a
direct rebuttal of the closest prior work (Zhao, Chen & Norton 2026), which
runs this analysis with no null and no significance test at all.

## 9. The three one-observer frames (decision D2)

W1 found them, W2 named their missing observer, and both reports left what to
do with them open. W3 closes it: **mask the wedge, keep the frame.**

| frame | date | missing | compositor's limb cutoff (W2 §5) |
|---|---|---|---|
| 853 | 2011-10-27 | Earth (SDO) | 58.0° |
| 1141 | 2012-03-25 | STEREO-B | 63.5° |
| 1820 | 2013-03-11 | Earth (SDO) | 69.5° |

Each frame's predicted-unobserved region is masked to NaN using **that frame's
own** measured cutoff — W2 proved there is no single one — and its μ and
`winner` are **recomputed from the two observers that were actually there**.
This matters: W2's geometry cube computes μ from all three observers on every
frame, so on these three frames the stored μ is the angle to an observer that
was not looking. Conditioning them against that μ would have divided real data
by an efficiency derived from a nonexistent view. The re-derivation reproduces
W2 §5 exactly (Jaccard 0.667 / 0.948 / 0.968).

The frames are kept in the cube and in every statistic, flagged, and excluded
from the ε fit only. Nothing is silently dropped.

## 10. Unattended operation

Hard rule 9, and the longest-running workstream so far: W3 touches 2446 frames
three times. The guarantee is **restartability**, not merely detachment — a
hard kill costs the item in flight and nothing else.

| stage | resume unit | durable state | wall time |
|---|---|---|---|
| 1 `measure_clv` | one frame | a per-frame Parquet shard + an fsync'd ledger row carrying its sha256 | 428 s, 0 failed |
| 2 `fit_efficiency` | the whole stage | atomic write (temp + fsync + `os.replace`) | seconds, idempotent |
| 3 `condition_cube` | one frame | the frame's own Zarr chunk + an fsync'd ledger row | 132 s, 0 failed |
| 4 `test_h1` | one frame, then one (rung, area, variant) cell | per-frame `.npz` + `.parquet` shards + ledger rows | see §7 |

Both properties were exercised rather than asserted. Detachment was proved on
stage 1 — **PPID 1, PGID == SID == PID, nice 10**, with `--status` answered
from a brand-new shell. Restartability was exercised by killing stage 1
mid-run and restarting it; it resumed from the shards and the ledger without
redoing finished frames. Stage 4 was additionally killed and restarted from
scratch once on purpose, after a defect was found in a validation run (§11),
which is the case the design exists for.

Every ledger keys on `section_hash(raw, PHOTOMETRY_SECTIONS)`, per hard rule 12,
and the work hash comes from a single function in `pipelines/_w3_common.py`
that no pipeline may override — the structural fix for W2 §8, where writer and
reader disagreed and silently produced a zero-row manifest.

## 11. What W3 found the hard way

Four defects were introduced and caught inside this workstream. Each is now a
`docs/known_dirt.md` entry with a test behind it.

1. **The D15 low-signal floor was applied to a dimensionless contrast.** The
   floor is 10 **DN/s**; `C` is of order 1. Applying it to the conditioned
   longitude profile deleted **96%** of it — 33–158 finite columns of 900 —
   and inflated the conditioned frame-to-frame rms to 0.32 against 0.043 raw,
   which would have read as "conditioning made H1 worse". `longitude_profile`
   now takes an explicit `apply_floor` flag and the test pins the symptom.
2. **A threshold compared two fields at two different levels** (§4).
3. **The AFT coefficient was read off the wrong model.** For any model above
   first order, the first coefficient is the slope at **disk centre**, not the
   published AFT `a`. Read that way this product gives **0.317** at the equator
   — which looks like agreement with the published 0.36 — against a true
   AFT-form **0.683**, and **0.000** polewards of \|lat\| 40 for bands whose
   limb brightening is real and large. It reached a product manifest before it
   was caught. `efficiency.aft_a()` now **raises** unless the model was fitted
   in the AFT form, and `slope_at_disk_centre()` carries the other meaning
   under its own name.
4. **An assumption reached verification as an assertion.** `verify_w3.py`
   carried a check that conditioning does not make the systematic worse. It
   does, and the check failed on a correct measurement rather than on a defect.
   It now **reports** the direction as a finding and **asserts the mechanism**
   instead — the monotone brightness ordering, in both latitude bands and both
   halves of the window, against data the ε fit never saw. A verification that
   encodes what you expect will eventually fail for being right.
5. **A per-rotation drift metric used a polynomial coefficient**, giving a
   spurious **3.5σ** trend over a range of 0.075–1.000. Switched to the
   shape-invariant ε(μ = 0.4), the same data give **1.3σ** (§5).

Defects 1, 3 and 5 share one shape: a number that is **wrong but plausible**.
None would have crashed anything, and two of them would have made the project
look *more* consistent with the literature than it is.

## 12. What W3 did not settle

- **The detector is provisional.** `detect/baseline.py` is the promoted smoke
  test, used to size a systematic, not to build a catalogue. W4 may replace it;
  §8 is then re-measured, which is why the gate is reported across the whole
  ladder and both area floors rather than at one operating point.
- **ε is not fitted per observer in the conditioning** (decision D4). The
  3.64% spread is a measurement W9 can use, not a correction W3 applied.
- **A brightness-dependent ε was not tried.** §8 identifies it as the obvious
  next model and measures the law it would have to follow, but it is not
  pre-registered and W3 makes no claim that it would rescue Headline B.
- **Nothing here touches the 195/284 channels**, the KMAS cross-link (W6), or
  the null itself (W9).
- **The missing 2014-08-19 → 2014-10-04 FITS** (defect D13) remain the PI's
  call, unchanged by W3.
- ~~**One re-ingest is outstanding.**~~ **Done, after this report was first
  written.** Narrowing `INGEST_SECTIONS` to the single `preregistered` leaf
  ingest actually reads changed the ingest section hash once, from
  `2d8190c9…` to `20866adf…`; the cube's contents were unaffected, only its
  ledger key was stale. The re-ingest has since been run and **all 2928 frames
  now carry `20866adf…`**. The fix makes ingest permanently immune to
  `preregistered` additions in W4 and later — the same price W2 paid for the
  same class of fix.
