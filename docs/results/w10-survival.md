# W10 — Headline A: does an active region survive an Earth-blind passage?

**Status: measured, with one pre-registered gate failed and acted on —
and, on 2026-12-17, that gate found to be substantially a counting
statistic (D37). The decision stands; §1 restates the reason for it.**
The plan and pre-registration is [docs/plans/w10.md](../plans/w10.md),
committed in `61be90f` before any W10 code existed. Adding it moved **zero**
published section hashes; the config hash moved `e2e5790a → 7fbb3730`, and
that movement is the pre-registration record.

`verify_w10.py` **32 checks**. `verify_w4.py` 50/0, `verify_w5.py` 37/0,
`verify_w6.py` 48/0 still pass — W10 staled nothing.

---

## 0. What was broken, and what fixed it

`preregistered.tracker.survival_definition` is vacuous (defect **D26**).
`survived_transit` is `n_far_side_transits > 0`, and a transit is *defined*
as a far-side run with near-side nodes on both sides inside one track, so it
reads **1.0000** under both policies and no data could move it.

**The numerator was never the problem.** The denominator counted only the
passages where the answer was already yes.

W10 builds the other denominator, and it can because **the far side is fully
observed**. STEREO-A + STEREO-B + SDO image the whole Sun every 12 h with no
longitude gap, so "far side" is a label on a longitude *relative to Earth*,
not a place this detector cannot see. A crossing is therefore a fact about
**a longitude and a clock** — Earth-visible at `pos`, Earth-invisible at
`pos + 1`, because the Sun turned — and no edge is consulted. A region whose
identity is lost *at* the terminator still enters the denominator.

**No KMAS quantity enters W10 at any point.** The far side is where
Headline A lives and the sunspot record cannot reach it, so hard rule 8 and
PI decision D4 do not bite. `SURVIVAL_SECTIONS` keys on `TRACK_SECTIONS`,
not `CROSSLINK_SECTIONS`, and `verify_w10.py` parses the sources to prove it.

## 1. THE GATE FAILED ON THE BASELINE SET. Read this before any rate.

The detector composites three observers through a winner rule and has no
idea where Earth is, so the rate at which tracks end must not depend on
where the region sits relative to the sub-Earth point.

| set | policy | `end_rate_ratio` | σ | `m3_share` | σ | |
|---|---|---:|---:|---:|---:|---|
| baseline | strict | 1.0185 | 1.58 | **0.0619** | **9.08** | FAIL |
| baseline | dominant_parent | 1.0141 | 0.78 | **0.0872** | **8.21** | FAIL |
| adaptive | strict | 1.0233 | 0.69 | 0.0645 | 2.30 | PASS |
| adaptive | dominant_parent | 1.0106 | 0.21 | 0.0537 | 0.80 | PASS |

**The two statistics disagree, and the disagreement is the finding.**
`end_rate_ratio` — the statistic Headline A's passage definition actually
depends on — passes everywhere at under 1.7σ: *the terminator itself is
clean*. What fails is the three-lobed term, and only on the baseline
detector. Dropping the three wedge-masked frames (D14/D15) moves nothing.

**The mechanism was measured, not guessed**, because a gate that says only
"fail" cannot be acted on. The death rate depends on the **winning
observer's μ**:

| | μ<0.5 | μ≥0.9 | ratio |
|---|---:|---:|---:|
| baseline, strict | 0.3788 | 0.2957 | **1.281** |
| baseline, dominant_parent | 0.2064 | 0.1485 | **1.391** |
| adaptive, strict | 0.1365 | 0.1266 | 1.078 |
| adaptive, dominant_parent | 0.0906 | 0.0821 | 1.104 |

The three observers separate over 3.6 years, so a μ-dependent death rate
becomes a **wandering** multi-lobed modulation rather than a fixed one — and
the m = 3 phase confirms it, running **177°, 62°, 152°, 142°** across
2011–2014 with amplitude 0.040–0.093. The baseline tracker also loses
objects **2.5× as often per node** (0.3132 against 0.1276). A region lost
because its best observer saw it obliquely is a detector failure being
counted as a region that did not come back.

### PI decision, 2026-12-16, taken AFTER the gate ran and recorded as such

The headline moves to the **promoted (adaptive) set**, which passes, and the
baseline is published in full as the contaminated comparison.
`preregistered.survival.gate_verdict` records it with
`decided_after_the_gate: true`.

**This is not decision D4.** D4 forbids a *near-side* statistic from
re-picking an operating point after the fact. The gate is a far-side, purely
geometric validity check with no KMAS quantity in it. W5 chose the baseline
on **recall**, which is near-side completeness; the gate asks whether the
number means anything at all. Those are different questions.

**The threshold was not relaxed.** `max_sigma` still reads 3.0 and
`config._validate` refuses any other value. The argument that a 6% effect at
9σ on 59 013 nodes is *a small effect measured precisely* — that `max_sigma`
is a detectability criterion rather than a size one — is recorded and **was
not acted on**. Restating a floor after seeing the value it must clear is
what emptied the splitting rule three times.

### 2026-12-17: that argument has now been measured, and it was right (D37)

The PI asked for the μ-dependent death rate above to be repaired. It cannot
be, downstream of the detector — the full negative is
[notes/mu_death_rate.md](../notes/mu_death_rate.md) — but the attempt
turned up a defect in **this gate**, and the rationale below is restated
because of it.

W4's caveat (1) says `sigma = frac_m · sqrt(N / n_bins)` exactly, and *quote
the decomposition, never sigma alone*. It was written for the promotion gate
and **was not carried into W10's pre-registration**, which compares two sets
differing **2.4× in detections and 6× in deaths**. Subsampling the baseline
with the rule held fixed:

| `strict` | N | deaths | m=3 amplitude | σ |
|---|---:|---:|---:|---:|
| **promoted (headline)** | 24 212 | 3 090 | **0.0645** | 2.27 |
| baseline, full | 59 013 | 18 484 | **0.0619** | 8.19 |
| baseline × 0.25 | 14 753 | 4 621 | 0.0630 | 3.71 |
| baseline × 0.10 | 5 901 | 1 848 | 0.0706 | 2.11 |

**The amplitude is flat across a 10× range of N** (0.0610–0.0706, spread
16%) while σ runs 8.19 → 2.11. `corr(√deaths, σ)` = **+0.9959** (`strict`)
and **+0.9983** (`dominant_parent`). And under `strict` **the promoted set's
amplitude is the higher of the two, 0.0645 against 0.0619**: the set that
passed has the marginally more observer-locked death pattern, and passed
because it has a sixth as many deaths.

**What this does and does not overturn.** It does not exonerate the
baseline. Two things survive it intact: the **μ-ratio** is a ratio of rates,
immune to counting, and really is 1.281/1.391 against 1.078/1.104; and under
`dominant_parent` there is a **real amplitude gap**, 0.0872 against 0.0537,
a factor 1.6 — though nothing like the 8.2-against-0.9 the σ report. Under
`strict` the gate's verdict is essentially all counting. One limit of the
control: it thins the baseline *randomly*, where the adaptive detector thins
*selectively*, so it isolates the counting contribution without showing the
two detectors are equivalent.

**THE DECISION STANDS; THE REASON FOR IT IS RESTATED.** The headline remains
on the promoted set, and nothing was edited to make that so — `max_sigma`
still reads 3.0, `preregistered.survival.gate_verdict` is exactly as it was
written on 2026-12-16, and no W10 product was restamped. But the baseline is
**not** set aside because it failed a gate at 9σ, and that sentence should
not be repeated. It is set aside because:

1. its μ-dependent death rate is genuinely higher — **1.281/1.391 against
   1.078/1.104** — and §1's mechanism paragraph stands unchanged; and
2. its passages are only **56.3%** (`strict`) and **42.9%**
   (`dominant_parent`) pure, against 86.2% and 84.7%, so a large share of
   what would be counted as a surviving region is a surviving complex.

Neither of those is a significance statement and neither depends on N.

**A gate re-specified on amplitude rather than significance would be a new
pre-registration, written before it is scored.** Editing `max_sigma` now is
exactly the move this project has refused three times, and the fact that the
refused argument turned out to be *correct* does not make acting on it after
the fact any more legitimate.

## 2. The denominator

At the headline cell (area ≥ 30 deg², ≥ 2 nodes before the crossing, ≥ 5 d
blind): **276 qualifying passages** under `strict`, **300** under
`dominant_parent`. On the baseline set, 533 and 716.

Against **77** completed transits on the same set — the failures are the
difference, and 237 passages in the table never return at all.

Verified against W2's ephemeris by a **law-free** recomputation: 100% of
crossings are Earth-visible at their own epoch (max |Δlon| 89.97°) and 100%
are gone one step later; median `blind_days` **14.01** against the geometric
180/13.166 = **13.67**.

### Two things the plan did not anticipate

**The series is not uniformly sampled, and it matters.** 95 cadence steps
exceed 0.6 d and the largest is 10.5 d. Only **35.87%** of passages have a
gap-free blind interval, and 88% of those with `blind_days > 15` straddle a
gap. `max_cadence_gap_days` and `blind_interval_complete` now travel with
every row — a property of the *interval*, not of the outcome, so recording
it does not breach the qualifier rule. **It moves the answer** (§3).

**The flicker guard is inert.** `min_blind_days` of 1, 3, 5 and 8 give
identical counts, because L0 advances monotonically at 13.166 °/day and
nothing can cross back. Reported, not removed.

## 3. THE RESULT

Headline set `adaptive_k3x15_parity_howard_g2`, primary qualifier cell.
**Count passages, not rows.**

| policy | n | S1 (lower) | **S2 (PRIMARY)** | S3 | clean |
|---|---:|---:|---:|---:|---:|
| `strict` | 276 | 0.2572 | **0.5471** | 0.3080 | 0.862 |
| `dominant_parent` | 300 | 0.4633 | **0.5600** | 0.3233 | 0.847 |

**Roughly 55% of qualifying active regions survive an Earth-blind passage as
a connected EUV structure** — and that is a population-level number where
the literature has N = 1.

**S2 is near policy-free (0.5471 vs 0.5600), which is exactly why it is
primary.** S1 swings 0.2572 → 0.4633, a factor 1.8: that gap *is* the
result's exposure to hazard H3, and it is why reporting one policy alone
would put a free parameter under the headline.

**On gap-free blind intervals only, S2 is 0.5960** (strict, n = 99) against
0.5198 where a cadence gap intervenes. The cleaner estimate is the higher
one, on a third of the data; both are reported and the headline is the
pooled value.

**On the `clean` subset (purity == 1), S2 is 0.5000** (strict, n = 238) and
0.5197 (`dominant_parent`, n = 254). Purity runs 1 or 2 and never higher on
the headline set; nothing saturated the sweep.

### THE DETECTOR DISAGREEMENT IS THE DOMINANT SYSTEMATIC, and it is quoted

`preregistered.survival.disagreement_is_a_result` is registered **true**,
and this is what it was registered for. The two detectors do not agree
about Headline A, and the gap between them is larger than any statistical
uncertainty quoted anywhere in this report.

| set | policy | n | S2 | clean % | **S2 \| clean** |
|---|---|---:|---:|---:|---:|
| promoted (headline) | `strict` | 276 | 0.5471 | 86.2% | **0.5000** |
| baseline | `strict` | 533 | 0.7824 | 56.3% | **0.6600** |
| promoted (headline) | `dominant_parent` | 300 | 0.5600 | 84.7% | 0.5197 |
| baseline | `dominant_parent` | 716 | 0.8087 | 42.9% | 0.6189 |

On the full sets the two differ by **0.235** (`strict`). Purity accounts
for about a third of that: restricted to pure passages, where each
surviving object holds exactly one pre-crossing identity, they still differ
by **0.160 — 0.5000 against 0.6600**. That residual is not explained, and
it is not noise: the chance null's p is 0.0120, the policy spread is 0.013
at S2, and the gap-free/gapped split is 0.076. **The detector is the
largest term in the error budget of Headline A.**

So the claim this report supports is not a single number:

> **Between about half and two-thirds of qualifying active regions survive
> an Earth-blind passage as a connected EUV structure** — 0.50 on the
> observer-clean but incomplete detector, 0.66 on the complete but blended
> one, both on pure passages. The headline value is **0.5471**, from the
> pre-registered headline set, and it sits at the bottom of that range.

Neither endpoint may be quoted alone, and **the midpoint is not an
estimate** — nothing here licenses averaging two detectors. The range is
the honest statement; which end of it is right depends on a splitting rule
that does not exist (§7).

### The qualifier surface — survival rises steeply with size

| area ≥ | n | S1 | S2 | S3 |
|---:|---:|---:|---:|---:|
| 15 | 435 | 0.2046 | 0.4184 | 0.2391 |
| **30** | **276** | **0.2572** | **0.5471** | **0.3080** |
| 60 | 135 | 0.2889 | 0.7037 | 0.3556 |
| 120 | 28 | 0.1786 | 0.8571 | 0.5000 |

**Bigger regions survive far more**: S2 runs 0.42 → 0.86 across the area
floor. Note S1 *falls* at 120 deg² while S2 rises — large envelopes merge,
and `strict` ends a life at every merge.

The history qualifier barely matters (S2 0.5566 → 0.5528 from 1 to 8 nodes),
and the blind-days rung is inert.

## 4. S3 IS NOT AN UPPER BOUND, and the reason is structural

S3 was registered as the permissive rung. It is not, and the pre-registration
was wrong about it.

Its tolerance is derived from the place-matched null at
`chance_match_target = 0.05`, giving **±1.5° latitude, ±3.0° longitude**
(measured chance rate 0.0408). But genuine survivors miss the predicted
return position by a median **2.67°** in longitude, p75 5.16°, p90 **6.88°**
— Howard's drift alone is −7.0° over 14 d at |lat| 30. **Only 40.8% of
regions S2 says survived fall inside the box the chance null permits.**

So the two registered constants are in tension: the chance target forces a
tolerance narrower than the rotation-law prediction error over a 14-day
blind interval. **S3 measures positional prediction accuracy as much as
recurrence, and it is a second lower bound, not an upper one.** The claim is
withdrawn, not restated — and `chance_match_target` was **not** loosened,
because loosening it after seeing that it binds is the move this project
does not make.

**The headline therefore has a bound below (S1) and none above.** That is
stated with the number, every time.

## 5. The nulls

**Null 2 — chance, for S3.** Observed 0.3080 (strict) against a
circular-shift null mean of **0.0392** (p95 0.0652): recurrence at the
predicted place is **7.9× chance**, empirical p = **0.0120**.
`dominant_parent` 0.3233 against 0.0405, p = **0.0160**. An empirical p,
never a z (D33). The circular shift displaces every predicted longitude by
one common offset, so the passage set keeps its own clustering and loses
only the correspondence — the conservative choice, and the reason the p is
not smaller.

**And that null is itself a null.** On **500** H0 passage sets built from
the real marginals with no correspondence, it rejects at **0.0500** where
0.0500 is nominal, 95% CI **[0.0309, 0.0691]**. (An earlier 60-dataset pass
read 0.1167; that was small-sample noise, and the registered size is 500.)
`check_leakage_null.py` set this precedent for W6, whose null came back at
0.0380.

**Null 1 — the tracker.** OUTLINE's prescription, taken verbatim, over all
18 of W5's track sets. Quoted for `strict`; `verify_w10.py` means the same
table over both policies and lands about a point higher on each axis, which
is the only reason the two printouts differ:

- rotation law: S2 **0.7448 – 0.7870** (`howard` lowest, `rigid` highest)
- gap horizon: S2 **0.7290 → 0.8253** from gap 0 to gap 6
- area floor: 0.8119 (4 deg²) against 0.7280 (15 deg²)

These are pooled across detectors and so sit near the baseline's values.
**The gap-horizon spread is real and is reported as what it is**: a survival
rate that moves with `max_gap_frames` is partly a statement about
`max_gap_frames`. The rotation law moves it by under 0.05, consistent with
W5's finding that gap edges change by 3 in 60 365 across the four laws.

## 6. Deliverable A2 — the degeneracy, retired

Greenwich, Debrecen and KMAS mint a **new identifier** for a far-side
survivor. ButterflAI 2.0 called that structural; the literature has broken
it once, at N = 1 (Finley et al. 2025, one nest, Solar Orbiter).

**At the headline cell, 149 of 276 regions (54.7%) would be recorded as two
or more distinct regions by any Earth-only catalogue**, at a mean of
**2.096** identifiers each and a maximum of 4.

**And it agrees with a completely different instrument.** W5's blinded
control re-tracks a far-side-*clipped* label cube and gives **2.094** on its
own (baseline) set. Two constructions that share no code agree to three
significant figures.

**Both denominators, and neither may be quoted alone** (W5's caution,
registered). Over all tracks the mean is **1.048** (`strict`) and 1.081
(`dominant_parent`), because most tracks never leave the near side. The
passage rate is the size of the effect; the all-tracks rate is its scale.

W5's blinded cube exists for the **baseline only**, so the corroboration is
a baseline number beside a promoted headline, and is labelled as one.

## 7. What is open

1. **The gate's m = 3 criterion — now measured, and still open as a
   decision.** A 6% effect at 9σ is a small effect measured precisely, and
   D37 shows the σ is the death count to `corr` 0.996. Whether `max_sigma`
   should ever have been a significance threshold rather than an amplitude
   one is now answered empirically — it should not have been — but **it
   must still not be answered by editing it**. A gate re-specified on
   amplitude is a new pre-registration, written before it is scored.
2. **S3 has no usable upper-bound form.** Any fix needs either a wider
   chance target (a re-registration) or a per-region drift prediction, which
   would import a measured rotation rate into the object definition and is
   forbidden by hard rules 7 and 15.
3. **The blinded control has not been re-run on the promoted set.**
4. **Only 36% of passages have a gap-free blind interval**, and the gap-free
   subset reads 8 points higher. A longer-cadence-aware denominator is
   possible and is not attempted here.
5. **The baseline's μ-dependent death rate is NOT fixable downstream** —
   attempted 2026-12-17 and closed as a negative. Gap bridging is inert
   (μ-ratio 1.285 → 1.287 across gaps 0–6); a per-μ contrast floor makes it
   worse (1.391 → 1.669 under `dominant_parent`, amplitude more than
   doubling); and the cause is the object definition, `corr(blending,
   μ-ratio)` = +0.826. Both upstream routes are closed: the splitting rule
   is halted three times, and a better limb conditioning re-opens the W3b
   gate and KMAS recall. See
   [notes/mu_death_rate.md](../notes/mu_death_rate.md).
6. **The detector disagreement, 0.50 against 0.66 on pure passages, is
   unexplained** (§3). It is the largest term in Headline A's error budget
   and nothing in W10 narrows it.

## 8. What W10 does not claim

- No rotation rate is published (hard rules 7, 15).
- `survived_transit` is never quoted, and `survival_schema.validate` raises
  on it so it cannot re-enter through W10's own product.
- No sunspot comparison. The sunspot-versus-plage question is still open and
  W10 adds nothing to it.
- Headline B is untouched and still blocked on two PI decisions.
- **No single survival number is claimed as the answer.** The headline is
  0.5471 from the pre-registered headline set; the two detectors bracket it
  at 0.50–0.66 on pure passages (§3), and the midpoint of that range is not
  an estimate of anything.
- **The gate is not claimed to have shown the promoted detector is less
  observer-locked.** Under `strict` its m = 3 amplitude is the higher of the
  two (D37). What is claimed is a higher μ-dependent death rate and a lower
  purity on the baseline, neither of which is a significance statement.
