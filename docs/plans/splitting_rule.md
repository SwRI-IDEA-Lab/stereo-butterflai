# Pre-registration: the saddle splitting rule

> ## OUTCOME: TWO calibrations, TWO halts, and NO threshold written.
>
> **Attempt 1** (§10), apertures at sunspot-group positions: θ = 11.19, μ
> check **passed**, transfer check **failed** at a floor that was
> mis-specified rather than unmet.
>
> **Attempt 2** (§11), re-registered by the PI with apertures seeded on the
> object's own **persistent maxima**: the transfer problem is **gone by
> construction** — and the μ check now **fails for real**. θ runs 2.92 at
> μ 0.3–0.5 to 4.67 at μ 0.85–1.0.
>
> `preregistered.splitting.threshold_pct` is still `null`.

**Status: REGISTERED TWICE; CALIBRATED TWICE; HALTED BOTH TIMES.** `preregistered.splitting.threshold_pct`
is `null` in this commit. Every quantity that determines it is registered here
and in `config/project.yaml`; the number is derived by
`pipelines/calibrate_splitting_rule.py` in the next commit, and may never be
set by hand. That ordering is the whole content of the word "pre-registration",
and it is the pattern W3b used (`2fb2eeb`, registered before the gate was run).

**Directed by the PI, 2026-12-16**, following
[kmas_agreement.md](../notes/kmas_agreement.md) and
[splitting_signals.md](../notes/splitting_signals.md).

---

## 1. The question this rule answers, and the one it must not

Nearly half the sunspot groups this project recovers share their EUV object
with another group — **46.75%** of recovered near-side group-days at the
product cell. The PI considers the sunspot record authoritative and wants the
EUV objects to agree with it.

**The rule is therefore calibrated on the control, not on the sunspots.** KMAS
is near-side only, and the near side rotates in Carrington longitude at exactly
the Carrington rate — hazard H1's period. A threshold chosen to minimise
blending would be a threshold chosen by an observer-locked statistic, and it
would write an m = 3 term straight into the object definition that Headline B
exists to measure. Hard rule 8 and PI decision D4 forbid it;
`config._validate` now refuses a config that licenses it.

Agreement with KMAS is the **outcome** this rule is judged by after the fact,
and it appears in no criterion below.

## 2. The statistic

**`depth_aperture_pct`** — the saddle depth between two apertures,
`min(peak_a, peak_b) − saddle`, expressed in **within-frame percentile points**.

The saddle is the highest level at which the two aperture maxima are still
connected: the minimax path value, by one union-find sweep over sorted pixels
(`detect/topology.py`), threshold-free, and wrap-aware per D12.

**The rank form only.** The same depth in quiet-Sun units separates at
**AUC 0.5824** against the percentile form's **0.9835**, because the
conditioned field's upper tail is compressed. The field-unit form is the one a
reader computes first and it is the one that does not work;
`preregistered.splitting.field_unit_form_licensed` is validated **false** so
that the trap is refused rather than remembered.

## 3. The calibration

| | |
|---|---|
| control | `different_envelope` — pairs of points in **separate** EUV objects |
| verdict source | the EUV detector's **own connectivity**, never KMAS |
| matching | ±1.5° in separation, ±0.05 in μ, pooled across frames |
| track set | `baseline_1.9x15_parity_howard_g2` (the product set) |
| target | the depth at which **5%** of known-separate pairs would be wrongly called one region |
| resampling | 60 draws of the one-to-one match, seed `20261216`; θ is their **mean**, and their spread is reported |

**Why 5%.** It is the conventional operating point, chosen for being
conventional. It was named before θ was computed and it is not revisited.

**Why the matched control.** The co-envelope pairs sit a median **15.06°**
apart and the raw control **58.11°**. Calibrating on the raw control would
calibrate on pairs that are far apart for reasons that have nothing to do with
whether they are distinct regions. The matching is what the AUC 0.9835 was
measured on and it is what θ is measured on.

**KMAS's only role is sampling.** It supplies *where* the apertures are placed.
The verdict attached to each control pair — "these are separate" — comes from
the detector's own labelling. No sunspot property enters the threshold.

## 4. The rule is conservative by construction, and that is deliberate

The control's separate pairs are separated by **quiet Sun**: their saddles drop
below the detection threshold. Real sub-structure inside one bright envelope
will be shallower than that. A threshold calibrated on the control therefore
**under-splits**, the measured split yield is a **lower bound**, and the rule
**cannot manufacture a split**. Given what is at stake for Headline B, erring
in that direction is the correct error.

## 5. The deployed form is not the calibrated form, and the gap is measured

θ is calibrated on apertures placed at sunspot-group positions. It must be
applied to an EUV object's **own maxima**, on a far side where no such
positions exist. **That transfer is an assumption, and it is checked, not
assumed.** Registered thresholds:

- **`min_peak_coincidence = 0.80`** — the fraction of apertures whose maximum
  is itself a persistent maximum of the object.
- **`min_depth_spearman = 0.80`** — the aperture depth against the pairwise
  depth between the corresponding maxima.

**If either fails, the rule as deployed is not the rule as calibrated, and the
pre-registration stops there.** This is not a formality: Arm A's peak-based
statistic `persistence_peak` separates at only **0.548**, so a maxima-based
form is *not* automatically the thing that worked.

## 6. The rule must not be observer-locked

θ is recomputed inside μ bins `[0.3, 0.5, 0.7, 0.85, 1.0]`. If any bin's value
departs from the pooled θ by more than **20%** (`max_mu_variation`), the rule
is μ-dependent — H1 in the object definition — and does not proceed.

## 7. Adoption criteria — none of them is a KMAS statistic

A splitting rule changes what an object **is**, so two published measurements
belong to the old detector and do not transfer.
`requires_gate_rerun` and `requires_recall_rerun` are both validated **true**.

| criterion | threshold | why |
|---|---|---|
| W3b gate cells passed | **≥ 5 of 6** | the criterion W3b and W4 already used, unchanged |
| injected-signal recovery | **≥ 0.5** | the guard W3b already used, unchanged |
| area conserved | **≥ 0.90** | `probe_fragmentation.py`'s lesson: a method that shatters a footprint into sub-floor crumbs reports blending near zero while **deleting** the science. A split conserves area; a deletion does not |

**Recall and blending are reported as outcomes and are criteria for nothing.**
If agreement improves, that is the result. If it does not, the rule still
stands or falls on the three rows above.

**`adoption.decided_by: PI`.** The code implements none of this. A passing
calibration is a licence to *measure*, not to adopt.

## 8. Disclosure: what was looked at before registering

A pre-registration is worth what its honesty about ordering is worth.

- The **control distribution** was examined before θ was registered: matched
  p05 ≈ 11.2 with a spread of ±0.06 across 60 matching draws. This is how the
  resampling count was chosen, and it is a property of the control alone.
- The **fraction of co-envelope pair-epochs** exceeding that depth was also
  computed (≈ 0.17). This is closer to the answer and is disclosed rather than
  omitted. **It did not and could not move θ**, which is a function of the
  control's 5th percentile and of nothing else — but a reader is entitled to
  know it was seen.
- **No agreement statistic was computed at any candidate threshold.** Blending
  and recall under the split rule are unmeasured as of this commit.

## 9. What runs next

1. `pipelines/calibrate_splitting_rule.py` — derives θ, runs §5's transfer
   check and §6's μ check, writes a manifest, and **refuses to write a
   threshold** if either check fails.
2. `θ` is written into `preregistered.splitting.threshold_pct`, changing the
   config hash — the pre-registration record.
3. Only then, and only on the PI's word: apply, re-run the W3b gate, re-run
   KMAS recall, and report agreement as §7's outcome.

**Adding this block moved zero section hashes** — `ec88fabc`, `20df7e1e`,
`edf5874a`, `f277d62c`, `e83b7071`, `e406c120` and `29a7a838` are all
unchanged, so no W1–W6 product went stale. The config hash moved
`13856bb5 → b90dfcdb`, which is the record that this was registered.


---

## 10. Outcome of the calibration run

`pipelines/calibrate_splitting_rule.py`, 2026-12-16.

### 10.1 θ

**θ = 11.1896 percentile points**, sd **0.0927** across the 60 matching
draws, matched control n = 2610 per draw. The draw is not a free parameter
at that spread, which is why averaging it out was enough.

At θ, **16.57%** of co-envelope pair-epochs (463 of 2795) would be split.
That is a **lower bound**, for §4's reason.

### 10.2 μ: PASS

| μ | n signal | n control | θ | deviation |
|---|---:|---:|---:|---:|
| 0.30–0.50 | 273 | 800 | 11.835 | +5.8% |
| 0.50–0.70 | 664 | 4511 | 12.451 | +11.3% |
| 0.70–0.85 | 845 | 6419 | 10.406 | +7.0% |
| 0.85–1.00 | 981 | 3302 | 11.054 | +1.2% |

Every bin inside the registered 20%. **The threshold is not observer-locked.**

### 10.3 Transfer: FAIL, and the two halves disagree

| | measured | floor | |
|---|---:|---:|---|
| `min_depth_spearman` — aperture depth against maxima depth | **0.8880** | 0.80 | **pass** |
| `min_peak_coincidence` — aperture max *is* the basin's peak | **0.0934** | 0.80 | **FAIL** |

**Reported, deciding nothing**: applied at θ, the two forms make the **same
split / no-split call for 97.78%** of pair-epochs (aperture form splits
16.57%, maxima form 15.99%). The aperture maximum is a median **0.8176** of
its basin's peak value, and there are a median **298** persistent maxima per
frame — a 1° aperture sits inside a basin far larger than itself, so its
maximum can rarely *be* that basin's global peak. Singly the coincidence is
0.279 and 0.330; jointly 0.093, which is their product.

### 10.4 What I got wrong, and what I did not do about it

**`min_peak_coincidence = 0.80` appears to have been unachievable by
construction.** §5 registered it as "the fraction of apertures whose maximum
is itself a persistent maximum of the object"; it was implemented as "the
aperture maximum equals the value of the peak owning the seed's basin,"
which is stricter — and even the registered wording was never checked for
achievability before being registered. That is my error, and it is the same
class as `verify_pngs.py`'s first version asserting a maximum that real data
exceeded.

**The floor was not lowered and the threshold was not written.** Lowering a
registered floor because real data missed it is precisely the move this
project has twice refused. Re-specifying the check after seeing it fail is a
**re-registration**, and it is the PI's.

### 10.5 The three ways forward, none of them taken here

1. **Re-register `min_peak_coincidence`** on a quantity that is achievable
   and still bears on transfer — e.g. the decision agreement at θ, with a
   floor named before it is re-measured on a different track set so the
   0.9778 above is not the number the floor is chosen against.
2. **Re-register the deployed statistic** as the aperture form, with
   apertures seeded on persistent maxima rather than on sunspot positions,
   making the calibrated and deployed statistics the same object.
3. **Stop.** θ = 11.19 with a 16.57% yield is a modest rule, and §4 says it
   is a lower bound; the PI may judge it not worth a gate re-run.

Nothing here is adopted, and `threshold_pct` is still `null`.

---

## 11. Re-registration and second calibration — maxima-seeded apertures

**PI direction, 2026-12-16**, taking §10.5's option 2. The apertures are
seeded on the object's own persistent maxima rather than on sunspot-group
positions, so the calibrated and the deployed statistic become **one
object** and the transfer question ceases to exist rather than being
evaded. The superseded floors and what they measured are **kept** in config
under `superseded_transfer_check`.

The new form is strictly stronger in the way this project cares about:
**KMAS leaves the loop entirely.** It supplied the aperture positions
before; now nothing about the rule — not the seeds, not the control, not the
threshold — touches the sunspot record, and the seeds exist on the **far
side**, where sunspot positions do not.

| | |
|---|---|
| statistic | `depth_maxima_pct` |
| seeds | persistence ≥ **0.10 × the frame's quiet Sun**, measured inside the object's own footprint — the middle rung of the ladder `probe_splitting_signals.py` already reports |
| signal | pairs of maxima **within** one object — the candidate splits |
| control | pairs of maxima in **different** objects — known-separate by the detector's own connectivity |
| measurement | `pipelines/measure_maxima_pairs.py`, 400 evenly-spaced two-observer frames, **143 242 within / 160 000 cross** |

### 11.1 The transfer problem is gone

`same_peak` = **0.0000**: when the seeds *are* the maxima, no pair ever
shares one. There are no two statistics left to compare.

### 11.2 θ = 4.0123, and the yield is much larger

sd **0.0444** over 60 draws, matched control n = 142 489. **46.48%** of
within-object maxima pairs clear θ, against the aperture form's 16.57% —
a far more aggressive rule.

### 11.3 μ check: **FAIL**, and this one is real

| μ | n signal | n control | θ | deviation |
|---|---:|---:|---:|---:|
| 0.30–0.50 | 14 045 | 7 842 | 2.918 | **+27.3%** |
| 0.50–0.70 | 29 809 | 36 891 | 3.367 | +16.1% |
| 0.70–0.85 | 40 119 | 67 467 | 3.060 | **+23.7%** |
| 0.85–1.00 | 55 240 | 46 900 | 4.665 | +16.3% |

**This is not a mis-specified floor.** The 20% tolerance is achievable —
the aperture form met it at a worst deviation of 11.3%. This form misses it
in two bins, and θ swings **52% between adjacent bins** (3.060 → 4.665).

**Why the first form passed and this one fails** is the interesting part.
Sunspot positions are fixed physical locations, so an aperture depth is
measured at the same places whatever the viewing angle. *Which maxima are
resolvable* is not: foreshortening merges structures near the limb, so the
object's own topology — and therefore the depth distribution the threshold
is a percentile of — **depends on where the observer was**.

An aggressive rule (46% of pairs) whose threshold varies with μ would split
more near disc centre than near the limb, writing a longitude-dependent
object definition into the catalogue. That is hazard H1 in the object
definition, and it is exactly what this check was registered to catch.

**No threshold is written, and the tolerance was not relaxed.**

### 11.4 Where this leaves the rule

Three options, none taken:

1. **A per-μ-bin θ**, as a *median lookup with no functional form* — which
   is precisely what `track/drift_mu.py` already does to remove the μ
   systematic from the drift, and which the project has accepted once. It
   would be a third re-registration.
2. **Go back to the aperture form** (§10) and re-specify
   `min_peak_coincidence` instead — it passed μ-flatness, and its failure
   was a bad floor rather than a bad rule.
3. **Stop.** Two honest attempts have each hit a registered guard. The
   saddle separates (AUC 0.9835) but no threshold derived from it has yet
   survived both checks at once.

My reading: option 1 is the only one with a precedent in this repo, and
option 2 is the only one where a check is known to be achievable. Option 3
is not obviously wrong — nothing so far says the rule is *needed*, only
that blending is large.

**Nothing is adopted and `threshold_pct` is still `null`.**