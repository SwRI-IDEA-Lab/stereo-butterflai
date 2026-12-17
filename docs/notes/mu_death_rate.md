# Can the baseline detector's μ-dependent death rate be fixed?

**No — not downstream of the detector. And the gate verdict it caused is
substantially a counting statistic.**

Asked by the PI on 2026-12-16: the open item W10 recorded and did not
attempt. `pipelines/probe_mu_death.py`, diagnostic standing — the same as
`probe_kmas_agreement.py` and `probe_splitting_signals.py`. Keyed on
nothing, read by nothing, `config/project.yaml` untouched. **No published
number moves.** Five tables in `data/probe_mu_death/`; every row carries
`decides = False`.

## Why it was worth trying

W10's terminator gate failed on the baseline set and the mechanism was
measured: the death rate depends on the **winning observer's μ** — 1.281
(`strict`) and 1.391 (`dominant_parent`) between μ < 0.5 and μ ≥ 0.9. A
region lost because its best observer saw it obliquely is a detector
failure being counted as a region that did not come back.

The prize is real. The baseline catalogue recovers **0.9434** of near-side
KMAS groups; the promoted set recovers **0.5390**. Headline A is bought in
recall, and that 0.9434 is why the PI chose the baseline for W5 in the
first place. A working repair would put Headline A back on the complete
catalogue.

## §0 — A track end is not one thing

Decomposed with no threshold anywhere. `policy_end`: the node *has* a
successor edge and the identity policy ended the track regardless (a
merge). `unassociated`: no successor, but a detection sits within 8° of the
rotation-predicted position one frame later — the tracker lost it.
`undetected`: no successor and nothing there — the detector lost it.

| baseline 1.9×/15, `strict` | share | n | μ-ratio |
|---|---|---|---|
| `policy_end` | 0.760 | 14 043 | 1.251 |
| `unassociated` | 0.029 | 529 | 1.274 |
| `undetected` | 0.212 | 3 912 | **1.396** |
| lineage-dead (the last two) | 0.240 | 4 441 | **1.382** |
| *all deaths* | — | 18 484 | *1.281* |

**Three quarters of `strict`'s deaths are bookkeeping**, not disappearance.
But the μ dependence is in **all three classes**, and it is *strongest in
the ones the detector owns*. Redefining death as loss of lineage
connectivity — the quantity S2 actually uses — makes it **worse**, 1.281 →
1.382. That kills the obvious first move.

**The mechanism is visible in one line.** At the same area, limb objects are
dimmer:

| | median area, μ<0.5 → μ≥0.9 | median peak contrast, μ<0.5 → μ≥0.9 |
|---|---|---|
| baseline 1.9×/15 | 52.5 → 56.6 deg² | **6.94 → 9.58** |
| adaptive 3.0×/15 | 36.4 → 35.3 deg² | 14.98 → 16.96 |

Area is flat; peak contrast falls **28%** toward the limb on the baseline.
That is residual centre-to-limb variation in the active-region cores that
W3b's ε does not remove — **defect D20**, which W3 measured and W3b
deliberately did not fully correct, because full quantile mapping would
have passed the H1 gate by construction. An object nearer the threshold
flickers out. The adaptive detector keeps only objects at 2× the contrast,
far above threshold, which is why its μ-ratio is 1.078.

The trend also **survives at fixed area**, in every quartile (1.20, 1.41,
1.30, 1.25 under `strict`). It is not a size-selection effect.

## §1 — Repair A: the gap horizon. **Completely inert.**

If the death were a flicker, a wider gap horizon would bridge it. The five
rungs are track sets W5 already built, so this cost nothing.

| gap | 0 | 1 | 2 | 4 | 6 |
|---|---|---|---|---|---|
| death rate | 0.3489 | 0.3238 | 0.3132 | 0.3028 | 0.2975 |
| **μ-ratio** | **1.285** | **1.274** | **1.281** | **1.286** | **1.287** |
| m=3 amplitude | 0.0610 | 0.0605 | 0.0619 | 0.0634 | 0.0652 |

The death rate falls 15% and **the μ dependence does not move at all**. The
amplitude drifts *up*. Whatever is killing these objects, they do not come
back two, four or six frames later: they are gone.

## §2 — Repair B: a per-μ peak-contrast floor. **Worse, or only by deletion.**

The mechanism points straight here. The floor is a quantile of **each μ
bin's own** contrast distribution — rank-based, per-bin, no functional form
(`drift_mu.py`'s pattern, D28 not repeated) and deliberately **not fitted
to the death rate**, which would make the gate pass by construction.

| q | N | `strict` μ-ratio | `strict` m=3 | `dp` μ-ratio | `dp` m=3 |
|---|---|---|---|---|---|
| 0.0 | 59 013 | 1.281 | 0.0619 | 1.391 | 0.0872 |
| 0.2 | 47 208 | 1.316 | 0.0642 | 1.537 | 0.1199 |
| 0.4 | 35 408 | 1.323 | 0.0631 | 1.746 | 0.1706 |
| 0.6 | 23 608 | 1.295 | 0.0558 | 1.641 | 0.1878 |
| 0.8 | 11 808 | **1.341** | 0.0396 | **1.669** | **0.1892** |

Under `strict` the μ-ratio gets **worse at every rung**, and the amplitude
only falls once 80% of the catalogue is gone. Under `dominant_parent` it is
a rout: the μ-ratio goes 1.391 → 1.669 and the m=3 amplitude **more than
doubles**. Keeping the brightest objects keeps the large blended envelopes,
which merge and split constantly — so the cure concentrates the disease.

## §3 — It is the object definition

Every licensed cell, against its own measured blending (fraction of nodes
in a merge or split):

| | corr(blending, μ-ratio) | corr(blending, m=3) |
|---|---|---|
| `strict` | **+0.558** | −0.372 |
| `dominant_parent` | **+0.826** | +0.031 |

The cells separate cleanly: every baseline cell sits at blending
0.287–0.447 with μ-ratio 1.17–1.40; every adaptive cell at 0.079–0.245 with
1.01–1.20. **The μ dependence is a property of how blended the objects
are** — the same foreshortening that failed the splitting rule's μ check at
attempt 2, where θ swung 52% between adjacent μ bins because *which maxima
are resolvable is not a fixed physical fact*. Sunspot positions are fixed
places; object topology is not.

So the repair is upstream, and both routes are closed:

- **Split the blended envelopes.** That is the splitting rule — registered
  3×, calibrated 3×, halted 3×, `threshold_pct` still `null`. Attempt 3
  failed because a known-separate control pair at 5° separation barely
  exists in a catalogue whose objects are *defined by connectivity*.
- **Condition the limb better.** A brightness- and μ-dependent ε would
  re-open the W3b gate and KMAS recall, and D20 already records that the
  version which would work passes the gate by construction.

**Blending does not predict m=3** (−0.372 / +0.031), which is the first
sign that the gate statistic is measuring something other than the
mechanism.

## §4 — The gate is a counting statistic. **Defect D37.**

W4's caveat (1), written for the promotion gate: `sigma = frac_m ·
sqrt(N / n_bins)` exactly, *quote the decomposition, never sigma alone*. I
did not carry it into W10's pre-registration, and the two sets the gate
compares differ by **2.4× in detections and 6× in deaths**.

Subsampling the baseline with the rule held fixed:

| `strict` | N | deaths | m=3 amplitude | sigma | pass |
|---|---|---|---|---|---|
| **promoted (headline)** | 24 212 | 3 090 | **0.0645** | 2.27 | ✓ |
| baseline full | 59 013 | 18 484 | **0.0619** | 8.19 | ✗ |
| baseline ×0.25 | 14 753 | 4 621 | 0.0630 | 3.71 | 27% |
| baseline ×0.15 | 8 852 | 2 772 | 0.0661 | 2.66 | 63% |
| baseline ×0.10 | 5 901 | 1 848 | 0.0706 | 2.11 | 77% |

**The amplitude is flat across a 10× range of N** (0.0610–0.0706, spread
16%; `dominant_parent` 0.0867–0.1016, 17%) while sigma runs 8.19 → 2.11.
`corr(√deaths, sigma)` = **+0.9959** (`strict`) and **+0.9983**
(`dominant_parent`).

And the comparison that matters: **under `strict` the promoted set's m=3
amplitude is 0.0645 against the baseline's 0.0619 — higher.** The set that
passed has the *more* observer-locked death pattern; it passed because it
has a sixth as many deaths. Under `dominant_parent` there is a genuine
amplitude gap (0.0872 against 0.0537, a factor 1.6) — but nothing like the
8.17-against-0.85 the sigmas report.

Draw-to-draw scatter is sd ≈ 1.3–1.5, so individual subsamples straddle
3.0. The honest statement is **not** "the baseline passes" but **"at
matched sample size the verdict is indeterminate, and the amplitudes are
the same."**

## What was not done, and why

**Nothing was acted on.** `max_sigma` still reads 3.0 and `config._validate`
still refuses any other value. `gate_verdict` is exactly as the PI recorded
it. The headline is still on the promoted set. No cell is named — §3's
table is a surface, and picking a cell off it is D4's shape, the same
reason `2.2× / 4 deg²` was recorded and not moved to in
[kmas_agreement.md](kmas_agreement.md).

CLAUDE.md lists as open: *whether `max_sigma` should ever have been a
significance threshold rather than an amplitude one — **and it must NOT be
answered by editing it now***. This measurement answers it empirically
without touching the constant. A gate re-specified on amplitude is a new
pre-registration, and it would have to be written before it is scored.

## What this leaves for the PI

1. **The μ-dependent death rate is real, and it is not repairable
   downstream.** Three repairs tried; one inert, one actively harmful, and
   the diagnosis puts the cause in the object definition.
2. **The gate verdict overstates the difference between the two
   detectors.** Under `strict` the amplitudes are equal and the promoted
   set's is marginally higher. Whether that reopens the choice of headline
   set is a decision, not a calculation — and it would be a decision taken
   after the gate, as the first one was, and should be recorded that way.
3. **If it reopens, the prize is 0.9434 recall against 0.5390.** The
   baseline's μ-dependent death rate does not go away; it would travel with
   the headline as a stated systematic, sized here at 1.28–1.39.
