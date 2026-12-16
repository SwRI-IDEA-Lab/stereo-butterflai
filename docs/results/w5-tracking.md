# W5 — tracking and identity

**Status: complete.** 18 track sets, 1 094 615 nodes, 1 078 036 edges,
573 302 tracks. `verify_w5.py`: **37 checks, 0 failed**. `pytest`: 312 tests,
0 failures. Every number below is printed by
[`w5_report_numbers.py`](../../pipelines/w5_report_numbers.py) or
[`verify_w5.py`](../../pipelines/verify_w5.py).

Read §6 before quoting anything about far-side survival.

---

## 1. What was built

The PI's decision of 2026-12-16 fixed the input: the **baseline** catalogue
`detections_w4_parity.parquet`, **1.9× / 15 deg², parity ε**, read through
`_w4_common.tracking_catalogue()` and never by filename (verify check 10).

| | |
|---|---|
| label cubes | 2446 frames × 5 baseline cells + 6 adaptive cells, int16, 76 MB |
| lineage graph | Parquet node table + Parquet edge list, never a pickled graph |
| tracks | both identity policies, as reductions over the stored graph |
| track sets | **18** — 1 product, 11 sensitivity, 6 diagnostic |

**The label cube is the detector, checked bitwise.** Verify check 2 re-runs
`baseline.detect` on sampled frames through the stage's own code path: 25
(frame, cell) maps, **worst |label difference| 0**. Check 3 compares object
counts against W4's own detection shards: 40 counts, **0 disagree**. The
primary cell gives **59 013 objects, 24.1 per frame**, which is W4's
catalogue figure; the promoted k = 3 / 15 deg² cell gives **24 212, 9.9 per
frame**, which is W4's.

---

## 2. Association is easy. Lineage is the work.

OUTLINE §4 said so, and the measurement agrees in both directions.

**Association is strong.** Of 59 013 detections at the primary cell there are
only **4175 births and 4466 deaths**, so 93% of objects link both ways, and
identity edges have a **median IoU of 0.671**. Nothing is flickering.

**The lineage is ambiguous, and that is hazard H3 arriving as predicted.**

| edge kind | n | share |
|---|---:|---:|
| continue | 38 401 | 63.61% |
| split | 9 534 | 15.79% |
| merge | 9 023 | 14.95% |
| gap bridged | 2 107 | 3.49% |
| merge + split | 1 300 | 2.15% |

**19 857 of 60 365 edges (32.89%) are an identity decision rather than an
observation.** The tracks are short because the Sun's EUV lineage branches,
not because the tracker loses regions.

| policy | tracks | median | p90 | max | single-node |
|---|---:|---:|---:|---:|---:|
| **strict** (primary) | 18 509 | 0.00 d | 3.50 d | 56.50 d | 53.9% |
| dominant_parent | 9 728 | 0.50 d | 6.49 d | **303.51 d** | 48.3% |

The policy changes the track count by a factor **1.903** and the longest
lifetime by a factor **5.4**. This is why both were pre-registered as
co-equal views of one stored graph: the policy is a reported covariate, never
a hidden assumption.

Figure t01 draws that decision for one track rather than for the
population. The longest `dominant_parent` track -- 589 detections over 294
days -- is the same pixels `strict` reads as **217 separate identities**; the
barcode under the longitude trace is that comparison with nothing else in it.
Note its area: the longest dominant-parent track is a large blended complex
rather than a single active region, which is hazard H3 seen from the other
side, and a reason not to read any one track as a region.

![t01](../../output/figures/w5/t01_lineage_light.png)

![t02](../../output/figures/w5/t02_lifetime_ladder_light.png)

---

## 3. The rotation law barely matters, and that is the result

Drift in the Carrington frame is **≤ 2.66 deg/day** over all four laws and
|lat| ≤ 60, so **≤ 1.33°** in one 12 h step — about a third of the linear
size of the smallest licensed object (√15 = 3.87°). Prediction is therefore
pre-registered as **gap-closing only**.

**Consecutive-frame edges are bit-identical under all four laws** (verify
check 8: snodgrass 0, allen 0, rigid 0 differences). Only gap edges can move,
and they move by 3 edges in 60 365. Track counts: howard 18 509, allen
18 507, rigid 18 507, snodgrass 18 506.

The 2025 review's warning that nest identification "is sensitive to the
rotation rate assumed" **does not bite on a dataset with no longitude gap**.
Identity here is observed, not inferred. That is a direct consequence of
full-Sun coverage and worth stating as a contribution.

![t03](../../output/figures/w5/t03_rotation_laws_light.png)

---

## 4. The tracks reproduce a rotation profile nobody fitted to them

No rotation law is ever fitted to this project's data (hard rule 7); the laws
are sunpy's, by name. So the measured drift profile is the **only
external-truth check available** on a series with no ground truth.

Shape correlation of the measured median profile against each law, over 18
latitude bins:

| law | shape correlation | median offset |
|---|---:|---:|
| snodgrass | **+0.9792** | +0.3995 deg/day |
| howard | **+0.9769** | +0.2326 deg/day |
| allen | **+0.9668** | +0.1508 deg/day |
| rigid | — | predicts no latitude dependence at all |

The profile falls from **+0.376 ± 0.087 deg/day at the equator** to
**−1.576 ± 0.328 at |lat| 42.5**, symmetric in both hemispheres, over 8539
fitted tracks.

**Three things this does not say.** It does not discriminate between the
laws — the three non-rigid ones are near-parallel in shape. It does not
publish a rotation rate; W5 publishes none. And **the offset is at least
partly instrumental**: the residual from the pre-registered law runs
**−0.91 deg/day at μ 0.2–0.3 to +0.27 at μ 0.9–1.0**, a swing of ~1.2 deg/day
locked to emission angle. A footprint eroded at the limb drags its centroid,
and the observers circulate at exactly the Carrington rate.

> **For W6.** `allen` and `howard` differ by **0.114 deg/day at the equator**
> and by **0.008 by |lat| 30**, so a sunspot-versus-plage drift comparison is
> separable only near the equator. The μ-dependent systematic above is **ten
> times larger than that separation**. W6 must remove it before comparing
> rates, or the comparison measures the limb.
>
> **And `allen` is not a sunspot law here.** sunpy documents it as Allen's
> *Astrophysical Quantities*. Calling it the sunspot rate without re-reading a
> sunspot paper would repeat defect D24 exactly. Registering a fifth law is a
> pre-registration, not an edit.

![t04](../../output/figures/w5/t04_drift_profile_light.png)

---

## 5. What the tracker's own events are locked to

The detected footprint breathes with emission angle (D20 / hazard H1), so the
probability of a gap, a split or a death may be locked to three sub-observer
longitudes that rotate at the Carrington rate. **Nothing upstream looked at
this**: the pre-registered gate was scored on detection counts.

| event | n | m = 3 share | σ_Poisson | total modulation | σ total |
|---|---:|---:|---:|---:|---:|
| all detections | 59 013 | 0.601% | 0.24 | 6.57% | 2.66 |
| **birth** | 4 175 | **14.919%** | **1.61** | 26.27% | 2.83 |
| in merge | 13 896 | 8.130% | 1.60 | 17.30% | 3.40 |
| death | 4 466 | 7.761% | 0.86 | 25.08% | 2.79 |
| in split | 14 497 | 5.163% | 1.04 | 14.12% | 2.83 |
| gap closed | 2 107 | 5.297% | 0.41 | 24.80% | 1.90 |

**Births are the most observer-locked event**, at 25× the m = 3 share of the
detections they come from.

**Read the figure's wiggle carefully: most of it is not m = 3.** Every panel
shows visible structure, and the total modulation column says it is real
(2–3σ). But the hazard is specifically three-lobed, because three observers
circulate at the Carrington rate, and the mode decomposition separates the
two cleanly:

| | m = 1 | m = 2 | **m = 3** | m = 4 |
|---|---:|---:|---:|---:|
| all detections | 0.0443 | 0.0401 | **0.0060** | 0.0090 |
| birth | 0.1175 | 0.0931 | **0.1492** | 0.0612 |

For **detections** the modulation is m = 1 and m = 2 with m = 3 an order of
magnitude smaller — a large-scale asymmetry, not an observer lock. For
**births** m = 3 is the *largest* mode. So the detections the catalogue is
built from are not three-lobed, and the tracker's decision to call something
new is.

**This decides nothing, and the table records `decides = False`.** The
pre-registered gate was stated on detection counts and its verdict is
settled; re-scoring a different quantity against `gate_max_sigma` would be a
second bite at a pre-registered criterion (conventions §9). It is a selection
effect handed to W9, exactly as W4 handed on the σ-threshold's activity
dependence.

![t05](../../output/figures/w5/t05_event_longitude_light.png)

---

## 6. Far-side survival: the pre-registered statistic is vacuous

**Read this before quoting any survival number from W5.**

`survived_transit` is `n_far_side_transits > 0`, and a transit is *defined* as
a maximal far-side run with a near-side node on **both sides inside one
track**. A transit therefore cannot exist unless identity already carried
across it. The column reads **1.0000** under both policies — 53 tracks under
`strict`, 216 under `dominant_parent` — and no arrangement of the data could
make it anything else. **This is defect D26.**

The failures it ought to count produce no transit at all: a region whose
identity breaks at the limb simply ends a track, and its far-side detections
become a different one.

The column is kept verbatim — the pre-registration names it, and a
measurement is not deleted for being inconvenient. Beside it W5 publishes the
raw material a real denominator needs:

| | strict | dominant_parent |
|---|---:|---:|
| far-side entries | 813 | 1005 |
| far-side returns | 804 | 991 |
| continuity | **0.9889** | 0.9861 |
| tracks ending on the far side | 8850 | 4598 |
| …of those, truncated by the series end | 13 | 13 |

**These still condition on the crossing having succeeded** — an entry needs a
near-side node followed by a far-side node *in the same track*. They bound the
tracker's continuity, which is real and useful. They are not a measurement of
whether an active region survives a far-side passage.

> **A non-vacuous survival denominator requires changing
> `preregistered.tracker.survival_definition`. That is a pre-registration
> decision, not an edit, and it is the PI's.** OUTLINE assigns the Headline A
> claim to W10 regardless.

![t06](../../output/figures/w5/t06_far_side_transits_light.png)

---

## 7. The near-side-blinded control

Re-tracking with the far side blanked — what a ground-based catalogue sees —
measures the degeneracy ButterflAI 2.0 called structural.

| population | tracks | identities minted | mean | median | max | split |
|---|---:|---:|---:|---:|---:|---:|
| all tracks | 11 375 | 11 575 | 1.018 | 1 | 4 | 1.66% |
| **completing a far-side passage** | **53** | **111** | **2.094** | 2 | 3 | **100%** |

Both are reported and neither may be quoted alone. Over every track the number
is dominated by short-lived regions that never leave the near side, which
blinding cannot split. The degeneracy is *about* the regions that complete a
passage, and **every one of those would be recorded as two or more separate
regions** from Earth alone.

This is a **tracker characterisation**, not Headline A.

![t07](../../output/figures/w5/t07_blinded_control_light.png)

---

## 8. Is the lineage any good

No ground truth exists for the real series, so: score what can be scored, and
measure self-consistency for the rest.

| check | result |
|---|---|
| **the fixture, with designed merge and split** | **TRA = 1.0000**, AOGM 0.0 of 294.5; 0 false negatives, 0 false positives, 0 node splits |
| **time reversal, the real series** | forward 60 365, reverse 60 364, **agree 60 345, Jaccard 0.99935** |
| cadence decimation to 24 h | 18 509 → 10 649 tracks, ratio **0.5753** |

AOGM/TRA is the Cell Tracking Challenge metric, the only published one that
scores split errors (OUTLINE W8). Mutual maximum overlap is symmetric, so a
correct implementation must give the same edges backwards; the 20 forward-only
edges out of 60 365 are the measured defect rate, and gap closing — which
looks forward only — is the asymmetric part.

![t09](../../output/figures/w5/t09_lineage_scores_light.png)

---

## 9. The fragmentation question, answered

[`docs/notes/fragmentation.md`](../notes/fragmentation.md) parked this for W5:
is a blended EUV envelope one region or two? **6703 recovered KMAS group-days
sit in a baseline object, 3133 of them (46.74%) in one holding ≥ 2 groups** —
reproducing W4's independently measured 0.4674.

**Reading A — blended envelopes live more eventful, shorter lives.**

| | n | nodes in a merge | in a split | track length |
|---|---:|---:|---:|---:|
| blended (≥ 2 groups) | 3133 | **0.4595** | **0.4373** | **3** |
| single-group | 3570 | 0.2509 | 0.2357 | 9 |

**Reading B — a tighter threshold does separate them.** Of the 654 blended
baseline objects the promoted detector still finds, **72.17% resolve into two
or more separate promoted tracks**; 27.83% remain one.

**Both readings point the same way: the single label was hiding two objects.**

**This selects nothing.** It picks no detector and moves no cell (hard rule 8,
decision D4). **Lifetimes are deliberately not compared**: defect D6 has KMAS
reusing `group_id` across physically distinct groups, which sits exactly on
the lifetime axis. Implementing a splitting rule would make the note a
pre-registration and require the W3b gate to be re-earned — a decision, not an
edit.

![t08](../../output/figures/w5/t08_blending_in_tracks_light.png)

---

## 10. Pre-registration and hashes

`preregistered.tracker` is a new block, deliberately separate from
`preregistered.tracking`: that one records the PI's *choice of catalogue*,
this one records *how to track*. Conventions §9 is the precedent — each
decision gets its own constant, so re-deciding one restamps only what depends
on it.

`TRACK_SECTIONS` adds `preregistered.rotation_laws`, `reference_rotation` and
`rotation_frame`. Before W5 those three were in **no section hash at all**,
which was correct while nothing read them; W5 is the first reader, and leaving
them out would key the tracks on a hash not covering something the tracker
reads — the converse of D23.

- Editing `preregistered.reference_rotation` moves **only** the track hash
  (verify check 16): not detect, not upgrade, not promotion, not photometry.
- Editing the tracker block does **not** restamp W4 — 2446 detection shards
  stay valid when W5 changes its mind.
- The label cubes key on **W4's** `work_hash_for(detector)`, the lineage on
  W5's `work_hash_track()` (verify check 13). Keying stage 1 on the tracker
  hash would be D23 exactly.

Keys: detect `edf5874a`, upgrade `f277d62c`, promoted `e83b7071`, track
`e406c120`. **W4's sanctioned disagreement is re-asserted, not tidied away**
(verify check 11): `promoted` still reads true, the promoted detector is still
`adaptive`, stage 5's manifest still records PROMOTE, and
`tracking.revokes_promotion` is still false.

---

## 11. Defects found in W5

| | |
|---|---|
| **D26** | the pre-registered survival statistic cannot fail — §6 above |
| **D27** | an empty label is not an object; a *clipped* label map breaks the contiguous-numbering invariant and made phantom NaN nodes. The blinded control read **25 identities per region** before the fix and **2** after |
| **D28** | inverse-variance weighting by a formal OLS error is wrong on 3-point fits and looks precise while being wrong — neighbouring latitude bins at +1.249 and −1.937 deg/day with error bars of ±0.010 |

D27 and D28 are fixed. D26 is reported and kept.

---

## 12. What W5 did not do, deliberately

The KMAS cross-link into the catalogue, the recurrence-linkage table, the
sunspot-likelihood score, and **the sunspot-versus-plage drift comparison
itself** (W6 — W5 emits the per-track columns and states, in §4, both where
the two rates are separable and the systematic that must be removed first);
the catalogue as a science product with a DOI (W7); NOAA/SRS validation and
published AOGM/TRA scoring of the real data (W8); the null (W9); the Headline
A and B claims, and the mechanism discriminator the drift profile feeds (W10).

No splitting rule is implemented. No fifth rotation law is registered. No rate
is described as a sunspot rate. **No pre-registered constant was changed to
make a number come out better** — in particular `merge_split_min_fraction`
stayed at 0.20 while §2 was measured, and tuning it is exactly the move the
pre-registration exists to prevent.
