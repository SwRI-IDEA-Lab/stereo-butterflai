# Scoping note: blended EUV regions, and what it would cost to split them

**Status: open question, deliberately parked until W5.** Nothing here is
implemented, pre-registered or decided. It is measured, so that when W5 has to
decide what an "object" is, the decision is made against numbers.

- Measured: 2026-12-15, during W4 stage 5, on the parity conditioned cube
- Reproduce: `python pipelines/probe_fragmentation.py --frames 60`
- Raw output: `data/detect/fragmentation_probe.parquet`
- Related: [`known_dirt.md`](../known_dirt.md) D25 · [`conventions.md`](../conventions.md) §9 ·
  [W4 report](../results/w4-detection.md) §6

## The observation

Nearly half the sunspot groups W4 recovers share their EUV object with another
group. From the W4 KMAS benchmark, over 43 410 verdicts:

| cell | recall | blended | mean groups per object |
|---|---|---|---|
| 1.6× / 4 deg² *(not licensed)* | 0.9646 | 0.5527 | 2.171 |
| 1.6× / 15 deg² | 0.9556 | 0.5579 | 2.182 |
| 1.9× / 4 deg² | 0.9472 | 0.4572 | 1.816 |
| **1.9× / 15 deg² (primary)** | **0.9265** | **0.4674** | **1.834** |
| 2.2× / 4 deg² | 0.9270 | 0.3938 | 1.641 |
| 2.2× / 15 deg² | 0.8915 | 0.4095 | 1.667 |

*blended* = the fraction of **recovered** groups that share their EUV object
with at least one other group.

Two things follow immediately. **The rung is already a fragmentation knob, and
a weak one**: 1.6× → 2.2× buys 0.164 of blending for 0.064 of recall. **The
area floor is not a knob at all**: 1.9×/4 and 1.9×/15 blend within 0.010 of
each other. Blending is topological, not a size effect, so no cell on the
pre-registered ladder reaches it.

## What each candidate change would cost

38 frames (of 60 sampled; one-observer frames skipped), 217 group-days, at the
primary cell. `area kept` is total detected area relative to the baseline's.

| method | obj/frame | recall | blended | area kept | median area |
|---|---|---|---|---|---|
| baseline (closing+opening 3×3) | 24.9 | 0.9171 | 0.5226 | 1.000 | 52.7 |
| no closing | 22.7 | 0.8710 | 0.4550 | 0.723 | 51.9 |
| 5×5 structuring element | 26.9 | 0.9309 | 0.5990 | 1.338 | 59.0 |
| seeded by 2.2× cores | 37.0 | 0.9078 | 0.3706 | 0.858 | 33.5 |
| **seeded by 2.5× cores** | 46.1 | 0.9078 | **0.2944** | 0.899 | 30.5 |
| seeded by 3.0× cores | 50.6 | 0.8848 | 0.1510 | 0.947 | 34.9 |
| h-maxima watershed, h = 0.5 | 33.4 | 0.1475 | 0.0000 | 0.233 | 19.0 |
| h-maxima watershed, h = 1.0 | 59.3 | 0.3088 | 0.0000 | 0.494 | 22.1 |
| h-maxima watershed, h = 2.0 | 71.1 | 0.5530 | 0.0167 | 0.796 | 27.3 |

**Hysteresis splitting is the only method that buys anything.** Keep the
footprint at the licensed rung; split it by its own cores at a higher multiple,
dividing at the intensity saddle between them. Seeding at 2.5× halves blending
(0.523 → 0.294) for **nine thousandths of recall**. The core level is built the
same relative way as the footprint's, so it inherits hard rule 2 rather than
introducing an absolute number.

**Dropping the closing step is a bad trade.** It loses 28% of total detected
area for 0.068 of blending, because closing is also filling interior holes, not
only bridging neighbours. Going the other way — a 5×5 structuring element —
merges more, as expected, which at least confirms the knob points the way the
morphology says it should.

**The h-maxima rows are a trap, and the reason `area kept` is in the table.**
They report blending near zero while destroying the footprint: at h = 0.5 they
keep 23% of the area and recall collapses to 0.15. Blending alone cannot tell a
split from a deletion. Any future splitting rule must be reported with a
conserved-area column beside it.

**Even the good rows leak area.** Seeding keeps 86–95%, because fragments fall
below the 15 deg² floor and are deleted. If this is ever implemented, the area
floor must be applied to the **footprint before the split**, not to the pieces
after it — otherwise splitting silently removes small active regions.

## Three constraints on ever acting on this

1. **It changes the detection rule**, so the W3b gate stops transferring
   verbatim. `verify_w4.py` check 7 — W4's objects *are* W3b's objects, 360
   comparisons, worst |area diff| 0.0e+00 — would go red by design, and the
   gate would have to be re-run. W4 stage 5 built the machinery that makes that
   cheap, so this is a cost, not a blocker.
2. **The core multiple may not be chosen from this table.** KMAS is near-side
   only and the near side rotates in Carrington longitude at exactly the
   Carrington rate — hazard H1's period. Picking a splitting parameter by
   minimising blending would let an observer-locked statistic define the
   detector, which is what hard rule 8 and PI decision D4 exist to prevent. Any
   rule must be pre-registered on its own grounds first; blending is then
   reported as an outcome, exactly as recall is.
3. **W5 pays for it.** 1.85× the objects means proportionally more split and
   merge events in a lineage graph whose entire subject is identity. Some of
   those events would be real structure; some would be a static plage envelope
   flickering between one label and two across consecutive frames.

## The question W5 actually has to answer

Blending may not be a defect. EUV 304 Å plage is genuinely more extended than
the sunspot groups inside it, and W4's 4.21 : 1 EUV-to-sunspot excess sits
inside the published 2–5×. Splitting to match KMAS would make the EUV catalogue
imitate a sunspot catalogue — a scientific choice, not a correction.

The thing to look at first is not this table but the tracks. **Does a blended
region track as one object?** If an envelope holding two sunspot groups is
stable across a disc passage, it is one EUV region with a complicated interior
and the catalogue is right as it stands. If it repeatedly splits and re-merges
frame to frame, the single label is hiding two objects and this note becomes a
pre-registration. That evidence does not exist until W5 produces tracks, which
is why nothing here is being decided now.

---

## Addendum, 2026-12-16: the promoted detector priced the question

W4's stage-5 promotion changed the primary detector to the adaptive
`μ + k·σ` rule at k = 3.0 / 15 deg², and its KMAS benchmark was re-run on the
promoted catalogue. The result bears directly on this note, so it is recorded
here rather than left in the W4 report alone.

| | baseline, 1.9× / 15 deg² | promoted, k = 3.0 / 15 deg² |
|---|---|---|
| recovered groups sharing an EUV object | 0.4674 | **0.1533** |
| most groups in one object | 8 | **5** |
| near-side recall | 0.9265 | **0.5292** |

**Raising the threshold unblends the catalogue, and the price is now known.**
The probe in this note found hysteresis splitting halving blending for about
nine thousandths of recall. The adaptive detector at k = 3 does better than
halve it — 0.4674 → 0.1533 — but costs recall 0.9265 → 0.5292. The two are
not the same instrument: the probe splits a licensed footprint by its own
cores and keeps the footprint's extent, while a higher threshold simply
erodes it, and erosion removes whole regions as well as the bridges between
them.

**This does not settle the question, and it narrows it in a useful way.** The
cheap route to unblending was never "threshold harder" — that was always
available and always cost completeness. What this note asks is whether an
object that contains two sunspot groups is one region or two, and that is
still a question about tracks, still unanswered, and still parked until W5
produces them.

One thing has changed: W5 now has **two** catalogues with measured and very
different blending. If a blended region in the baseline catalogue corresponds
to two separate, separately-tracking regions in the promoted one, that is
evidence the single label was hiding two objects — obtainable without
implementing any splitting rule at all, and without letting a near-side
statistic choose a detector (hard rule 8, decision D4).

---

## W5's verdict (2026-12-16): the single label was hiding two objects

The question this note parked — *is a blended EUV envelope one region or
two?* — now has tracks to answer it with, and **both independent readings
point the same way.** Full numbers in
[the W5 report §9](../results/w5-tracking.md).

**6703 recovered KMAS group-days sit in a baseline object; 3133 of them
(46.74%) in one holding ≥ 2 groups** — reproducing W4's independently
measured 0.4674 through an entirely different code path.

**Reading A — blended envelopes live more eventful, shorter lives.** A
blended object spends **0.4595** of its nodes in a merge and **0.4373** in a
split, against **0.2509 / 0.2357** for a single-group object, and its track is
**3 nodes long against 9**. An envelope containing two sunspot groups is not a
stable region that happens to be large; it is a region that keeps coming apart
and re-forming.

**Reading B — a tighter threshold separates them.** Of the 654 blended
baseline objects the promoted adaptive detector still finds, **72.17% resolve
into two or more separate, separately-tracking promoted tracks.** Only 27.83%
remain a single promoted track.

That is the test this note's addendum proposed, run exactly as proposed: no
splitting rule implemented, and no near-side statistic allowed to choose a
detector.

### What this does and does not license

**It does not change anything by itself.** It picks no detector and moves no
cell (hard rule 8, decision D4). The PI's 2026-12-16 choice to track the
baseline catalogue stands, and the promotion verdict stands.

**Lifetimes are deliberately not compared.** Defect D6 has KMAS reusing
`group_id` across physically distinct groups, which sits exactly on the
lifetime axis — so the one comparison that would look most decisive is the
one that cannot be trusted.

**What it changes is the standing of the question.** Before W5 this was a
suspicion supported by a probe that split footprints by their own cores.
After W5 it is a measurement in track space, from two directions, on the
instrument of record. **Implementing a splitting rule would make this note a
pre-registration and require the W3b gate to be re-earned on the split
catalogue.** That is a decision for the PI, and it is now a decision with
evidence behind it rather than a hunch.
