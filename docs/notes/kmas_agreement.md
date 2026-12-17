# Where the sunspot record and the EUV catalogue disagree

**A diagnostic, not a pre-registration.** `pipelines/probe_kmas_agreement.py`
sits outside the hashed stage chain with the same standing as
`probe_fragmentation.py` and `probe_splitting_signals.py`: keyed on nothing,
read by nothing, `config/project.yaml` untouched. `verify_w4.py` 50/0,
`verify_w5.py` 37/0 and `verify_w6.py` 48/0 still pass — it staled nothing.

**It selects nothing, and this note is the wrong place to look for a
recommended cell.** KMAS is near-side only and the near side rotates in
Carrington longitude at exactly the Carrington rate — hazard H1's period. A
cell, a rung or a splitting threshold chosen to maximise agreement here would
be chosen by an observer-locked statistic, which is what hard rule 8 and PI
decision D4 forbid, and it would write an m = 3 term into the object
definition that Headline B exists to measure. Every number below is an
**outcome** to report after a rule is pre-registered on other grounds.

## 0. The question, and the three ways agreement fails

Asked by the PI on 2026-12-16: what would maximise agreement between the
sunspot record and the EUV catalogue? Agreement fails in three directions and
only two of them are defects, so they are measured apart.

| | at the product cell | is it fixable? |
|---|---|---|
| **too coarse** — one EUV object holds ≥ 2 sunspot groups | **46.75%** of recovered group-days | yes; §2 |
| **missed** — a near-side group with no EUV object | **5.66%** (recall 0.9434) | half of it; §1 |
| **excess** — more EUV objects than sunspot groups | 4.21 : 1 | **no, and you would not want to**: 304 Å plage without a sunspot is real structure, and the ratio sits inside the published 2–5× |

## 1. D29 is load-bearing, and it is a quarter of the misses

The benchmark tables were written before W6's repair and still carry the 131
phantom group-days at Carrington (0, 0). They are never recovered, so they
would have been **131 of 533** apparent misses — a quarter of §1's subject,
all at one Carrington-fixed longitude. They are removed by the **conjunction**
(`lat == 0 AND lon == 0 AND area == 0`), which the probe shows is unique in
this window where no single field is: `lat == 0` alone catches 133,
`lon == 0` alone 133, `area == 0` alone exactly 131. The count reproduces the
repaired table's `is_no_group_marker` and the recall reproduces W6's
correction to four decimals, **0.9265 → 0.9434 on 7235 → 7104 group-days**.

One phantom *was* recovered — the point (0, 0) happened to fall inside a real
EUV object on one frame. That is the hazard in miniature.

### 1a. Half the misses are small, half are faint

Of **402** missed group-days at `1.9× / 15 deg²`, 397 sit on pixels with data
(5 are on no-data pixels, a coverage property, not a detection failure). The
conditioned contrast is read at the group's own pixel and compared with that
frame's own `1.9×` level, measured on the field (`reference=None`, per D17 —
the conditioned band median is ≈ 0.78, not 1.0):

| | n | share | |
|---|---:|---:|---|
| **above** the rung — bright enough, lost to the area floor or just outside a footprint | 199 | 50.1% | **small** |
| **below** the rung — no rung on this ladder would have found it | 198 | 49.9% | **faint** |

The two halves are different objects. Median corrected KMAS area: recovered
**95.0**, missed-and-small **7.8**, missed-and-faint **26.9**. The small ones
are genuinely tiny sunspot groups; the faint ones are a factor 3 larger and
still produce no 304 Å excess — a **sunspot group with no EUV counterpart**,
which is a physical statement, not an instrumental one.

**It is not a limb effect.** Median μ to the winning observer is **0.818 for
the missed against 0.784 for the recovered** — the misses sit *closer* to disc
centre. That is consistent with W6's flat-in-μ recall (0.8837–0.9579).

### 1b. The ceiling is +0.041, and it costs blending to reach

Crossing §1a's cut with "is this group-day recovered at any looser cell of the
pre-registered ladder?":

| | no looser cell reaches it | some looser cell does |
|---|---:|---:|
| **below the rung (faint)** | **111** | 87 |
| **above the rung (small)** | 14 | 185 |

**111 group-days — 28.0% of the misses, 1.56% of all 7104 — are unreachable by
the entire pre-registered ladder.** So the most that loosening could ever buy
is **0.9844** recall against the product cell's 0.9434: a ceiling **+0.041**
away. §2 is what that costs.

## 2. The trade-off, both ladders

![the KMAS agreement ladder](../results/figures/w6b/s10_kmas_agreement_light.png)

`one_to_one` = recall × (1 − blending): the share of near-side sunspot
group-days that got an EUV object **and** did not have to share it. It is
reported for all twelve cells **precisely so that no one cell can be presented
as the answer**. It is descriptive. It is not an objective function, and it is
the most attractive nuisance in this note.

| detector | cell | licensed | recall | blending | 1:1 | mean groups | median deg² alone | blended |
|---|---|---|---:|---:|---:|---:|---:|---:|
| baseline | 1.6× / 4 | **no** | 0.9817 | 0.5531 | 0.4388 | 2.171 | 174.0 | 753.2 |
| baseline | 1.6× / 15 | yes | 0.9730 | 0.5580 | 0.4300 | 2.182 | 178.4 | 753.2 |
| baseline | 1.9× / 4 | yes | 0.9645 | 0.4572 | 0.5235 | 1.816 | 116.0 | 474.8 |
| **baseline** | **1.9× / 15** ← product | yes | **0.9434** | **0.4675** | 0.5024 | 1.834 | 123.0 | 474.8 |
| baseline | 2.2× / 4 | yes | 0.9441 | 0.3938 | 0.5724 | 1.641 | 87.0 | 342.8 |
| baseline | 2.2× / 15 | yes | 0.9079 | 0.4095 | 0.5362 | 1.667 | 93.6 | 342.8 |
| adaptive | 2.5× / 4 | yes | 0.7407 | 0.1693 | 0.6153 | 1.219 | 36.6 | 109.6 |
| adaptive | 2.5× / 15 | yes | 0.6244 | 0.2000 | 0.4996 | 1.258 | 45.4 | 111.1 |
| adaptive | 3.0× / 4 | yes | 0.6764 | 0.1238 | 0.5926 | 1.154 | 31.0 | 97.8 |
| **adaptive** | **3.0× / 15** ← promoted | yes | **0.5390** | 0.1533 | 0.4564 | 1.191 | 39.7 | 98.0 |
| adaptive | 3.5× / 4 | yes | 0.6164 | 0.0987 | 0.5556 | 1.121 | 27.2 | 86.0 |
| adaptive | 3.5× / 15 | yes | 0.4652 | 0.1289 | 0.4053 | 1.158 | 36.2 | 86.7 |

**The two detectors occupy disjoint regions of the plane** and neither
dominates: the baseline ladder lives at recall 0.91–0.98 and blending
0.39–0.56, the adaptive ladder at recall 0.47–0.74 and blending 0.10–0.20.
No cell of either reaches both corners, which is the whole content of the
PI's question.

**Blended objects are four times larger** than unblended ones at the product
cell — 474.8 deg² against 123.0 — and the ratio holds along the whole baseline
ladder. Blending is a property of large envelopes, which is what Arm A's
saddle result predicts and what a splitting rule would act on.

**`2.2× / 4 deg²` is measured and must not be read as a recommendation.** It
reads recall 0.9441 against the product cell's 0.9434 with blending 0.3938
against 0.4675 — the same recall, seven points less blending. It is a cell of
the pre-registered ladder, it is licensed, and nobody has occupied it. It is
also exactly the kind of observation D4 exists to stop being acted on: a cell
re-picked on a near-side statistic after the fact. Recording it here is the
correct handling; moving to it would need a pre-registration whose grounds are
not this table, and would force the W3b gate and KMAS recall to be re-measured.

## 3. Three cross-checks the probe did not write

Each comes from a different path — W4 re-detects from the cube, W6 reads
stored label maps through the track sets, this probe reads the stored
benchmark shards:

| quantity | here | published | |
|---|---:|---:|---|
| baseline 1.9×/15 blending | 0.4675 | 0.4674 (W4) / 46.79% (W6) | ok |
| baseline 1.9×/15 recall | 0.9434 | 0.9434 (W6) | ok |
| adaptive 3.0×/15 recall | 0.5390 | 0.5390 (W6) | ok |

## 4. What this does and does not license

**Does**: it sizes both failure directions on a common denominator; it shows
the miss is half area-limited and half genuinely spotless-in-EUV; it bounds
what loosening can buy at +0.041 recall; and it shows blending is carried by
large envelopes, which is the object a saddle rule would split.

**Does not**: name a cell, name a threshold, or support a change of operating
point. The splitting rule the PI wants should be calibrated on the
**different-envelope control** of `probe_splitting_signals.py` — pairs known
to be separate, matched on separation and μ, with no sunspot information in
the loop — and the agreement numbers in this note then reported as its
outcome. See [splitting_signals.md](splitting_signals.md) §3 for Arm A, whose
saddle separates at AUC 0.9835, and its §8 for why no rule may be chosen by
minimising blending.

## Reproduce

```bash
conda activate stereo-bfly
python pipelines/probe_kmas_agreement.py     # sections 0-2, three cross-checks
python pipelines/make_splitting_figures.py   # s10
```
