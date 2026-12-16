# Results: W4 — detection, and the catalogue on the restricted ladder

- Spec: [`OUTLINE.md`](../../OUTLINE.md) §4 (the W4 line), §6 (KMAS), §3 (hazard H1)
- Branch: `w0-scaffolding`
- Previous report: [`w3b-brightness-dependent-gate.md`](w3b-brightness-dependent-gate.md)
- Pre-registration: commit `c6e18a3`, *"W4: pre-register the restricted ladder,
  the KMAS rules and the upgrade"* — the licensed cells, the primary cell, the
  KMAS match rule with `may_select: false`, and the upgrade's own ladder and
  promotion rule were all committed **before** any W4 stage was run against the
  full cube. The gate threshold (`gate_max_sigma = 1.0`) was **not** touched.

> **Every number below is printed by `pipelines/w4_report_numbers.py` or
> `pipelines/verify_w4.py`**, both committed, both runnable against the
> products, and `verify_w4.py` check 13 fails if any bolded number here is
> not. Figures are referred to by code (`h01`–`h05`, `h08`), which is also
> their filename under [`figures/w4/`](figures/w4/). The light variant is
> embedded below; a `_dark` version of each sits beside it in that
> directory. `h06`, `h07` and `h09` belong to stage 5 and the promotion.

> ### The catalogue exists, and the W3b gate applies to it — measured, not assumed.
>
> PI decision D1 licensed W4 to harden the provisional detector rather than
> replace it, on the grounds that the gate's verdict would then transfer
> *verbatim*. That is a claim about objects, so it is checked against objects:
> W4's detections are compared with W3b's own shards, frame by frame and cell
> by cell. **360 (frame, cell) comparisons, worst |area difference|
> 0.0e+00.** The detection rule did not change; everything around it did.
>
> **735 872 detections** over 2446 frames and six ladder cells, with the
> excluded cell kept and flagged rather than deleted. Near-side recall against
> KMAS is **0.9265** at the primary cell, and **nearly flat in emission
> angle** — which is the completeness curve W9's selection function needs.

> ### Stage 5 ran the gate on a published detector, and the verdict is PROMOTE.
>
> The pre-registered upgrade — a per-frame adaptive threshold `μ + k·σ` over
> `|lat| ≤ 60°` — passes the gate in **6 of 6** cells against the baseline's
> **5 of 6**, with signal recovery **6 of 6**. The promotion rule was
> committed before the run, so this is a verdict and not a choice. The
> promoted catalogue is `detections_w4_adaptive_parity.parquet`,
> **220 039** detections, primary cell **k = 3.0 / 15 deg²**,
> **24 212** objects at **9.9** per frame. **The baseline catalogue is kept**,
> because it is the evidence behind the gate transfer above.
>
> **Two things about that verdict are said here rather than buried.** First,
> the re-read the plan required found the method attributed to the wrong
> paper (**defect D24**): `μ + k·σ` with k = 3 for 304 Å is Jha et al.,
> **arXiv:2609.00225** §IV.1, not Hamada et al. 2024, which states no
> multiplier. Second, **σ = frac_m · √(N / n_bins) exactly**, so a detector
> that finds fewer objects lowers σ mechanically — and the adaptive primary is
> **0.410** of the baseline's object count. The decomposition is printed, both
> factors are shown separately, and the promotion is argued on `frac_m` and on
> recovery, which a smaller catalogue cannot fake (§9).

> ### And the promotion has a price, measured rather than assumed: completeness.
>
> KMAS near-side recall was re-measured on the promoted catalogue, because
> recall belongs to a detector and not to the data. At its primary cell the
> promoted detector recovers **0.5292** of near-side sunspot groups against
> the baseline's **0.9265** on the *same* **7235** group-days — and **every**
> adaptive cell is less complete than **every** baseline cell, the loosest
> (**0.7273**) falling below the strictest baseline one (**0.8915**).
>
> The curve is still **nearly flat in emission angle** (**0.4419**–**0.5512**),
> so it is a usable selection function; it is simply a much lower one. Blending
> falls with it: **0.1533** of recovered groups share their EUV object against
> the baseline's **0.4674**, which is the fragmentation question of
> [`notes/fragmentation.md`](../notes/fragmentation.md) answered as a side
> effect, at a cost that note never had to price.
>
> **This does not revise the verdict**, and it must not: the promotion rule was
> pre-registered on the gate and recovery, KMAS selects nothing (hard rule 8,
> decision D4), and the promoted primary was fixed before this number existed.
> What it licensed was an explicit decision, and the PI has taken it:
> **W5 tracks the baseline catalogue** (2026-12-16, on completeness, §11).
> The promotion stands unaltered beside it — a gate decided one, the PI
> decided the other, and `verify_w4.py` check 19 fails if either record is
> edited into agreement with the other.

## Summary

| Question | Answer |
|---|---|
| Does the W3b gate transfer to this catalogue? | **Yes, and it is measured.** W4's objects *are* W3b's objects: **360** (frame, cell) comparisons over 60 frames, worst \|area diff\| **0.0e+00** (§7) |
| How big is the catalogue? | **735 872** detections over **2446** frames, **48** Carrington rotations (**2106**–**2153**), six cells. Primary cell: **59 013** objects, **24.1** per frame (§3, §4) |
| Does it agree with anything measured before this code existed? | **Yes.** Scoping measured **22** objects/frame at native FITS resolution, same rung and floor; W4 gets **24.1**, a ratio of **1.10×**. Conditioning flattens the limb, so slightly *more* regions clear a relative threshold (§7) |
| Is the threshold ever absolute? | **No.** Measured per frame from the field's own band median: **1.767** median, range **1.701**–**1.783**, implying a band median of **0.9299** and emphatically not 1.0 (defect D17) (§3) |
| How many objects does longitude wrap actually affect? | **2411** at the primary cell, **4.09%** — the objects constant padding would split in two. Over all six cells, **18 948** of **735 872** (**2.57%**) (§4) |
| Did the one-observer wedge mask matter? | **Yes, and it would have invented objects.** It removed **38 262**, **5905** and **4741** *finite* pixels on the three flagged frames — defect D15 again. Frames kept, never dropped (§3) |
| Is the restriction visible in the product? | **Yes.** 1.6× / 4 deg² is detected and written with `licensed = False` across all **274 387** of its rows, and excluded from `primary`. Deleting it would make the W3b restriction unauditable in W8 (§4) |
| Does the catalogue mean one thing? | **Yes, enforced on write.** `primary` selects exactly one cell (**59 013** rows); a schema validator refuses a tampered `licensed` flag, a second primary cell, an object below its own floor, an unknown cell, or an empty table (§4) |
| **What does KMAS say about recall?** | **0.9265** at the primary cell over **7235** distinct group-days, falling from **0.9646** (loosest cell) to **0.8915** (strictest) exactly as a ladder should (§6) |
| **Does recall degrade toward the limb?** | **Barely, and not monotonically**: **0.8837**–**0.9387** across five μ bins, with the *lowest* values at the two extremes. Nearly flat is the result, and it is reported, not smoothed (§6) |
| Can KMAS move the operating point? | **No, structurally.** The primary was pre-registered by gate margin before any recall number existed; the benchmark reads the *cube*, not the catalogue; and a test fails if any catalogue-writing module so much as names the KMAS config key (§6) |
| Is the EUV-to-sunspot excess a false-positive rate? | **No, and this is the most inviting wrong conclusion in W4.** **24.1** EUV objects/frame against **5.73** sunspot groups/frame is **4.21 : 1**, inside the published 2–5× (§6) |
| Do KMAS and this project agree on Carrington longitude? | **Yes, and it was checked rather than assumed.** **99.16%** of group-days fall within 90° of our SPICE sub-Earth longitude, p99 separation **85.5°** (§7) |
| **Did the pre-registered upgrade pass its gate?** | **Yes, 6 of 6 cells**, σ_Poisson **0.07**–**0.31**, recovery **6 of 6** (**0.77**–**1.20**). The baseline passed 5 of 6. **VERDICT: PROMOTE** (§9) |
| Was the upgrade's source what the plan said it was? | **No — defect D24.** The re-read found `μ + k·σ`, k = 3 for 304 Å, is **arXiv:2609.00225** §IV.1 (Jha et al.), not Hamada et al. 2024. Reported, not quietly corrected (§9) |
| Is the gate margin evidence about the systematic? | **Partly, and the rest is counting.** σ = frac_m·√(N/n_bins); the adaptive primary holds **0.410** of the baseline's objects, so √N contributes **0.641** of the **0.369** net ratio and frac_m **0.576** (§9) |
| What does the promoted catalogue contain? | **220 039** detections, six cells, all licensed. Primary **k = 3.0 / 15 deg²**: **24 212** objects, **9.9**/frame, median area **35.2** deg², **418** straddling 0/360 (**1.73%**) (§9) |
| **What does the promotion cost in completeness?** | **A lot, and it is measured.** Promoted primary recall **0.5292** against the baseline's **0.9265** on the same **7235** group-days; every adaptive cell is below every baseline cell (**0.7273** at its loosest against **0.8915** at the baseline's strictest) (§9) |
| Is the promoted completeness curve usable? | **Yes — flat, just lower**: **0.4419**–**0.5512** across five μ bins, the same shape as the baseline's (§9, `h09`) |
| Did the stricter detector unblend the regions? | **Yes, substantially.** **0.1533** of recovered groups share their EUV object against the baseline's **0.4674** — the fragmentation question answered as a side effect (§9) |
| **Which catalogue does W5 track?** | **The baseline**, 1.9× / 15 deg², parity ε — PI decision of 2026-12-16, taken on completeness (**0.9265** against **0.5292**). It does **not** revoke the promotion, which still reads `promoted: true` / `adaptive`; `revokes_promotion` is validated false (§11) |
| Does promoting destroy the baseline? | **No, and config forbids it.** `keep_baseline_catalogue` is validated true; both catalogues sit side by side, on different resume keys (§9) |
| Does a width-based threshold import a drift? | **Yes, and it is measured.** σ_field rises **+24.7%** over **3.54** yr while the quiet Sun falls **−17.2%** — opposite directions. The threshold is also activity-dependent (**+3.2%** quiet third → active third) where the baseline's is **+0.1%** (§9) |
| Was anything verified against things W4 did not write? | **50 checks, 0 failed**, plus 267 tests (§7) |
| Did anything run attached? | **No.** Every stage detaches and resumes per frame from fsync'd state: **4429 s** detection, **1360 s** benchmark, **7304 s** the gate, **1461 s** the promoted detection, **446 s** the promoted benchmark, **0 failed** in all five (§8) |

---

## 1. What was built

```
stereo_butterflai/
  detect/attributes.py      per-object measurements W5/W6/W9 need
  detect/qc.py              the wedge mask and per-frame detection QC
  catalog/schema.py         the detection-table schema, validated ON WRITE
  crosslink/kmas_reference.py  the KMAS group-day table, read-only
  crosslink/benchmark.py       nearest-frame assignment, containment, recall
  grid.py                   + lon_index / lat_index (world -> pixel, in ONE place)
pipelines/
  condition_cube_q.py       W4 stage 1: both conditioned_q cubes
  detect_frames.py          W4 stage 2: detect, attribute, QC, shard
  build_catalogue.py        W4 stage 3: re-hash, assemble, validate, manifest
  benchmark_kmas.py         W4 stage 4: near-side recall (recall only)
  run_w4.sh                 the whole chain, --detach / --status
  verify_w4.py              50 cross-checks against things W4 did not write
  w4_report_numbers.py      every number in this report
tests/  test_detect.py  test_catalogue.py  test_crosslink.py
```

Every stage runs through `harvest.runner` with `--detach`/`--status` and
resumes per frame from a `runstate.py` ledger.

### Two hashes, on purpose

This is hard rule 12 applied **per stage**, not per workstream:

| stage | keys on | because |
|---|---|---|
| `condition_cube_q.py` | `work_hash_q()` = **20df7e1e** | it materialises `conditioned_frame_q` and reads nothing in `detect:` |
| `detect_frames.py`, `benchmark_kmas.py` | `work_hash_w4()` = **edf5874a** | they do read the ladder and the area floors |

So editing the ladder re-runs detection **without** rebuilding the cubes, and
re-fitting ε rebuilds everything. W4 declared **nothing** stale upstream:
`ingest` **20866adf**, `geometry` **0a62e1f6**, `photometry` **ec88fabc**,
`photometry_q` **20df7e1e** are all unchanged, and every W1/W2/W3/W3b ledger
is current under them.

Getting this wrong is §10's first defect, and it was caught by the verifier
rather than by review.

## 2. Stage 1 — the conditioned_q cubes

The cube W3 left on disk carries the quiet-Sun ε that **failed** the gate.
W3b conditioned on the fly and materialised nothing, so there was no cube of
the field that passed. Stage 1 makes two:

| cube | ε | role |
|---|---|---|
| `euv304_condq_par_0p4.zarr` | **parity** — an even-rotation frame gets the odd-fit model and vice versa | **primary**: exactly what the gate scored |
| `euv304_condq_all_0p4.zarr` | the all-rotations model | robustness variant (decision D2) |

Both cover 2446 frames. Median contrast **0.9299** (parity) and **0.9302**
(all). ε was held flat on **4.99%** of pixels in the median frame, rising to
**11.20%** at the window ends — which reproduces W3's probe P4 through an
entirely different code path.

The out-of-sample split is real: **1245** even-rotation and **1201**
odd-rotation frames, and **0 of 2446** frames were conditioned by a model
that saw them.

The binding check is bitwise, not approximate: on 12 sampled frames per split
including all three one-observer frames, the stored cube equals what
`conditioned_frame_q` returns, **worst |diff| 0.000e+00**. The two splits are
genuinely different fields (worst |parity − all| **1.8515**) but agree to
**0.251%** in the median.

The W3 cube was **not** overwritten and **not** deleted. It is the field whose
failure is the first half of the story.

## 3. Stage 2 — detection

The detection *rule* does not change: double → close → open → label →
undouble (D12), cos(lat)-weighted area floor, threshold a multiple of the
field's own per-frame quiet-Sun statistic. That is the whole point of decision
D1. What W4 adds is everything around it.

**Thresholds are measured, never assumed.** `reference=None` throughout, so
`threshold_level` takes the field's own band median. At 1.9× the per-frame
threshold is **1.767** median over the range **1.701**–**1.783**, implying a
band median of **0.9299**. ε is normalised at disk centre, not at the band
median, so the pre-registered *policy* transfers and the *number* does not —
defect D17, and the reason a hard-coded 1.0 would have silently shifted every
cell.

**The one-observer frames are masked with their own cutoff, and it mattered.**
W2 §5 proved there is no single limb cutoff, so each frame uses its own:

| frame | missing observer | finite pixels removed |
|---|---|---|
| 2011-10-27 | Earth | **38 262** |
| 2012-03-25 | STEREO-B | **5905** |
| 2013-03-11 | Earth | **4741** |

*Finite*, not NaN — defect D15 a second time. But `h05` shows the three
frames are **not alike**, which the counts alone hide.

On **2011-10-27 the compositor wrote above-floor values across 38.7% of the
wedge** — **16.03%** of the entire map — and they are not the near-zero noise
W1 found: their p90 is **580.1** DN/s against **712.6** outside. Structured,
plausible, and in a region geometry says no observer saw. On 2012-03-25 and
2013-03-11 the same figure is **12.3%** and **12.0%**.

W4 cannot tell extrapolated from real there, so it masks, and the choice is
the conservative one in the direction that matters: W1 measured that trusting
such pixels set those frames' thresholds **25–34% too low**, whereas masking
costs at most a thin rim on three frames out of **2446**. All three are kept
and flagged, never dropped.

One detail `h05` makes visible and prose would not: on 2011-10-27 the
unobserved region is **two** gaps, not one. With Earth missing, STEREO-A and
B sit roughly 210° apart, so the union of their two hemispheres leaves a gap
on each side. A wedge mask that assumed one contiguous region would have been
wrong on this frame.

![h05](figures/w4/h05_one_observer_wedges_light.png)

**Per-frame QC**: **443** of **2446** frames carry a flag — **440**
`one_object_dominates` and **3** `wedge_masked`. Flagged and kept. A frame
where one object holds more than 35% of the detected area is visible rather
than averaged in; whether that is a real large region or a merge failure is a
question for W5, which is why the flag exists instead of a cut.

**Scale**: **735 872** object rows across six cells, **2446** frames, **48**
Carrington rotations **2106**–**2153**, in **4429 s** detached with **0
failed**.

`h01` — one frame with every ladder cell drawn on it. The pixel sets are
nested because closing and opening are monotone; the object identities are
not, which is why each cell is detected and stored separately.

![h01](figures/w4/h01_detected_frame_light.png)

`h02` — counts and total area per rotation at every licensed cell, with the
quiet-Sun level the thresholds are measured against beneath them.

![h02](figures/w4/h02_counts_in_time_light.png)

`h03` — the area distribution per cell, and where each floor bites.

![h03](figures/w4/h03_area_distribution_light.png)

## 4. Stage 3 — the catalogue

`output/catalog/detections_w4_parity.parquet`, one row per (frame, cell,
object), 25 columns. Every one of the **2446** shards was re-hashed against
its ledger row before being read: **0** mismatches.

### Validated on write, not on read

Validating on read is the wrong end: a catalogue that is wrong on disk has
already been copied, cited and tracked by the time anyone reads it strictly.
`catalog/schema.py` refuses, at write time:

- a `licensed` flag that disagrees with the pre-registered ladder;
- more or fewer than exactly one `primary` cell;
- an object below its own cell's area floor;
- a cell that is neither licensed nor excluded;
- an empty table.

All five were exercised against deliberately tampered tables, and `primary`
selects exactly one cell: **59 013** rows at 1.9× / 15 deg².

### The restriction is in the product

1.6× / 4 deg² failed the W3b gate at 1.60σ. It is detected anyway and written
with `licensed = False` across all **274 387** of its rows, excluded from
`primary`. Deleting it would make the restriction invisible in the product and
unauditable in W8; keeping it unflagged would let a statistic default to it.

### The wrap measurement

OUTLINE §4 notes that longitude wrap-around is unaddressed across the entire
literature, so circular padding here is a small, genuine contribution. This is
its size: at the primary cell **2411** objects — **4.09%** — straddle
Carrington 0/360. Over all six cells, **18 948** of **735 872** (**2.57%**).

Those are the objects that constant padding, as chosen by Illarionov et al.
2020, would split into two.

**The fraction rises *with* the area floor, not against it** — **1.99%** and
**2.10%** at the 4 deg² floor against **4.76%**, **4.09%** and **3.43%** at
15 deg². A higher floor keeps only the larger objects, and larger objects
span more longitude, so more of them cross any given meridian. At the primary
cell a straddling object's median area is **134.7** deg² against **50.2** for
the rest, and its mean longitude extent **23.2°** against **16.9°**.

So constant padding does not lose a random 4%: it **halves the largest
regions in the catalogue and doubles their count**, which is precisely the
population an active-longitude statistic is most sensitive to.

![h04](figures/w4/h04_wrap_light.png)

## 5. The sensitivity report

The five licensed cells are not a ladder to pick from after the fact. The
primary is fixed in config before any of this was looked at.

| cell | licensed | N | per frame | per rotation | median area | p90 area | ε-flat |
|---|---|---|---|---|---|---|---|
| 1.6× / 4 deg² | **False** | **274 387** | **112.2** | **5716** | **7.8** | **77.3** | **9.69%** |
| 1.6× / 15 deg² | True | **75 672** | **30.9** | **1576** | **44.0** | **428.3** | **11.05%** |
| 1.9× / 4 deg² | True | **161 247** | **65.9** | **3359** | **9.3** | **128.2** | **11.13%** |
| **1.9× / 15 deg²** | **True (primary)** | **59 013** | **24.1** | **1229** | **51.5** | **345.9** | **11.86%** |
| 2.2× / 4 deg² | True | **115 275** | **47.1** | **2402** | **11.6** | **140.1** | **11.73%** |
| 2.2× / 15 deg² | True | **50 278** | **20.6** | **1047** | **51.7** | **275.6** | **12.38%** |

Two things worth reading off this table. The ε-extrapolated fraction rises
monotonically with the rung, from **9.69%** to **12.38%** — brighter objects
sit at higher μ where the fit was capped, so the strictest cells lean hardest
on flat-extended ε. And the median area at the 4 deg² floor (**7.8**–**11.6**
deg²) is close to the floor itself, meaning those cells are dominated by
objects near the detection limit. That is the expected shape, and it is also
why the 4 deg² cells are the ones the gate found hardest.

## 6. Stage 4 — KMAS near-side recall

**Recall only.** A KMAS sunspot group is a region that was definitely there,
so asking whether the detector found it has a right answer. The converse does
not: an EUV 304 Å detection with no sunspot group is spotless plage, **not** a
false positive. No precision number is computed here and none is derivable
from the outputs.

### The reference

`kmas_12_final_all_1954-2026.csv`, sha256 **3750fb0f…**, read-only, from the
sibling repo. Over the frame span it holds **7458** group-days, **1425**
groups, **1294** distinct days — **5.76** groups/day mean, **6** median,
**14** max, latitudes **−40.4** to **34.7**.

Bounded by the **frame span**, not by calendar days: truncating at midnight on
the era's last day gives 7452 / 1424 / 1293 instead, dropping six group-days
the last frame (12:06 UTC) can still match. Both are printed so the two cannot
be confused.

**Defect D6 measured independently.** The sibling repo's F2 — `group_id`
reused for physically distinct groups — quotes 1.30% of group-days. Here,
**11** of **1425** ids span more than one Carrington rotation, touching
**1.07%** of group-days. `(group_id, day)` duplicates are **zero**, so the
reuse is an id *reappearing later*, not a same-day collision. The benchmark
keys on (epoch, lon, lat) and is immune; a test proves it by scrambling every
id and asserting the recall figure is bit-for-bit unchanged.

### The match rule

Pre-registered: a group counts as recovered if it falls **inside** an EUV
object's footprint — not if the centroids are close, because EUV plage is
systematically larger than its sunspot group and a fixed radius is the wrong
instrument. Containment is tested against the **label map**, not a bounding
box; a box is not a footprint and would inflate recall by exactly the amount
an object is not rectangular. Each group-day is assigned to its **nearest**
frame within ±12 h, so a 12 h cadence cannot double-weight it: **7235**
verdicts over **7235** distinct group-days.

**223** group-days (**3.0%**) fall outside every window. That is a coverage
property, not a detection failure, and it is counted separately so the two
cannot be conflated.

### Recall

| cell | licensed | n | recovered | recall |
|---|---|---|---|---|
| 1.6× / 4 deg² | False | 7235 | **6979** | **0.9646** |
| 1.6× / 15 deg² | True | 7235 | **6914** | **0.9556** |
| 1.9× / 4 deg² | True | 7235 | **6853** | **0.9472** |
| **1.9× / 15 deg²** | **True (primary)** | 7235 | **6703** | **0.9265** |
| 2.2× / 4 deg² | True | 7235 | **6707** | **0.9270** |
| 2.2× / 15 deg² | True | 7235 | **6450** | **0.8915** |

Recall falls monotonically as the cell tightens, which is the behaviour a
ladder must show; a ladder whose recall did not respond to the rung would mean
the rung was not doing anything.

**Against emission angle to the winning observer** — never against distance
from the sub-Earth point, and never against longitude, because the near side
rotates in Carrington longitude at exactly the Carrington rate, hazard H1's
period, so that axis is confounded by construction:

| μ to winner | n | recall |
|---|---|---|
| 0.0 – 0.2 | **43** | **0.8837** ± 0.0489 |
| 0.2 – 0.4 | **457** | **0.9300** ± 0.0119 |
| 0.4 – 0.6 | **1156** | **0.9386** ± 0.0071 |
| 0.6 – 0.8 | **2121** | **0.9387** ± 0.0052 |
| 0.8 – 1.0 | **3456** | **0.9155** ± 0.0047 |

**The curve is nearly flat — a span of 0.8837 to 0.9387 — and it is not
monotonic.** Recall is highest in the middle and lowest at both ends. The
limb end is unsurprising and has only **43** groups behind it. The disk-centre
dip is not an artefact of small numbers: it rests on **3456** groups and is
~5σ below the 0.6–0.8 bin. The most likely explanation is a selection effect
in KMAS rather than in us — a near-side survey resolves smaller, younger
groups best at disk centre, and those are precisely the groups least likely to
have an EUV counterpart above a 15 deg² floor. W4 states the observation and
does not resolve it; W9 reads the curve, and a flat curve is good news for a
selection function whatever its cause.

![h08](figures/w4/h08_kmas_recall_light.png)

**Multiplicity is recorded, not collapsed**: **0.4674** of recovered groups
share their EUV object with another group, up to **8** in one object. OUTLINE
§6 calls that a measurement in its own right, and it is the quantitative form
of "EUV regions are larger than sunspot groups".

### The ratio, with its context attached

**24.1** EUV objects/frame against **5.73** sunspot groups/frame is
**4.21 : 1**, inside the published 2–5× (SPoCA: 190 EUV regions vs 37 NOAA;
51% of 6063 SMARP regions carry no NOAA number). This is recall's denominator,
not an error rate, and the number is printed with that sentence attached every
place it appears.

### It selects nothing

Decision D4, enforced three ways rather than promised: the primary cell was
pre-registered by gate margin before any recall number existed; the benchmark
reads the **cube**, not the catalogue, so it has no path back into one; and a
test fails if any catalogue-writing module even names the KMAS config key.
Low recall would have been a measured property for W9 to carry, not grounds to
re-pick a cell on a near-side statistic.

## 7. Verification — **50 checks, 0 failed**

`verify_w4.py` checks against things W4 did not write.

**The gate transfers.** W4's detections are compared with W3b's own object
shards — written by a different pipeline on a differently-computed field:
**360** (frame, cell) comparisons over 60 frames, worst |area diff|
**0.0e+00**. This is what makes decision D1's "verbatim" a measurement.

**Against scoping.** OUTLINE §4 records **22** objects/frame at 1.9× with a
15 deg² floor at native FITS resolution, and **13** on byte-scaled PNGs at 6 h
cadence. W4 measures **24.1**, a ratio of **1.10×**. The direction is the
expected one: conditioning flattens the limb, so slightly more regions clear a
relative threshold. The check passes within a factor of two, so a change that
altered the detector's meaning would fail rather than read as drift.

**KMAS and this project agree on Carrington longitude.** This had to be
checked, not assumed. KMAS is a near-side survey, so every group it records
must have been on the Earth-facing hemisphere when observed. Against
`grid.L0` — SPICE, never the closed form (hard rule 11, D9) — **99.16%** of
group-days lie within 90° of the sub-Earth longitude, with the p99 separation
at **85.5°**, hugging the limb exactly as a near-side survey must. A
convention mismatch would have collapsed that fraction.

KMAS's own `dist_center` spans **0.0**–**177.2** (**3.3%** NaN), which cannot
be an on-disk angle. W4 does not try to settle its definition; it records that
the column is unusable as geometry and that nothing reads it.

**The budget holds**: **32** of 64 cores (**50.0%**), **500** of ~1007 GB
(**49.6%**), `gpu=off (ceiling 2)`. The verifier asserts the fractions, so a
later edit that loosens them turns a check red.

**The upgrade's objects are recomputed, not trusted.** Check 15 re-derives
level(k = 3) from the conditioned cube on sampled frames and compares it with
the stage's own ledger: worst |difference| **0.0e+00**, and 0 difference in
object count. Check 16 recomputes the promotion verdict from
`upgrade_gate.parquet` and `upgrade_recovery.parquet` and fails if it
disagrees with the manifest, **and separately fails if the clipped diagnostic
could have changed it** — a statistic that decides nothing must be shown to
decide nothing. Check 17 is the D24 guard: it fails if the superseded paper is
named as the source anywhere in the module or this report.

**Tests**: 267 passed, 0 failed. (Unbolded: it comes from the test
runner, not from a product.)

Two of the 50 are about this report rather than the catalogue. Check 13
fails if any bolded number here is not printed by a committed script. (Unbolded, and
necessarily so: bolding the count of bolded numbers makes the check its own
subject.) Check 14 fails if a report links a figure
directory and embeds nothing from it, or points at a figure the repo does
not carry; both faults were live in the W3b report until now.

## 8. Resumption, and what it cost

Hard rule 9 is a property, not a stopwatch. Every stage detaches, resumes per
frame from an fsync'd ledger, and was exercised that way in this session —
including one deliberate mid-run stop (§10).

| stage | frames | wall | failed |
|---|---|---|---|
| conditioned_q cubes | 2446 × 2 | ~200 s each | **0** |
| detection (baseline) | **2446** | **4429 s** | **0** |
| catalogue | 2446 shards | seconds | **0** |
| KMAS benchmark | **1263** | **1360 s** | **0** |
| stage 5, the gate (§9) | **2446** | **7304 s** | **0** |
| detection (adaptive) + promoted catalogue (§9) | **2446** | **1461 s** | **0** |
| KMAS benchmark (adaptive, §9) | **1260** | **446 s** | **0** |

The benchmark is faster than detection because only **1263** of **2446**
frames carry KMAS groups: KMAS observes about once a day against our 12 h
cadence. Stage 5 is the slowest because it detects **24** times per frame —
four fields × three k × two moment policies — against stage 2's six.

`bash pipelines/run_w4.sh --status` reports the whole chain from any later
shell, on any day, with an exit code of 0 complete, 1 running, 2 killed.

## 9. Stage 5 — the upgrade, its gate, and the PROMOTE verdict

The plan committed to this before it ran: a second detector, implemented and
**gated on the same criterion**, so that W5 inherits a defensible choice
rather than a default. `preregistered.detection.upgrade` — the model, the
k-ladder [**2.5**, **3.0**, **3.5**], the statistic band, and the promotion
rule — was committed at `c6e18a3`, with `gate_max_sigma = 1.0` untouched.

### The re-read came first, and it changed the citation (defect D24)

The W4 plan, `OUTLINE.md` and `CLAUDE.md` all attributed `threshold =
μ + k·σ` to Hamada et al. 2024 (ApJ 977, DOI 10.3847/1538-4357/ad8636).
The plan required re-reading that paper before implementing it. The re-read
found that it does **not** state a multiplier: it thresholds on a bimodal
split of the intensity histogram. The rule actually implemented here —
`μ + k·σ` with k = 3 named for 304 Å — is **Jha et al.,
arXiv:2609.00225, §IV.1** (accepted, ApJS).

This is filed as **D24**, and it is the one class of defect no numeric check
can catch: every number downstream of a wrong citation is correct. The guard
is therefore structural rather than numeric — `verify_w4.py` check 17 fails if
the report or the module names the superseded paper as the source — and
`docs/conventions.md` §9 now carries the rule that a reimplemented method is
re-read before it is implemented, not after.

**The re-read also exposed two gaps, both reported rather than absorbed:**

1. **The published statistic is iteratively σ-clipped**; the pre-registration
   names plain moments. These are not the same rule on this data —
   σ_clipped / σ_plain is **0.392**, with the clip rejecting a median
   **7.10%** of the band. **Both are run; the pre-registered one decides**,
   and the clipped one is reported as a diagnostic and never substituted.
2. **The published area floor is ~120 MSH = 2.48 deg², below both of ours**
   (4 and 15 deg²). The floors are this project's, from the pre-registered
   ladder, and are not inherited from the paper.

Nothing is claimed beyond that. This is a **single-channel reimplementation of
one published rule on a different product**: Hamada's 2-of-3 wavelength vote
needs 195/171, which this project does not have.

### The run

2446 frames, **0 failed**, **7304 s** detached, **1 967 385** detections over
four fields (`conditioned_q`, `raw`, and each with the Carrington-fixed signal
injected at 123.0°) × three k × two moment policies. The DN/s floor is applied
to the **raw** field only (hard rule 10) and never to the conditioned one
(D16); the three one-observer frames are wedge-masked exactly as in stage 2.

### The gate, on the pre-registered statistic

| field | k | floor | N | m = 3 share | σ_Poisson | verdict |
|---|---|---|---|---|---|---|
| conditioned_q | 2.5 | 4 | **55 795** | **0.79%** | **0.22** | PASS |
| conditioned_q | 2.5 | 15 | **28 543** | **0.74%** | **0.15** | PASS |
| conditioned_q | 3.0 | 4 | **48 527** | **1.18%** | **0.31** | PASS |
| **conditioned_q** | **3.0** | **15** | **24 212** | **0.38%** | **0.07** | **PASS** |
| conditioned_q | 3.5 | 4 | **42 533** | **0.86%** | **0.21** | PASS |
| conditioned_q | 3.5 | 15 | **20 429** | **1.15%** | **0.19** | PASS |

**6 of 6**, best **0.07**, worst **0.31**, against a pre-registered ceiling of
1.0. Signal recovery: **6 of 6**, range **0.77**–**1.20** against a floor of
**0.5**. The baseline passed **5 of 6**. The promotion rule —
*gate_cells ≥ 5 **and** recovery ≥ 0.5* — is therefore satisfied, and the
verdict is **PROMOTE**.

**The clipped diagnostic disagrees in one cell**: on conditioned_q it passes
**5 of 6** (k = 3.0 / 4 deg² at **1.10**), and on the raw field **0 of 6**.
It is printed beside the pre-registered result and decides nothing. Running
both and reporting both is the only honest handling of a rule that turned out
to differ from its source.

### Where the margin came from — the part that could have been hidden

The gate statistic is not a free measurement of the systematic. Written out,

> σ_Poisson = amp_m / √(mean_bin), and amp_m = frac_m · mean_bin, so
> **σ = frac_m · √(N / n_bins)** exactly.

Detecting fewer objects lowers σ **mechanically**. The adaptive detector does
detect fewer, and by a lot:

| baseline cell | adaptive cell | N ratio | from √N | from frac_m | net σ ratio |
|---|---|---|---|---|---|
| 1.9× / 15 (primary) | k = 3.0 / 15 (primary) | **0.410** | **0.641** | **0.576** | **0.369** |
| 1.6× / 4 (the cell W3b excluded) | k = 3.0 / 4 | **0.177** | **0.421** | **0.456** | **0.192** |

So roughly **half** the improvement in σ at the primary cell is counting, not
physics. What is left is `frac_m` itself — the observer-locked share of the
object counts, **0.38%** against the baseline primary's **0.66%** — and the
recovery statistic, which a smaller catalogue **cannot** fake: deleting
objects deletes injected signal too, and recovery stayed at **6 of 6**.

That is the honest statement of what was promoted and why. The upgrade is a
stricter detector whose residual systematic is smaller **both** in share and
in total; it is not evidence that adaptive thresholding removes a systematic
the baseline could not.

### What a σ-based threshold imports

σ is a **width**, and widths carry solar-cycle signatures. Measured over the
series (figure `h07`):

| quantity | median | over **3.54** yr |
|---|---|---|
| σ_field | **0.9532** | **+24.7%** |
| μ_field | **1.1485** | **+6.1%** |
| quiet Sun (DN/s) | **378.6504** | **−17.2%** |

σ_field and the quiet Sun move in **opposite** directions, which is the point:
the threshold is not tracking the instrument's decline, it is tracking how
structured the conditioned field is. The resulting level(k = 3) has median
**4.0066** and range **2.7299**–**8.2879**, against the baseline primary's
near-constant **1.77**.

**It is also activity-dependent, where the baseline's is not.** Splitting the
frames into terciles by primary-cell object count, level(k = 3) runs
**3.945** → **4.070** (**+3.2%**) from the quiet third to the active third,
while the baseline rung runs **1.7652** → **1.7670** (**+0.1%**). The detector
gets stricter exactly when the Sun is busiest. That is a real selection effect,
it is carried to W9, and it is **not** why the gate passed: the gate is scored
in the Carrington frame and activity is not Carrington-locked.

![the upgrade gate](figures/w4/h06_upgrade_gate_light.png)

*`h06` — the two ladders on two axes, because they are not the same ladder:
multiples of a quiet-Sun level on the left, k·σ on the right. The pre-registered
ceiling is the same line in both.*

![sigma drift](figures/w4/h07_sigma_drift_light.png)

*`h07` — σ_field, μ_field and the quiet-Sun level against time, each scaled to
its own median so the directions are comparable.*

### The promoted catalogue

`output/catalog/detections_w4_adaptive_parity.parquet`, **220 039**
detections over **2446** frames and **48** rotations, built by the same
stages with `--detector adaptive`:

| cell | N | per frame | median area | p90 area |
|---|---|---|---|---|
| k = 2.5 / 4 deg² | **55 795** | **22.8** | **15.6** | **78.6** |
| k = 2.5 / 15 deg² | **28 543** | **11.7** | **38.5** | **108.6** |
| k = 3.0 / 4 deg² | **48 527** | **19.8** | **15.0** | **66.4** |
| **k = 3.0 / 15 deg² (primary)** | **24 212** | **9.9** | **35.2** | **91.2** |
| k = 3.5 / 4 deg² | **42 533** | **17.4** | **14.2** | **57.7** |
| k = 3.5 / 15 deg² | **20 429** | **8.4** | **32.8** | **80.1** |

All six are `licensed = True` — the upgrade passed all six, so there is no
excluded cell to flag here, and the baseline's `licensed = False` row survives
in the baseline catalogue where it belongs. At the primary cell **418**
objects straddle Carrington 0/360 (**1.73%**), and **13.20%** of objects carry
ε-extrapolated pixels.

**The baseline catalogue is not overwritten.** `keep_baseline_catalogue` is
validated true in `config._validate`, the two files have different names, and
the three detection products sit on **three distinct resume keys** —
`work_hash_w4` **edf5874a** for the baseline shards, `work_hash_upgrade`
**f277d62c** for the gate, `work_hash_promoted` **e83b7071** for the promoted
catalogue. A test asserts all three differ, because if any two collided,
promoting would stale or overwrite the evidence for the promotion itself.

### What it cost: completeness, re-measured rather than inherited

**Recall is a property of a detector, not of the data.** The baseline's
completeness curve describes the baseline's objects and nothing else, so the
benchmark was re-run against the promoted ladder —
`benchmark_kmas.py --detector adaptive`, **1260** frames, **446 s**,
**0 failed**, writing `kmas_benchmark_adaptive_parity.parquet` beside the
baseline's table and never over it. The same **7235** group-days, the same
containment rule, the same ±12 h window, the same SPICE geometry.

| | baseline | promoted |
|---|---|---|
| primary cell | 1.9× / 15 deg² | k = 3.0 / 15 deg² |
| **recall** | **0.9265** | **0.5292** |
| loosest cell | **0.9646** (1.6× / 4) | **0.7273** (k = 2.5 / 4) |
| strictest cell | **0.8915** (2.2× / 15) | **0.4568** (k = 3.5 / 15) |
| recall across five μ bins | **0.8837**–**0.9387** | **0.4419**–**0.5512** |
| recovered groups sharing an object | **0.4674** | **0.1533** |

**Every adaptive cell is less complete than every baseline cell.** The
promoted ladder's *loosest* rung recovers **0.7273**, below the baseline's
*strictest* at **0.8915**. This is not a cell-selection artefact: the two
ladders use the same two area floors and the same groups.

**The curve keeps its shape.** Recall against emission angle is still nearly
flat — **0.4419**–**0.5512**, the same mild rise-then-fall as the baseline's —
so it remains a usable selection function for W9. It is a lower one, and W9
must carry the curve belonging to whichever catalogue it reads. Pairing the
baseline's **0.9265** with the promoted catalogue's objects would overstate
completeness by about **40** percentage points.

**Blending collapses with it**, and that is a genuine side benefit:
**0.1533** of recovered groups share their EUV object with another, against
the baseline's **0.4674**, with the maximum falling from 8 groups per object
to **5**. [`notes/fragmentation.md`](../notes/fragmentation.md) asked what it
would cost to split blended regions and found hysteresis splitting bought a
halving of blending for about nine thousandths of recall. The adaptive
detector buys a *larger* reduction — but for a fall in recall from **0.9265**
to **0.5292**, not 0.009.
The note's question now has a price attached, and the answer is that
unblending by raising the threshold is expensive.

![completeness, both detectors](figures/w4/h09_completeness_light.png)

*`h09` — the two completeness curves on one axis, because recall against a
fixed external reference is the one quantity on which the two detectors are
directly comparable, and the per-cell bars with each detector's own ladder
labelled in its own units.*

**None of this revises the verdict, and it may not.** The promotion rule was
pre-registered on the gate and on signal recovery; the promoted primary was
fixed by that rule before any recall number for it existed; the benchmark
reads the cube, writes `may_select: false` into its manifest, and
`verify_w4.py` check 18 asserts the primary cell in that manifest came from
config. Re-picking a detector on a near-side statistic is exactly what hard
rule 8 and decision D4 forbid, and the fact that the near-side statistic now
*disfavours* the promoted detector is precisely when that rule earns its keep.

What the measurement does do is turn the choice into an explicit one, which
§11 states as a PI decision rather than resolving here.

## 10. Four defects of W4's own, three caught by a check and one by a re-read

Recorded here rather than quietly fixed, because the point of the verifier is
that it catches what review does not.

**D22 — a duplicated config path.** `detect.kmas_csv` was added alongside the
`references.kmas_csv` that had existed since W0 and already had a live reader
in `make_kmas_fixture.py`. Two paths that can drift, with no mechanism to
notice. The duplicate is gone; `DETECT_SECTIONS` names the dotted leaf
`references.kmas_csv`, so editing the path makes the detection stage stale —
the behaviour the duplicate would have silently lost. Cost: the detect hash
moved `e016d622` → `edf5874a` and a 65-minute detection run restarted, which
is what per-frame resumption is for.

**D23 — a stage keyed on a hash it does not read.** The conditioned_q cubes
keyed on `work_hash_w4()`, but they read nothing in `detect:`. Editing the
ladder therefore declared both cubes stale. This surfaced as `verify_w4.py`
check 4 reporting "**0 of 2446** conditioned" — a product that was correct on
disk being reported as absent. They now key on W3b's `work_hash_q()`. This is
hard rule 12 one level further in than the rule as written: the rule says a
*stage* keys on the sections that stage reads, and "stage" means the stage,
not the workstream it was written during.

A third, smaller: `catalog_dir()` hard-coded `data_root/catalog` while
`paths.catalog` had named `output/catalog` since W0 — the headline deliverable
landing somewhere the config did not point at.

**D24 — a method attributed to the wrong paper.** The full account is §9. It
belongs in this list because it is the only defect here that **no numeric
check could have caught**: every number computed from the rule was correct,
and only reading the cited paper exposed that the rule was not in it. The plan
required that re-read; the re-read is why this is a defect report rather than
a wrong citation in a published figure caption.

**D25 — a config constant with no reader.** `detect.structuring_element: 3`
has sat in `config/project.yaml` since W4 stage 2 while `detect/baseline.py`
hard-codes `np.ones((3, 3))`. Nothing reads the constant, so editing it
changes nothing while *looking* as though it changes the detector — the mirror
image of D22. It is **deliberately not fixed in W4**: wiring it up would move
the detect section hash and restamp 2446 shards for zero behavioural change,
and those shards are the evidence behind §7's gate transfer. It is recorded,
with the fix deferred to the next edit that moves that hash anyway.

All five now have tests or a recorded guard.

## 11. What this licenses, and what it does not

**The promoted catalogue at k = 3.0 / 15 deg², adaptive detector, parity ε**
— `detections_w4_adaptive_parity.parquet` — **is the detector the gate
promoted**, because the upgrade passed the pre-registered criterion in 6 of 6
cells against the baseline's 5 of 6, with recovery 6 of 6, and the promotion
rule was committed before the run.

**The baseline catalogue at 1.9× / 15 deg² is what W5 tracks**, by PI decision
of 2026-12-16 taken on completeness — see the decision below. It is also what
§7's gate transfer was measured against and what the W3b verdict applies to
*verbatim*, kept on disk and on its own resume key. Deleting it would make the
promotion unauditable.

**Both statements are true at once**, and the project keeps them that way
deliberately: a gate decided one, the PI decided the other, and neither may
be read as overruling the other.

Headline B proceeds restricted, exactly as the PI's call set out: on the
baseline ladder, 1.9× and 2.2× at both floors and 1.6× / 15 deg², with
1.6× / 4 deg² present in the catalogue, flagged, and excluded from every
statistic. **The promotion does not widen that restriction.** The adaptive
ladder passed all six of its own cells, but those cells are a different
ladder: they were scored by the same criterion, not inherited through it.

**W4 does not license a precision claim, a false-positive rate, or any
statement that the 4.21 : 1 excess is error.** It does not license re-picking
the operating point on recall. And it does not license treating recall as
constant: the curve is nearly flat, which is a measurement with error bars,
not an identity.

**Three further things the promotion specifically does not license.**

1. **It does not license reading a lower σ as a smaller systematic**, because
   σ = frac_m·√(N/n_bins) and the promoted catalogue holds **0.410** of the
   baseline's objects at the primary cell (§9). The decomposition is printed
   wherever the margin is quoted.
2. **It does not transfer the KMAS recall curve**, and now there is no excuse
   for doing so: both curves are measured. The promoted catalogue's own
   completeness is **0.5292** at its primary cell against the baseline's
   **0.9265**, so pairing the wrong one with the wrong objects would overstate
   completeness by about **40** percentage points (§9).
3. **It does not license quoting the clipped statistic**, which passes 5 of 6
   and is a different rule from the pre-registered one (§9).

### The decision W4 handed to the PI, and the PI's answer

The promotion is settled: the pre-registered rule was met and the adaptive
detector is primary. The separate question — which catalogue **W5 tracks** —
was handed to the PI because the two properties that matter point in opposite
directions.

| | baseline, 1.9× / 15 deg² | promoted, k = 3.0 / 15 deg² |
|---|---|---|
| gate (W3b / stage 5 criterion) | 5 of 6 cells | **6 of 6** |
| observer-locked share at the primary | **0.66%** | **0.38%** |
| near-side completeness | **0.9265** | **0.5292** |
| objects | **59 013** | **24 212** |
| blended with another sunspot group | **0.4674** | **0.1533** |

**Headline A (far-side identity) is a question about whether a region
survives a passage**, so it is bought and sold in completeness: a detector
that misses **47%** of regions that definitely carried sunspots will lose
tracks across a far-side transit for reasons that have nothing to do with the
physics being measured. **Headline B (active longitudes) is a question about a
systematic**, and there the promoted detector is the better instrument.

> ### PI decision, 2026-12-16: **W5 tracks the baseline catalogue.**
>
> `detections_w4_parity.parquet`, **1.9× / 15 deg²**, parity ε — the
> completeness argument above, taken on Headline A's terms. Recorded in
> `preregistered.tracking`, which is where W5 reads it and the only place it
> is written down.

**This does not revoke the promotion, and the code will not let it.**
`preregistered.tracking` is a separate block from `preregistered.promotion`;
`revokes_promotion` is validated **false**, `promoted` still reads **true**,
`promotion.primary.detector` still reads `adaptive`, and stage 5's manifest
still records **PROMOTE**. The two coexist because they answer different
questions: a gate rule decided the promotion on an observer-locked
systematic, and the PI decided tracking on completeness. A later tidy-up that
"resolved" the apparent contradiction would delete a pre-registered verdict
with a completeness measurement — so `verify_w4.py` check 19 and three tests
fail if either record is edited into agreement with the other.

**Nor is it decision D4 being broken**, and the distinction is worth stating
precisely because this is the case where it would be easiest to blur. D4
forbids a near-side statistic from re-picking an **operating point** after
the fact — recall against longitude is confounded by the near side rotating
at exactly the Carrington rate, hazard H1's period. Three things keep this
choice clear of that, and all three are checked rather than asserted:

1. **No cell moved.** Both primaries sit exactly where their own
   pre-registered rules put them. This names one of two catalogues that
   already exist, each gated on its own terms.
2. **It moves toward the larger measured systematic, not away from it.** The
   baseline's observer-locked share is **0.66%** against the promoted
   detector's **0.38%**, and it passes the gate in **5** cells against **6**.
   A choice that makes Headline B *harder* cannot manufacture a Headline B
   detection; the conflict-of-interest runs the safe way.
3. **The W3b gate was measured on this catalogue verbatim** (§7: 360
   comparisons, worst |area diff| **0.0e+00**), so tracking it requires no new
   gate argument at all.

**Scope.** This names W5's tracking catalogue. It does **not** decide which
catalogue W9's longitude statistic runs on — the promoted catalogue remains
available, is the better instrument for that question, and that choice stays
open. Two further things stay open and are recorded rather than resolved:

- **A middle cell exists and is already scored.** k = 2.5 / 4 deg² passes the
  gate at **0.22** and recovers **0.7273**, a point neither primary occupies.
  Moving a primary there would be a change to a pre-registered constant —
  a decision and a re-registration, not an edit.
- **The completeness gap is not yet split into small regions and faint ones.**
  A KMAS group is a region that was definitely there, so a miss is a miss; but
  whether the missing **47%** are small or faint is measurable from the two
  catalogues on disk and is not measured here.

### Not done in W4, deliberately

- **Splitting the completeness gap into small regions and faint ones.** §11's
  third weighing point; both catalogues are on disk and the measurement is a
  join, not a run.
- **Per-observer conditioning**, still D4: measured in W3, never applied.
- **Wiring up `detect.structuring_element`** (D25, §10), deferred to the next
  edit that moves the detect hash anyway.
- **Splitting blended EUV regions.** Nearly half the recovered sunspot groups
  share their EUV object with another (multiplicity, §6). Whether that is a
  defect or the physics is a question about *tracks*, so it is parked until W5
  and measured in the meantime:
  [`notes/fragmentation.md`](../notes/fragmentation.md), reproducible with
  `pipelines/probe_fragmentation.py`. Short version: hysteresis splitting —
  the licensed footprint divided by its own cores at a higher multiple —
  halves blending for about nine thousandths of recall, and nothing else
  tested buys anything. It is not implemented, because it changes the
  detection rule (so §7's transfer would have to be re-earned through the
  gate) and because its parameter may not be chosen against a near-side,
  observer-locked statistic (hard rule 8, decision D4).
- Tracking and lineage (W5); the KMAS cross-link *into* the catalogue, the
  recurrence-linkage table and the sunspot-likelihood score (W6 — all three
  are judgements about a *track*, and there are no tracks yet); the catalogue
  as a science product (W7); NOAA label validation (W8); the null (W9).
- The 195/284 channels. The missing 2014-08-19 → 2014-10-04 FITS (D13).
- The `all`-split catalogue: the cube exists and is verified bitwise, but only
  the parity split has been detected. It is a one-command re-run.

---

## Reproducing every number here

```bash
conda activate stereo-bfly
python pipelines/w4_report_numbers.py      # every number in this report
python pipelines/verify_w4.py              # 50 cross-checks
pytest -q                                  # 267 tests
bash   pipelines/run_w4.sh --status        # the chain, from any later shell
bash   pipelines/run_w4.sh --promote       # re-run the promoted catalogue
```
