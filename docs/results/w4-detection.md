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
> directory. `h06` and `h07` belong to stage 5 and do not exist yet.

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
| Was anything verified against things W4 did not write? | **33 checks, 0 failed**, plus 249 tests (§7) |
| Did anything run attached? | **No.** Every stage detaches and resumes per frame from fsync'd state: **4429 s** detection, **1360 s** benchmark, **0 failed** in both (§8) |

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
  verify_w4.py              30 cross-checks against things W4 did not write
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

Getting this wrong is §9's first defect, and it was caught by the verifier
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

## 7. Verification — **33 checks, 0 failed**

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

**Tests**: 249 passed, 0 failed. (Unbolded: it comes from the test
runner, not from a product.)

Two of the 33 are about this report rather than the catalogue. Check 13
fails if any bolded number here is not printed by a committed script — it
finds 130 of them and all 130 are. (Unbolded, and
necessarily so: bolding the count of bolded numbers makes the check its own
subject.) Check 14 fails if a report links a figure
directory and embeds nothing from it, or points at a figure the repo does
not carry; both faults were live in the W3b report until now.

## 8. Resumption, and what it cost

Hard rule 9 is a property, not a stopwatch. Every stage detaches, resumes per
frame from an fsync'd ledger, and was exercised that way in this session —
including one deliberate mid-run stop (§9).

| stage | frames | wall | failed |
|---|---|---|---|
| conditioned_q cubes | 2446 × 2 | ~200 s each | **0** |
| detection | **2446** | **4429 s** | **0** |
| catalogue | 2446 shards | seconds | **0** |
| KMAS benchmark | **1263** | **1360 s** | **0** |

The benchmark is faster than detection because only **1263** of **2446**
frames carry KMAS groups: KMAS observes about once a day against our 12 h
cadence.

`bash pipelines/run_w4.sh --status` reports the whole chain from any later
shell, on any day, with an exit code of 0 complete, 1 running, 2 killed.

## 9. Two defects of W4's own, both caught by the verifier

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
landing somewhere the config did not point at. All three now have tests.

## 10. What this licenses, and what it does not

**The catalogue is the product of record at 1.9× / 15 deg², parity ε**, and
the W3b gate's partial pass applies to it because §7 measured that it is the
same detector on the same field. Headline B proceeds restricted, exactly as
the PI's call set out: 1.9× and 2.2× at both floors and 1.6× / 15 deg², with
1.6× / 4 deg² present in the catalogue, flagged, and excluded from every
statistic.

**W4 does not license a precision claim, a false-positive rate, or any
statement that the 4.21 : 1 excess is error.** It does not license re-picking
the operating point on recall. And it does not license treating recall as
constant: the curve is nearly flat, which is a measurement with error bars,
not an identity.

### Not done in W4, deliberately

- **Stage 5, the adaptive upgrade and its gate** (`detect/adaptive.py`,
  `test_h1_upgrade.py`). Pre-registered in `preregistered.detection.upgrade`
  at commit `c6e18a3` — k-ladder [2.5, 3.0, 3.5], promotion only if it passes
  the gate in at least as many cells as the baseline's five with recovery
  ≥ 0.5. The research note marks the Hamada dataset paper *partially
  unverified*, so the paper and its repository must be re-read before
  implementing, and the result reported as a **single-channel
  reimplementation** — the published 2-of-3 wavelength vote needs 195/171,
  which this project does not have.
- **Figures `h06`** (baseline vs the adaptive upgrade across the ladder) and
  **`h07`** (σ_field against time). Both describe stage 5, so an empty panel
  would imply a comparison nobody has made. `h01`–`h05` and `h08` are built,
  in `viz/w4.py`.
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
python pipelines/verify_w4.py              # 30 cross-checks
pytest -q                                  # 249 tests
bash   pipelines/run_w4.sh --status        # the chain, from any later shell
```
