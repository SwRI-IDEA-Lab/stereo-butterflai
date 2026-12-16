# W6 — the KMAS cross-link, the recurrence table, and a sunspot-likelihood score

**Status: complete.** 18 track sets cross-linked, **127 764 link rows**,
**41 distinct recurrence assertions** of which **5 pairs (10 sunspot groups)
survive every rule at the product track set**, **28 237** scored tracks, and
the μ systematic W5 left on the table **removed**.
`verify_w6.py`: **41 checks, 0 failed**. `pytest`: **355 tests, 0 failures**
(43 of them new). `verify_w4.py` 50/0 and `verify_w5.py` 37/0 still pass —
W6 staled nothing.

> **Corrected 2026-12-16 — read §7 before quoting the leakage table.**
> Defect **D34**: the two `frac_m` columns there were not on one scale, so
> `strict`'s μ conditioning costs **+15%, not +68%**, and
> `dominant_parent`'s costs **nothing**. The table has been **restated on a
> common denominator** at the PI's direction; quote **`frac_m_ref`**. The σ
> values, every sign and every verdict stand. In the same check the shuffle null was tested against
> **D33** and holds (0.0380 rejection where 0.0500 is nominal, on 500
> null datasets). `verify_w6.py` is now **48 checks, 0 failed**.

Every number below is printed by
[`w6_report_numbers.py`](../../pipelines/w6_report_numbers.py) or
[`verify_w6.py`](../../pipelines/verify_w6.py). The plan written before the
code is [`docs/plans/w6.md`](../plans/w6.md).

**Two things to read before quoting anything from W6:**

- **§2 — defect D29.** KMAS writes a day with no groups as a zero row at
  latitude 0, longitude 0. 131 of them sat in W4's recall denominator **at a
  Carrington-fixed longitude**. W4's published recall figures are superseded
  below. The correction moves no operating point and revises no verdict.
- **§4 — the recurrence table is not a survival statistic.** It has D26's
  exact shape: a link exists only where identity already carried. The
  failures produce no link, just as they produce no transit.

---

## 1. What was built

| product | rows | where |
|---|---|---|
| repaired KMAS reference | 7321 group-days, 1435 `kmas_uid` | `data/crosslink/kmas_repaired_w6.parquet` |
| observing-day record | 1293 days, each with a verdict | `data/crosslink/kmas_observing_days_w6.parquet` |
| **cross-link table** | **127 764** rows, 18 track sets | `output/catalog/kmas_links_w6.parquet` |
| recurrence table, full | 34 713 rows (41 distinct pairs at purity 1) | `output/catalog/kmas_recurrence_w6.parquet` |
| **recurrence, published** | 131 rows = **41 distinct pairs**; **5 pairs / 10 groups** at the product set | `output/catalog/kmas_recurrence_clean_w6.parquet` |
| **sunspot-likelihood score** | **28 237** tracks, both policies | `output/catalog/sunspot_score_w6.parquet` |
| μ correction + corrected profile | 10 μ bins, 18 latitude bins | `data/crosslink/drift_*_w6.parquet` |

Six detachable stages, `bash pipelines/run_w6.sh --detach`, resumable per
track set on the ledger key `29a7a838`. The product track set is
**`baseline_1.9x15_parity_howard_g2`**, read through
`_w4_common.tracking_catalogue()` and never by filename (verify group 2).

**Nothing W6 produces removes anything.** The cross-link is additive, the
score is a covariate, and `may_select` is validated false on both
(verify groups 6 and 10, and `config._validate` refuses the file otherwise). That is
hard rule 8 and PI decision D4, enforced rather than intended.

---

## 2. Defect D29: a day with no sunspots is written as a group at the origin

KMAS carries one row per calendar day. On a day with **no groups** it writes a
row with latitude 0.0, longitude 0.0, area 0.0, a null `group_id`, and a
timestamp of exactly `00:00:00`. (0, 0) is a perfectly valid heliographic
coordinate, so `kmas_reference.load`'s NaN-position filter passed it, and
**131 phantom group-days entered W4's recall denominator** — all of them at
Carrington longitude 0, which is a **Carrington-fixed point**.

This is defect **D15's shape in a different file**: the absence did not arrive
as a null, it arrived as a plausible value that every guard accepted.

**The marker is separable on five fields at once, measured not assumed.** In
the science window **no real group-day carries a `00:00:00` timestamp** (real
Kislovodsk observing times run 02:52–10:00 UT), and none sits at (0, 0) with
zero area. The rule is the conjunction of all five, because each one alone is
a legitimate measurement — a test the new
[`tests/test_crosslink_w6.py`](../../tests/test_crosslink_w6.py) makes
explicit.

### What it does to W4's published recall

| | published in W4 | D29 markers removed | n |
|---|---|---|---|
| baseline, primary cell (1.9× / 15 deg²) | 0.9265 | **0.9434** | 7235 → 7104 |
| promoted, primary cell (k = 3 / 15 deg²) | 0.5292 | **0.5390** | same |

**These are estimator corrections and they move nothing.** The 40-point gap
behind the PI's decision that W5 tracks the baseline catalogue stands
unchanged — **0.9434 against 0.5390**. No cell moved, no operating point was
re-picked, and the W3b gate transfer is untouched. W4's report keeps its
numbers; this is the correction, in the workstream that found it.

### The observing-day record, and what it says

OUTLINE §0 asks for this before W6 leans on KMAS: without it an absent group
is indistinguishable from bad weather, and every recurrence gap is
mis-measured.

| verdict | days | what it means |
|---|---|---|
| `observed` | **1162** | groups present |
| `not_observed` | **82** | a no-group day **flanked by groups on both sides** |
| `ambiguous` | **49** | a no-group day whose neighbours are also empty |

The `not_observed` verdict is measured **from the Sun, not from the file**: a
sunspot group lives days to weeks, and the flanking days carry a median of 5
groups each side, so the Sun cannot have been spotless in between. It is a
**reported classification and never a cut** — no row is removed on the
strength of it.

![k01](../../output/figures/w6/k01_observing_days_light.png)

---

## 3. Defect D6 repaired: a `group_id` that is reused is two identities

D6 (inherited as F2 from `sunspot-homogenization`) is that KMAS reuses a
`group_id` for physically distinct groups. A recurrence table cannot be built
on an identifier that silently means two things.

**The repair reads KMAS timestamps and nothing else** (PI decision Q2). A run
is broken wherever one id's consecutive observations are further apart than
`max_gap_days`. `kmas_id_repair.uses_euv` is validated false, and
[`test_the_repair_reads_no_euv_product`](../../tests/test_crosslink_w6.py)
parses the module to prove it: EUV continuity is the **evidence** for a
recurrence assertion, so letting it also decide which ids to split would make
the assertion partly circular.

**The constant is a structural separator, not a tuned cut** — the same
argument as `low_signal_floor`. Measured over the science window *before* the
value was registered:

| | |
|---|---|
| largest gap **inside** a continuous observation run | **8.00 d** |
| smallest gap that is id **reuse** | **309.01 d** |
| empty band between them | **301.01 d** |
| registered `max_gap_days` | **27.2753 d** (one Carrington rotation) |

Any value in that band is the same classifier. One rotation was chosen for a
physical reason, not a numerical one. `gap_separation()` re-measures the band
every run and `verify_w6.py` fails if it ever narrows below 100 days.

**Result: 1424 `group_id`s → 1435 `kmas_uid`s. 11 ids split, 80 group-days
(1.09%) flagged `id_reused`.** The flag travels with every downstream row and
the recurrence table is reported with and without those ids.

---

## 4. The cross-link

7452 KMAS rows in the science window, 131 D29 markers removed, **7321
group-days**, of which **7098 are assigned** to a science frame within ±12 h.
The 223 that are not are a **coverage** fact, not a detection failure, and
they are counted, never dropped silently.

The rule is **footprint containment**: the group's own (lon, lat) cell must
carry a non-zero label. No radius, no bounding box, no nearest-object
fallback — the same rule and the same reasoning as W4's benchmark, so recall
and the cross-link cannot describe different data while appearing to describe
the same.  300 sampled links are re-read straight from the label cube and
**0 disagree** (verify group 8).

**The two paths agree.** W6 reads stored label maps; W4 re-detects from the
conditioned cube. At the product cell on the same 7104 group-days they differ
by **−0.000048** (verify group 5) — two independent code paths, one answer.

### Recall is flat in emission angle

| μ to the winning observer | recall | n |
|---|---|---|
| < 0.2 | 0.8837 | 43 |
| 0.4–0.5 | **0.9579** | — |
| 0.9–1.0 | 0.9359 | — |

**μ is to the *winning* observer, never to Earth** (`condition_on:
mu_to_winner`, validated). A far-side object at STEREO-A disk centre is seen
under *better* geometry than a near-side object at Earth's limb, and
conditioning on the Earth angle would mix the two. The geometry is read from
W2's cube at the **group's own pixel**, not at the matched object's centroid —
reading it at the object would compute the curve over recovered rows only and
return 1.0000 in every bin, which is what the first implementation did.

![k02](../../output/figures/w6/k02_recall_vs_mu_light.png)

### Blending, reproduced

**3133 of 6696 recovered group-days (46.79%)** sit inside an EUV object that
holds two or more sunspot groups. W4 measured 0.4674 and W5 measured 46.74%
by different routes. This is the number that makes §5's purity rule necessary.

![k03](../../output/figures/w6/k03_blending_light.png)

---

## 5. The recurrence table — 5 asserted pairs at the product set

**What it asserts**: two KMAS sunspot groups, at least one Carrington rotation
apart, that EUV identity says are the **same region**. That is a claim about
somebody else's catalogue, which makes it the most exposed product this
project has released.

**Purity is a column, never a cut** (PI decision Q1). `purity` is the largest
number of distinct KMAS identities the track held **at one epoch** — not over
its lifetime, which would score 2 for the very recurrence being asserted and
publish nothing. `clean` is `purity == 1`, named in
`preregistered.crosslink.recurrence.published_subset` **before** the run.

Over all 18 track sets, as **rows** (the count the ledger writes, kept here
because the next section's purity argument is about rows):

| policy | all rows | clean rows | with a repaired id | median rotations apart |
|---|---|---|---|---|
| `strict` | 19 | 17 | 6 | 1.06 |
| `dominant_parent` | 34 694 | 114 | 603 | 1.53 |
| **total** | **34 713** | **131** | | |

### Count the pairs, not the rows

**A row count summed over the 18 track sets is not a count of anything
physical**, because those sets are 18 overlapping views of the same Sun and the
same pair recurs in several of them. The table holds **131 clean rows**, which
deduplicate to **41 distinct group-pairs involving 64 distinct KMAS groups** —
and most of those 41 come from sensitivity or diagnostic sets, not from the
product.

**The product is one track set.** At `baseline_1.9x15_parity_howard_g2`:

| | `strict` | `dominant_parent` |
|---|---|---|
| **published assertions** | **1** | **5** |
| distinct KMAS groups in them | 2 | **10** |
| with far-side nodes between the sightings | 1 of 1 | 5 of 5 |

`strict`'s single pair is also one of `dominant_parent`'s five, so the union is
**5 pairs over 10 groups**. Every one has far-side nodes between the two
sightings, which is the evidence that makes the assertion worth anything.

**As a fraction**, at the product set with both policies pooled:

- **10 of 1435** KMAS groups in the science window = **0.70%**
- **10 of 1293** groups that matched an EUV object at all = **0.77%**

**Neither is a survival rate** — see the end of this section. It is the
fraction of sunspot groups for which this project can *assert* a recurrence,
which is a statement about what the method yields, not about what the Sun does.

### Where the other 99.3% goes

| | `strict` | `dominant_parent` |
|---|---|---|
| KMAS groups matched to an EUV object | 1293 | 1293 |
| tracks holding ≥ 2 distinct groups | 880 | 245 |
| …of those, purity = 1 (never blended) | 31 | 61 |
| pairs also ≥ 1 rotation apart (any purity) | 1 | 2945 |
| **→ clean, published** | **1** | **5** |
| → distinct KMAS groups in them | 2 | 10 |

**The two policies fail for opposite reasons, and that is the finding.**
`strict` terminates identity at every merge and split, so its tracks are short
(median ~1.5 days): 880 of them hold two sunspot groups, but almost always
*simultaneously* — that is blending, not recurrence — and exactly **one** pair
is ever a rotation apart. `dominant_parent` survives merges, so it reaches 2945
pairs a rotation apart, and then **purity removes 99.8% of them**, because
those long tracks are blended complexes: a complex holding seven groups at once
asserts 21 pairs and means none of them.

Both numbers are reported and **neither may be quoted alone**. The honest
summary is that of ~1300 sunspot groups visible in EUV, **this method can
confidently assert that 10 of them form 5 recurrent pairs** — a small, clean
product, and §12 asks whether it is publishable at all.

**The purity rule earns its keep, and the distribution shows it.** The full
table runs purity 1 → 8 with the bulk at 6 and 7 (8449 and 12 888 rows).
**Without the rule, 99.6% of published assertions would come from blended
envelopes** — a complex holding seven groups at once asserts twenty-one pairs
and means none of them.

**A looser alternative is reported and decides nothing.** `purity_local`
measures concurrency only over the span *between* the two sightings; a track
can be blended in a month that has nothing to do with the pair in question. It
would publish `strict` 17 and `dominant_parent` **398** instead of 114.
Adopting it **after** seeing that the pre-registered rule publishes five
assertions at the product cell would be choosing a looser rule from its
answer, which is what pre-registration exists to prevent. Switching is a
re-registration and the PI's. This is the project's standing pattern: W4 ran
the σ-clipped statistic beside the pre-registered plain one, let the
pre-registered one decide, and published both.

**The full table is kept and that is enforced**, not intended:
`keep_full_table` is validated true and `recurrence_schema.validate` **refuses
a table in which every row is clean**, because that would mean the unclean
rows were dropped before writing and the restriction became invisible. Same
argument that keeps 1.6× / 4 deg² in the W4 catalogue with `licensed = false`.

![k04](../../output/figures/w6/k04_recurrence_light.png)

### This is not a survival statistic, and the schema refuses to let it become one

A recurrence link exists **only where identity already carried across the
passage**. The failures — the regions that did not come back — produce no
link, exactly as they produce no transit. Quoting "5 recurrences out of 1293
groups" as a far-side survival rate would be **D26 committed a second time**,
in a product other people will cite: **0.77% is a yield, and the denominator
of a survival rate is not in this table at all.**

`recurrence_schema.validate` raises on any column named `survived` or
`is_survival_statistic`, `preregistered.crosslink.recurrence.
is_survival_statistic` is validated false, and a test asserts each. Three
places, deliberately. **A real survival denominator needs
`preregistered.tracker.survival_definition` changed, which is a
pre-registration decision; OUTLINE assigns the Headline A claim to W10.**

Both identity policies are mandatory in the table. Publishing one alone would
put a free parameter under a cited data product, and hazard H3 is not small:
the two policies differ by a factor 5.4 in the longest lifetime they produce.

---

## 6. The sunspot-likelihood score

**Per track, and positive if any near-side epoch of the track contains a KMAS
group** (PI decision Q3). Logistic regression on nine pre-registered features,
each with a recorded reason, fitted **out of sample by Carrington-rotation
parity** — never a random row split, because rows inside one track are not
independent and a random split leaks the answer across the fold boundary
(W3b's precedent).

| policy | tracks | positive | base rate | scored out of sample |
|---|---|---|---|---|
| `dominant_parent` | 9728 | 836 | 8.59% | **100%** |
| `strict` | 18 509 | 2525 | 13.64% | **100%** |

### It separates, strongly

| quintile | `strict` observed rate | `dominant_parent` |
|---|---|---|
| Q1 | 0.0024 | 0.0000 |
| Q2 | 0.0038 | 0.0005 |
| Q3 | 0.0240 | 0.0026 |
| Q4 | 0.1515 | 0.0242 |
| **Q5** | **0.5003** | **0.4024** |

### Read the coefficients before believing the separation

The largest standardised coefficient under **both** policies is
**`n_near_side_nodes`, at +1.97 to +2.76** — larger than any morphological
term. **The score is substantially an exposure detector**: a track with more
near-side epochs had more chances to be matched, and the model has found that
first. That is exactly why exposure is a *registered feature* rather than
something left out — a briefly-visible track would otherwise be scored
spotless for lack of chances — but it means **the quintile separation above is
not purely physical** and must not be quoted as though it were.

The morphological terms that do carry signal are `mean_contrast_mean`
(+0.87 to +1.14) and the `area_peak_deg2` / `area_mean_deg2` pair, which under
`strict` sit at **+3.36 and −3.10**: a nearly cancelling, strongly collinear
pair acting as a "briefly large" contrast. Individually they are not
interpretable, and are not interpreted here.

**The score selects nothing.** `score.may_select` is validated false. It is an
analysis covariate — a weight or a stratification variable — for W7 and W9.

### Calibration, and where it fails

Calibration gaps sit within ±0.02 in every emission-angle bin except the worst
one: at **μ < 0.2** the score over-predicts by **+0.018** (`dominant_parent`)
and **+0.057** (`strict`). **The score is worst exactly where the geometry is
worst**, which is the next section's problem.

![k05](../../output/figures/w6/k05_score_calibration_light.png)

---

## 7. The three mandatory mitigations (OUTLINE §6(c)) — and one real finding

**None of this is a gate.** The pre-registered gate was stated on detection
counts and its verdict is settled; re-scoring a different quantity against it
would be re-opening a decided question. `leakage.decides` is validated false
and **every row of the output carries `decides = False`** (verify group 11).
These are selection effects, carried to W9.

### Mitigation 1 — condition on μ to the winner, structurally

Not on `lon − L0`. Verify group 11 asserts the statistic never reads the
Earth-relative longitude: that would condition on the thing being tested.

### Mitigation 2 — near-limb calibration as a far-side proxy

| policy | near limb (μ ≤ 0.5) | disc (μ > 0.5) | widening |
|---|---|---|---|
| `dominant_parent` | gap **+0.0097** (n = 1367) | −0.0005 (n = 8361) | **+0.0102** |
| `strict` | gap −0.0006 (n = 2766) | −0.0005 (n = 15 743) | −0.0000 |

A gap that widens toward the limb is a score that will be wrong on the **far
side**, because the far side is where limb-like geometry lives. Under
`dominant_parent` it widens by one point; under `strict` it does not.

### Mitigation 3 — is the score itself three-lobed in the observer frame?

**Significance is a shuffle null, not a Poisson floor — see §9, defect D30.**

**Restated on a common denominator, by the PI's decision of 2026-12-16
(defect D34).** `frac_m_ref` divides both rows of a policy by the **raw**
profile's level, so the pair is comparable; `frac_m` divides each row by its
own, and residualising moves that level. `frac_m` is kept in the table and in
the stored product — a measurement is not deleted for being the wrong one to
quote — but **`frac_m_ref` is the column to read**.

| quantity | policy | **m = 3 (`frac_m_ref`)** | *(`frac_m`, superseded)* | σ (shuffle) | p |
|---|---|---:|---:|---:|---:|
| raw score | `dominant_parent` | 3.52% | 3.52% | −0.37 | 0.61 |
| μ-residual | `dominant_parent` | **3.54%** | *4.10%* | −0.35 | 0.60 |
| raw score | `strict` | 8.33% | 8.33% | **+6.18** | 0.0000 |
| **μ-residual** | **`strict`** | **9.60%** | *14.00%* | **+7.40** | **0.0000** |

**Under `dominant_parent` there is no leakage, and μ conditioning changes
nothing at all** — the amplitude moves +0.4%, and the whole of the superseded
3.52% → 4.10% was the denominator. **Under `strict` there is leakage, and μ
conditioning makes it worse by +15%, not by +68%.**

`σ`, `p`, `amp_m` and every sign are **unchanged**: they are computed before
any division, so the restatement moves no verdict. Every pre-existing column
of `score_leakage_w6.parquet` is bit-identical after the re-run, and the
144-row per-bin profile is unchanged; the table gained `frac_m_ref` and
`reference_mean` and lost nothing.

> #### CORRECTION, 2026-12-16 — defect D34. The two `frac_m` columns above are not on one scale.
>
> `frac_m` is `amp_m / mean_bin`, and `residualise_on_mu` **moves
> `mean_bin`**: it subtracts a per-μ-bin *median* from a score bounded in
> [0, 1] and heavily skewed (mean 0.1359, median 0.0421 under `strict`), so
> the residual's mean is the distribution's mean-minus-median — its skew —
> and not a profile level. Decomposed:
>
> | policy | amplitude | denominator | published | on a common denominator |
> |---|---:|---:|---:|---:|
> | `strict` | **+15.3%** | **−31.4%** | 8.33% → **14.00%** | 8.33% → **9.60%** |
> | `dominant_parent` | +0.4% | −13.8% | 3.52% → 4.10% | 3.52% → **3.54%** |
>
> So **conditioning on μ does make `strict` worse, but by +15%, not +68%**,
> and under `dominant_parent` it changes **nothing at all** — the published
> +16.5% there is entirely the denominator.
>
> **The comparison with W5 in the original text was also between different
> quantities** and is withdrawn: births at 14.92% and detections at 0.60%
> are normalised by a mean *count* per bin, which is a level.
>
> **No verdict moves, and nothing here is a new measurement.** `amp_m` and
> `σ(shuffle)` are computed *before* the division, so **+6.18σ and +7.40σ
> stand**, the sign of every row stands, `dominant_parent` is still not
> significant and `strict` still is. The leakage still decides nothing and
> still goes to W9 as a selection effect.
>
> **The PI restated the table on a common denominator on 2026-12-16**, and
> the table above is the restated one. `frac_m` is kept beside `frac_m_ref`
> rather than replaced. See
> [`pipelines/check_leakage_null.py`](../../pipelines/check_leakage_null.py) §4
> for the decomposition this came from.

> #### AND THE SHUFFLE NULL WAS CHECKED, after D33, and it holds.
>
> [D33](../known_dirt.md) found that an epoch-shuffle null is not a null for
> two autocorrelated series. The same failure mode would apply here if the
> unit this null shuffles — a track's observer-frame longitude bin, permuted
> within its rotation — had internal structure the permutation destroys,
> such as nearby tracks carrying similar scores.
>
> Measured, not argued. On **500 H0 datasets** built from the real marginals
> with no m = 3 present, the null rejects **0.0380** where 0.0500 is nominal,
> 95% CI **[0.0189, 0.0571]** — calibrated. Injecting spatial clustering
> breaks it, and hard: at a measured clustering strength of 0.13 it rejects
> 0.34, and at 0.57 it rejects 0.67. **The real data's clustering strength is
> −0.0106** — none at all, at the bottom of that sweep, confirmed by a flat
> semivariogram (0.0481 at |Δ| < 2° against 0.0476 at 120–180°).
>
> **D33's failure mode is present in principle and absent in fact. The 6.18σ
> and 7.40σ are not inflated by it.**

That the μ residual is *larger* than the raw score says the leakage is **not**
a simple emission-angle effect that conditioning can absorb. The most likely
reading, stated as the hypothesis it is: `strict` terminates identity at every
merge and split, so its tracks are short, and short tracks are dominated by
the exposure term — which is itself three-lobed because the three observers
are. **It decides nothing and it is not a reason to prefer one policy**; it is
a selection effect W9's null must be built to survive, and it is reported
under both policies so neither can be quoted alone.

![k06](../../output/figures/w6/k06_score_leakage_light.png)

---

## 8. The μ systematic, measured and removed

W5 found that its drift residual runs with emission angle and said so: the
systematic is **ten times** the `allen` − `howard` separation at the equator,
so sunspot-versus-plage cannot be attempted until it is gone. **W6 removes
it. The comparison itself waits for W10** (PI decision Q4) — this section
publishes a corrected profile, not a discriminator, and **no rotation rate**.

| | |
|---|---|
| residual at μ 0.2–0.3 | **−0.9109 deg/day** |
| residual at μ 0.9–1.0 | **+0.2679 deg/day** |
| **swing** | **1.1820 deg/day** |
| `allen` − `howard` at the equator, for scale | **+0.1137 deg/day** |

W5 measured the same swing at ~1.2 deg/day by its own route. The correction
is a **per-μ-bin median lookup**, with no functional form imposed: nothing in
the literature says what shape a centroid-erosion bias should have, and
inventing one would be fitting a story. The **median**, not an
inverse-variance mean — that is defect D28, found in W5 and not repeated.

**A track in a μ bin with no measurement keeps its raw drift and is flagged
`mu_corrected = False`.** Dropping it would make the corrected profile a
different population from the raw one, and the two are published side by side
precisely so they can be compared. In practice 100% of fits are corrected.

### What the correction does to the latitude profile

| | at lat −2.5 | median over 18 bins |
|---|---|---|
| raw − `howard` | 0.2380 | 0.2363 |
| **corrected − `howard`** | **0.0039** | **0.0292** |

The profile nobody fitted to the data moves from 0.24 deg/day off `howard` to
**0.03**, an eightfold reduction, with no rotation law anywhere in the
correction. **This is not a measurement of the rotation rate and must not be
quoted as one** (hard rules 7 and 15): the measured rate is an output,
`track/rotation.py` imports neither `drift.py` nor the new `drift_mu.py`, and
verify group 12 plus two tests parse the source to prove it.

**`allen` is not a sunspot law** (defect D24). `separation_context` carries
`allen_is_a_sunspot_law = False` so W10 cannot inherit the mistake.

![k07](../../output/figures/w6/k07_drift_mu_light.png)

---

## 9. Defects found in W6

| | |
|---|---|
| **D29** | a KMAS day with no groups is written as a zero row at (0, 0) with a midnight timestamp. 131 of them entered W4's recall denominator at a **Carrington-fixed longitude**. D15's shape in a different file. **Fixed**: a five-field conjunction, with the separability measured against real KMAS, not assumed. |
| **D30** | **a Poisson floor does not apply to a weighted mean.** `gate.gate_statistic`'s `σ = amp_m / sqrt(N / n_bins)` is the standard deviation of a **count**. This profile's bin value is a mean probability of order 0.1, so that square root is the square root of a probability and means nothing: it returned **0.015σ for a 7% modulation** — a reassuring number with no content. **Fixed**: significance comes from a within-rotation shuffle null (400 permutations) that preserves the score distribution and every bin's occupancy and breaks only the score-to-longitude pairing. `sigma_poisson` is now **absent** from the output, and both a verify check and a test fail if it returns. |

Three implementation errors were also caught and fixed during the run and are
recorded here because each produced a *plausible* wrong number rather than a
crash: recall-versus-μ read at the matched object's centroid instead of the
group's own pixel (**every bin read 1.0000**); the leakage rotation index
derived from a frame-count proxy instead of W5's own `rotation` column; and
`verify_w6`'s `dist_center` scan matching the comments that forbid it. The
last is why that check now **parses** the source rather than grepping it —
the same distinction `verify_w5.py` draws for the core-count call.

---

## 10. Pre-registration and hashes

`preregistered.crosslink` was committed in one commit **before** stage 1 was
first run, so the config hash in every W6 manifest is the evidence that
nothing was chosen after seeing an answer. Same discipline as W3's gate, W3b's
second attempt, W4's detection block and W5's tracker.

**`CROSSLINK_SECTIONS = TRACK_SECTIONS + ("preregistered.crosslink",)`.**
W6 reads the tracks, so re-deciding *what* or *how* W5 tracks must restamp W6
— the converse of D23. Editing a cross-link rule must restamp **W6 only**.
Both directions are checked (verify group 13, and two tests):

- editing `preregistered.crosslink.leakage.lon_bins` moves **only** the
  crosslink hash — not track, not detect;
- editing `preregistered.tracking.rung` **does** move the crosslink hash.

Keys: detect `edf5874a`, upgrade `f277d62c`, promoted `e83b7071`, track
`e406c120`, **crosslink `29a7a838`**. The track hash is unchanged from the W5
report, so **no W5 product went stale** when the crosslink block was added.

**W4's sanctioned disagreement is re-asserted, not tidied away** (verify group
14): `promoted` still reads true, the promoted detector is still `adaptive`,
and `tracking.revokes_promotion` is still false. W6's D29 correction raises
both recall figures and changes neither record.

Nine `_validate` rules refuse a config W6 may not follow, each with a test:
`may_select` and `score.may_select` false, `leakage.decides` false,
`kmas_id_repair.uses_euv` false, `recurrence.is_survival_statistic` false,
`drift_mu.publishes_rotation_rate` and `compares_spot_vs_plage` false,
`max_gap_days` strictly inside the measured empty band, and `match_rule ==
footprint_containment`. The two near-side definitions — the tracker's and the
cross-link's — must be **equal**, because two near-side definitions in one
project is defect D22's shape.

---

## 11. What W6 did not do, deliberately

- **The sunspot-versus-plage drift comparison.** Q4: W6 removes the
  systematic that blocked it; W10 owns the discriminator.
- **Any survival claim.** §5. Headline A is W10's and needs a
  pre-registration change first.
- **Choosing a catalogue for W9.** The promoted catalogue remains the better
  instrument for the longitude statistic and that question is still open, as
  W4 recorded it.
- **Adopting `purity_local`.** Reported at 398 against 114, decides nothing,
  and switching is the PI's.
- **Resolving the `strict` leakage.** 9.60% at 7.4σ (§7, restated) is
  measured, reported and carried to W9 as a selection effect. It is not a reason to prefer a
  policy and it re-opens no gate.
- **Re-publishing W4's recall.** The corrected 0.9434 / 0.5390 are stated
  here, in the workstream that measured them, as estimator corrections that
  move no operating point.

---

## 12. Open questions for the PI

1. **Does `purity_local` become the published rule?** It would take the clean
   subset from 131 to 415 **rows** — 114 to 398 under `dominant_parent` alone.
   It is a re-registration, and W6 will not take it from its answer.
2. **Is 5 pairs at the product set enough to publish as a product at all?**
   48 rotations is thin, and only a track that both carries a sunspot group
   and survives a rotation at purity 1 can contribute. The schema explicitly
   allows an empty table because a small population is a **result** — but 5
   pairs is small enough that it may belong in the paper as a worked
   demonstration rather than as a catalogue.
3. **Does the `strict` leakage change what W9's null must preserve?** 9.60%
   at 7.4σ (§7, restated on a common denominator — the superseded figure was
   14.00%). The σ is what makes it hard to dismiss, not the percentage: it is
   unchanged by the restatement, and it is larger than anything W5 reported
   outside births. **The comparison with W5's 14.92% is withdrawn** — that is
   a count-normalised quantity and this one is not.
