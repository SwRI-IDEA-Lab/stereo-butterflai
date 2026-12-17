# stereo-butterflai — project context

## What this is

Continuous full-Sun EUV active-region **identity**, from STEREO-A + STEREO-B +
SDO 304 Å synchronic maps over 2011-02 → 2014-09 — the only window where the
whole Sun is imaged every 12 hours with no longitude gap.

Two co-equal headlines (PI direction): **far-side identity** (does an active
region survive a far-side passage? measured at population level, where the
literature has N = 1) and **active longitudes** (is there a preferred longitude
at all, against an efficiency-preserving null?).

Deliverables: a research paper, and a longitude-complete catalogue fed back into
butterflai2. The scientific plan is [OUTLINE.md](OUTLINE.md) — **read §3
(hazards) and §4 (workstreams) before writing code.**

## Read these first

| file | what it settles |
|---|---|
| [OUTLINE.md](OUTLINE.md) | the science, the twelve workstreams W0–W11, and the kill criterion |
| [docs/conventions.md](docs/conventions.md) | **normative.** Coordinates, formats, pre-registration, machine limits |
| [docs/known_dirt.md](docs/known_dirt.md) | D1–D34: every defect that can silently corrupt a result, and its guard |
| [docs/results/w0-scaffolding.md](docs/results/w0-scaffolding.md) | **the W0 results report**, with figures: what the scaffolding measured while being built |
| [docs/results/w1-harvest-ingest.md](docs/results/w1-harvest-ingest.md) | **the W1 results report**: the mirror, the cube, and what the full archive turned out to contain |
| [docs/results/w4-detection.md](docs/results/w4-detection.md) | **the W4 results report**: the catalogue, the wrap measurement, KMAS recall, and **§9, the gated upgrade and the PROMOTE verdict** |
| [docs/results/w5-tracking.md](docs/results/w5-tracking.md) | **the W5 results report**: the lineage graph, both identity policies, the drift profile, and **§6, why the pre-registered survival statistic is vacuous** |
| [docs/results/w6-crosslink.md](docs/results/w6-crosslink.md) | **the W6 results report**: the KMAS cross-link, the recurrence table, the score, and **§2, defect D29 and the corrected recall** |
| [docs/results/w10-survival.md](docs/results/w10-survival.md) | **the W10 results report**: the denominator D26 said was missing, the three survival rungs, **the terminator gate that FAILED on the baseline set**, and the degeneracy retired at population level |
| [docs/plans/w10.md](docs/plans/w10.md) | **Headline A's PRE-REGISTRATION**, written before any W10 code existed, and its amendment after the gate ran |
| [docs/plans/w6.md](docs/plans/w6.md) | the W6 plan, written before the code, with the PI's four decisions of 2026-12-16 |
| [docs/notes/splitting_signals.md](docs/notes/splitting_signals.md) | **the splitting diagnostic**: which signal could separate two sunspot groups inside one EUV object. Arm A (the saddle) carries it, Arms B and C do not at the spans available, the PNG gate passes. **Not a pre-registration** |
| [docs/plans/splitting_rule.md](docs/plans/splitting_rule.md) | **the splitting rule's PRE-REGISTRATION**, and §10 its outcome: theta = 11.19, mu check passes, **the transfer check FAILS and no threshold is written** |
| [docs/notes/mu_death_rate.md](docs/notes/mu_death_rate.md) | **can the baseline's mu-dependent death rate be fixed?** No -- not downstream. Gap bridging is inert, a per-mu contrast floor makes it worse, the cause is the object definition. And **defect D37: the gate's sigma is the death COUNT** (corr 0.996) |
| [docs/notes/kmas_agreement.md](docs/notes/kmas_agreement.md) | **where the two catalogues disagree**: the miss is half SMALL and half FAINT, the ladder's recall ceiling is +0.041, and the two detectors occupy DISJOINT corners of the recall/blending plane. **Names no cell** |
| [docs/notes/fragmentation.md](docs/notes/fragmentation.md) | **answered by W5**: blended envelopes merge/split ~2x as often and live 3 nodes against 9, and 72% resolve into separate promoted tracks. Still not a splitting rule -- that would be a pre-registration |
| `research_notes/STEREO EUV active region tracking/` | what was measured first-hand during scoping |

## Setup

```bash
export PIP_CACHE_DIR=/d0/$USER/.cache/pip     # /home has <10 GB free
conda env create -f environment.yml           # lands on /d0 via ~/.condarc
conda activate stereo-bfly
pip install -e .
pytest -q
```

## Hard rules

These are not style preferences. Each one has a defect behind it.

1. **Never read the FITS WCS.** It is wrong on both axes (D1). Coordinates come
   from `stereo_butterflai.grid` and nowhere else.
2. **Never use an absolute intensity threshold.** The quiet Sun falls
   373 → 215 DN/s across the series (D4 / hazard H2). Thresholds are multiples
   of a per-frame quiet-Sun statistic, from the pre-registered ladder.
3. **Longitude wraps — and so does every neighbourhood operation.** Double
   first, then morphology/convolution/labelling, then undouble (D12).
4. **Never call `os.cpu_count()`.** This is a shared machine and nothing may
   take more than **50% of CPU or RAM** (32 of 64 cores, 500 of ~1007 GB), with
   a recorded GPU ceiling of 2 that this project does not spend. Use
   `stereo_butterflai.resources`. Tightened from 2/3 in W4 by PI instruction;
   `config._validate` rejects anything looser.
5. **No unconditional GPU import** (`cuml`, `cupy`, `torch`, `jax`). This
   project uses no GPU at all (D8).
6. **Nothing is written to `/home`.** Data lives under `data/`, which is on
   `/d0` and gitignored (D10).
7. **Do not fit the rotation law to the data the longitude statistic is then
   computed on.** It is pre-registered in config and used for prediction inside
   the tracker only. That is the 2003 error.
8. **Never filter the catalogue on a KMAS match or its absence.** Cross-link and
   score; the sunspot-likelihood score is a covariate, never a cut (PI
   direction, OUTLINE §7).
9. **Long jobs must survive a disconnect.** Every pipeline runs through
   `stereo_butterflai.harvest.runner`: `--detach`, `--status`, a lock, an
   atomically-written state file, and resumption from durable on-disk state
   via `stereo_butterflai.runstate`. Never depend on the editor, the SSH
   session or an agent session staying up. This is a property the code has,
   not a stopwatch: a stage that only works attached is a bug.
10. **"No data" means NaN *or* below `preregistered.low_signal_floor`.** A
    missing observer is not always written as NaN — on two science frames it
    arrived as finite near-zero noise that every guard passed (D15). Any
    statistic answering "what does this frame show" goes through
    `fits_map._mask_low`. Never test for NaN alone, and never trust a coverage
    fraction you did not compute after the floor.
11. **Carrington is defined in one place.** SPICE (or Horizons) supplies a
    position vector; `sunpy`'s `HeliographicCarrington` turns it into a
    longitude, via `grid.L0` and `geometry.ephemeris.to_carrington`, which are
    the same definition. Never use `grid.L0_closed_form` for a longitude the
    science depends on: its error is a ~1.4° **annual** oscillation (D9), and
    an annual systematic in longitude is exactly what Headline B cannot
    absorb.
12. **Resumption keys on `config.section_hash`, not `config_hash`.** The
    whole-file hash is the provenance record and goes in every manifest; a
    stage's ledger keys on the sections that stage actually reads, so an
    unrelated config edit in a later workstream cannot declare a finished
    product stale. One ledger implementation, in `runstate.py`.  A section may be a **dotted leaf**
    (`preregistered.low_signal_floor`), and for `preregistered:` it must be:
    that block is where every workstream registers its own constants, so a
    stage naming the whole block goes stale every time a *later* workstream
    adds one.
13. **The low-signal floor is in DN/s. Never apply it to a dimensionless
    field.** `C = I / (quiet_sun · eps)` is of order 1; the floor is 10 DN/s.
    Applying it to a contrast deletes ~96% of it (D16). A derived field has
    already had the no-data question answered upstream — `conditioned_frame()`
    propagates NaN from `_mask_low`, so the mask is **carried, not recomputed**.
14. **A threshold rung is a multiple of the field's own quiet-Sun level, and
    that level is not 1.0 for the conditioned field.** ε is normalised at disk
    centre, so the conditioned band median is ≈0.78. Always pass
    `reference=None` to `detect.baseline.threshold_level` and let it measure
    the field per frame. The pre-registered **policy** transfers; the number
    does not (D17).

15. **The measured rotation rate is an output and must never become a
    predictor.** `track/rotation.py` may not import `track/drift.py`, and no
    pipeline passes a measured rate into `predict_lon`. Fitting a law to the
    data the longitude statistic is then computed on is the 2003 error (hard
    rule 7); W5 makes the separation structural rather than promised, and
    both `tests/test_track.py` and `verify_w5.py` check 14 parse the source
    to prove it.
16. **Never quote `survived_transit` as a result.** It is vacuous by
    construction — a transit is *defined* as a far-side run inside one track,
    so it reads 1.0000 under both policies and no data could change that
    (D26, W5 report §6). The same caution covers `n_far_side_entries` and
    `n_far_side_returns`: they bound the tracker's **continuity**, not a
    region's survival. A real denominator needs
    `preregistered.tracker.survival_definition` changed, which is a
    pre-registration decision.
17. **An empty label is not an object.** `detect.baseline.detect` numbers its
    output 1..n with no gaps, but any path that **clips** a stored label map
    instead of re-detecting it breaks that invariant. Anything enumerating
    `1..max(label)` must skip labels with no pixels, or it creates nodes with
    NaN centroids and zero area that track as themselves (D27).
18. **A sentinel row is not a null.** A KMAS day with no sunspot groups is
    written as a group at latitude 0, longitude 0, area 0, null id, timestamp
    `00:00:00` -- a Carrington-FIXED point that sat in W4's recall
    denominator 131 times (D29). Identify any "no data" marker by the
    **conjunction** of its fields, show the conjunction is unique in the real
    data, and keep the rows with a flag. Never delete at load.
19. **W6 selects nothing, and the code refuses to.** `crosslink.may_select`
    and `crosslink.score.may_select` are validated **false**. A detection
    with no sunspot group is spotless plage; a low score is a low score. The
    sunspot-likelihood score is a covariate -- a weight or a stratification
    variable -- never a cut (hard rule 8, PI decision D4).
20. **A recurrence link is not a survival statistic, and it is counted in
    PAIRS.** It has D26's exact shape: a link exists only where identity
    already carried, so the 5 asserted pairs say nothing about the regions
    that did not come back -- 0.77% of matched groups is a **yield**, and a
    survival denominator is not in that table at all.
    `catalog/recurrence_schema.py` raises on a `survived` column, and
    `recurrence.is_survival_statistic` is validated false. **Never quote the
    clean table's ROW count**: 131 rows over 18 overlapping track sets is
    **41** distinct pairs, and **5** at the product set.
21. **Check what a significance estimator's bin value COUNTS before reusing
    it.** `gate.gate_statistic`'s Poisson floor is the sd of a count. On a
    mean probability it returned 0.015 sigma for a 7% modulation -- quietly,
    in the reassuring direction (D30). Where the quantity is not a count,
    significance comes from a shuffle null. The same rule extends hard rule
    15: `track/rotation.py` may import neither `drift.py` nor `drift_mu.py`.

22. **A far-side crossing is GEOMETRY, not a detection, and the qualifier
    may never see past it.** The crossing is "Earth-visible at `pos`,
    Earth-invisible at `pos + 1`, because the Sun turned" -- no edge is
    consulted, so a region whose identity is lost AT the terminator still
    enters the denominator. Select the denominator on anything that happens
    after the crossing and only the passages identity already survived are
    left, which is D26 rebuilt one layer down.
    `preregistered.survival.qualifier.may_use_post_crossing_information` is
    validated false and `tests/test_survival.py` pins it with a region seen
    exactly once and never again.

23. **S3 is NOT an upper bound, whatever the pre-registration called it
    (D35).** Its tolerance is derived from the chance null at 0.05, which
    gives +/-3.0 deg in longitude -- narrower than the rotation-law
    prediction error over a 14-day blind interval (Howard alone drifts
    -7.0 deg at |lat| 30). Only **40.8%** of regions S2 says survived fall
    inside it. Quote S3 as a second LOWER bound, say the headline has no
    bound above it, and never loosen `chance_match_target` to fix this.

24. **The science series is not uniformly sampled, and a 14-day statistic
    feels it.** 95 cadence steps exceed 0.6 d and the largest is 10.5 d;
    only **35.87%** of Earth-blind passages have a gap-free interval, and
    survival reads **0.5960** on those against **0.5198** on the rest. Any
    statistic spanning days must carry `blind_interval_complete` or its
    equivalent. It is a property of the INTERVAL, not of the outcome, so
    recording it does not breach rule 22.

## Layout

```
config/project.yaml          eras, archive, grid, storage, paths, resources,
                             preregistered  -- hashed into every manifest
stereo_butterflai/
  grid.py                    THE conventions module.  Import coordinates here.
  reduce.py                  native 0.1 -> working 0.4 deg/px, with the edge rule
  config.py                  load_config(), config_hash(), validation
  resources.py               shared-machine caps: workers, BLAS threads, memory
  provenance.py              run manifests: git sha, config hash, input sha256s
  io/  fits_map naming store tables
  harvest/ index mirror runner qc cadence ingest                    (W1)
  runstate.py                the shared resume ledger (fsync'd JSONL)
  geometry/ kernels ephemeris emission seams png_markers           (W2)
  photometry/ clv efficiency condition decompose gate              (W3)
  photometry/quantile_eps.py  the brightness-dependent epsilon        (W3b)
  detect/ baseline attributes qc adaptive                (W3 provisional, W4)
  catalog/schema.py          the detection table, validated ON WRITE   (W4)
  crosslink/ kmas_reference benchmark    KMAS recall; selects nothing  (W4)
  track/ rotation associate lineage tracks drift metrics             (W5)
                             rotation.py must NEVER import drift.py: the
                             measured rate is an output, never a predictor
  catalog/track_schema.py    the track table, validated ON WRITE        (W5)
  crosslink/ kmas_repair link recurrence score leakage               (W6)
                             kmas_repair reads KMAS TIMESTAMPS ONLY: our EUV
                             continuity is the evidence for a recurrence, so
                             it may not also decide which ids to split
  track/drift_mu.py          the emission-angle systematic, removed      (W6)
                             rotation.py must import NEITHER drift.py NOR
                             drift_mu.py
  catalog/recurrence_schema.py  the recurrence table, validated ON WRITE (W6)
                             refuses a survival column outright (D26, D29)
  detect/topology.py         saddles, bottlenecks and persistence by one
                             union-find sweep; wrap by modular indexing (W6b)
  detect/apertures.py        aperture extraction, the mu regression and the
                             growth / transient statistics              (W6b)
  detect/surrogates.py       nulls that KEEP a series' autocorrelation and
                             an empirical p, never a z (D33)            (W6b)
  io/png_map.py              the 8-bit palette inverted from the frame's own
                             colours.  index 0 is NO COVERAGE, not darkness,
                             and ONLY RANK STATISTICS transfer         (W6b)
  viz/splitting.py           the s01-s09 figure set                     (W6b)
  viz/w10.py                 the v01-v06 figure set                     (W10)
  track/passages.py          W10: Earth-blind passages.  A CROSSING IS
                             GEOMETRY, NOT A DETECTION -- a region whose
                             identity is lost AT the terminator still enters
                             the denominator, which is the whole difference
                             from survived_transit (D26)
  track/survival.py          the three rungs as predicates over the stored
                             graph.  S2 (lineage connectivity) is PRIMARY and
                             policy-free; purity is a COLUMN, never a cut
  catalog/survival_schema.py the passage table, validated ON WRITE.  RAISES
                             on `survived_transit`: D26 may not re-enter
                             through W10's own product
  catalog/ stats/                                                  (W7..W9)
                             W5 and W6 read `_w4_common.tracking_catalogue()`
                             -- the PI's choice, never a hard-coded filename
pipelines/
  check_conventions.py       print every convention for eyeball check
  harvest_fits.py            W1 stage 1: mirror the archive (--detach/--status)
  ingest_cube.py             W1 stage 2: FITS -> cube, manifest, slot table
  run_w1.sh                  the whole W1 chain, detachable
  make_w1_figures.py         the W1 figure set
  verify_w1.py               cross-check the cube against things W1 did not write
  fetch_kernels.py           W2 stage 1: the SPICE mirror (--detach/--status)
  build_geometry.py          W2 stage 2: ephemeris table + geometry cube
  fetch_png_sample.py        W2 stage 3: PNGs for the burned-in marker check
  measure_seams.py           W2 stage 4: seams and the Carrington convention
  run_w2.sh                  the whole W2 chain, detachable
  make_w2_figures.py         the W2 figure set
  verify_w2.py               cross-check the geometry against Horizons and pixels
  measure_clv.py             W3 stage 1: the (mu, lat, observer) tracer stack
  fit_efficiency.py          W3 stage 2: fit epsilon, per-observer, per-rotation
  condition_cube.py          W3 stage 3: the conditioned contrast cube
  test_h1.py                 W3 stage 4: THE GATE
  run_w3.sh                  the whole W3 chain, detachable
  make_w3_figures.py         the W3 figure set
  verify_w3.py               cross-check epsilon and the gate against unfitted data
  w3_report_numbers.py       every number in both W3 reports
  measure_clv_quantiles.py   W3b stage 1: the per-quantile CLV knots
  test_h1_q.py               W3b stage 2: THE GATE, re-run
  verify_w3b.py              cross-check the brightness-dependent epsilon
  make_w3b_figures.py        the W3b figure set
  measure_clv_by_brightness.py  is the CLV the same for quiet Sun and ARs?
                             (diagnostic; outside the hashed stage chain)
  condition_cube_q.py        W4 stage 1: both conditioned_q cubes
  detect_frames.py           W4 stage 2: detect, attribute, QC, shard
  build_catalogue.py         W4 stage 3: re-hash, assemble, validate
  benchmark_kmas.py          W4 stage 4: near-side recall (RECALL ONLY);
                             --detector adaptive re-measures it for the
                             promoted catalogue -- recall never transfers
  test_h1_upgrade.py         W4 stage 5: THE GATE, re-run on the upgrade
  run_w4.sh                  the whole W4 chain, detachable
  verify_w4.py               40 cross-checks against things W4 did not write
  w4_report_numbers.py       every number in the W4 report
  make_w4_figures.py         the W4 figure set h01-h09
  probe_fragmentation.py     would splitting blended regions help?  (diagnostic;
                             outside the hashed stage chain -- see
                             docs/notes/fragmentation.md)
  build_label_cube.py        W5 stage 1: label maps, keyed on W4's hash (D23)
  track_objects.py           W5 stage 2: association -> the lineage graph
  build_tracks.py            W5 stage 3: tracks, under BOTH identity policies
  measure_track_drift.py     W5 stage 4: drift -- an output, never fed back
  measure_track_events.py    W5 stage 5: what the tracker's events are locked
                             to, and the near-side-blinded control.  NOT a gate
  score_lineage.py           W5 stage 6: AOGM/TRA, time reversal, decimation,
                             and the fragmentation question answered
  run_w5.sh                  the whole W5 chain, detachable
  verify_w5.py               37 cross-checks against things W5 did not write
  w5_report_numbers.py       every number in the W5 report
  make_w5_figures.py         the W5 figure set t01-t09
  repair_kmas.py             W6 stage 1: D29 markers, the observing-day
                             record, and the D6 id repair (KMAS time only)
  crosslink_tracks.py        W6 stage 2: group-day -> label -> node -> track,
                             by CONTAINMENT, for all 18 track sets
  build_recurrence_table.py  W6 stage 3: the linkage table, both policies,
                             purity as a column and `clean` as the product
  fit_sunspot_score.py       W6 stage 4: the covariate, fitted out of sample
                             by Carrington-rotation parity.  SELECTS NOTHING
  test_score_leakage.py      W6 stage 5: OUTLINE 6(c)'s three mitigations.
                             NOT A GATE -- every row carries decides = False
  correct_drift_mu.py        W6 stage 6: the mu systematic removed, and the
                             corrected profile.  Publishes NO rotation rate
  run_w6.sh                  the whole W6 chain, detachable
  verify_w6.py               48 cross-checks against things W6 did not write
  w6_report_numbers.py       every number in the W6 report
  make_w6_figures.py         the W6 figure set k01-k07
  probe_splitting_signals.py which signal could split a blended region?
                             Arms A (saddles), B (time) and C (motion), with
                             all four controls.  DIAGNOSTIC, outside the
                             hashed stage chain, SELECTS NOTHING -- see
                             docs/notes/splitting_signals.md
  harvest_pngs.py            the 6-hourly 195/284/304 PNG mirror, in two
                             phases on one ledger (--detach/--status/--verify)
  probe_splitting_channels.py  Arm D, GATED on the 304 PNG reproducing the
                             304 FITS.  No physical depth is ever quoted for
                             a byte-scaled channel
  probe_splitting_cadence.py  Arm B at 6 h on the PNG series, GATED.  Three
                             samplings through ONE estimator; png12 is png6
                             DECIMATED, never a second fetch
  probe_splitting_nulls.py   the 6-h tail against three AUTOCORRELATION-
                             PRESERVING nulls (D33).  Section 0 calibrates
                             every null on data built to have no signal
  measure_maxima_pairs.py    saddle depths between an object's OWN maxima.
                             KMAS IS NOT READ -- seeds, control and threshold
                             are all EUV, and maxima exist on the FAR SIDE
  calibrate_splitting_rule.py  the pre-registered saddle threshold, derived
                             from the CONTROL alone.  REFUSES to write one if
                             the transfer or mu check fails -- see
                             docs/plans/splitting_rule.md
  probe_mu_death.py          CAN the baseline's mu-dependent death rate be
                             repaired?  Five sections, SELECTS NOTHING: no
                             cell named, no threshold written, max_sigma
                             untouched, headline set not moved.  Section 4
                             is a control on W10's OWN pre-registration
  probe_kmas_agreement.py    where EUV and the sunspot record disagree, in
                             BOTH directions, over all 12 cells.  DIAGNOSTIC,
                             SELECTS NOTHING -- see docs/notes/kmas_agreement.md
  check_leakage_null.py      is W6's leakage shuffle a null?  D33's question
                             asked of W6; found D34 instead.  CHANGES NO
                             PUBLISHED NUMBER
  verify_pngs.py             the PNG mirror against the listing, the ledger,
                             SPICE and the FITS cadence
  make_splitting_figures.py  the probe figure set s01-s09
  _w10_common.py             W10's ONE work hash and paths.  Keys on
                             TRACK_SECTIONS, never CROSSLINK: W10 reads no
                             KMAS quantity at any point
  build_passages.py          W10 stage 1: THE DENOMINATOR, printed before any
                             outcome.  Too few passages IS the finding
  measure_survival.py        W10 stage 2: the three rungs, purity, the
                             qualifier surface.  S3's tolerance is DERIVED
                             from the null, never set by hand
  test_terminator_gate.py    W10 stage 3: THE GATE, and it can halt W10.  Runs
                             BEFORE stage 2 on purpose
  test_survival_nulls.py     W10 stage 4: the tracker ladder and the chance
                             null, the latter VALIDATED on H0 data
  measure_earth_equivalent.py  W10 stage 5: what an Earth-only catalogue would
                             have recorded.  BOTH denominators, always
  run_w10.sh                 the whole W10 chain, detachable.  THE GATE RUNS
                             SECOND and can halt it; --ignore-gate continues
                             only because gate_verdict records the decision,
                             and it changes NO threshold
  verify_w10.py              32 cross-checks against things W10 did not write
  make_w10_figures.py        the W10 figure set v01-v06
  make_fixtures.py           synthetic fixture (--check verifies reproducibility)
  make_real_fixture.py       reduce downloaded FITS into the committed fixture
  make_kmas_fixture.py       extract the KMAS excerpt incl. its F2 defect
tests/                       pytest; see tests/fixtures/README.md
docs/                        conventions.md, known_dirt.md
data/ output/                gitignored, on /d0
```

## Status

**W0, W1, W2, W3, W3b, W4, W5, W6 and W10 are complete.** See the reports:
[w0-scaffolding.md](docs/results/w0-scaffolding.md),
[w1-harvest-ingest.md](docs/results/w1-harvest-ingest.md),
[w2-geometry.md](docs/results/w2-geometry.md),
[w3-photometric-conditioning.md](docs/results/w3-photometric-conditioning.md),
[w3b-brightness-dependent-gate.md](docs/results/w3b-brightness-dependent-gate.md),
[w4-detection.md](docs/results/w4-detection.md),
[w5-tracking.md](docs/results/w5-tracking.md)
[w6-crosslink.md](docs/results/w6-crosslink.md)
and [w10-survival.md](docs/results/w10-survival.md).

> ### W10 / HEADLINE A: HALF TO TWO-THIRDS OF REGIONS SURVIVE AN
> ### EARTH-BLIND PASSAGE -- headline **0.5471**, and the DETECTOR
> ### DISAGREEMENT (0.50 vs 0.66 on pure passages) is the dominant term.
> ### The denominator D26 said was missing now exists -- and THE GATE FAILED
> ### ON THE BASELINE SET, though D37 later showed that gate is largely a
> ### COUNTING statistic.  The decision stands; the reason is restated.
>
> The report is
> [docs/results/w10-survival.md](docs/results/w10-survival.md); the
> pre-registration is [docs/plans/w10.md](docs/plans/w10.md), committed in
> `61be90f` **before any W10 code existed**. Adding it moved **ZERO**
> published section hashes; the config hash moved `e2e5790a -> 7fbb3730`,
> and that movement is the record. `verify_w10.py` **32 checks**;
> `verify_w4.py` 50/0, `verify_w5.py` 37/0, `verify_w6.py` 48/0 still pass.
>
> **THE NUMERATOR WAS NEVER THE PROBLEM.** `survived_transit` reads 1.0000
> because a transit is DEFINED as a far-side run inside one track (D26);
> the denominator counted only the passages where the answer was already
> yes. W10 builds the other one, and it can because **THE FAR SIDE IS
> FULLY OBSERVED**: a crossing is a fact about **a longitude and a clock**,
> not an edge, so a region whose identity is lost AT the terminator still
> enters the denominator. **276 qualifying passages** at the headline cell
> against **77** completed transits; 237 rows never return at all.
> Cross-checked law-free against W2's ephemeris: 100% Earth-visible at
> their own epoch, 100% gone one step later, median `blind_days` **14.01**
> against the geometric 13.67.
>
> **NO KMAS QUANTITY ENTERS W10 AT ANY POINT.** The far side is where
> Headline A lives and the sunspot record cannot reach it, so hard rule 8
> and decision D4 do not bite. `SURVIVAL_SECTIONS` keys on
> `TRACK_SECTIONS`, never `CROSSLINK_SECTIONS` -- keying it on the
> cross-link would assert a dependency that does not exist (D23's
> converse), and `verify_w10.py` parses the sources to prove it.
>
> ### THE TERMINATOR GATE FAILED, AND THE TWO STATISTICS DISAGREE.
>
> `end_rate_ratio` -- the statistic Headline A's passage definition
> actually depends on -- **PASSES everywhere at under 1.7 sigma: the
> terminator itself is clean.** `m3_share` **FAILS on the baseline** (6.19%
> / 9.08 sigma strict, 8.72% / 8.21 dominant_parent) and **PASSES on the
> promoted set** (6.45% / 2.30, 5.37% / 0.80). The three wedge frames
> (D14/D15) move nothing.
>
> **THE MECHANISM IS MEASURED**, because a gate that says only "fail"
> cannot be acted on. The death rate depends on the **WINNING OBSERVER'S
> mu**: baseline **1.281** / **1.391** between mu < 0.5 and mu >= 0.9,
> promoted 1.078 / 1.104. The observers separate over 3.6 years, so that
> becomes a **WANDERING** multi-lobed modulation -- the m = 3 phase runs
> **177, 62, 152, 142 deg** across 2011-2014. The baseline tracker also
> loses objects **2.5x as often per node**. A region lost because its best
> observer saw it obliquely is a detector failure counted as a region that
> did not come back.
>
> **PI DECISION 2026-12-16, taken AFTER the gate and recorded as such**
> (`gate_verdict.decided_after_the_gate: true`): the headline moves to the
> **promoted set**, the baseline is published in full as the contaminated
> comparison. **NOT decision D4** -- D4 forbids a NEAR-SIDE statistic from
> re-picking an operating point; this gate is far-side and purely
> geometric, and W5 chose the baseline on RECALL, which answers a different
> question. **THE THRESHOLD WAS NOT RELAXED**: `max_sigma` still reads 3.0
> and `config._validate` refuses any other value. The argument that a 6%
> effect at 9 sigma is *a small effect measured precisely* is recorded and
> **was not acted on**.
>
> **2026-12-17 -- THE DECISION STANDS, THE REASON IS RESTATED (D37).** That
> recorded argument has now been measured and it was right: the gate's
> sigma is the death COUNT to `corr(sqrt(deaths), sigma)` = **0.996**, and
> under `strict` the PROMOTED set's m = 3 amplitude is the HIGHER of the
> two (0.0645 against 0.0619). **The baseline is NOT set aside because it
> failed a gate at 9 sigma, and that sentence is not to be repeated.** It
> is set aside because its mu-dependent death rate is genuinely higher
> (**1.281/1.391 against 1.078/1.104**, a ratio of rates and immune to
> counting) and its passages are only **56.3% / 42.9% pure** against 86.2%
> / 84.7%. Neither depends on N. **Nothing was edited**: `max_sigma` is
> 3.0, `gate_verdict` is as written on 2026-12-16, no W10 product was
> restamped, and a gate re-specified on amplitude would be a NEW
> pre-registration written before it is scored.
>
> ### THE DETECTOR DISAGREEMENT IS HEADLINE A'S DOMINANT SYSTEMATIC.
>
> `disagreement_is_a_result` is registered true and this is what for. On
> pure passages the two detectors read **0.5000 (promoted) against 0.6600
> (baseline)** -- a gap of **0.160** after purity is controlled, against
> 0.235 on the full sets. For scale: the policy spread is 0.013, the
> gap-free/gapped split 0.076, the chance null's p 0.0120. **The detector
> is the largest term in the error budget.** So the supported claim is a
> RANGE -- *between about half and two-thirds survive* -- with **0.5471**
> the pre-registered headline sitting at its bottom. Neither endpoint may
> be quoted alone and **the midpoint is not an estimate**.
>
> ### THE RESULT: S2 = 0.5471 (strict) / 0.5600 (dominant_parent), n = 276 / 300.
>
> **S2 is near POLICY-FREE, which is exactly why it is primary.** S1 swings
> **0.2572 -> 0.4633**, a factor 1.8 -- that gap IS the exposure to hazard
> H3. On gap-free blind intervals S2 is **0.5960**; on the `clean` subset
> (purity == 1, 86% of rows) it is **0.5000**. **Survival rises steeply
> with size**: S2 runs **0.4184 (15 deg2) -> 0.5471 -> 0.7037 -> 0.8571
> (120 deg2)**, while S1 FALLS at 120 because large envelopes merge and
> `strict` ends a life at every merge.
>
> **S3 IS NOT AN UPPER BOUND, and the pre-registration was wrong about
> it.** Its tolerance is derived from the chance null at 0.05, giving
> **+/-1.5 deg lat, +/-3.0 deg lon** -- but genuine survivors miss the
> predicted position by a median **2.67 deg** (p90 **6.88**), and Howard's
> drift alone is -7.0 deg over 14 d at |lat| 30. **Only 40.8% of S2
> survivors fall inside the box the null permits.** The claim is
> **WITHDRAWN**, and `chance_match_target` was NOT loosened. **The headline
> has a bound below and none above, and that is said with the number.**
>
> **THE SERIES IS NOT UNIFORMLY SAMPLED, and it moves the answer.** 95
> cadence steps exceed 0.6 d, the largest 10.5 d; only **35.87%** of
> passages have a gap-free blind interval and 88% of the long ones straddle
> a gap. S2 is **0.5960** gap-free against **0.5198** with a gap.
> `max_cadence_gap_days` and `blind_interval_complete` travel with every
> row. The flicker guard `min_blind_days` is **INERT** -- 1, 3, 5 and 8 d
> give identical counts, because L0 advances monotonically.
>
> ### A2: THE DEGENERACY IS RETIRED, and two instruments agree to 3 s.f.
>
> **149 of 276 regions (54.7%) would be recorded as two or more distinct
> regions by any Earth-only catalogue**, mean **2.096** identifiers each,
> max 4. W5's blinded control -- a re-track of a far-side-CLIPPED label
> cube, sharing no code -- gives **2.094**. **BOTH DENOMINATORS, ALWAYS**:
> over all tracks the mean is **1.048**, because most tracks never leave
> the near side. The blinded cube exists for the BASELINE only, so that
> corroboration is labelled as a baseline number beside a promoted
> headline.
>
> **Nulls, and the chance null is ITSELF A NULL.** S3 against a circular
> shift in longitude: **0.3080 vs 0.0392**, 7.9x chance, empirical p
> **0.0120** (never a z -- D33). On **500 H0 passage sets** that null
> rejects at **0.0500 where 0.0500 is nominal**, 95% CI [0.0309, 0.0691] --
> `check_leakage_null.py`'s discipline, applied before the number was
> quoted. The tracker ladder moves S2 **0.7290 -> 0.8253 across the gap
> horizon** -- reported as what it is, a statement partly about
> `max_gap_frames` -- and only **0.7448-0.7870** across the four rotation
> laws.
>
> **Open**: whether `max_sigma` should ever have been a significance
> threshold rather than an amplitude one -- **now answered empirically by
> D37 (it should not have been) and STILL not to be answered by editing
> it**; S3 has no usable upper-bound form that does not import a measured
> rotation rate (hard rules 7, 15); the blinded control is not re-run on
> the promoted set; 64% of passages straddle a cadence gap; the **0.160
> detector disagreement on pure passages is unexplained**; and the
> baseline's mu-dependent death rate is **closed as NOT fixable
> downstream** (2026-12-17, see below).

> ### THE mu-DEPENDENT DEATH RATE CANNOT BE FIXED DOWNSTREAM -- and the
> ### GATE THAT CAUGHT IT IS A COUNTING STATISTIC (D37).
>
> `pipelines/probe_mu_death.py`, asked by the PI on 2026-12-16: W10's open
> item, attempted. Diagnostic standing, keyed on nothing,
> `config/project.yaml` **untouched** -- all seven published section hashes
> AND the config hash `288b9793` unmoved; `verify_w4.py` 50/0,
> `verify_w5.py` 37/0, `verify_w6.py` 48/0, `verify_w10.py` 32/0 and 442
> tests still pass. The note is
> [docs/notes/mu_death_rate.md](docs/notes/mu_death_rate.md).
>
> **THE MECHANISM IS ONE LINE.** At equal area, limb objects are DIMMER:
> median peak contrast **9.58 -> 6.94** from mu >= 0.9 to mu < 0.5 while
> median area is flat (56.6 -> 52.5 deg2). That is residual CLV in the AR
> cores -- **D20**, which W3b deliberately did not fully correct because
> the version that works passes the H1 gate by construction. An object
> nearer the threshold flickers out. The adaptive detector sits at 2x the
> contrast and reads mu-ratio 1.078.
>
> **A TRACK END IS NOT ONE THING.** `strict`: **76% `policy_end`** (has a
> successor; the policy ended the track anyway), 2.9% `unassociated`
> (tracker lost it), 21.2% `undetected` (detector lost it). The mu
> dependence is in ALL THREE and is **strongest where the detector owns
> it** (1.396). **Redefining death as lineage loss makes it WORSE, 1.281
> -> 1.382** -- so the obvious first move is dead.
>
> **REPAIR A, the gap horizon: COMPLETELY INERT.** mu-ratio **1.285,
> 1.274, 1.281, 1.286, 1.287** across gaps 0-6 while the death rate falls
> 15%. They do not come back two, four or six frames later.
>
> **REPAIR B, a per-mu contrast floor: WORSE, or only by deletion.** Under
> `strict` the mu-ratio rises at every rung (1.281 -> 1.341) and the
> amplitude falls only once **80% of the catalogue is gone**. Under
> `dominant_parent` it is a rout: **1.391 -> 1.669** and the m = 3
> amplitude **more than doubles** (0.0872 -> 0.1892). Keeping the
> brightest keeps the large blended envelopes, so the cure concentrates
> the disease.
>
> **IT IS THE OBJECT DEFINITION.** Over all licensed cells,
> **corr(blending, mu-ratio) = +0.558 (strict) / +0.826
> (dominant_parent)**; every baseline cell sits at blending 0.287-0.447
> and mu-ratio 1.17-1.40, every adaptive cell at 0.079-0.245 and 1.01-1.20.
> Same foreshortening that failed the splitting rule's mu check at attempt
> 2. Both upstream routes are closed: the splitting rule is halted 3x, and
> a better limb conditioning re-opens the W3b gate and KMAS recall.
> **Blending does NOT predict m = 3** (-0.372 / +0.031) -- the first sign
> the gate is measuring something else.
>
> ### DEFECT D37: the gate's sigma IS the death count, to corr 0.996.
>
> W4's caveat (1) -- `sigma = frac_m * sqrt(N / n_bins)`, *quote the
> decomposition, never sigma alone* -- was written for the promotion gate
> and **I did not carry it into W10's pre-registration**, which compares
> two sets differing **2.4x in detections and 6x in deaths**. Subsampling
> the baseline with the rule held fixed: the m = 3 **amplitude is FLAT
> across a 10x range of N** (0.0610-0.0706 strict, spread 16%;
> 0.0867-0.1016 dp, 17%) while sigma runs **8.19 -> 2.11** and **8.17 ->
> 1.81**. **corr(sqrt(deaths), sigma) = +0.9959 / +0.9983.**
>
> **And under `strict` the PROMOTED set's amplitude is HIGHER than the
> baseline's: 0.0645 against 0.0619.** The set that passed has the more
> observer-locked death pattern; it passed because it has a sixth as many
> deaths. Under `dominant_parent` there IS a real amplitude gap (0.0872
> against 0.0537, 1.6x) -- but nothing like 8.17 against 0.85. Draw sd is
> ~1.3-1.5, so the honest statement is **not** "the baseline passes" but
> **"at matched N the verdict is indeterminate and the amplitudes are the
> same."**
>
> **NOTHING WAS ACTED ON.** `max_sigma` still reads 3.0 and
> `config._validate` still refuses any other value; `gate_verdict` is
> exactly as the PI recorded it; the headline is still on the promoted
> set; no cell is named. CLAUDE.md's open item said whether `max_sigma`
> should have been an amplitude threshold **must NOT be answered by
> editing it now** -- this answers it empirically without touching the
> constant. **A gate re-specified on amplitude is a new pre-registration,
> written before it is scored.**
>
> **What this leaves the PI**: the mu-dependent death rate is real and not
> repairable downstream; the gate verdict overstates the gap between the
> detectors; and if that reopens the headline set, the prize is **0.9434
> recall against 0.5390** -- with the 1.28-1.39 mu systematic travelling
> alongside as a stated one. That is a decision taken AFTER a gate, like
> the first one, and should be recorded that way.

> ### THE SPLITTING RULE: REGISTERED 3x, CALIBRATED 3x, HALTED 3x.
> ### NO THRESHOLD IS WRITTEN, and the third failure is the informative one:
> ### THE CONTROL CANNOT ANSWER THE QUESTION AT THE SEPARATION IT IS ASKED AT.
>
> `docs/plans/splitting_rule.md`, registered in `ffbcac5` with
> `threshold_pct: null` **before the number existed** -- W3b's pattern
> (`2fb2eeb`). `config._validate` REFUSES a config with
> `may_use_kmas: true`, `field_unit_form_licensed: true`, or either
> `requires_*_rerun: false`; five tests pin it, one of them asserting all
> seven published section hashes are unmoved. **Adding the block moved ZERO
> section hashes**; the config hash moved `13856bb5 -> b90dfcdb`, which is
> the pre-registration record.
>
> **CALIBRATED ON THE CONTROL, NEVER ON KMAS.** The different-envelope
> control's verdict comes from the detector's OWN connectivity; KMAS
> supplies only where the apertures sit. **theta = 11.1896 percentile
> points, sd 0.0927** over 60 matching draws (matched control n = 2610), the
> depth at which 5% of KNOWN-SEPARATE pairs would be called one region.
> **16.57%** of co-envelope pair-epochs clear it -- and that is a **LOWER
> BOUND**: the control's pairs are separated by QUIET SUN, so the rule
> under-splits by construction and cannot manufacture a split.
>
> **mu check PASSES**: theta per mu bin runs 10.41-12.45, worst deviation
> +11.3% against a registered 20%. The threshold is not observer-locked.
>
> **TRANSFER CHECK FAILS, and its two halves DISAGREE.**
> `min_depth_spearman` passes at **0.8880** (floor 0.80);
> `min_peak_coincidence` fails at **0.0934** (floor 0.80). Reported and
> deciding nothing: at theta the aperture and maxima forms make the **SAME
> call for 97.78%** of pair-epochs, and the aperture max is a median
> **0.8176** of its basin's peak with ~**298** maxima per frame -- a 1 deg
> aperture inside a far larger basin can rarely BE that basin's global peak.
>
> **THE FLOOR WAS MIS-SPECIFIED, AND IT WAS NOT LOWERED.** I registered a
> check without first testing it was achievable; that is my error and it is
> `verify_pngs.py`'s first version again.
>
> ### ATTEMPT 2, re-registered by the PI: MAXIMA-SEEDED apertures.
>
> The apertures are seeded on the object's OWN persistent maxima
> (persistence >= 0.10 x quiet Sun, the middle rung of an existing ladder),
> so calibrated and deployed are **ONE statistic** and the transfer question
> ceases to exist rather than being evaded. **`same_peak` = 0.0000**,
> exactly as predicted. The superseded floors are KEPT in config under
> `superseded_transfer_check` -- a pre-registration that quietly loses the
> check it failed is not one. **KMAS leaves the loop ENTIRELY**: not the
> seeds, not the control, not the threshold -- and the seeds exist on the
> FAR SIDE, where sunspot positions do not.
>
> `measure_maxima_pairs.py`, 400 evenly-spaced two-observer frames,
> **143 242 within-object / 160 000 cross-object pairs**.
> **theta = 4.0123, sd 0.0444**, and **46.48%** of within-object pairs clear
> it against the aperture form's 16.57% -- a far more aggressive rule.
>
> **AND THE mu CHECK NOW FAILS FOR REAL.** theta runs **2.918 (mu 0.3-0.5),
> 3.367, 3.060, 4.665 (mu 0.85-1.0)** -- two bins outside the registered
> 20%, and a **52% swing between ADJACENT bins**. This is not a
> mis-specified floor: the aperture form met the same tolerance at 11.3%.
> **Sunspot positions are fixed physical places; WHICH MAXIMA ARE
> RESOLVABLE IS NOT.** Foreshortening merges structures near the limb, so
> the object's own topology -- and the depth distribution the threshold is a
> percentile of -- depends on where the observer was. An aggressive rule
> with a mu-dependent threshold would split more near disc centre than near
> the limb: H1 written into the object definition, which is what the check
> exists to catch.
>
> **The tolerance was NOT relaxed.**
>
> ### ATTEMPT 3, re-registered by the PI: a PER-MU MEDIAN LOOKUP.
>
> `track/drift_mu.py`'s pattern -- a table, **no functional form** (D28),
> nothing forced monotone (D20), an unmeasured bin keeps the pooled value
> and is **flagged**, W6's drift_mu bin ladder verbatim. The replacement
> guard is **harder, not softer**: the false-merge rate is flat BY
> CONSTRUCTION under a lookup, so what must be flat is the **SPLIT RATE on
> real objects** -- the quantity an m = 3 term in the object definition
> would show up in.
>
> **FAIL, worst +69.5% against 20%**, and theta itself swings **4x between
> ADJACENT bins** (1.71 at mu 0.3-0.4, 7.49 at 0.2-0.3). That is not a
> threshold, it is noise.
>
> **AND THE REASON IS STRUCTURAL.** Within-object pairs sit a median
> **5.11 deg** apart; only **1669 of 160 000** control pairs (**1.04%**) sit
> within 10.1 deg, and per mu bin that pool is **8 to 450 DISTINCT pairs**.
> The match COUNT looks healthy (99%+) because the draw is with replacement
> from that tiny pool -- a 5th PERCENTILE of 16 distinct values is noise
> however often it is drawn. **A "known-separate pair 5 deg apart" is nearly
> a contradiction in a catalogue whose objects are DEFINED BY CONNECTIVITY**:
> two bright maxima that close are joined into one object and become a
> `within` pair. **The control can say what 35 deg looks like; it cannot say
> what a genuinely-separate 5 deg pair looks like.** This also retroactively
> qualifies attempt 1: its sd 0.09 across matching draws measures the DRAW,
> not the pool.
>
> **I STOPPED AT THREE.** A fourth variant chosen now would be chosen
> BECAUSE the first three failed, which is the pattern that empties a
> pre-registration of meaning. What is not in doubt: the saddle separates
> (AUC 0.9835), blending is large (46.75%), blended objects are 4x larger.
> What is in doubt is whether any THRESHOLD on it can be set without either
> the sunspot record (forbidden, D4) or a control that does not exist at the
> relevant separation. Plan section 12.4 lists what remains, and all of it
> is different in kind from re-registering the threshold again.
>
> The probe re-run that produced the deployable columns left **every
> pre-existing column bit-identical** in all three products; it added five
> and lost none.

> ### AGREEMENT WITH THE SUNSPOTS: the miss is HALF SMALL, HALF FAINT, and
> ### the ceiling is +0.041 recall.  No cell is named, and none may be.
>
> `pipelines/probe_kmas_agreement.py`, asked by the PI on 2026-12-16.
> Diagnostic standing, keyed on nothing, `config/project.yaml` untouched;
> `verify_w4.py` 50/0, `verify_w5.py` 37/0, `verify_w6.py` 48/0 and 405
> tests still pass. The note is
> [docs/notes/kmas_agreement.md](docs/notes/kmas_agreement.md).
>
> **D29 is a QUARTER of the apparent misses.** The benchmark tables predate
> the repair, so 131 phantom group-days at Carrington (0, 0) would have been
> **131 of 533** -- all at one Carrington-FIXED longitude. Removed by the
> CONJUNCTION, which is unique where no single field is (`lat == 0` alone
> catches 133, `lon == 0` alone 133, `area == 0` exactly 131); recall
> reproduces W6's **0.9265 -> 0.9434 on 7235 -> 7104** to four decimals.
> One phantom WAS recovered -- (0, 0) fell inside a real object once.
>
> **Of 402 misses: 199 (50.1%) sit ABOVE the 1.9x level** -- bright enough,
> lost to the area floor -- **and 198 (49.9%) below it**, where no rung
> reaches. They are different objects: median KMAS area **7.8** for the
> small against **26.9** for the faint and **95.0** for the recovered. The
> faint ones are 3x larger and still make no 304 A excess: a sunspot group
> with no EUV counterpart is a PHYSICAL statement. **Not a limb effect** --
> the missed sit CLOSER to disc centre (mu 0.818 against 0.784).
>
> **111 group-days (28.0% of misses, 1.56% of all 7104) are unreachable by
> the WHOLE pre-registered ladder**, so loosening could buy at most
> **0.9844** against 0.9434: a ceiling **+0.041** away.
>
> **The two detectors occupy DISJOINT corners and neither dominates**:
> baseline recall 0.91-0.98 at blending 0.39-0.56, adaptive 0.47-0.74 at
> 0.10-0.20. **Blended objects are 4x larger** (474.8 deg2 against 123.0 at
> the product cell) -- blending is carried by large envelopes, which is the
> object a saddle rule would split.
>
> **`2.2x / 4 deg2` reads the SAME recall as the product cell (0.9441
> against 0.9434) with SEVEN POINTS less blending (0.3938 against
> 0.4675)** -- licensed, pre-registered, unoccupied. **Recording it is the
> correct handling; moving to it is not.** That is a cell re-picked on a
> near-side statistic after the fact, which is exactly D4. `one_to_one` =
> recall x (1 - blending) is reported for all 12 cells SO THAT no one cell
> can be presented as the answer: descriptive, never an objective function.
>
> **Three cross-checks reproduce published numbers through a DIFFERENT
> path** (W4 re-detects, W6 reads label maps, this reads benchmark shards):
> blending 0.4675 against 0.4674, recall 0.9434 against 0.9434, adaptive
> 3.0x/15 recall 0.5390 against 0.5390.
>
> **The splitting rule should be calibrated on the DIFFERENT-ENVELOPE
> CONTROL**, not on this table: pairs known to be separate, matched on
> separation and mu, with no sunspot information in the loop. Agreement is
> then the OUTCOME. Any rule still needs its own pre-registration and would
> force the W3b gate and KMAS recall to be re-measured.

> ### THE SPLITTING DIAGNOSTIC: the SADDLE carries it; time and motion do not.
>
> Not a workstream and **not a pre-registration** -- a diagnostic with
> `probe_fragmentation.py`'s standing, keyed on nothing, read by nothing,
> `config/project.yaml` untouched. The note is
> [docs/notes/splitting_signals.md](docs/notes/splitting_signals.md).
> **3160 blended pair-epochs, 1199 pair-runs, 29 928 control rows**, over the
> product set and the promoted set as a partial answer key.
> `verify_pngs.py` **15 checks, 0 failed** over the complete 15 536-file PNG
> mirror; **411 tests pass**; `verify_w4.py` 50/0, `verify_w5.py` 37/0 and
> `verify_w6.py` **48/0** still pass -- the probe staled nothing.
>
> **Arm A (spatial topology) separates; Arms B and C do not.** Against the
> different-envelope control matched on separation and mu, the saddle depth
> in **percentile points** runs 5.03 against 26.64, **AUC 0.9835** pooled
> (n = 2610) and **0.9792** same-frame (n = 192); the saddle's own percentile
> runs 93.98 against 72.57. **The SAME depth in quiet-Sun units separates
> barely at all, AUC 0.5824** -- the conditioned field's upper tail is
> compressed, so quote the rank form and treat the field-unit form as the one
> a reader computes first. Arm B's two apertures sit at **0.21 sigma against
> their own epoch-shuffle null** at 12 h; Arm C's separation rate fails to
> beat its own residual scatter in **three runs out of four** (median span
> 5.0 d, scatter 0.76 deg/day). Single-frame excursions are a median
> **0.000** of epochs -- the PI's expectation about flares, measured.
>
> **The separations barely overlap and the matched n is the price**: 15.06
> deg for co-envelope pairs, 58.11 deg for the control. Never quote an Arm A
> number without it.
>
> **ARM B AT 6 HOURS CHANGES NOTHING, and the PNG cadence is why the
> question could be asked.** Three samplings through the SAME estimator
> (`probe_splitting_signals.arm_b`, imported): `fits12`, `png6`, and `png12`
> = **png6 DECIMATED**, so cadence is compared with the product held fixed --
> 6-h PNG against 12-h FITS would confound cadence with compositor. Gate
> **Spearman 0.9594** pooled and **0.9195** on which aperture is brighter,
> n = 21 820 over 10 910 epochs: **PASS** on Arm D's floors, reused. The
> re-measurement **reproduces the published arm**: `fits12` contrast gives
> **0.0607 on n = 1023**, section 5's number and n. Paired on **881 runs**,
> epochs go **9 -> 19 (p ~ 1e-146)** and the shuffle z goes **0.1693 ->
> 0.1726**, +0.07 sigma at **p = 0.092** -- in the WRONG direction for
> asynchrony. **Both |z| tails inflate** (z < -2: 2.6% -> 10.8%; z > +2:
> 9.9% -> 16.1%) because 6-hourly samples are more autocorrelated than
> 12-hourly ones and an EPOCH shuffle destroys all of it: only the ASYMMETRY
> is evidence, and it does not change. **Never quote the 6-h negative tail
> alone.** Single-frame transients FALL, 0.0061 -> 0.0022 (p 3e-9): an event
> filling one 12-h frame fills two or three 6-h ones, so **the 12-h transient
> fraction was an upper bound** and the PI's expectation holds more strongly
> at the resolving cadence.
>
> ### DEFECT D33: an EPOCH SHUFFLE is not a null for two autocorrelated series.
>
> It compares a SMOOTH series against a JAGGED one, so any two
> serially-correlated series beat it whether or not they are related, and it
> degrades as the sampling gets finer. Measured on **UNRELATED AR(1) pairs**
> at a nominal 0.05, it rejects at **0.05 when lag-1 is 0.21** and **0.10 at
> 0.59**, reaching **0.27 at 0.85**. The real series sit at lag-1 **0.21/0.25
> at 12 h and 0.49/0.59 at 6** -- a 6-hourly series is **2.4x more
> autocorrelated** -- so the 6-h negative tail was **mostly the null**.
> D30's shape again.
>
> **`detect/surrogates.py` supplies three nulls that keep the
> autocorrelation** and an EMPIRICAL p, never a z: circular shift (exact, but
> resolution **1/n**, so unusable at short n and NEVER for a cadence
> comparison -- 67% of 12-h runs cannot reach p < 0.05), block permutation
> (to a MEASURED length), phase randomisation (whole spectrum, no
> length-dependent floor). Under the last, the left tail grows **1.07**
> across the cadence step against the epoch shuffle's **1.49**.
>
> **The published 12-h Arm B is UNAFFECTED and if anything strengthened**: an
> over-rejecting null makes a NULL result harder to obtain. **Not transferred
> to W6's leakage null, which was NOT checked** -- it permutes bin assignment
> within a rotation and its statistic is a binned Fourier amplitude, a
> different structure. That is an open question, not a finding.
>
> ### W6'S LEAKAGE NULL WAS CHECKED AGAINST D33, and it HOLDS. D34 found instead.
>
> `pipelines/check_leakage_null.py`. On **500 H0 datasets** from the real
> marginals with no m = 3, the null rejects **0.0380** where 0.0500 is
> nominal, 95% CI **[0.0189, 0.0571]**: calibrated. Injected clustering
> breaks it -- 0.34 at measured strength 0.13, 0.67 at 0.57 -- but the real
> data's strength is **-0.0106**, none at all (flat semivariogram, 0.0481
> near against 0.0476 far). **D33's failure mode is present in principle and
> ABSENT IN FACT; the 6.18 and 7.40 sigma are not inflated.**
>
> **DEFECT D34: a fractional amplitude is not comparable across a
> residualisation.** `frac_m = amp_m / mean_bin`, and `residualise_on_mu`
> MOVES `mean_bin`: subtracting a per-mu-bin MEDIAN from a bounded, skewed
> score (mean 0.1359, median 0.0421) leaves a residual whose mean is the
> **skew**, not a level. `strict`'s amplitude rose **+15.3%** while the
> denominator fell **-31.4%**, so the published **8.33% -> 14.00% is
> 8.33% -> 9.60%** on a common denominator; `dominant_parent`'s **3.52% ->
> 4.10% is +0.4%** in the amplitude and nothing else. The comparison with
> W5's births (14.92%) and detections (0.60%) is **withdrawn** -- those
> divide by a mean COUNT per bin, which is a level.
>
> **NO VERDICT MOVES.** `amp_m` and `sigma_shuffle` are computed BEFORE the
> division, every sign stands, `strict` still leaks and `dominant_parent`
> still does not.
>
> **PI DECISION 2026-12-16: THE TABLE IS RESTATED on `frac_m_ref`**, the
> raw profile's level, which both rows of a policy share. `frac_m` is KEPT
> beside it in the stored product -- a measurement is not deleted for being
> the wrong one to quote. The re-run left **every pre-existing column
> bit-identical** and the 144-row per-bin profile unchanged; the table
> gained two columns and lost none. `verify_w6.py` is **48 checks**.
>
> **WHAT SURVIVES IS THE OTHER TAIL, and it argues AGAINST splitting.**
> Excess over the phase-randomised null at p < 0.05, in points: apart
> **+1.56 (12 h) / +2.61 (6 h)**, together **+4.13 / +5.70**. And only the
> right tail looks like anything -- left-tail runs are indistinguishable from
> the population on every covariate (separation 16.74 against 18.32, mu 0.800
> against 0.800), while right-tail runs are the **CLOSEST** pairs (11.91 deg)
> and the smoothest (lag-1 0.623). Pairs that sit nearer together brighten
> together, which is what ONE region does. **Arm A's saddle remains the only
> signal that separates.**
>
> **The PNG path reproduces the FITS at 304, so Arm D is readable -- and Arm
> D is a clean negative.** On the **COMPLETE mirror, 15 536 files / 8.3 GB**:
> gate **Spearman 0.9316** on the saddle percentile (pre-stated floor 0.60)
> and **0.8316** agreement on which core is brighter (floor 0.80), n = 285
> over 335 PNG frames: **PASS**. D5 blocks *calibration*, not *inversion*.
> Paired over **401** pairs measured in all three channels, the depth moves
> **+0.32 percentile points at 195 A (p = 0.021)** and **-0.20 at 284 A
> (p = 0.0011, the WRONG direction)**; 284 is shallower than 195 at
> p ~ 1e-20, so the hottest channel is the least useful of the three. **A
> coronal channel beats 304 by > 5 points for 11.7% of pairs** -- a minority
> worth a follow-up, nothing at the median.
>
> **Phase 1 (23% of the grid) and the full mirror agree, and that is the
> point of having run both.** No verdict moved and no sign flipped; every
> channel effect kept its size and direction while its p-value fell, which
> is a negligible effect measured more precisely, not a result waiting for
> data. The gate's n barely grew (282 -> 285) though its PNG frames did
> (195 -> 335): **the 06 and 18 UT frames have NO FITS counterpart**, so half
> this product is unpairable by construction. Core-order agreement fell
> 0.8582 -> 0.8316 against the 0.80 floor -- still a pass, and if a later
> sample lands below it that is a finding about the two composites, never a
> licence to lower the floor.
>
> **The 6-hourly mirror found observer gaps the 12-hourly FITS never
> sampled.** Index 0 is NO COVERAGE: median 0.0002-0.0005 of the panel, but
> **377 frames (2.43%) exceed 10%, up to 66.6%, over 165 distinct days**,
> against **three** such frames in 2446 science FITS (D14/D15) -- only 4 of
> the 377 land on one of them. 2013-11-13..17 holds 15 consecutive frames
> near 0.309. **The two composites do not lose the same thing**: at
> 2011-10-27 00 UT the FITS lost a 103 deg wedge and the NRL PNG shows 7.5%
> at 195/304 and 0.013% at 284. It is a property of the NRL product, NOT
> evidence about any FITS frame. `verify_pngs.py` checks the MEDIAN and
> reports the tail as a finding: its first version asserted a maximum, failed
> on a real 32% frame, and would have been "fixed" by loosening it.
>
> **171 A DOES NOT EXIST in this product, and the decision to add it was mine
> to get wrong.** `EUV_synchronic/euvi_aia/` serves **195, 284, 304** only;
> `euvi_aia/171/` is a 404. The sequence has two coronal points, not three.
>
> **Two defects, both D30's or D26's shape.** **D31**: `topology.analyse`
> keyed seeds by pixel with a plain dict, so two seeds on one pixel lost one
> and the pair read NaN -- *never connected*, when they are the same pixel.
> 24 of 169 pair-epochs in the first pass, all in the set with the smallest
> footprints. **D32**: with two apertures a common-mode residual correlation
> is **-1 by construction**; it is not reported, and the shuffle null runs on
> the mu-regressed series instead.
>
> **It selects nothing.** KMAS is near-side only and the near side rotates at
> hazard H1's period, so a splitting rule chosen by minimising blending would
> be a rule chosen by an observer-locked statistic (hard rule 8, decision
> D4). Any rule needs its own pre-registration first, and would force the
> W3b gate and KMAS recall to be re-measured.

> ### W6 cross-linked KMAS, and found a Carrington-FIXED phantom in W4's recall.
>
> **127 764 link rows over 18 track sets, 41 distinct recurrence assertions
> of which 5 pairs survive at the product set, 28 237 scored tracks.**
> `verify_w6.py` **48
> checks, 0 failed**; **355 tests pass** (43 new). `verify_w4.py` 50/0 and
> `verify_w5.py` 37/0 still pass -- W6 staled nothing, and the track hash is
> still `e406c120`. The plan is [docs/plans/w6.md](docs/plans/w6.md); the
> crosslink key is `29a7a838`.
>
> **DEFECT D29: a KMAS day with no groups is a group at the origin.**
> Latitude 0, longitude 0, area 0, null id, timestamp exactly `00:00:00`.
> (0,0) is a valid coordinate, so the NaN-position filter passed it, and
> **131 phantom group-days sat in W4's recall denominator at Carrington
> longitude 0 -- a Carrington-FIXED point**, in a project whose Headline B is
> active longitudes. This is **D15's shape in a different file**.
>
> **W4's published recall is superseded**: baseline primary **0.9265 ->
> 0.9434** (7235 -> 7104 group-days), promoted primary **0.5292 -> 0.5390**.
> **These are estimator corrections and they move NO operating point.** The
> gap behind the PI's choice of the baseline catalogue for W5 stands at
> 0.9434 against 0.5390 -- the same argument. No cell moved, no verdict is
> revised, and the W3b gate transfer is untouched.
>
> **The two recall paths agree to -0.000048.** W6 reads stored label maps,
> W4 re-detects from the cube; 300 sampled links re-read from the cube, 0
> disagree. Recall is flat in mu to the WINNING observer (0.8837-0.9579), and
> blending reproduces at **46.79%** against W4's 0.4674 and W5's 46.74%.
>
> **D6 is repaired, on KMAS timestamps alone.** 1424 group_ids -> 1435
> `kmas_uid`s, 11 split, 80 group-days (1.09%) flagged. `uses_euv` is
> validated false and a test parses the module: EUV continuity is the
> EVIDENCE for a recurrence, so it may not also decide which ids to split.
> The constant is a **structural separator** -- the measured empty band runs
> **8.00 d to 309.01 d** and 27.2753 d sits inside it for a physical reason.
>
> ### The recurrence product is 5 PAIRS, not 131. COUNT PAIRS, NOT ROWS.
>
> The clean table holds **131 ROWS over 18 track sets x 2 policies**, and
> those sets are **18 overlapping views of the same Sun**, so that number is
> not a count of anything physical. Deduplicated: **41 distinct group-pairs,
> 64 distinct KMAS groups**. **At the product set
> `baseline_1.9x15_parity_howard_g2`: `strict` 1 pair, `dominant_parent` 5
> pairs (strict's is one of them), over 10 distinct sunspot groups**, every
> one with far-side nodes between the sightings. As a fraction: **10 of 1435
> groups in the window (0.70%), 10 of 1293 matched to an EUV object
> (0.77%)**. **That is a YIELD, never a survival rate** -- the failures are
> in no denominator here (D26).
>
> **The funnel, and the two policies fail for OPPOSITE reasons.** Of 1293
> matched groups: `strict` has 880 tracks holding >= 2 groups but its tracks
> are short (median ~1.5 d), so the two groups are almost always
> *simultaneous* -- blending, not recurrence -- and exactly **1** pair is
> ever a rotation apart. `dominant_parent` survives merges, reaches **2945**
> pairs a rotation apart, and then **purity removes 99.8%** of them, because
> those long tracks are complexes holding six or seven groups at once and a
> seven-group complex asserts 21 pairs while meaning none of them.
>
> Purity is **concurrency** (most identities held at ONE epoch), a **column,
> never a cut**, and `clean` (purity == 1) was named before the run. The
> row-level distribution runs 1-8 with the bulk at 6-7. A looser
> `purity_local` would publish **398 rows instead of 114** under
> `dominant_parent` -- reported, **decides nothing**, and switching is a
> re-registration and the PI's.
>
> ### THE RECURRENCE TABLE IS NOT A SURVIVAL STATISTIC (D26's shape again).
>
> A link exists only where identity ALREADY carried; the failures produce no
> link, exactly as they produce no transit. `recurrence_schema.validate`
> **raises** on a `survived` column, `is_survival_statistic` is validated
> false, and a test asserts each. Headline A is still W10's.
>
> **The score separates -- and is substantially an EXPOSURE detector.**
> `dominant_parent` 9728 tracks / 8.59% base rate, `strict` 18 509 / 13.64%,
> **100% scored out of sample** by Carrington-rotation parity. Quintiles run
> Q1 0.0024 -> Q5 **0.5003** (strict). But the largest standardised
> coefficient under both policies is **`n_near_side_nodes`, +1.97 to +2.76**,
> larger than any morphological term. **Quote the separation with that
> caveat.** Calibration is within +/-0.02 except at mu < 0.2, where the score
> **over-predicts by +0.057** (strict).
>
> **`strict` leaks the observer's geometry and mu conditioning makes it
> WORSE.** m = 3 in observer-frame longitude: `dominant_parent` 3.52% raw ->
> 4.10% residual, both **not significant**; `strict` 8.33% at **6.18 sigma**
> -> **14.00% at 7.40 sigma**. For scale, W5's births are 14.92% and all
> detections 0.60%. **It decides nothing** (`decides = False` on every row),
> it is not a reason to prefer a policy, and it goes to W9 as a selection
> effect.
>
> **DEFECT D30: a Poisson floor does not apply to a weighted mean.** It is
> the sd of a COUNT; the bin value here is a mean probability of order 0.1,
> so it returned **0.015 sigma for a 7% modulation** -- quietly, in the
> reassuring direction. Significance now comes from a **within-rotation
> shuffle null** and `sigma_poisson` is absent from the output.
>
> **The mu systematic is removed.** Residual **-0.9109 deg/day at mu 0.2-0.3
> to +0.2679 at 0.9-1.0, swing 1.1820** (W5 measured ~1.2 its own way). A
> per-mu **median** lookup, no functional form, D28 not repeated; a track in
> an unmeasured bin keeps its raw drift and is flagged. The latitude profile
> moves from **0.2363 to 0.0292 deg/day** median distance from `howard`,
> eightfold, with no rotation law in the correction. **This is NOT a
> rotation-rate measurement and W6 publishes none** (hard rules 7, 15).
> `allen` is still **not** a sunspot law (D24). The sunspot-vs-plage
> comparison itself waits for **W10** (PI decision Q4).
>
> **Open and recorded as open**: does `purity_local` become the rule
> (131 -> 415 rows)? Is **5 pairs** at the product set a catalogue, or a
> worked demonstration for the paper? Does the `strict` leakage change what
> W9's null must preserve?

> ### W5 tracked the Sun, and lineage -- not association -- is the work.
>
> **18 track sets, 1 094 615 nodes, 1 078 036 edges, 573 302 tracks.**
> `verify_w5.py` **37 checks, 0 failed**; 312 tests pass. The label cube is
> the detector *bitwise* (worst |label diff| **0** over 25 re-detected
> (frame, cell) maps) and its counts match W4's own shards, so the primary
> cell reproduces **59 013 objects, 24.1 per frame** and the promoted cell
> **24 212, 9.9 per frame**.
>
> **Association is easy and the lineage is ambiguous, exactly as OUTLINE §4
> said.** Only **4175 births and 4466 deaths** in 59 013 detections, median
> identity-edge IoU **0.671** -- 93% of objects link both ways. But
> **19 857 of 60 365 edges (32.89%) are merge, split or both**: hazard H3,
> sized. That, not lost association, is why tracks are short.
> `strict` gives **18 509** tracks (max 56.5 d), `dominant_parent` **9728**
> (max **303.5 d**) -- a factor 1.9 in count and 5.4 in lifetime, which is
> why both are reported and neither is a hidden assumption.
>
> **The rotation law barely matters, and that is a contribution.**
> Consecutive-frame edges are **identical under all four laws**; only gap
> edges move, by 3 in 60 365. With no longitude gap, identity is *observed,
> not inferred*, so the 2025 review's warning about sensitivity to the
> assumed rotation rate does not bite here.
>
> **The tracks reproduce a rotation profile nobody fitted to them** -- the
> only external-truth check available with no ground truth. Shape
> correlation **0.977 (howard) / 0.979 (snodgrass) / 0.967 (allen)** over 18
> latitude bins. It does **not** discriminate between the laws and W5
> publishes **no rotation rate**. The offset is partly instrumental: the
> residual runs **-0.91 deg/day at mu 0.2-0.3 to +0.27 at mu 0.9-1.0**.
>
> ### THE PRE-REGISTERED SURVIVAL STATISTIC IS VACUOUS (D26). READ W5 §6.
>
> `survived_transit` is `n_far_side_transits > 0`, and a transit is
> **defined** as a far-side run with near-side nodes on both sides *inside
> one track*. It cannot exist unless identity already carried across it, so
> the column reads **1.0000** under both policies and no data could change
> it. **Never quote it as a result.** The failures it should count produce
> no transit at all -- the track just ends.
>
> It is kept verbatim (the pre-registration names it; a measurement is not
> deleted for being inconvenient), with `n_far_side_entries`,
> `n_far_side_returns`, `ends_on_far_side` and `starts_on_far_side` beside
> it. Continuity is **804 returns from 813 entries (0.9889)** -- but that
> still conditions on the crossing having succeeded. **A real denominator
> needs `preregistered.tracker.survival_definition` changed, which is a PI
> decision, not an edit.** OUTLINE assigns the Headline A claim to W10.
>
> **The blinded control, by contrast, is a real measurement**: of the 53
> tracks completing a far-side passage, **100% would be recorded as two or
> more separate regions** from Earth alone (mean 2.09 identities). Over all
> 11 375 tracks it is 1.018, because most never leave the near side --
> **both are reported and neither may be quoted alone.**
>
> **W5's own H1 exposure, which nothing upstream looked at**: births are the
> most observer-locked event, m = 3 share **14.92% at 1.61 sigma** against
> all detections' 0.60% at 0.24. **It decides nothing** (`decides = False`)
> -- the gate was scored on detection counts and is settled. A selection
> effect for W9.
>
> **Scores**: fixture **TRA = 1.0000** (0 FP, 0 FN, 0 node splits); real
> series tracked backwards **Jaccard 0.99935** (60 345 of 60 365 edges);
> halving the cadence leaves ratio 0.5753.
>
> **Fragmentation is answered, both ways.** Blended envelopes merge/split
> **~2x as often** (0.46/0.44 against 0.25/0.24) and live **3 nodes against
> 9**; **72.17%** of blended baseline objects resolve into >= 2 separate
> promoted tracks. **It selects nothing**, and lifetimes are NOT compared
> (D6 sits on that axis).
>
> **Two W5 defects found and fixed**: **D27** a *clipped* label map breaks
> `detect`'s contiguous numbering and made phantom NaN nodes -- the blinded
> control read 25 identities per region before the fix and 2 after;
> **D28** inverse-variance weighting by a formal OLS error on 3-point fits
> manufactures false precision (neighbouring bins +1.249 and -1.937 deg/day
> at +/-0.010). The profile quotes the **median**.
>
> **For W6**: `allen` and `howard` differ by **0.114 deg/day at the equator**
> and 0.008 by |lat| 30, so sunspot-vs-plage is separable only near the
> equator -- and the mu systematic above is **ten times that separation**.
> Remove it first. And `allen` is **not** a sunspot law (D24).

> ### W4 built the catalogue, and the W3b gate applies to it -- measured.
>
> PI decision D1 licensed hardening the provisional detector rather than
> replacing it, so the gate's verdict would transfer *verbatim*. That is a
> claim about objects, so `verify_w4.py` check 7 checks it against objects:
> W4's detections against W3b's own shards, **360 (frame, cell) comparisons,
> worst |area diff| 0.0e+00**. The rule did not change; everything around it
> did -- the wedge mask, per-object attributes, QC, provenance, resumability.
>
> **735 872 detections** over 2446 frames and six cells; primary cell
> (1.9x / 15 deg2) **59 013 objects, 24.1 per frame** against scoping's
> independent 22 at native FITS resolution. **2411 objects (4.09%) straddle
> Carrington 0/360** -- the wrap measurement OUTLINE calls a genuine
> contribution. 1.6x / 4 deg2 is kept with `licensed = False`, never deleted.
>
> **KMAS near-side recall is 0.9265** at the primary cell over 7235 group-days
> and is **nearly flat in emission angle (0.8837-0.9387)** -- the completeness
> curve W9 needs. It is **recall only**: an EUV detection with no sunspot group
> is spotless plage, not a false positive, and the 4.21:1 excess sits inside
> the published 2-5x. It **selects nothing** (hard rule 8, decision D4).
>
> **KMAS and this project agree on Carrington longitude**, checked rather than
> assumed: 99.16% of group-days fall within 90 deg of our SPICE sub-Earth
> longitude, p99 separation 85.5 deg.
>
> ### Stage 5 gated a second detector, and the verdict is PROMOTE.
>
> The pre-registered adaptive threshold `mu + k*sigma` over |lat| <= 60 passes
> the gate **6 of 6** cells (sigma 0.07-0.31) against the baseline's **5 of
> 6**, with signal recovery **6 of 6** (0.77-1.20). The rule -- *gate_cells
> >= 5 AND recovery >= 0.5* -- was committed before the run.
>
> **The promoted catalogue is `output/catalog/detections_w4_adaptive_parity.parquet`**:
> 220 039 detections, primary cell **k = 3.0 / 15 deg2, 24 212 objects,
> 9.9/frame**. Build it with `bash pipelines/run_w4.sh --promote`.
>
> **The baseline catalogue is kept, and that is enforced, not intended.**
> `preregistered.promotion.keep_baseline_catalogue` is validated true; the
> detection products sit on distinct resume keys -- detect `edf5874a`,
> upgrade `f277d62c`, promoted `e83b7071`, and W5's tracks `49b39c35`
> (`TRACK_SECTIONS`, so re-deciding what W5 tracks restamps tracks and
> nothing else). The baseline is the evidence behind the gate transfer above
> -- overwriting it would make the promotion unauditable.
>
> **Two caveats travel with the verdict, always.** (1) **sigma = frac_m *
> sqrt(N / n_bins) exactly**, and the promoted primary holds **0.410** of the
> baseline's objects, so roughly half the margin is counting, not physics.
> Quote the decomposition, never sigma alone. (2) **Recall belongs to a
> detector, never to the data.** Both curves are measured; never pair one
> catalogue's completeness with the other's objects.
>
> ### The promotion cost completeness, and that is an open PI decision.
>
> The promoted catalogue recovers **0.5292** of near-side KMAS groups at its
> primary cell against the baseline's **0.9265**, on the same 7235 group-days
> -- and every adaptive cell is below every baseline cell (0.7273 loosest
> against 0.8915 strictest). The curve keeps its shape (flat, 0.4419-0.5512),
> so it is usable; it is simply much lower. Blending falls with it: **0.1533**
> of recovered groups share an EUV object against the baseline's 0.4674.
>
> **This does NOT revise the verdict and must not** -- the rule was
> pre-registered on the gate and recovery, and KMAS selects nothing (hard rule
> 8, decision D4). The near-side statistic now *disfavours* the promoted
> detector, which is exactly when that rule earns its keep.
>
> ### PI DECISION 2026-12-16: W5 TRACKS THE BASELINE CATALOGUE.
>
> `output/catalog/detections_w4_parity.parquet`, **1.9x / 15 deg2, parity
> epsilon**, taken on completeness: Headline A asks whether a region SURVIVES
> a passage, so it is bought in recall, and 0.5292 against 0.9265 is the
> whole argument. Recorded in `preregistered.tracking` -- the only place it
> is written down, and what W5 reads via `_w4_common.tracking_catalogue()`.
> **Never hard-code a catalogue filename in W5.**
>
> **It does NOT revoke the promotion, and the code will not let it.**
> `promoted` still reads true, `promotion.primary.detector` still reads
> `adaptive`, stage 5's manifest still records PROMOTE, and
> `tracking.revokes_promotion` is validated false. A gate decided one, the PI
> decided the other, and they answer different questions. If you ever find
> yourself "resolving" the apparent contradiction, stop: that would delete a
> pre-registered verdict with a completeness measurement. `verify_w4.py`
> check 19 and three tests fail if either record is edited into agreement
> with the other.
>
> **Nor is it decision D4 being broken.** D4 forbids a near-side statistic
> from re-picking an OPERATING POINT after the fact. Here no cell moved; the
> choice moves TOWARD the larger measured systematic (baseline frac_m 0.66%
> against 0.38%, gate 5 cells against 6), so it makes Headline B harder and
> cannot manufacture a detection; and the W3b gate was measured on this
> catalogue verbatim.
>
> **Still open, and recorded as open**: which catalogue W9's longitude
> statistic runs on (the promoted one is the better instrument for it); the
> middle cell k = 2.5 / 4 (gate 0.22, recall 0.7273) that neither primary
> occupies; and whether the missing 47% are small regions or faint ones.
>
> **The re-read the plan required found the upgrade attributed to the wrong
> paper (D24).** `mu + k*sigma` with k = 3 for 304 A is **Jha et al.,
> arXiv:2609.00225** (accepted ApJS) section IV.1, not Hamada et al. 2024,
> which states no multiplier. Two further gaps, reported rather than hidden:
> the published statistic is **iteratively sigma-clipped** where the
> pre-registration names plain moments (sigma_clipped is 0.392 of sigma_plain
> here, so they are different rules -- both are run, the pre-registered one
> decides, and the clipped one passes only 5 of 6), and the published area
> floor (~120 MSH = 2.48 deg2) is **below** both of ours, so the floors are
> not inherited from it.
>
> **A sigma-based threshold is activity-dependent**, where the baseline's is
> not: level(k=3) runs 3.945 -> 4.070 (+3.2%) from the quiet third of frames
> to the active third, against the baseline rung's +0.1%. sigma_field also
> rises +24.7% over the series while the quiet Sun falls 17.2%. Both are
> measured, plotted (h07) and carried to W9 as selection effects.

> ### W3b re-ran the gate with a brightness-dependent ε, and it PARTIALLY passes.
>
> **Read both verdicts in order.** W3 ran the pre-registered gate and failed it
> **18 of 18**. W3b changed the correction — pre-registered in commit `2fb2eeb`
> *before* it was run — and passes **5 of 6** cells, with the signal-recovery
> guard satisfied **6 of 6**. The one failure is the loosest rung and smallest
> area floor, **1.6× / 4 deg² at 1.60σ** against a pre-registered 1.0σ.
>
> **The model is the minimal extension of the one that failed:**
> `ε(μ, lat, q) = 1 + a(lat, q)·(1 − μ)`, the published AFT form with its one
> coefficient depending on the pixel's brightness quantile, forced
> non-increasing in q so conditioning can never reorder two pixels. At the
> equator `a` runs **+0.471 (q = 2) → −0.319 (q = 99.5)**: defect D20's sign
> reversal, reproduced as a fitted model. Full quantile mapping was
> deliberately **not** used — it would pass the gate by construction.
>
> **Three guards, all pre-registered:** the model is minimal; the fit is out of
> sample (`carrington_rotation_parity` — **0 of 50** rotations saw their own
> half); and a known Carrington-fixed signal injected at 123.0° must survive,
> recovered at **0.88–1.15** of the raw field's detected excess against a floor
> of 0.5. The object-space m = 3 share falls from **7.38–19.58%** (quiet-Sun
> conditioned) and **3.53–7.93%** (raw) to **0.66–2.60%**.
>
> **What this licenses is the pre-registered MIDDLE outcome**: Headline B
> proceeds **restricted** to 1.9× and 2.2× at both area floors and
> 1.6× / 15 deg², with the restriction reported and 1.6× / 4 deg² excluded, and
> with **both attempts reported in order**. The out-of-sample halves disagree
> at the 4 deg² floor (even 6/6, odd 4/6), which points the same way.
> `σ_empirical` passes 6 of 6 but is **not** the pre-registered statistic and
> must not be substituted. **The PI's call is now narrower than W3's:** does
> Headline B proceed on the restricted ladder? See the W3b report §7.

> ### W3 ran the gate, and the gate did not pass.
>
> **Headline B (active longitudes) does not survive as pre-registered.** The
> criterion — the observer-locked modulation in stacked object counts must be
> ≤ 1.0σ of that stack's Poisson floor — **fails in 18 of 18 cells**: every
> field (raw, conditioned, conditioned with a μ floor), every rung of the
> ladder, both area floors. The closest is the **raw** field at 2.2× / 15 deg²,
> at **1.14σ**.
>
> **Hazard H1 is confirmed, not refuted.** On the FITS, over 3.6 years, against
> W2's true emission angles, the observer-locked term is m = 3 dominated at
> **25.24** — against scoping's **24.4** on byte-scaled PNGs over a 50-day
> block. Two independent measurements, 3% apart.
>
> **What failed is the correction, and W3 measured why (defect D20).** The
> 304 Å centre-to-limb curve **depends on brightness and reverses sign**: the
> limb/centre ratio runs 1.496 (p10, quiet Sun) → 0.881 (p99, AR cores) at
> |lat| < 15, and 1.291 → 0.603 at |lat| < 50. ε is fitted on the quiet Sun and
> applied to every pixel, so conditioning **over-corrects active regions** and
> makes the object-space systematic *worse* at every rung (m = 3 share
> 0.035–0.079 → 0.074–0.196) even while it improves brightness-space statistics
> (m = 3: 25.24 → 13.31). Any future conditioning must be brightness-dependent.
>
> **The next step is a PI decision, not a coding task** (OUTLINE §6): re-scope
> to Headline A alone, or pre-register a brightness-dependent ε and re-run the
> gate. **Do not start W4 against Headline B without that decision.**

W0 delivered: repo layout, the `stereo-bfly` env, the hashed config with the
pre-registered ladder and rotation laws, the grid/reduce/store/resources/
provenance modules, three fixtures (synthetic with ground truth, 3 real reduced
frames with verbatim headers, a KMAS excerpt carrying its F2 defect), both docs,
and 60-odd tests including an end-to-end smoke test that detects, wrap-handles
and links the synthetic cube against ground truth without touching the archive.

W1 delivered: the verified 76 GB mirror of the harvest window, the 0.4°/px Zarr
cube with its coverage variable, the populated frame manifest, the observing-slot
table, the detached-run machinery, and three findings:

- **The FITS science window ends 2014-08-18, not 2014-09-30** (D13). The next
  frame is 441 days later; `era.science.end` is now the measured value.
- **A missing observer does not always arrive as NaN** (D15). On two science
  frames a 125° and 103° wedge of longitude arrived as near-zero *finite* noise,
  so every guard reported 0.00% longitude gap and 99.99% coverage while a third
  of the map was unobserved — and the zeros set those frames' thresholds 25–34%
  too low. `preregistered.low_signal_floor` now defines no-data as NaN **or**
  sub-floor, in one place every statistic routes through.
- **One frame does lose an observer honestly** (D14, as NaN). Three of 2446
  science frames are affected in total; all three are flagged, none dropped.
  W3 settled what to do with them: mask the wedge, keep the frame.

Not done in W1, deliberately: SPICE and the D9 `L0` discrepancy (W2), the PNG
mirror and decode (W2 for the ephemeris cross-check, W8 for the burned-in NOAA
labels), the 195/284 channels, detection/tracking/catalogue (W4/W5/W7).

W2 delivered: the verified SPICE kernel mirror, the per-frame observer
ephemeris, the `mu`/`winner` geometry cube, the PNG marker cross-check, the
seam measurement, and these findings:

- **Defect D9 is resolved, and it was never a disagreement about convention.**
  The closed form advances L0 at a *uniform* synodic rate; Earth's orbital
  angular velocity is not uniform. `sunpy − closed form` is a smooth **annual**
  curve of ~1.4° amplitude. `grid.L0` is confirmed authoritative, and the
  closed form must never be used for a longitude the science depends on.
- **The three one-observer frames name their missing observer from geometry
  alone** — SDO on 2013-03-11 and 2011-10-27, STEREO-B on 2012-03-25 — and
  measure the compositor's effective limb cutoff, which is *not* the same on
  all three.
- **The PNG sub-observer markers are small 2–3 px dots, not the ring-and-cross**,
  settling the scoping note's open question; they agree with SPICE to ~0.6°.
- **The inter-instrument seam is a tilted curve, sweeping a median 10.8° of
  longitude across |lat| ≤ 45 (p90 14.8°)** — comparable to or wider than the
  window one would search in, so any column-wise seam statistic measures noise.
  Seams must be de-tilted before they are stacked.
- **The compositor did not use the closed form.** The measured-minus-predicted
  seam longitude carries an annual term of **0.085 ± 0.085°** — consistent
  with zero, and excluding the closed form's 1.914° at 22σ. The cube's
  longitudes carry **no annual systematic**, which is the risk Headline B
  could not have absorbed. Note the per-frame seam itself is **not** detectable
  at 304 Å (seam/control gradient ratio 0.814); the bound comes from the
  de-tilted stack over 400 frames.

W3 delivered: the CLV stack, the ε model, the conditioned cube, the gate, and
beyond the verdict above:

- **A measured 304 Å quiet-Sun centre-to-limb curve** — a deliverable in its
  own right, since no fitted one usable for completeness correction exists.
  In the AFT form, **a = 0.683** at the equator rising to **0.962** at
  |lat| 57.5, against the one published value **0.36**. The AFT form fits this
  product poorly (rms 0.02895 against 0.00690 for a cubic), so that is a
  comparison, not a replacement.
- **ε must be fitted by NNLS and never extrapolated downward.** An
  unconstrained cubic was non-monotone in 8 of 12 bands and dipped to 0.874,
  inventing a darkening near disk centre out of an extrapolation.
- **The CLV *shape* does not drift**, at 1.3σ over 48 rotations, even though
  the *level* does (D4/H2).
- **The inter-instrument spread is 3.64%** at disk centre (D5) — measured,
  reported, deliberately **not** applied.
- **A hard μ floor would have reintroduced H1 as a hard aperture**: the cut is
  flat in the Carrington frame (m = 3 amplitude/mean 0.002) but three-lobed in
  the observer frame (**0.704**), rotating at the Carrington rate. No floor is
  applied; the fit is capped instead, and flat-extended pixels are flagged.
- Four of W3's own defects, all "wrong but plausible" numbers, are D16–D19.

Not done in W3, deliberately: a brightness-dependent ε (**done in W3b**, see
above), the 195/284 channels, the KMAS cross-link (W6), and the null itself
(W9). The detector in `detect/baseline.py` is **provisional**: it sizes a
systematic, it does not build a catalogue — if W4 replaces it, the W3b gate
must be re-measured, which is why it is reported across the whole ladder.

W3b delivered: `photometry/quantile_eps.py` (the `a(lat, q)` model with its
isotonic constraint), the injected-signal and recovery statistics in
`photometry/gate.py`, two detachable stages (`measure_clv_quantiles.py`,
`test_h1_q.py`), `verify_w3b.py` (**11 checks, 0 failed**, including the D20
diagnostic the fit never saw at corr 0.997), the figure set `g01`–`g04`, and
the verdict above. Its ledger keys on `work_hash_q()` — `PHOTOMETRY_SECTIONS`
plus the dotted leaf `preregistered.second_attempt` — so **no W3 product went
stale**: every W3 manifest still carries `ec88fabc…`.

Not done in W3b, deliberately: a better functional form (the AFT form was kept
so the gate result stays attributable; W3 measured a cubic fits 4× better), the
1.6× / 4 deg² cell, per-observer conditioning (still D4: measured, not
applied), and everything W3 left out.

W6 delivered: the repaired KMAS reference and the observing-day record
(`crosslink/kmas_repair.py`), the cross-link over all 18 track sets
(`crosslink/link.py`), the recurrence table under both policies with purity as
a column (`crosslink/recurrence.py` and `catalog/recurrence_schema.py`), the
out-of-sample sunspot-likelihood score (`crosslink/score.py`), the three
mandatory mitigations with a shuffle null (`crosslink/leakage.py`), the
emission-angle correction (`track/drift_mu.py`), six detachable stages,
`verify_w6.py` (**48 checks, 0 failed**, 7 added by D34 and its
restatement), 43 new tests, the figure set
`k01`-`k07`, and the two defects D29 and D30 above.

Not done in W6, deliberately: the sunspot-versus-plage drift comparison (W10 —
W6 removes the systematic that blocked it and publishes no rate); any survival
claim (W10, and it needs `survival_definition` changed first); choosing which
catalogue W9's longitude statistic runs on (still open, as W4 recorded it);
adopting `purity_local` (reported at 398 against 114, decides nothing);
resolving the `strict` leakage (measured at 9.60% / 7.4σ after D34's
restatement, carried to W9 as a selection effect, re-opens no gate); and re-publishing W4's report with the
corrected recall — the corrections are stated in the W6 report, in the
workstream that measured them.

## Verification

```bash
conda env list | grep stereo-bfly            # must be under /d0
df -h /home                                  # must be unchanged by a build
grep -rn "import cuml\|import cupy\|import torch\|import jax" stereo_butterflai/
grep -rn "cpu_count()" stereo_butterflai/ pipelines/
python pipelines/check_conventions.py
python pipelines/make_fixtures.py --check
python pipelines/verify_w1.py                # 44 independent cross-checks
python pipelines/verify_w3.py                # epsilon and the gate, cross-checked
python pipelines/verify_w3b.py               # the brightness-dependent eps, cross-checked
python pipelines/w3_report_numbers.py        # every number in both W3 reports
python pipelines/verify_w4.py                # 50 cross-checks incl. the W3b gate transfer
python pipelines/verify_w5.py                # 37 cross-checks on the lineage and the drift
python pipelines/w5_report_numbers.py        # every number in the W5 report
python pipelines/verify_w6.py                # 48 cross-checks on the cross-link and the score
python pipelines/verify_w10.py               # 32 cross-checks on Headline A
python pipelines/build_passages.py           # W10 stage 1: the DENOMINATOR, first
python pipelines/test_terminator_gate.py     # W10 stage 3: THE GATE; can halt W10
python pipelines/measure_survival.py         # W10 stage 2: the three rungs
python pipelines/test_survival_nulls.py      # W10 stage 4: both nulls, H0-validated
python pipelines/measure_earth_equivalent.py # W10 stage 5: the degeneracy, retired
python pipelines/make_w10_figures.py         # the W10 figure set v01-v06
bash   pipelines/run_w10.sh --detach         # the whole W10 chain, detachable
bash   pipelines/run_w10.sh --status         # from any later shell, any day
python pipelines/w6_report_numbers.py        # every number in the W6 report
python pipelines/probe_splitting_signals.py  # the splitting diagnostic, Arms A/B/C
python pipelines/probe_splitting_channels.py # Arm D, gated on the 304 PNG
python pipelines/probe_splitting_cadence.py  # Arm B at 6 h, gated on the same
python pipelines/probe_splitting_nulls.py    # the tail, against 3 nulls (D33)
python pipelines/check_leakage_null.py       # is W6's leakage null a null? (D34)
python pipelines/probe_mu_death.py           # can the mu-dependent death rate be fixed?
python pipelines/probe_kmas_agreement.py     # recall AND blending, all 12 cells
python pipelines/measure_maxima_pairs.py     # maxima-seeded pairs; KMAS not read
python pipelines/calibrate_splitting_rule.py # theta from the control; may write NOTHING
python pipelines/verify_pngs.py              # the PNG mirror; must be 0 bad
bash   pipelines/run_w5.sh --detach          # the whole W5 chain, survives a disconnect
bash   pipelines/run_w5.sh --status          # from any later shell, any day
bash   pipelines/run_w6.sh --detach          # the whole W6 chain, detachable
bash   pipelines/run_w6.sh --status          # from any later shell, any day
bash   pipelines/run_w4.sh --promote --detach   # rebuild the promoted catalogue
python pipelines/w4_report_numbers.py        # every number in the W4 report
pytest -q
python pipelines/make_w0_figures.py --native <dir-with-one-native-frame>

# W1, unattended: start it, then disconnect anything you like
bash   pipelines/run_w1.sh --detach
bash   pipelines/run_w1.sh --status      # from any later shell, any day
tail -f output/logs/w1_chain_latest.log
python pipelines/harvest_fits.py --verify   # re-hash the mirror; must be 0 bad
```

W10 delivered: the Earth-blind passage denominator
(`track/passages.py`), the three survival rungs as predicates over the one
stored lineage graph (`track/survival.py`), the passage table validated on
write and refusing `survived_transit` outright
(`catalog/survival_schema.py`), five detachable stages, `verify_w10.py`
(**32 checks**), 19 new tests, the figure set `v01`-`v06`, the two defects
D35 and D36, and hard rules 22-24.

Not done in W10, deliberately: re-running W5's blinded control on the
promoted set (its cube exists for the baseline only, so A2's corroboration
is labelled a baseline number); any attempt to fix the baseline detector's
mu-dependent death rate (the finding is published, the repair is not
attempted); a usable upper-bound form for S3 (every one needs either a
looser chance target -- a re-registration -- or a per-region drift
prediction, which hard rules 7 and 15 forbid); a cadence-gap-aware
denominator (64% of passages straddle a gap, and the gap-free subset is
reported instead); the sunspot-versus-plage comparison (W10 adds nothing to
it, and no KMAS quantity entered W10 at all); and anything touching
Headline B, which is still blocked on two PI decisions.

## Related repos

- `/d0/amunozj/git_repos/sunspot-homogenization` — produces the KMAS near-side
  reference (`output/groups/kmas/kmas_12_final_all_1954-2026.csv`). Its findings
  F1 and F5 are our D8 and D7; its F2 is our D6.
- `/d0/amunozj/git_repos/butterflai2` — the project this feeds back into (W11).
