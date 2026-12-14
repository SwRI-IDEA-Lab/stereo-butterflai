# Test fixtures

Three fixtures, each with a different job.

| fixture | committed? | what it is for |
|---|---|---|
| `synthetic/` | generator + manifest only | **ground truth.** Known-answer tests for wrap-around, lineage (merge/split/birth/death), and both measured hazards H1 and H2. |
| `real/` | yes, ~1 MB | **reality.** Real headers, real NaN pattern, real intensity distribution. See `real/PROVENANCE.md`. |
| `kmas_2012.csv` | yes, 86 kB | **the near-side reference**, including rows that carry the sibling repo's F2 defect so W6's repair guard has a positive case. |

The synthetic cube is regenerated at test time from a fixed seed
(`pipelines/make_fixtures.py`) and checked against the committed SHA-256 in
`synthetic/manifest.json`, so the repo stays small and drift is still caught:

```
python pipelines/make_fixtures.py          # write it
python pipelines/make_fixtures.py --check  # verify it is reproducible
```

## The synthetic fixture carries the hazards on purpose

The project's kill criterion is that hazard **H1** — the m=3 observer-locked
systematic — turns out not to be separable from real structure. W3 is the gate
where that gets decided. Baking a **known** ±6% m=3 modulation, locked to three
sub-observer longitudes that circulate at the Carrington rate, into the fixture
means W3 arrives at that gate with a calibrated instrument instead of meeting
the real thing cold.

Likewise **H2** (threshold non-stationarity): the fixture compresses the
measured 373 → 215 DN/s quiet-Sun fall into its 8 frames, applied as a
multiplicative gain. A fixed absolute threshold fails that test and a per-frame
relative threshold passes it. Measured on the current fixture:

| threshold policy | detected area, frame 0 → 7 | CV |
|---|---|---|
| fixed, `1.9 × 373 DN/s` | 1186 → **169** deg² | **0.51** |
| relative, `1.9 ×` own quiet-Sun median | 1186 → **1302** deg² | **0.14** |

(Full detector: relative threshold, wrap-safe morphology and labelling, 15 deg²
area floor — the same code path the figures use, so the numbers agree.)

The residual 0.14 under the correct policy is **H1 showing through** once H2 is
removed — which is the point.

## W2 additions

No new committed fixture. The geometry tests are deliberately fixture-free:

* the emission-angle and winner-map tests are **closed-form geometry** checked
  against analytic values (mu = 1 under the sub-observer point, the limb at
  89.73 deg at 1 AU, a lone observer leaving half the sphere unseen), so they
  need no data at all;
* the Carrington-convention test is checked against **sunpy's own `L0`/`B0`**,
  which is already a dependency, so a silent change there fails a test rather
  than moving every longitude in the project;
* the missing-observer wedge test builds its own synthetic hole from the
  prediction and asks the fitter to recover it, including the D15 variant
  where the hole is finite sub-floor noise rather than NaN;
* the two tests that need mirrored SPICE kernels **skip** when the mirror is
  absent (`pytest.mark.skipif(kernels.missing())`), so the suite still runs
  with no network and no `data/` directory.
