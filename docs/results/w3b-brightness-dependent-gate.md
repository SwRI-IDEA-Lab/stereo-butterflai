# Results: W3b — a brightness-dependent ε, and the gate re-run

- Spec: [`OUTLINE.md`](../../OUTLINE.md) §6 (the decision W3's verdict forced), §3 (hazard H1)
- Branch: `w0-scaffolding`
- Previous report: [`w3-photometric-conditioning.md`](w3-photometric-conditioning.md)
- Pre-registration: commit `2fb2eeb`, *"W3b: pre-register the second attempt at
  the gate, BEFORE running it"* — the model, the three guards, the injected
  signal and the joint verdict were all committed before any W3b pipeline was
  run against the full cube. The gate threshold itself (`gate_max_sigma = 1.0`)
  was **not** touched; it is the number W3 first committed.

> **Every number below is printed by `pipelines/w3_report_numbers.py` §11–12 or
> `pipelines/verify_w3b.py`**, both committed, both runnable against the
> products. Figures are referred to by code (`g01`–`g04`), which is also their
> filename under [`figures/w3b/`](figures/w3b/). The light variant is embedded
> below; a `_dark` version of each sits beside it in that directory.

> ### The verdict is **PARTIAL**, and it is not the verdict W3 got.
>
> W3 failed the gate in **18 of 18** cells. W3b passes it in **5 of 6**, with
> the signal-recovery guard satisfied in **6 of 6**. The one failing cell is the
> loosest rung and smallest area floor (1.6× / 4 deg²) at **1.60σ** against a
> pre-registered 1.0σ.
>
> This is a second look at data that already said no once. §7 says plainly what
> that does and does not license.

## Summary

| Question | Answer |
|---|---|
| Can defect D20 be written down as a model? | **Yes.** `ε(μ, lat, q) = 1 + a(lat, q)·(1 − μ)` — the published AFT form with its one coefficient allowed to depend on the pixel's brightness quantile. At the equator `a` runs **+0.471 (q = 2) → −0.319 (q = 99.5)**: the quiet Sun limb-*brightens*, the AR cores limb-*darken* (§2, `g01`) |
| Is the fit forced to behave? | **Yes, by construction.** `a` is forced non-increasing in q by isotonic regression, so conditioning can never reorder two pixels. Isotonic movement **2.853**; worst pixel reordering **0.00e+00** across all six fitted models (§2, §6) |
| Does it hold out of sample? | **Yes.** Fitted on the even Carrington rotations and applied to the odd, and vice versa: **0 of 50** rotations were conditioned by a model that saw them. The two halves' coefficients agree to **0.200 worst-case, 0.0201 median** (§3, §6) |
| Does it fix **brightness** space further? | **Yes.** Observer-locked m = 3 falls **25.24 (raw) → 13.31 (W3) → 9.14 (W3b)**; observer-locked / Carrington-fixed amplitude **1.619 → 1.072 → 0.910** (§4) |
| **THE GATE: does it survive into detections?** | **5 of 6 cells pass**, against 0 of 6 for W3's conditioning. The m = 3 share of stacked object counts falls from **7.38–19.58% (W3 conditioned)** and **3.5–7.9% (raw)** to **0.66–2.60%**. The failing cell is 1.6× / 4 deg² at **1.60σ** (§5, `g02`) |
| **Does the correction eat the signal it is supposed to preserve?** | **No.** A Carrington-fixed blob injected at 123.0° at 0.35 of quiet Sun is recovered at **0.88–1.15** of the raw field's detected excess, against a pre-registered floor of 0.5. W3's quiet-Sun conditioning recovers **0.71–1.14** (§5, `g03`) |
| Does the out-of-sample half agree? | **Not uniformly.** The even-rotation half passes **6 of 6**; the odd-rotation half passes **4 of 6**, failing at 1.6×/4 deg² (1.36σ) and 2.2×/4 deg² (1.01σ). Both halves were conditioned by the model fitted on the *other* half (§5) |
| Does a μ floor help? | **No — it hurts, again.** `conditioned_q` with a μ ≥ 0.3 floor passes **1 of 6**, with the m = 3 share rising from 0.66–2.60% to **3.43–6.51%**. W3's decision D3 stands and is now measured twice (§5) |
| Is the pre-registered σ the right σ? | **It is the conservative one.** σ_Poisson treats every detection as independent; at 12 h cadence one object is re-detected on ~10 frames, so it is **too tight** and errs toward killing Headline B. Against the rotation-to-rotation scatter the same six cells read **0.17–0.87σ** and pass 6 of 6 — reported alongside, **not** substituted (§5) |
| Was anything verified against data the fit never saw? | **Yes, 11 checks, 0 failed**, including the D20 diagnostic the model never saw: **corr 0.997, worst \|diff\| 0.076** at \|lat\| < 15 over a matched μ span (§6) |
| **Does Headline B survive?** | **Restricted, and the restriction is the pre-registered middle outcome.** It survives at 1.9× and 2.2× at both area floors and at 1.6× / 15 deg²; it does **not** survive at 1.6× / 4 deg². §7 states what the PI is actually being asked to decide |
| Did anything run attached? | **No.** Both W3b stages detach and resume per frame from fsync'd state; the gate covers **2446 frames**, 9324 s of wall time in its final pass, with **0 failed** (§8) |

---

## 1. What was built

```
stereo_butterflai/photometry/quantile_eps.py   the a(lat, q) model: fit, isotonic
                                               constraint, evaluate, serialise
stereo_butterflai/photometry/gate.py           + injected_signal, signal_recovery
stereo_butterflai/viz/w3b.py                   g01-g04
pipelines/
  measure_clv_quantiles.py   W3b stage 1: per-frame quantile knots per (mu, lat) cell
                             (--inject measures the law on the injected frames)
  test_h1_q.py               W3b stage 2: THE GATE, re-run
  verify_w3b.py              11 cross-checks against things W3b did not write
  make_w3b_figures.py        g01-g04, light and dark
tests/test_quantile_eps.py   11 tests
```

Both stages run through `harvest.runner` with `--detach`/`--status` and resume
per frame from a `runstate.py` ledger keyed on `work_hash_q()`, which hashes
`PHOTOMETRY_Q_SECTIONS` — W3's `PHOTOMETRY_SECTIONS` plus the dotted leaf
`preregistered.second_attempt`. The two hashes are different
(`ec88fabc…` vs `20df7e1e…`), and **every W3 manifest still carries the
unchanged `ec88fabc…`**: nothing already built went stale. `tests/test_photometry.py`
asserts this rather than leaving it to luck.

## 2. The model

The pre-registration names it the **minimal** extension of the model that
failed, and that word is doing work. W3 measured that the 304 Å CLV depends on
brightness (defect D20). The obvious response is full quantile mapping — force
the pixel distribution to be identical at every μ. That is deliberately **not**
what W3b does, because it would equalise the observer-locked term *by
construction* and pass the gate while proving nothing.

Instead the published AFT form keeps its shape and its single coefficient is
allowed to depend on q, the pixel's quantile within its own (μ, |lat|) cell:

```
eps(mu, lat, q) = 1 + a(lat, q) * (1 - mu),    a non-increasing in q
```

`a` may be negative, because the bright tail limb-darkens. `ε ≡ 1 at μ = 1` for
every q, so W3's normalisation convention and the pre-registered threshold
ladder carry over untouched.

Fitted on 2443 frames, 496 109 (frame, cell) rows, 48 Carrington rotations,
265 of 480 (μ, |lat|) cells populated:

| q | 2 | 5 | 10 | 25 | 50 | 75 | 90 | 95 | 98 | 99.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| equator | +0.471 | +0.428 | +0.393 | +0.331 | +0.255 | +0.171 | +0.087 | +0.025 | −0.089 | **−0.319** |
| \|lat\| 50–55 | +0.322 | +0.296 | +0.275 | +0.242 | +0.188 | +0.128 | +0.085 | +0.052 | +0.016 | −0.031 |

**The sign reversal of D20 is reproduced as a fitted model**, from a fit that
never saw the D20 diagnostic (§6, check 4). The quiet-Sun end, q = 2, agrees
with W3's independent NNLS quiet-Sun ε — a different estimator on a different
binning — to **12.7% worst case** (§6, check 3).

The monotonicity constraint is not cosmetic. Without it an ε that decreased
then increased with brightness could map a dimmer pixel above a brighter one,
and a detector run on the result would be measuring the correction. Isotonic
regression moves the raw fit by **2.853** in total and leaves **worst pixel
reordering 0.00e+00** in all six fitted models.

`g01` — the law, with the sign reversal visible in all three panels and the two
half-sample fits overplotted.

![g01](figures/w3b/g01_quantile_law_light.png)

## 3. The three guards

The pre-registration committed three, all before the run:

1. **The model is minimal** (§2) — not quantile mapping.
2. **Out of sample.** `split_sample: carrington_rotation_parity`. A frame in an
   even Carrington rotation is conditioned with the model fitted on the **odd**
   rotations and vice versa. Verified: **0 of 50** rotations used their own
   half. A correction that only flattens the rotations it was fitted on is
   fitting noise, and the odd-half result in §5 shows the guard has teeth.
3. **Signal recovery.** A Carrington-fixed Gaussian — a synthetic active
   longitude, exactly the thing Headline B exists to find — at **123.0°**,
   σ_lon **12°**, σ_lat **20°**, amplitude **0.35** of the frame's own
   quiet-Sun level, is injected into the raw frames and **the whole chain is
   re-fitted on the injected data**, because that is what the real analysis
   does: the law is fitted on data that already contains the solar signal.

Guard 3 has a property worth stating: injecting the signal moves the measured
quantile knots by a median **0.656%** (p99 3.045%) and `a(lat, q)` by at most
**0.033** (median 0.0046). The recovery comparison therefore measures what the
correction does to the signal, not a change in the correction.

## 4. Brightness space

| | observer-locked \|FFT\| m = 3 | g/f amplitude |
|---|---|---|
| raw (W3, re-derived on the FITS) | 25.24 | 1.619 |
| conditioned, quiet-Sun ε (W3) | 13.31 | 1.072 |
| **conditioned_q (W3b)** | **9.14** | **0.910** |

Full spectrum for `conditioned_q`, m = 1…8:
`6.50  7.69  9.14  4.33  2.05  1.61  1.97  0.96` — m = 3 is still the largest
term, but it is no longer dominant the way it is in the raw field, where it
stands at 25.24 against 4.4–9.1 for its neighbours.

Brightness space was never the gate, for the reason W3 gave: it is a median
dominated by quiet Sun, and W3's conditioning improved it while making
detections worse. It is reported for continuity.

## 5. The gate

3 760 490 detections. Raw and quiet-Sun-conditioned detections are **reused
from W3** — same detector, same frames, same rungs, same hash `ec88fabc…` —
rather than recomputed.

### conditioned_q, both halves pooled (the pre-registered primary)

| rung | area (deg²) | N | m = 3 share | σ_Poisson | σ_empirical | verdict |
|---|---|---|---|---|---|---|
| 1.6 | 4 | 274 394 | 2.60% | **1.60** | 0.87 | **FAIL** |
| 1.6 | 15 | 75 676 | 1.80% | 0.58 | 0.48 | PASS |
| 1.9 | 4 | 161 257 | 2.07% | 0.98 | 0.68 | PASS |
| 1.9 | 15 | 59 014 | 0.66% | 0.19 | 0.17 | PASS |
| 2.2 | 4 | 115 285 | 2.48% | 0.99 | 0.70 | PASS |
| 2.2 | 15 | 50 278 | 1.43% | 0.38 | 0.35 | PASS |

For comparison, at the same six cells: **raw** m = 3 share 3.53–7.93%
(σ_P 1.14–4.68, 0 of 6 pass); **W3 conditioned** 7.38–19.58% (σ_P 1.96–11.95,
0 of 6 pass). W3b is the first field in this project to pass the gate anywhere.

### the out-of-sample halves

| split | cells passing | failing cells |
|---|---|---|
| even rotations (conditioned by the odd-fit model) | **6 of 6** | — |
| odd rotations (conditioned by the even-fit model) | **4 of 6** | 1.6×/4 deg² at 1.36σ, 2.2×/4 deg² at 1.01σ |

The halves disagree, and the disagreement sits at the 4 deg² floor in both
cases. The honest reading is that at the smallest area floor the correction is
near the edge of what this data supports, which is the same place the pooled
run fails.

### the μ-floor robustness variant

`conditioned_q` with a hard μ ≥ 0.3 floor passes **1 of 6** and raises the m = 3
share to **3.43–6.51%**. This is the second independent measurement that W3's
decision D3 — no hard floor, cap the fit instead — was right: W3 measured that
the floor is a three-lobed aperture in the observer frame rotating at the
Carrington rate (m = 3 amplitude/mean 0.704), and W3b now measures what that
aperture does to the gate.

### signal recovery

Detected-object excess within ±2σ_lon of 123.0°, as a fraction of the raw
field's excess at the same cell. Pre-registered floor **0.5**.

| rung / area | W3 conditioned | **W3b conditioned_q** |
|---|---|---|
| 1.6 / 4 | 0.71 | **0.88** |
| 1.6 / 15 | 0.92 | **1.07** |
| 1.9 / 4 | 1.00 | **1.02** |
| 1.9 / 15 | 1.05 | **1.15** |
| 2.2 / 4 | 1.14 | **1.09** |
| 2.2 / 15 | 1.11 | **0.88** |

**6 of 6 above the floor, range 0.88–1.15.** The correction does not eat the
signal; at four of six cells it recovers slightly more of it than the raw field
does, which is what a correction that removes an observer-locked *deficit* at
the limb should do.

### the σ caveat, stated because it cuts against the result

σ_Poisson is `√(N / n_bins)` and treats every detection as independent. At 12 h
cadence a single object is re-detected on roughly 10 consecutive frames, so the
true floor is wider and **the pre-registered statistic is too tight**. Against
the rotation-to-rotation scatter of the per-bin count, which absorbs that
correlation, the same six cells read **0.17–0.87σ** and pass 6 of 6.

That is reported, not substituted. The pre-registered number is σ_Poisson and
the verdict above is computed from σ_Poisson. The caveat is recorded because it
errs toward killing Headline B, and a pre-registration that is conservative in
one direction should say so in the same breath as its result.

`g02` — the gate across all variants, rungs and floors.

![g02](figures/w3b/g02_gate_light.png)

`g03` — recovery: the half of the verdict that stops a correction from passing
by erasing the science it is supposed to preserve.

![g03](figures/w3b/g03_recovery_light.png)

`g04` — the stacked observer-frame count profile, raw against both corrections.

![g04](figures/w3b/g04_profile_light.png)

## 6. Verification — 11 checks, 0 failed

`pipelines/verify_w3b.py`, against things W3b did not write:

1. All **six** fitted models monotone in q — worst reordering **0.000e+00**.
2. ε(μ = 1, lat, q) = 1 exactly — max |ε − 1| = 0, so the ladder transfers.
3. W3b's q = 2 against W3's NNLS quiet-Sun ε: two independent fits, different
   estimators, different binnings — agree to **12.7% worst** (lat 2.5, μ 0.40:
   1.283 vs 1.392; μ 0.80: 1.094 vs 1.084).
4. Against the **D20 diagnostic the fit never saw** (`clv_by_percentile.parquet`,
   a separate script outside the hashed chain, different μ binning): at
   |lat| < 15 over the matched μ span 0.538–0.988, measured/predicted
   1.244/1.182 (p10), 1.204/1.127 (p50), 1.119/1.078 (p90), 0.901/0.900 (p99) —
   **corr 0.997, worst |diff| 0.076**. Both decline monotonically with
   brightness; the sign reversal is confirmed.
5. `carrington_rotation_parity` really is out of sample — **0 of 50** rotations
   used their own half.
6. Re-conditioning and re-detecting 8 random frames from the `.npz` model alone
   reproduces the stored object counts — **worst difference 0 objects**.
7. The injection does not rewrite the law — max |Δa| **0.033**.
8. The injected blob lands at lon **122.95**, lat 0.15, amplitude 0.3500 —
   **0.05° off** target; 1.62% of the map above half maximum.

One check needed correcting during the session and the correction is worth
recording. Check 4 first compared the *pooled* `lat_lt_50` diagnostic against a
*per-latitude-band* model over the diagnostic's full μ range, and failed at
corr 0.741. The cause is geometric, not a defect in either quantity:
**|lat| 47.5 is never seen above μ = 0.762**, so the pooled band's high-μ bins
contain only low-latitude pixels and the pooled ratio mixes latitude with
emission angle. The check now compares over a matched μ span. At |lat| < 50 the
model still understates the sign reversal (p99 measured 0.891 against predicted
1.008); that residual is the AFT form's own inadequacy, which W3 measured at
rms 0.02895 against 0.00690 for a cubic. W3b keeps the AFT form anyway, because
changing the functional form and the brightness dependence at once would leave
the gate result unattributable.

`pytest -q`: 197 passed (a test-runner count, not a product number), including
11 in `tests/test_quantile_eps.py`.

## 7. What this does and does not license

**It is a second look at data that already said no once.** W3 ran the
pre-registered gate and failed it 18 of 18. W3b changes the correction and
passes 5 of 6. Everything in §3 exists to make that second look honest — the
model is the minimal extension rather than the one that would pass by
construction, the fit is out of sample, and a known signal has to survive — but
no set of guards converts a second attempt into a first one. The paper must
report both attempts in order.

**What is licensed:** the pre-registered middle outcome. Headline B proceeds
**restricted to 1.9× and 2.2× at both area floors and 1.6× / 15 deg²**, with
the restriction pre-registered and reported, and with 1.6× / 4 deg² excluded.
The restriction was written into the plan before the answer was known, which is
the only reason it can be used now.

**What is not licensed:**

- Reading the σ_empirical column as the result. It is not the pre-registered
  statistic.
- Treating the odd-half failures as noise. The guard found a real disagreement
  at the 4 deg² floor, and it points the same way the pooled failure does.
- Carrying this correction into W4 unexamined. `detect/baseline.py` is still
  the **provisional** detector promoted from the smoke test. If W4 replaces it,
  §5 must be re-measured — which is why the gate is reported across the whole
  ladder and both floors rather than at one operating point.
- Claiming the 304 Å CLV is now solved. The AFT form fits this product poorly
  (§6), and the mid-latitude sign reversal is understated by the model that
  passed the gate.

**The decision this asks of the PI** is narrower than the one W3's verdict
asked. It is not re-scope-or-extend any more; the extension has been tried and
pre-registered and it works at four of six operating points, five of six
pooled. It is: *does Headline B proceed on the restricted ladder, with both
attempts reported?*

## 8. Unattended operation

Frames are counted as §13 of `w3_report_numbers.py` counts them: rows carrying
the stage's **current** work hash, which is the only count that means the
product is up to date. The gate's final run processed 2440 of its 2446; the
other six were already current from a six-frame smoke test run under the same
hash.

| stage | frames current | wall | resume unit | failed |
|---|---|---|---|---|
| `measure_clv_quantiles.py` | 2443 | 177 s | one frame | 0 |
| `measure_clv_quantiles.py --inject` | 2443 | 165 s | one frame | 0 |
| `test_h1_q.py` | **2446** | **9324 s** | one frame | 0 |

Wall times come from the run logs, which are not products; §13 prints them and
says so. Both stages detach, both resume per frame from an fsync'd JSONL
ledger, both were started with `--detach` and ran to completion with the editor
session disconnected and recompacted twice. The gate's pass reassembles from
shards verified against their sha256 (`verify_w3b.py` check 6 re-derives 8 of
them from the model alone and reproduces the stored counts exactly).

`/home` unchanged at 8.7 G free. No `os.cpu_count()` outside `resources.py`, no
GPU import. Load average 15 on 64 cores, inside the 2/3 cap.

## 9. What W3b did not settle

- **The functional form.** The AFT form was kept to keep the result
  attributable; W3 already measured that a cubic fits this product 4× better.
  A re-fit in a better form is a separate, separately pre-registered question.
- **The 1.6× / 4 deg² cell.** It fails pooled and in the odd half. Whether that
  is the correction's limit or the provisional detector's noise floor is not
  distinguishable from here.
- **Per-observer conditioning.** Still measured, still not applied (W3
  decision D4). The 3.64% inter-instrument spread is unchanged by W3b.
- **The 195/284 channels, the KMAS cross-link (W6), and the null itself (W9).**
- **Nothing in the ingest.** The re-ingest the W3 report listed as outstanding
  has since been run; all 2928 frames carry `20866adf…`, which is also what
  every W3b manifest records. W3b did not touch the ingest section hash.
