# Results: W0 — scaffolding

- Plan: `~/.claude/plans/plan-the-w0-step-quiet-puppy.md` (approved 2026-12-14)
- Spec: [`OUTLINE.md`](../../OUTLINE.md) §4, the W0 line
- Branch: `scoping-baseline`
- Environment: conda env **`stereo-bfly`**, created from `environment.yml` on this
  machine (Python 3.12.16, numpy 2.5.5, sunpy 8.0.1, astropy 8.0.3, zarr 3.4.2,
  spiceypy 8.4.0; 2.4 GB, entirely on `/d0`)
- Decisions taken in session by the PI, 2026-12-14: **Zarr working + HDF5 for
  release**; fixture is **synthetic (ground truth) + 3 real reduced frames**; a
  **new dedicated env**, fully installed and cached on `/d0`; and **never more
  than 2/3 of any resource** on this shared machine.

> **Every number below is produced by a committed script and read from a committed
> fixture.** W0 has no scientific result to report — it is scaffolding — so what
> this report records is what the scaffolding *measured while being built*: four
> things that were not known before, two of which change how later workstreams
> must be written. Each claim names the figure that shows it, and **every figure
> is embedded here with a caption**, so the argument can be read without opening
> a file. Figures are referred to by code (`f01`–`f07`), which is also their
> filename under [`figures/w0/`](figures/w0/). Each is rendered light and dark;
> the light variant is embedded because it renders everywhere, and the
> `*_dark.png` beside it is there for dark slides and talks.

## Summary

| Question | Answer |
|---|---|
| Is the scaffolding complete and does it run? | **Yes.** 75 tests, **3.3 s**, all green, single-process. Editable install works; env is 2.4 GB entirely on `/d0`; `/home` was not touched (8.7 GB free before and after) |
| Does the archive still carry the defects scoping found? | **Yes, all of them, verified first-hand on three freshly downloaded frames.** The WCS is still wrong on both axes, there is still no `DATE-OBS`, and `DATE` is still the 2016-01-26 reprocessing stamp. The committed headers now make a reprocessed archive fail a test rather than silently shift every longitude by 180° (§2, `f01`) |
| Is hazard H1 reproducible as a known-answer test? | **Yes.** The fixture carries a ±6% observer-locked m=3 field whose minima sit on the sub-observer longitudes to within a pixel and which rotates at the Carrington rate. **W3 now reaches its gate with a calibrated instrument** instead of meeting the real thing cold (§3, `f02`) |
| Does the threshold policy actually matter? | **Decisively.** Through one detector, across the measured 373 → 215 DN/s drift: a fixed threshold keeps **169 deg² of 1186** (CV 0.51); the per-frame relative threshold keeps **1302** (CV 0.14). The ladder is pre-registered in multiples of a per-frame statistic (§4, `f03`) |
| **New: is wrap-safe labelling enough?** | **No — and this was not known.** Morphology run *before* longitudinal doubling erodes the array edge and splits a seam-straddling region in two *before labelling ever sees it*. Found by the smoke test; now defect **D12** with a documented order (§5, `f04`) |
| **New: do the three `L0` sources agree?** | **No.** sunpy 47.57°, closed form 46.61°, burned-in PNG marker 48.4° — a **1.79° spread** where the notes recorded "agreement to 1.2 deg". Pinned in a test; **resolving it is W2's job** (§7, `f06`) |
| Does 0.4°/px really cost nothing? | **Nearly — and the scoping numbers were slightly optimistic.** Re-measured on a real native frame, counts agree to **+2, +1, −1** across the ladder (not ±1) and areas to **10.8%** at the loosest rung (not ~8%). The conclusion stands; the numbers are now ours (§6, `f07`) |
| Can W1 start? | **Yes.** W1 should call `grid`, `reduce`, `io.naming` and `io.store` rather than invent them |

---

## 1. What was built

```
config/project.yaml        eras, archive, grid, storage, paths, resources,
                           preregistered  — hashed into every manifest
stereo_butterflai/
  grid.py                  the conventions module; everything imports here
  reduce.py                native 0.1° → working 0.4°/px, with the edge rule
  config.py  resources.py  provenance.py
  io/ fits_map naming store tables
  geometry/ photometry/ detect/ track/ crosslink/ catalog/ stats/   (W2–W9)
pipelines/                 check_conventions, make_fixtures, make_real_fixture,
                           make_kmas_fixture, make_w0_figures
tests/                     75 tests, 3.3 s
docs/                      conventions.md (normative), known_dirt.md (D1–D12)
```

3,252 lines of Python. **785 kB** of committed fixture — the synthetic cube is
regenerated at test time from a fixed seed and checked against a committed
SHA-256, so the repo stays small and drift is still caught.

Three storage decisions were fixed and proved rather than asserted: **Zarr v3,
one chunk per frame** `(1, 450, 900)` — which is what will make W1's harvest
safely parallel across the 40 workers the shared-machine budget allows, since
concurrent writes to independent chunks are safe in Zarr and are not in HDF5;
**HDF5 for release**, with a bitwise round-trip test passing in W0 rather than
being discovered as a problem at W7; and **Parquet for every table including the
lineage graph**, never a pickle, because W7 releases under a DOI and the lineage
must be language-neutral.

## 2. The science window, and the defects that come with it

![A 304 Å synchronic map for 2012-06-01, full 360° of Carrington longitude with no gap, the sub-Earth longitude and the analysis band marked, and a coverage bar reading 100.00%.](figures/w0/f01_science_window_light.png)

**Figure f01** — one of the three real frames now committed as a fixture. Within
`|lat| < 45` the coverage is **100.00%**: three observers, no longitude gap
anywhere. This is the condition that ends in 2014-09 and that nothing restores.

The three frames were downloaded fresh during W0 and every scoping claim about
them re-checked. All held: `3601 × 1801` float32, NaN fraction 0.01%, longitude
gap 0.00%, quiet-Sun median 389–390 DN/s over `|lat| < 60`. The headers are
committed **verbatim**, byte for byte, which is the point — `wcs_is_known_bad()`
asserts that `CTYPE='CRLN-CEA'/'CRLT-CEA'` with `CDELT2=0.1` over 1801 px is
still there, so if the archive is ever reprocessed with a correct WCS we find
out through a failing test rather than through a silent 180° longitude shift in
every downstream result.

Two header facts are schema constraints, not trivia. There is **no `DATE-OBS`**,
so the observation time exists only in the filename and `parse_frame_name` is
the single source of truth — anything that loses the filename loses the time.
And `DATE = '2016-01-26'` on these pre-2016 files marks the bulk reprocessing
boundary that W1 must flag.

## 3. Hazard H1, made testable

H1 is the project's **kill criterion**: if the m=3 observer-locked systematic
cannot be separated from real structure at the amplitude that matters, Headline
B is dead and the project is re-scoped to Headline A alone. W3 is the gate.

![Left: the efficiency departure against Carrington longitude for three frames, three cycles each, minima on the marked sub-observer longitudes. Right: the FFT amplitude by azimuthal mode, with m=3 at 27 against about 1 for every other mode.](figures/w0/f02_hazard_h1_m3_light.png)

**Figure f02** — the synthetic fixture carries a **±6.0%** multiplicative
modulation locked to three sub-observer longitudes. Its minima land on those
longitudes to within a pixel; `|FFT|` at m=3 is **27 against ≈1** elsewhere, more
than five times every other mode. The pattern **rotates at exactly the
Carrington rate**, verified to 1e-6 — which is precisely why H1 is dangerous:
it lives at the period Headline B targets.

This is the part worth stating plainly. The fixture is not a convenience; it
means **W3 can be developed against a known answer**. A correction that cannot
recover a 6% injected m=3 from synthetic data has no business being run on the
real maps, and now that is a test rather than a judgement call.

## 4. Hazard H2 decides the detection policy

![Left: quiet-Sun median falling linearly from 378 to 218 DN/s across eight frames, annotated 42% fall. Right: detected area per frame under a fixed and a relative threshold, the fixed line collapsing to 169 deg² and the relative one holding near 1300, with the no-coverage frames shown as a break.](figures/w0/f03_hazard_h2_threshold_light.png)

**Figure f03** — the fixture compresses the measured real-series drift
(373 → 215 DN/s, 2011 → 2020) into eight frames and applies it as a
**multiplicative gain**. Through one detector — same morphology, same wrap
handling, same 15 deg² floor — the only difference being the threshold
reference:

| policy | area, frame 0 → 7 | CV |
|---|---|---|
| fixed, `1.9 × 373 DN/s` | 1186 → **169** deg² | **0.51** |
| relative, `1.9 ×` own quiet-Sun median | 1186 → **1302** deg² | **0.14** |

A stale absolute threshold throws away **86%** of the catalogue by the end of
the series.

Building this exposed a modelling error worth recording. The drift was first
written as an **additive** background shift, which made the relative threshold
look *worse* than the fixed one — because the regions kept their absolute
brightness while the background fell, so their relative contrast *rose*.
Detector degradation dims the quiet Sun and the regions together, so it is a
**gain**, and only then does the relative policy win. The fixture now models it
that way.

An honest limit travels with it: the real drift is **not purely
multiplicative** — the notes record it as part degradation and part the
non-photospheric component of the emission, "so a degradation correction alone
will not fix it". The fixture models the part a relative threshold removes.
That H2 survives even a correct relative threshold is exactly why it stays a
live hazard into W3. Note too that the residual CV of 0.14 under the correct
policy is **H1 showing through** once H2 is removed.

## 5. A new defect: wrap-safe labelling is not enough

This one was not known before W0 and it changes how W4 must be written.

![Two panels showing the same region at Carrington longitude 2°. On the left, morphology applied before doubling, the region is split into two differently-coloured objects with a gap at the seam. On the right, morphology applied after doubling, it is a single object crossing the seam intact.](figures/w0/f04_seam_morphology_light.png)

**Figure f04** — one region, at lon 2°. The project's stated contribution is
that **longitude wrap-around is unaddressed across the entire published
literature** on this problem, so the obvious move is wrap-aware connected
components. That is not sufficient. scipy's `binary_erosion` treats
outside-the-array as background, so an opening run on the single-period array
**eats the boundary columns and disconnects the region before labelling ever
sees it**. No amount of wrap-aware labelling can then recover it.

The rule, now in `grid.double_longitude` and in `docs/conventions.md`: **double
first, then every neighbourhood operation — morphology, convolution, gradient,
smoothing — then label, then undouble.** It is registered as defect **D12** and
guarded by the smoke test, which asserts the seam object is one object in every
frame *and* occupies columns at both ends of the array.

It was the end-to-end smoke test that found it, which is the argument for
writing that test in W0 rather than in W4.

## 6. The fixture, and what 0.4°/px costs

![Eight panels, one per fixture frame, showing a region straddling the longitude seam, a converging pair that merges and splits, a region that is born and dies, the injected no-coverage wedge, and the whole series dimming.](figures/w0/f05_synthetic_fixture_light.png)

**Figure f05** — the synthetic fixture. Object 1 straddles lon 0/360; objects 2
and 3 merge into 23 at frame 4 and split back at frame 6 (hazard **H3**, the
documented dominant failure mode of every EUV detector); object 4 is born at
frame 2 and dies after frame 5; the band at lon 200–230° in frames 3–4 is the
injected no-coverage wedge. The background banding is H1 and the overall dimming
is H2. Ground truth — per-frame objects, centroids, cos-weighted areas and the
lineage edge list — ships as Parquet.

The separations were widened during W0 after the first version put the pair
26° apart, where any sane detector sees one object while the ground truth
claimed two. At a 1.9× threshold a σ = 8° blob is detected out to ~1.5 σ, so the
pair blends well before it physically merges. *That the blend point depends on
the threshold at all is hazard H3*; the fixture now keeps the designed merge
unambiguous so H3 can be studied deliberately instead of tripped over.

![Two bar panels comparing native 0.1 deg/px against working 0.4 deg/px at three threshold rungs: object counts differing by at most one, and total areas differing by 10.8, 6.7 and 6.8 per cent.](figures/w0/f07_resolution_light.png)

**Figure f07** — measured on the real native 2012-06-01 frame, not quoted from
the notes. **Both scoping claims are slightly exceeded when re-measured**, and
both at the loosest rung. Object counts differ by **+2, +1 and −1** across the
ladder, against the notes' "±1". Areas differ by **10.8%, 6.7% and 6.8%**,
against the notes' "within ~8%".

The conclusion is unchanged — active regions are tens of degrees across, far
above either pixel scale, so 0.4°/px buys a 16× saving for a few percent in
area — but the numbers that go in the paper are now **within 2 objects and
within 11%**, measured here, rather than ±1 and 8% carried over from a scoping
note. The discrepancy is concentrated at 1.6 × background, which is the rung
where the detector is picking up the most marginal, smallest objects, i.e.
exactly where a 4× resolution change should matter most.

## 7. Two defects pinned, neither fixed

![Left: a dot plot of the sub-Earth Carrington longitude from three sources — sunpy 47.57, closed form 46.61, PNG marker 48.40 — spanning 1.79 degrees. Right: a log-scaled histogram of group_id spans, clean ids clustered below 20 days and thirteen F2-defective ids at 180 to 350 days.](figures/w0/f06_defects_d9_d6_light.png)

**Figure f06** — the two things W0 deliberately did **not** resolve.

**D9, left.** The three sources for the sub-Earth Carrington longitude at
2012-03-01T00:06:15 disagree by **1.79°**, where the scoping notes recorded
"agreement to 1.2 deg". W0 adopts `sunpy.coordinates.sun.L0` as authoritative,
demotes the closed form to a cross-check, and pins all three in a test.
**Adjudicating is W2's job** — that is where SPICE arrives — and doing it early
would mean guessing. Shown as a dot plot, not bars: a 1.8° spread on a 47°
value, and bars on a non-zero baseline would misstate it.

**D6, right.** The KMAS fixture deliberately includes **13 `group_id`s that span
180–350 days**. No physical sunspot group lives that long; these are the sibling
repo's finding F2 — an id reused for physically distinct groups. The defect
corrupts **lifetimes** specifically, which is this project's comparison axis, and
it corrupts exactly the field W6(b)'s recurrence linkage table depends on. A
reused id would otherwise be silently asserted to be a far-side survivor —
which is the *claim the product makes*. W6 must repair or exclude these ids
**before** linkage. The fixture gives that guard a positive case from day one.

## 8. Shared-machine and disk constraints, enforced in code

Both PI constraints are code and config, not discipline:

- `resources.worker_count()` caps at **40 of 64 cores**; nothing in the repo
  calls `os.cpu_count()` and a grep enforces it. `thread_env()` bounds all five
  BLAS/OpenMP variables — which matters more than the pool size, since an
  unconstrained BLAS runs 64 threads *inside each* worker. `memory_guard()`
  refuses at **600 GB of ~1007** rather than triggering the OOM killer on
  someone else's job. **No GPU**: `use_gpu` is `false` and `config.py` *rejects*
  a config that sets it true.
- The env is **2.4 GB entirely on `/d0`**, and `/home` showed **8.7 GB free
  before and after**. The live risk was pip, not conda: conda's dirs already
  resolve to `/d0`, but `pip cache dir` returns `/home/…/.cache/pip`, already
  **15 GB on a partition with 8.7 GB free**. The environment is therefore all
  conda-forge — including `spiceypy` — so the `pip:` section is empty, and
  `PIP_CACHE_DIR` is documented for the editable install. A test asserts no data
  path resolves under `/home/`.

One inherited lesson applied: `pyproject.toml` uses `setuptools.build_meta`, not
the non-existent `setuptools.backends.legacy:build` that makes `pip install -e .`
impossible in the sibling repo (its F5, our D7).

## 9. Pre-registration

`config/project.yaml` carries a `preregistered:` block and the whole config is
hashed into every product manifest, so changing it is visible after the fact:

- **threshold ladder** `[1.6, 1.9, 2.2]` × the per-frame quiet-Sun median, and
  area floors `[4, 15]` deg² — all from first-hand measurement, §4 above;
- **rotation laws** `[howard, snodgrass, allen, rigid]`, reference `howard`,
  because it is fitted to *small magnetic features*, the closest available
  analogue to EUV plage.

The coefficients are **not transcribed into this repo**. They are taken by name
from `sunpy.sun.models.differential_rotation`, which ships them with citations,
so there is nothing to mistype; a test pins the resulting equatorial rates
(14.3263, 14.1135, 14.4400, 14.1844 °/day sidereal). This matters because the
outline is emphatic that the law must be used **for prediction inside the
tracker only, never fitted to the data the longitude statistic is then computed
on** — "that is the 2003 error".

## 10. Verification

```bash
cd /d0/amunozj/git_repos/stereo-butterflai
export PIP_CACHE_DIR=/d0/$USER/.cache/pip
df -h /home /d0                                   # before
conda env create -f environment.yml
conda env list | grep stereo-bfly                 # → /d0/amunozj/.conda/envs/stereo-bfly
df -h /home                                       # unchanged: 8.7 GB free
pip install -e . && python -c "import stereo_butterflai"
grep -rn "import cuml\|import cupy\|import torch\|import jax" stereo_butterflai/   # none
grep -rn "cpu_count()" stereo_butterflai/ pipelines/                               # none
python pipelines/check_conventions.py
python pipelines/make_fixtures.py --check         # sha256 OK
pytest -q                                          # 75 passed in 3.26s
python pipelines/make_w0_figures.py --native <dir-with-one-native-frame>
```

All pass as written. `f07` is the only figure needing an uncommitted input: one
native frame is 26 MB, so the script writes the other six and says so if it is
not given one.

## 11. What W0 did not do

Deliberately out of scope, each belonging to a named workstream: the ~70 GB
mirror and the populated frame manifest (**W1** — W0 defines the schema and the
parser and downloads three frames); SPICE and the D9 adjudication (**W2**);
detection, tracking and the catalogue (**W4**, **W5**, **W7**). The probe
scripts under `research_notes/` stay as the record of what was measured; they
are reimplemented in the workstream that needs each one.

**W1 can start.** It should open by calling `grid`, `reduce`, `io.naming` and
`io.store`.
