# Results: W1 — harvest and ingest

- Plan: `~/.claude/plans/plan-step-w1-and-unified-mist.md` (approved 2026-12-14)
- Spec: [`OUTLINE.md`](../../OUTLINE.md) §4, the W1 line
- Branch: `w0-scaffolding`
- Previous report: [`w0-scaffolding.md`](w0-scaffolding.md)
- Decisions taken in session by the PI, 2026-12-14: mirror the **full harvest
  window** (2010-08-01 → 2016-01-31, not science-only); **truncate the science
  era** to the measured last FITS frame rather than back-fill from the PNGs;
  **4 concurrent connections**; **no PNG mirror in W1**; and — the one that
  reshaped the plan — **W1 must run with the editor, the SSH session and the
  agent session all disconnected.**

> **Every number below is printed by `pipelines/w1_report_numbers.py` or
> `pipelines/verify_w1.py`, both committed, both runnable against the products.**
> Figures are referred to by code (`f01`–`f05`), which is also their filename
> under [`figures/w1/`](figures/w1/); each is rendered light and dark, and the
> light variant is embedded because it renders everywhere.
>
> W1 was planned as "mostly engineering with known answers". It was — but the
> engineering found **two new defects, D14 and D15**, and D15 is the most
> consequential thing discovered in this project so far: a missing observer that
> every existing guard reported as perfectly good data, on frames inside the
> science window, biasing exactly the quantity the project's headline depends on.

## Summary

| Question | Answer |
|---|---|
| Is the mirror complete and verified? | **Yes.** 2928 of 2928 listed frames, **75.97 GB**, every file **exactly 25 945 920 bytes**, SHA-256 recorded for all; `--verify` re-hashed the lot and reported **0 bad**. 0 failed downloads. 96 minutes at 4 connections |
| Did it survive disconnection? | **Yes, and this was proved, not assumed.** The detached run showed `PPID 1`, `SID == PID`, `STAT SNsl` while the launching shell was gone (§6) |
| Does the cube match an independent measurement? | **Yes, bitwise.** The three W0 fixture frames — downloaded weeks of code earlier, by different code — re-reduce to arrays **identical** to their cube rows, and their recorded SHA-256s match the mirror (§7) |
| Where does the science window actually end? | **2014-08-18**, not 2014-09-30. The FITS product stops there and the next frame is **441 days later**; the PNG product runs straight through. Defect **D13**; `era.science.end` is now the measured value (§2, `f01`) |
| Is the threshold policy's premise confirmed? | **Yes, now on all 2446 science frames instead of twelve annual samples.** The reference falls **401 → 346 DN/s (−13.9%)**, so a 1.9× threshold fixed on the first frame would sit at **2.21×** by the last (§3, `f02`) |
| **New: is the science window really longitude-complete?** | **Not quite — 2443 of 2446.** Three frames each lose one observer for a single half-day. One was caught by every guard; two were caught by none (§4, `f03`) |
| **New: can a missing observer be invisible?** | **Yes, and it was.** On two science frames a **125.2°** and **103.2°** wedge arrived as near-zero *finite* noise, not NaN. Both reported a normal NaN fraction, a **0.00% longitude gap** and 99.99% coverage, while their quiet-Sun median — and therefore every pre-registered threshold on them — was dragged **25–34% low**. Defect **D15**; now guarded in one place (§4) |
| Did scoping's three feared defects materialise? | **No, none of them.** Zero duplicate timestamps in all 8866 files; no reprocessing boundary anywhere inside the science window; 4 off-hour frames of 2928 (§5) |
| Can W2 start? | **Yes.** The cube, the frame manifest and the slot table exist and cross-check. W2 should read `t_obs` from the manifest and never re-derive it |

---

## 1. What was built

```
stereo_butterflai/harvest/
  index.py     fetch + parse the Apache listing; snapshot the HTML verbatim
  mirror.py    resumable downloader: .part files, Range resume, exact-size check
  runner.py    the unattended machinery: flock, atomic state, --detach/--status
  qc.py        per-frame statistics and the flag vocabulary
  cadence.py   the nominal 12 h slot grid, slot matching, the gap table
  ingest.py    read → QC → reduce → write one frame; the parallel driver
pipelines/
  harvest_fits.py  ingest_cube.py  run_w1.sh
  make_w1_figures.py  w1_report_numbers.py  verify_w1.py
tests/test_harvest.py            41 tests, no network anywhere
tests/fixtures/archive_index_excerpt.html   2591 bytes of the real listing
```

**119 tests, 6.9 s, all green, single-process, zero warnings** (75 at the end of
W0). The suite never touches the network: the index tests run against a
committed 8-row excerpt of the real listing, chosen to carry the 2014
discontinuity, both compositing-minute families, the off-hour frame and two
reprocessing batches; the download tests drive a fake session.

### Products

| product | path | size |
|---|---|---|
| Archive index snapshot (verbatim HTML + parsed table) | `data/raw/archive_index_304fits.{html.gz,parquet}` | 2.0 MB |
| The mirror | `data/raw/304fits/*.fts` | **75.97 GB**, 2928 files |
| **The cube** | `data/cubes/euv304_harvest_0p4.zarr` | 4.10 GB |
| **The frame manifest** | `…frames.parquet` | 2928 rows × 26 columns |
| The observing-slot table | `…slots.parquet` | 4020 slots |

The cube carries three variables: `euv304` (float32), `valid` (bool) and a new
`coverage` (uint8, 0–16 = how many of the 16 native pixels in the cell were
finite). Coverage costs one byte per cell and is what lets W3 weight a
half-covered seam cell correctly; the alternative is re-reading 76 GB of FITS.

### The config hash changed twice, and both changes are recorded

| when | hash | what changed |
|---|---|---|
| end of W0 | `4c40d873c01a12ab…` | — |
| W1, era truncation | `4f5787ec859f3293…` | `era.science.end` → 2014-08-18 (D13); new `harvest:` block; `paths.logs` |
| W1, final | `0c5db78978a54057…` | `preregistered.low_signal_floor: 10.0` (D15) |

Nothing was invalidated: no cube or catalogue manifest predates these. Recording
both transitions is the entire point of hashing the config, and the second one
is a change to a **pre-registered** constant, so it is called out rather than
folded into a diff.

---

## 2. The science window ends 2014-08-18 (D13)

![f01 — cadence and gaps](figures/w1/f01_cadence_and_gaps_light.png)

The FITS archive lists 8866 files spanning 2010-05-13 → 2024-03-31. Inside the
harvest window there are 2928, of which 2446 fall in the science era. The
observing record is 4020 nominal 12-hour slots, 2928 filled (72.8%): **1412 days
with both slots, 104 with one, 494 with none**, and 33 gaps longer than a day.

The dominant gap is not subtle. **There is no FITS frame at all between
2014-08-18 and 2015-11-03** — 441 days — while the `euvi_aia/304` PNG product
runs continuously through 2014-08-19 → 2014-10-04 and on. The data exist; only
the FITS product stops. The scoping note's "2011-02 → 2014-09" came from
measuring the PNGs and is 43 days optimistic for this project's actual input.

`era.science.end` is now **2014-08-18**, pinned by
`test_config_and_resources.py`, and the index excerpt carries the discontinuity
so a test fails if it ever closes. Back-filling from the PNGs was considered and
**rejected**: splicing an 8-bit byte-scaled product into the middle of the series
is precisely the silent systematic this project exists to avoid. Asking JHU/APL
to produce the missing FITS is one email and would recover ~1.6 rotations; that
is a cheap follow-up, not a blocker.

Within the science era, **2446 of 2590 slots are filled (94.4%)**, and frames sit
a median **6.25 minutes** from their nominal slot (max 46.25).

---

## 3. Hazard H2, measured on every frame

![f02 — the quiet-Sun drift](figures/w1/f02_quiet_sun_drift_light.png)

Until now the threshold policy rested on twelve annual samples. It now rests on
2928 frames.

Across the science era the quiet-Sun reference falls **401.4 → 345.6 DN/s, a
13.9% decline**, with the solar-cycle structure plainly visible on top of the
instrument trend. The consequence is the whole argument for the pre-registered
ladder: **a 1.9× threshold fixed on the first science frame would, by the last,
sit at 2.21× that frame's own quiet Sun** — a different rung of the ladder
entirely. p99 moves the other way over the same span, 1382 → 1839 DN/s.

Two conventions were pinned here, because both are immaterial scientifically and
fatal reproducibly:

- **The canonical reference is the working-grid median over `|lat| ≤ 60`.** The
  native-grid value runs 0.6% lower (mean ratio **1.00646** over all 2928 frames,
  range 1.0037–1.0092, and the working grid reads high on *every single frame*).
  Detection runs on the working grid, so the reference is computed there;
  `quiet_sun_native` rides along as a cross-check and is never a threshold.
- **Neither column is comparable to the scoping table's DN/s values.** Those
  (373, 375, 354, 336 …) are **whole-map** medians, poles included.
  `verify_w1.py` reproduces every one of them to ±1 DN/s on the whole map — and
  the same frames read **1.8% to 9.4% higher** over `|lat| ≤ 60`. The offset is
  not a constant; it tracks how much dim polar area a frame has. The two series
  are different quantities, not one rescaled into the other, and the scoping
  note's "373 → 215 DN/s" describes the whole map over a span running to 2024,
  not this project's science window.

---

## 4. Two new defects: a missing observer, encoded two ways

![f03 — longitude coverage](figures/w1/f03_longitude_coverage_light.png)

The science window is defined by one quantity — complete 360° longitude coverage
— and W1 is the first time it has been measured on every frame rather than one
per month. **2443 of 2446 science frames read exactly 0.00%.** Three do not, and
all three are the same physical event: one of the three observers contributes
nothing to that single half-day frame.

| frame | gap | NaN | sub-floor | quiet Sun | how it was encoded |
|---|---|---|---|---|---|
| 2013-03-11 12:06 | 33.9% | **38.6%** | 0.000% | 356.8 | NaN — **D14** |
| 2012-03-25 00:06 | 30.2% | 0.012% | **34.8%** | 403.2 | near-zero noise — **D15** |
| 2011-10-27 00:16 | 8.4% | 0.014% | **28.6%** | 432.6 | near-zero noise — **D15** |

### D14 — the honest encoding

`2013-03-11T12:06:15Z` is 38.6% NaN, with a contiguous **121.6°** band
(69.0° → 190.2°) empty at every latitude. The frames 12 h either side are
complete. Every guard caught it: `nan_fraction`, `longitude_gap_fraction` and
`coverage` all report it correctly, and it carries `partial_coverage`. It is
registered because it is the *only* such frame in 2446, so a statistic computed
over "the science era" silently mixes one 61%-covered map in with 2445 complete
ones unless someone decides what to do about it. **W3 and W9 should either
exclude it explicitly or weight by `coverage`, and say which.**

### D15 — the encoding nothing caught

On `2012-03-25T00:06:15Z` and `2011-10-27T00:16:15Z`, a contiguous **125.2°** and
**103.2°** band of longitude carries values scattered around zero — median
−0.4 DN/s, running to −8 — and **finite in every pixel**.

Both frames therefore reported:

- a normal NaN fraction (0.012%, 0.014% — the same as a healthy frame);
- a **0.00% longitude gap**;
- a 99.99% coverage fraction;

while a quarter to a third of the map had not been observed. Every guard this
project had passed them. Worse, the near-zero values dragged the quiet-Sun median
down to **300.0** and **346.1 DN/s** against a local trend of ~400 and ~422, so
**every pre-registered threshold on those two frames was set 25–34% too low** —
and the unobserved wedge, 125° of longitude inside the science window, would have
contributed no detections at all while the coverage mask declared it fine. In a
project whose co-equal headline is *active longitudes*, that is the exact shape
of systematic that manufactures or destroys a signal.

They were found only because they appeared as **−55σ and −37σ** outliers against
a 27-day rolling median while `f02` was being checked. Nothing else would have
surfaced them.

**The guard.** `preregistered.low_signal_floor: 10.0` DN/s now defines no-data as
NaN **or** sub-floor, applied in one place — `fits_map._mask_low` — that
`quiet_sun_level`, `p99` and `longitude_gap_fraction` all route through, so no
statistic can forget it. The floor is **not tuned**: across all 2928 frames the
2921 healthy ones have a minimum in-band pixel of **21.6 DN/s and not one pixel
below it**, while the affected frames reach −210, so any value in (0, 20) is the
same classifier. `config._validate` refuses one outside that range.

`low_signal_frac` and `low_signal_wedge_deg` are manifest columns — covariates,
never cuts — the `low_signal_wedge` QC flag fires on exactly these two frames,
and `verify_w1.py` pins both the frames and their widths so a third fails the
check instead of passing unnoticed. The wedge width is measured **with wrap**
(D12) and counts only *finite* sub-floor pixels, so that an honest NaN far-side
hole in the two-observer era is not confused with a dishonest one.

After the repair the two frames read 403.2 and 432.6 DN/s, back on their local
trend, and the science-era minimum rises from 300.0 to **336.2 DN/s**.

### A third defect, found while fixing the second

Re-ingesting after the floor was added, the pipeline **skipped all 2928 frames
and rebuilt the manifest from the old statistics**. Nothing raised; the numbers
were simply the previous ones. The ingest ledger keyed resumption on filename
alone, so "already done" survived a change to what "done" means.

The ledger now records the config hash on every row, and `read_ledger` refuses
rows written under a different one. Resumption must mean *this work is done*, and
a frame measured under different pre-registered constants is not the same work.
`test_a_ledger_row_from_a_different_config_is_not_a_completed_frame` pins it.

---

## 5. Three defects scoping feared, and none of them appeared

![f05 — QC summary](figures/w1/f05_qc_summary_light.png)

Nothing is ever dropped on a flag; the flag is recorded and counted.

| flag | count |
|---|---|
| `post_reprocessing` | 2492 |
| `partial_coverage` | 66 |
| `off_hour` | 4 |
| `low_signal_wedge` | **2** |
| `duplicate_timestamp` | **0 — never fired** |
| `conjunction_gap` | **0 — never fired** |
| `shape_mismatch` | **0 — never fired** |
| `byte_count_mismatch` | **0 — never fired** |

- **No duplicate timestamps.** Not one, in all 8866 files — not even two frames
  in a single half-day. The `duplicate_timestamp` flag was inherited from the PNG
  index, where duplicates do occur. The guard stays; it now has a measured zero
  behind it.
- **No reprocessing boundary inside the science window.** All 2787 pre-2015 files
  sit in a **single 2016-01 `Last-Modified` batch**; only 2015-11 → 2016-01 frames
  were reprocessed later (2016-02, -04, -05). Defect **D3** is therefore much less
  dangerous than feared: the header `DATE` is still a meaningless bulk stamp, but
  no processing-version step falls anywhere in the data we will analyse.
- **Off-hour frames are rare.** 4 of 2928 (00:46, 12:36). Flagged, never dropped.

Three facts about the archive held on every one of the 2928 frames, and each is
asserted rather than assumed: **the WCS is still wrong on every frame** (D1 — if
the archive is ever reprocessed with a correct WCS, W1 says so loudly rather than
shifting every longitude by 180°); **no frame carries `DATE-OBS`** (D2 — time
comes from the filename and nowhere else); and `DATE` takes only six distinct
values, all in 2016 (D3).

One thing remains unexplained and is recorded as a question, not a defect: frames
come in **compositing-minute families** — `:06` (2073), `:16` (814), `:01` (32)
and a handful of singletons. No pattern in era, batch or coverage explains it.

![f04 — coverage maps](figures/w1/f04_coverage_maps_light.png)

The per-era coverage maps show where this actually lives. The science era is
uniformly near-complete; the ramp-in and two-observer eras carry the drifting
observer seams as diagonal stripes, and the south polar row is the worst-covered
part of every era. Note the stretched colour scale — on a 0–1 scale all four eras
are the same pale colour and the seams are invisible.

---

## 6. Running unattended

The mirror takes ~1.6 hours and the full chain longer than one sitting, so the
PI's requirement — *it must survive disconnecting VSCode and this conversation* —
was treated as a property of the code, not a way of invoking it.

Checked on this machine before relying on any of it: `tmux`, `screen`, `setsid`,
`nohup` and `flock` are present; `/etc/systemd/logind.conf` leaves
`KillUserProcesses` at the distro default of `no`; and `loginctl` listed sessions
in the `closing` state with live processes in them. `Linger=no`, so `systemd
--user` units are **not** a reliable mechanism here and are not used.

Each long pipeline is a runner with `--detach` (re-execs under `setsid nohup`,
applies `os.nice`, prints the PID and log path, returns at once), an exclusive
`flock` so a second invocation refuses rather than races, a line-buffered log
with a stable `*_latest.log` symlink, a JSON state file written atomically every
~20 items, `SIGTERM`/`SIGINT` handling that finishes the in-flight item and
flushes state, and `--status` / `--wait` that work from a brand-new shell.

**The real guarantee is not the detachment, it is that every stage is restartable
and idempotent.** For the mirror, a file is done iff it exists at full expected
size — the state file is a convenience and the filesystem is the truth. For the
ingest, each completed frame appends one fsync'd line to a ledger, so a
half-written Zarr chunk is simply rewritten. Detachment means a disconnect costs
nothing; restartability means even a hard kill costs only the in-flight file.

It was tested rather than asserted. After `--detach`, `ps -o pid,ppid,pgid,sid,stat`
showed **`PPID 1`, `SID == PID`, `STAT SNsl`** — the job had already outlived the
shell that started it. The full chain then ran mirror → verify → ingest → figures
with no session attached.

```bash
bash   pipelines/run_w1.sh --detach     # one command, then disconnect anything
bash   pipelines/run_w1.sh --status     # from any later shell, any day
python pipelines/harvest_fits.py --verify
```

**Measured:** 2918 files fetched in 96 minutes at 4 connections (0.507 items/s;
10 more came from an earlier smoke run), **0 failed**. Verification re-hashed all
2928 and reported **0 bad**. The ingest ran in **76 seconds** across 40 workers —
download dominates completely, as predicted.

---

## 7. Verification

`w1_report_numbers.py` describes the products. `verify_w1.py` tries to break
them, and **nothing in it checks a W1 product against another W1 product**:

```
--- 1. the committed W0 fixture, against the mirror and the cube --
  PASS  20120601_000615_304.fts: mirrored bytes == W0's separate download (sha256)
  PASS  20120601_000615_304.fts: re-reduced at 1 deg/px is bitwise the committed fixture
  PASS  20120601_000615_304.fts: re-reduced at 0.4 deg/px is bitwise cube row 1271
  PASS  20120601_000615_304.fts: quiet_sun_native == W0's 388.989
  …12 checks across the three frames

--- 2. the scoping table (whole-map statistics, by its definition) 
  PASS  2011-06-01: whole-map median  373.09 vs scoping 373   (|lat|<=60 reads 406.48, +8.9%)
  PASS  2011-06-01: whole-map p99     1486.6 vs scoping 1487
  …15 checks across five frames

--- 3. the era claim: the science window is longitude-complete ----
  PASS  exactly three science frames have a longitude gap, and they are the D14 and D15 frames
  PASS  the other 2443 science frames read exactly 0.00% gap

--- 4. D15: a missing observer written as near-zero noise, not NaN 
  PASS  exactly the two known D15 frames carry the flag, at the known widths
  PASS  2012-03-25 00:06: quiet Sun now 403.2 DN/s, was 300.0 before the floor
        -- a +34% correction to every threshold on this frame

all checks passed          (44 checks)
```

The three W0 fixture frames are the strongest check available: they were
downloaded by different code before any of this existed, carry their own recorded
SHA-256 and their own recorded native quiet-Sun, and they match the mirror and the
cube **bitwise**.

```bash
df -h /home                                  # 8.7 GB free, unchanged by a 76 GB harvest
python pipelines/check_conventions.py        # config_hash 0c5db78978a540…
python pipelines/harvest_fits.py --verify    # 2928 files, 0 bad
python pipelines/w1_report_numbers.py
python pipelines/verify_w1.py                # 44 checks, all pass
pytest -q                                    # 119 passed in 6.9s, 0 warnings
grep -rn "import cuml\|import cupy\|import torch\|import jax" stereo_butterflai/   # none
```

Two greps in `CLAUDE.md` have **one expected hit each**, and W0's report was
wrong to say "none":

- `cpu_count()` → `stereo_butterflai/resources.py:43`, `os.cpu_count() or 1`, the
  non-Linux fallback *inside* the sanctioned wrapper. Every other call site goes
  through `resources.worker_count()`.
- `astropy.wcs` → `stereo_butterflai/io/fits_map.py:11`, the docstring that
  forbids it.

Both are correct; they are listed here so the next person does not spend ten
minutes on them. Resources held throughout: **40 workers of 64**, 600 GB memory
cap of 985 available, GPU off.

---

## 8. What W1 did not do

Deliberately out of scope, each belonging to a named workstream: **SPICE and the
D9 `L0` adjudication** (W2 — still a 1.79° three-way disagreement); the **PNG
mirror and decode** (W2 for the ephemeris cross-check, W8 for the burned-in NOAA
labels); the **195 and 284 Å channels**; **detection, tracking and the
catalogue** (W4, W5, W7); and anything after 2016-01-31.

Two things are left as decisions for the PI rather than taken unilaterally:

1. **What W3 and W9 do with the three one-observer frames.** They are flagged and
   measured, never dropped. Excluding them and weighting by `coverage` are both
   defensible; doing it silently is not.
2. **Whether to ask JHU/APL for the missing 2014-08-19 → 2014-10-04 FITS.** One
   email, ~1.6 rotations of fully-covered science window.

**W2 can start.** It should read `t_obs` from the frame manifest and never
re-derive it, and it should treat `low_signal_frac` as a covariate from the
outset.
