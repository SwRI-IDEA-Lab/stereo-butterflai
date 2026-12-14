# Real-data test fixture — provenance

## Source

Public JHU/APL STEREO/SECCHI EUV synchronic map archive:
`https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/`

Three consecutive frames from the science window (2011-02 → 2014-09, the only
era with complete 360° Carrington coverage):

| file | t_obs (UTC) |
|---|---|
| `20120601_000615_304.fts` | 2012-06-01 00:06:15 |
| `20120601_120615_304.fts` | 2012-06-01 12:06:15 |
| `20120602_000615_304.fts` | 2012-06-02 00:06:15 |

Each source file is 25 945 920 bytes, `3601 × 1801` float32 at 0.1°/px.
Retrieval date and per-file SHA-256 are recorded in `frames_1deg.json`.

## What is committed here, and what was done to it

- **`frames_1deg.npz`** — the three frames reduced to **1.0°/px** (`360 × 180`
  float32) by the same edge rule the production pipeline uses (drop the
  duplicate meridian column 3600 and the +90° pole row 1800, then NaN-aware
  block-mean), with `block = 10` instead of the production `block = 4`. This is
  purely to keep the fixture small enough to commit. Also carries the `lat`,
  `lon` and `t_obs` arrays.
- **`*.hdr`** — each frame's **verbatim** primary header blocks, exactly as
  served, byte for byte. These are not a paraphrase.
- **`frames_1deg.json`** — per-frame measured quantities (quiet-Sun level, NaN
  fraction, longitude-gap fraction, the WCS-defect flag, header cards).

## Why the headers are committed

The FITS WCS is wrong on both axes (defect **D1**): `CTYPE='CRLN-CEA'/'CRLT-CEA'`
with `CDELT=0.1` would span only ±57.3° over 1801 px, and `CRPIX1=1801`
puts the longitude origin 180° from where it actually is. The pipeline
hard-codes the correct mapping and never reads the WCS.

Committing the real headers means the test suite asserts that the defect is
**still present** in the archive. If the archive is ever reprocessed with a
correct WCS, we find out through a failing test rather than through a silent
180° longitude shift in every result.

The headers also pin defects **D2** (no `DATE-OBS` — the observation time
exists only in the filename) and **D3** (`DATE = '2016-01-26'`, a bulk
reprocessing date, on pre-2016 files).

## Regenerating

```
python pipelines/make_real_fixture.py <dir-with-downloaded-fts>
```
