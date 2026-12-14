# stereo-butterflai

Continuous full-Sun EUV active-region identity from STEREO-A + STEREO-B + SDO
304 Å synchronic maps, 2011-02 → 2014-09 — the only window in which the whole
Sun is imaged every 12 hours with no longitude gap.

Two questions the Earth-facing record cannot answer:

- **Does an active region survive a far-side passage?** Greenwich, Debrecen and
  KMAS all mint a *new* identifier for a region that does, so "recurrent nest"
  and "catalogue recurrence" were indistinguishable before this data existed.
  The literature has broken that degeneracy exactly once, at N = 1.
- **Is there a preferred solar longitude at all**, measured against a null that
  preserves the detection-efficiency field?

See [OUTLINE.md](OUTLINE.md) for the plan, [CLAUDE.md](CLAUDE.md) to get set up,
and [docs/conventions.md](docs/conventions.md) before writing any code that
touches coordinates.

## Status

W0 (scaffolding) complete — **[read the W0 report](docs/results/w0-scaffolding.md)**,
which has the figures. W1 (harvest and ingest) next.

```bash
export PIP_CACHE_DIR=/d0/$USER/.cache/pip
conda env create -f environment.yml && conda activate stereo-bfly
pip install -e . && pytest -q
```
