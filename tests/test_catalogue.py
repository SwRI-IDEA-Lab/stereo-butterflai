"""W4: the catalogue schema, validated ON WRITE.

Validating on read is the wrong end.  A catalogue that is wrong on disk has
already been copied, cited and tracked by the time anybody reads it strictly.

The tests that matter here are the two that defend a pre-registered decision
against accidental erosion downstream: ``licensed`` must agree with the
restricted ladder, and ``primary`` must select exactly one cell.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from stereo_butterflai.catalog import schema

LICENSED = [(1.6, 15.0), (1.9, 4.0), (1.9, 15.0), (2.2, 4.0), (2.2, 15.0)]
EXCLUDED = [(1.6, 4.0)]
PRIMARY = {"rung": 1.9, "min_area_deg2": 15, "detector": "baseline",
           "eps_split": "parity"}


def _table(n: int = 4, rung: float = 1.9, floor: float = 15.0) -> pd.DataFrame:
    d = pd.DataFrame({
        "frame_index": np.arange(n, dtype="int64"),
        "t_obs": pd.to_datetime(["2012-01-01"] * n, utc=True),
        "rotation": np.full(n, 2120, dtype="int64"),
        "rung": np.full(n, rung), "min_area_deg2": np.full(n, floor),
        "lon": np.linspace(10.0, 300.0, n), "lat": np.linspace(-20.0, 20.0, n),
        "lon_start": np.full(n, 5.0), "lon_extent_deg": np.full(n, 10.0),
        "lat_min": np.full(n, -25.0), "lat_max": np.full(n, 25.0),
        "straddles_seam": np.zeros(n, dtype=bool),
        "area_deg2": np.full(n, floor + 5.0),
        "n_pixels": np.full(n, 100, dtype="int64"),
        "peak_contrast": np.full(n, 3.0), "mean_contrast": np.full(n, 2.0),
        "mu_centroid": np.full(n, 0.8),
        "winner_centroid": np.full(n, 1, dtype="uint8"),
        "mu_mean": np.full(n, 0.8),
        "eps_extrapolated_frac": np.zeros(n),
        "coverage_frac": np.ones(n),
    })
    d = schema.stamp(d, detector="baseline", eps_split="parity",
                     primary=PRIMARY, licensed_cells=LICENSED)
    return d[list(schema.COLUMNS)]


def _validate(df):
    schema.validate(df, licensed_cells=LICENSED, excluded_cells=EXCLUDED,
                    primary=PRIMARY)


def test_a_well_formed_catalogue_is_accepted():
    _validate(_table())


def test_stamp_marks_the_excluded_cell_unlicensed():
    """1.6x / 4 deg2 failed the W3b gate at 1.60 sigma.

    It is kept so the restriction stays visible and auditable in W8, and
    flagged so no statistic can default to it.
    """
    excluded = _table(rung=1.6, floor=4.0)
    assert not excluded["licensed"].any()
    assert not excluded["primary"].any()
    # kept, not rejected: the catalogue carries all six cells
    _validate(pd.concat([_table(), excluded], ignore_index=True))


def test_a_tampered_licensed_flag_is_refused():
    """The restriction has one source: the pre-registered ladder."""
    d = _table()
    d.loc[0, "licensed"] = False
    with pytest.raises(ValueError, match="licensed"):
        _validate(d)


def test_primary_must_select_exactly_one_cell():
    """"The catalogue" has to mean one thing, because W5 tracks it."""
    d = pd.concat([_table(), _table(rung=2.2, floor=4.0)], ignore_index=True)
    d.loc[d.index[-1], "primary"] = True
    with pytest.raises(ValueError, match="exactly one"):
        _validate(d)


def test_an_object_below_its_own_area_floor_is_refused():
    """The check that would catch a floor applied to the wrong column."""
    d = _table()
    d.loc[0, "area_deg2"] = 1.0
    with pytest.raises(ValueError, match="area floor"):
        _validate(d)


def test_a_cell_outside_the_pre_registered_grid_is_refused():
    d = _table()
    d.loc[0, "rung"] = 9.9
    with pytest.raises(ValueError, match="neither licensed nor excluded"):
        _validate(d)


def test_an_empty_catalogue_is_an_error_not_a_file():
    """W2 section 8: a zero-row product with nothing going red."""
    with pytest.raises(ValueError, match="empty"):
        _validate(_table(0))


def test_longitudes_stay_circular_and_latitudes_real():
    d = _table()
    d.loc[0, "lon"] = 400.0
    with pytest.raises(ValueError, match="lon outside"):
        _validate(d)


def test_the_schema_carries_what_the_later_workstreams_need():
    """Each of these is here because a named workstream cannot be written
    without it -- W6's emission-angle conditioning, W9's selection function,
    and the wrap measurement OUTLINE calls a genuine contribution."""
    for col in ("mu_centroid", "winner_centroid", "eps_extrapolated_frac",
                "straddles_seam", "rotation", "licensed", "primary"):
        assert col in schema.COLUMNS, col
