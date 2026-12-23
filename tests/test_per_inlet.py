"""Check grates with different opening areas and rate controls."""

import numpy as np
import pytest
from depression_to_inlet.terrain import Grid
from depression_to_inlet.models import simulate


def test_openings_change_d_only():
    # Two disconnected but otherwise identical cells with their own terminals.
    g = Grid(
        [[0, np.nan, 0]],
        10,
        [
            dict(id="small", row=0, col=0, width_m=5, opening_m2=0.005),
            dict(id="large", row=0, col=2, width_m=5, opening_m2=0.08),
        ],
        cover=[[1, 0, 1]],
    )
    d = simulate(g, [40, 0, 0, 0], "D")
    assert d.volumes["small"].sum() < d.volumes["large"].sum()
    assert d.edges[0]["opening_m2"] == pytest.approx(0.005)
    free = simulate(g, [40, 0, 0, 0], "D2")
    np.testing.assert_allclose(free.volumes["small"], free.volumes["large"], atol=1e-10)


def test_opening_on_boundary_rejected():
    with pytest.raises(ValueError, match="inlet"):
        Grid(
            [[0]], 1, [dict(id="exit", row=0, col=0, kind="boundary", opening_m2=0.01)]
        )
