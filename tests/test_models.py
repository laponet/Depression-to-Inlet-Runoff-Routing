"""Conservation, limits and independent small-case checks for runoff and routing."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest
from depression_to_inlet.__main__ import columns, main
from depression_to_inlet.curve_number import cumulative_runoff_mm, incremental_runoff_series
from depression_to_inlet.models import simulate
from depression_to_inlet.swmm import route
from depression_to_inlet.terrain import Grid, load_grid

EX = Path(__file__).resolve().parents[1] / "examples"
OUT = [dict(id="x", row=0, col=0)]
TOL = 1.0e-7


def fixture():
    g, cfg = load_grid(EX / "site.json")
    rain = columns(EX / "rain.csv", ["minute", "rain_mm"])[:, 0]
    prior = columns(EX / "prior.csv", ["interval", "rain_mm", "et_mm"])
    return g, cfg["parameters"], rain, prior


def test_cn_cumulative_and_incremental():
    p = np.array([0, 5, 10, 50, 50])
    s = 25400 / 80 - 254
    expected = (50 - 0.2 * s) ** 2 / (50 + 0.8 * s)
    np.testing.assert_allclose(
        cumulative_runoff_mm(p, 80, 0.2), [0, 0, 0, expected, expected]
    )
    assert incremental_runoff_series(
        [5, 5, 40, 0], 80, 0.2
    ).runoff_increment_mm.sum() == pytest.approx(expected)


@pytest.mark.parametrize("m", list("ABCD"))
def test_no_rain_no_discharge(m):
    g = Grid([[0, 1]], 1, OUT, cover=[[0, 1]], k=12)
    result = simulate(g, [0.0] * 4, m)
    assert (
        np.all(result.volumes["x"] == 0)
        and abs(result.audit["domain_residual_m3"]) < TOL
    )


@pytest.mark.parametrize(
    "m,expected",
    [
        ("A", 39.66433223558),
        ("B", 39.04373223558),
        ("C", 59.88547289870),
        ("D1", 46.80479549658),
        ("D2", 47.70221110773),
        ("D", 47.70221110773),
    ],
)
def test_synthetic_event(m, expected):
    g, opt, rain, prior = fixture()
    result = simulate(g, rain, m, opt, prior)
    a = result.audit
    assert g.total_area == 2016 and rain.sum() == pytest.approx(38)
    assert a["rainfall_m3"] == pytest.approx(76.608)
    assert a["inlets_m3"] == pytest.approx(expected, abs=TOL)
    assert abs(a["domain_residual_m3"]) < TOL
    assert all((v >= -1e-10).all() for v in result.volumes.values())
    if m in ("D", "D2"):
        assert a["additional_routes"] == 7
        assert sum(e["edge_release_m3"] > 0 for e in result.edges) > a["pool_count"]
    if m == "C":
        assert a["roof_runon_infiltration_m3"] > 0
        assert a["ground_contact_infiltration_m3"] > 0
        assert a["ponded_infiltration_m3"] > 0


@pytest.mark.parametrize("m", list("ABCD"))
def test_direct_roof_and_external_accounting(m):
    g = Grid(
        [[0, 2, 0]],
        2,
        [OUT[0], dict(id="other", row=0, col=2, kind="boundary")],
        cover=[[1, 1, 1]],
        roofs=[dict(id="pipe", area_m2=20.0, direct="x")],
    )
    result = simulate(g, [40] + [0] * 8, m, dict(surface_dt_s=15))
    assert result.audit["inlets_m3"] > result.audit["boundary_m3"] > 0
    assert abs(result.audit["domain_residual_m3"]) < TOL


def test_inlet_limit_is_active():
    g = Grid([[0]], 10, [dict(id="x", row=0, col=0, width_m=5)], cover=[[1]])
    rain = [40.0] + [0.0] * 4
    cfg = dict(inlet_area_m2=0.005, pavement_storage_mm=0)
    d = simulate(g, rain, "D", cfg)
    unlimited = simulate(g, rain, "D2", cfg)
    assert d.edges[0]["cap_duration_s"] > 0
    assert d.volumes["x"].max() < unlimited.volumes["x"].max()
    assert (
        d.audit["final_surface_storage_m3"]
        > unlimited.audit["final_surface_storage_m3"]
    )


def test_no_soil_infiltration_without_conductivity():
    g = Grid([[0.0, 0.02]], 2, OUT, cover=[[0, 1]], k=0)
    result = simulate(g, [10, 1, 0], "C")
    assert result.audit["direct_and_contact_infiltration_m3"] == 0


def test_zero_cn_loss_on_perfect_pavement():
    g = Grid([[0]], 2, OUT, cover=[[1]])
    result = simulate(g, [0.0, 3.0, 7.0], "A", dict(CN_imp=100))
    np.testing.assert_allclose(result.volumes["x"], [0.0, 0.012, 0.028])


@pytest.mark.parametrize(
    "r,opt",
    [
        ([np.nan], {}),
        ([-1.0], {}),
        ([], {}),
        ([1], {"surface_dt_s": 7}),
        ([1], {"soil_m_s": 0}),
        ([1], {"storage_scale": 0}),
        ([1], {"inlet_area_m2": 0}),
        ([1], {"unknown_option": 1}),
    ],
)
def test_invalid(r, opt):
    with pytest.raises(ValueError):
        simulate(Grid([[0]], 1, OUT, cover=[[1]]), r, "C", opt)


def test_missing_k_and_unassigned_area():
    with pytest.raises(ValueError, match="kfs"):
        simulate(Grid([[0]], 1, OUT, cover=[[0]]), [0.0], "C")
    g = Grid([[0, np.nan, 0]], 1, OUT, cover=[[1, 1, 1]])
    for m in "ABCD":
        with pytest.raises(ValueError, match="Unresolved|Closed"):
            simulate(g, [1.0], m)


def test_weather_rejects_missing_minutes(tmp_path):
    f = tmp_path / "rain.csv"
    f.write_text("minute,rain_mm\n0,0\n2,1\n")
    with pytest.raises(ValueError, match="consecutive"):
        columns(f, ["minute", "rain_mm"])


def test_cli_and_no_overwrite(tmp_path, monkeypatch):
    output = tmp_path / "sub"
    monkeypatch.setattr(
        sys,
        "argv",
        ["depression_to_inlet", "subcatchments", str(EX / "site.json"), "--out", str(output)],
    )
    main()
    assert json.loads((output / "run.json").read_text())["area_m2"] == 2016
    with pytest.raises(SystemExit):
        main()


def test_sewer_route_and_flow_units(tmp_path):
    pytest.importorskip("pyswmm")
    inp = EX / "network.inp"
    forcing = {"west": np.r_[1.0, np.zeros(48)], "east": np.zeros(49)}
    depth, err = route(inp, forcing, "monitor")
    assert len(depth) == 49 and depth.max() > 0 and abs(err) < 1
    wrong = tmp_path / "bad.inp"
    wrong.write_text(inp.read_text().replace("CMS", "CFS"))
    with pytest.raises(ValueError, match="CMS"):
        route(wrong, forcing, "monitor")
    with pytest.raises(ValueError, match="minute"):
        route(inp, {"west": np.zeros(170)}, "monitor")
