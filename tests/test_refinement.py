from pathlib import Path
import csv
import json
import numpy as np
import pytest
from depression_to_inlet.terrain import Grid, load_grid
from depression_to_inlet import subcatchments, depressions
from depression_to_inlet.models import simulate

EX = Path(__file__).resolve().parents[1] / "examples"


def test_cost_groups_and_primary_paths(tmp_path):
    cfg = json.loads((EX / "site.json").read_text())
    for k in ["dem", "cover", "buildings"]:
        cfg[k] = str(EX / cfg[k])
    cfg["refine_outlet_groups"] = [["west", "east"]]
    site = tmp_path / "site.json"
    site.write_text(json.dumps(cfg))
    g, _ = load_grid(site)
    base = subcatchments.delineate(g, refine=False)[0]
    changed = subcatchments.delineate(g)[0]
    count = np.count_nonzero(base != changed)
    assert count == 18
    assert (base[g.mask] > 0).all() and (changed[g.mask] > 0).all()
    assert subcatchments.export(g, tmp_path)["cost_refined_cells"] == count
    assert (tmp_path / "initial_outlet_codes.csv").is_file()
    depressions.export(g, tmp_path, cfg["parameters"])
    with (tmp_path / "primary_paths.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len([r for r in rows if r["step"] == "0"]) == 7
    assert all(r["ultimate_outlet"] in {"west", "east"} for r in rows)
    assert abs(simulate(g, [15], "A").audit["domain_residual_m3"]) < 1e-9


def test_overlapping_groups_rejected():
    with pytest.raises(ValueError, match="disjoint"):
        Grid(
            [[0, 1, 2]],
            1,
            [dict(id=m, row=0, col=i) for i, m in enumerate("abc")],
            refine_outlet_groups=[["a", "b"], ["b", "c"]],
        )


def test_site_without_cover(tmp_path):
    f = tmp_path / "terrain.csv"
    f.write_text("0,4,1,3,0\n")
    cf = tmp_path / "case.json"
    cf.write_text(
        json.dumps(
            dict(
                dem=f.name,
                cell_m=1,
                outlets=[
                    dict(id="G01", row=0, col=0, width_m=0.6),
                    dict(id="edge", row=0, col=4, kind="boundary"),
                ],
            )
        )
    )
    g, _ = load_grid(cf)
    assert g.cover is None
    pit = depressions.delineate(g)
    assert pit.terminal[pit.units[2]] == 2
    assert subcatchments.export(g, tmp_path)["area_m2"] == 5
