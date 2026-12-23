"""Small, hand-checkable terrain examples and file-based GIS round trip."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest
from depression_to_inlet import depressions as dp
from depression_to_inlet import subcatchments as sc
from depression_to_inlet.terrain import Grid, curve, flow, load_grid

HERE = Path(__file__).resolve().parents[1] / "examples"


def inlet(r, c, name="inlet", **extra):
    return dict(id=name, row=r, col=c, **extra)


@pytest.mark.parametrize("shape", [(1, 3), (2, 1), (1, 1)])
def test_reject_misaligned_kfs_csv(tmp_path, shape):
    np.savetxt(tmp_path / "dem.csv", np.zeros((2, 3)), delimiter=",")
    np.savetxt(tmp_path / "soil.csv", np.ones(shape), delimiter=",")
    cfg = {"dem": "dem.csv", "cell_m": 1, "kfs_mm_h": "soil.csv"}
    site = tmp_path / "site.json"
    site.write_text(json.dumps(cfg), encoding="utf8")
    with pytest.raises(ValueError, match="kfs_mm_h"):
        load_grid(site)


def test_scalar_and_aligned_kfs():
    z = np.zeros((2, 3))
    k = np.arange(6).reshape(z.shape)
    assert np.all(Grid(z, 1, [], k=9.5).k == 9.5)
    assert np.array_equal(Grid(z, 1, [], k=k).k, k)


def test_long_flat_drains_without_cycle():
    g = Grid(np.full((7, 90), -2.0), 3, [inlet(3, 0)])
    z, _, count = sc.delineate(g)
    assert not count and np.all(z == 1)
    assert len(dp.delineate(g).sinks) == 1
    rec, order = flow(g)
    rank = np.argsort(order)
    assert (rank[rec[rec >= 0]] < rank[rec >= 0]).all()


def test_pit_fill_is_only_for_assignment(tmp_path):
    g = Grid([[0, 4, 1, 3, 0]], 2, [inlet(0, 0), inlet(0, 4, "edge", kind="boundary")])
    labels, h, _ = sc.delineate(g)
    assert h[0, 2] == 3 and g.z[0, 2] == 1 and labels[0, 2] == 2
    d = dp.delineate(g)
    pit = d.units[2]
    e = d.primary[pit]
    assert e["crest_m"] == 3 and d.terminal[pit] == 2
    dp.export(g, tmp_path, {})
    with (tmp_path / "units.csv").open() as f:
        row = list(csv.DictReader(f))[pit]
    assert float(row["storage_m3"]) == 8
    assert row["destination"] == "edge"


def test_merge_and_terminal_protection():
    g = Grid([[0, 5, 1, 2, 1, 4, 0]], 1, [inlet(0, 0), inlet(0, 6, "b")])
    d = dp.delineate(g)
    assert len(d.merges) == 1 and d.units[2] == d.units[4]
    assert d.terminal[d.units[2]] == 2
    assert d.units[0] != d.units[6]


def test_unresolved_components_and_blocked_corner():
    g = Grid([[2, np.nan], [np.nan, 1]], 1, [inlet(0, 0)])
    assert sc.delineate(g)[0].tolist() == [[1, 0], [0, 0]]
    d = dp.delineate(g)
    assert len(d.sinks) == 2 and d.terminal.tolist() == [1, 0]


def test_closed_without_any_outlet_is_mapped():
    g = Grid([[2, 1, 1], [3, 2, 1]], 1, [])
    assert not sc.delineate(g)[0].any()
    assert dp.delineate(g).terminal.tolist() == [0]


def test_split_roof_and_direct_connection():
    b = [[0, 1, 1, 1, 0], [0, 0, 0, 0, 0]]
    r = [
        dict(id="a", building=1, eave_row=0, eave_col=1, row=0, col=0),
        dict(id="b", building=1, eave_row=0, eave_col=3, direct="east"),
    ]
    g = Grid(
        [[0, 1, 1, 1, 0], [1, 2, 3, 2, 1]],
        2,
        [inlet(0, 0), inlet(0, 4, "east")],
        cover=b,
        roofs=r,
        buildings=b,
    )
    lab, rows, zones = sc.areas(g, sc.delineate(g)[0])
    assert [x["area_m2"] for x in zones] == [8, 4]
    assert lab[0].tolist() == [1, 1, 1, 2, 2]
    assert sum(i["total_m2"] for i in rows) == 40


def test_contact_path_excludes_direct_grate():
    g = Grid([[4, 3, 2, 1]], 1, [inlet(0, 3)], cover=[[1, 0, 1, 0]])
    assert dp.delineate(g).contact.tolist() == [0.5]


def test_elevation_volume_relation():
    h, v = curve([0, 1, 1, 3], 2)
    np.testing.assert_allclose(h, [0, 1, 3])
    np.testing.assert_allclose(v, [0, 2, 14])


def test_mapped_secondary_and_cycle():
    g, _ = load_grid(HERE / "site.json")
    d = dp.delineate(g)
    assert len(d.extra) == 7 and not dp.selected_edges(g, d, {})
    assert all(e["dst"] != d.primary[e["src"]]["dst"] for e in d.extra)
    e = dp.describe_edges(g, d.extra)[0]
    assert len(dp.selected_edges(g, d, {"additional_routes": [e]})) == 1
    with pytest.raises(ValueError, match="Duplicate"):
        dp.selected_edges(g, d, {"additional_routes": [e, e]})
    with pytest.raises(ValueError, match="Cycle"):
        dp.selected_edges(
            g,
            d,
            {
                "additional_routes": [
                    e,
                    dict(
                        from_row=e["to_row"],
                        from_col=e["to_col"],
                        to_row=e["from_row"],
                        to_col=e["from_col"],
                        crest_m=2.0,
                        width_m=1.0,
                    ),
                ]
            },
        )


@pytest.mark.parametrize(
    "options",
    [
        dict(outlets=[inlet(0, 0), inlet(0, 0, "z")]),
        dict(outlets=[inlet(0, 0), inlet(0, 1)]),
        dict(outlets=[inlet(0, 0, crest_m=-1)]),
        dict(cover=[[0, 2]]),
        dict(k=-1),
        dict(buildings=[[0, 1]]),
        dict(roofs=[dict(id="r", area_m2=2, direct="missing")]),
        dict(outlets=[inlet(3, 2)]),
    ],
)
def test_invalid_site(options):
    args = dict(outlets=[inlet(0, 0)])
    args.update(options)
    with pytest.raises(ValueError):
        Grid([[0, 1]], 1, **args)


def test_projected_geotiff(tmp_path):
    rio = pytest.importorskip("rasterio")

    def grid(name, x=300000, crs="EPSG:32615"):
        with rio.open(
            tmp_path / name,
            "w",
            driver="GTiff",
            count=1,
            height=2,
            width=2,
            dtype="float32",
            crs=crs,
            transform=rio.transform.from_origin(x, 3030000, 2, 2),
        ) as f:
            f.write(np.array([[1, 1], [0, 1]], np.float32), 1)

    def site(**extra):
        f = tmp_path / "site.json"
        f.write_text(
            json.dumps(
                dict(
                    dem="dem.tif", outlets=[dict(id="n", x=300001, y=3029997)], **extra
                )
            )
        )
        return load_grid(f)[0]

    grid("dem.tif")
    g = site()
    assert g.outlets[0]["row"] == 1
    sc.export(g, tmp_path)
    dp.export(g, tmp_path, {})
    with rio.open(tmp_path / "subcatchments.tif") as src:
        assert src.crs.to_epsg() == 32615 and src.read(1).min() == 1
    assert json.loads((tmp_path / "depressions.geojson").read_text())["features"]
    grid("other.tif", x=300002)
    with pytest.raises(ValueError, match="Unaligned"):
        site(cover="other.tif")
    grid("dem.tif", crs="EPSG:4326")
    with pytest.raises(ValueError, match="Projected"):
        site()
