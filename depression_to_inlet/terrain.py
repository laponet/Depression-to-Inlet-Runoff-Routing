"""Raster primitives. Zero-based row and column, affine in metres."""

import csv
import json
import math
import re
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

NEIGH = tuple((r, c) for r in (-1, 0, 1) for c in (-1, 0, 1) if (r, c) != (0, 0))


def number(a, name, minimum=0):
    x = float(a)
    if not np.isfinite(x) or x < minimum:
        raise ValueError(f"Invalid {name}")
    return x


def coords(rec, shape, profile, prefix=""):
    if (prefix + "row" in rec or prefix + "col" in rec) and (
        prefix + "x" in rec or prefix + "y" in rec
    ):
        raise ValueError("Provide a cell or projected coordinates, not both")
    if prefix + "row" in rec or prefix + "col" in rec:
        r, c = rec[prefix + "row"], rec[prefix + "col"]
        if any(
            isinstance(v, bool) or not isinstance(v, (int, np.integer)) for v in (r, c)
        ):
            raise ValueError("Row and column must be integers")
    else:
        if not profile:
            raise ValueError("x,y require a georeferenced grid")
        x, y = float(rec[prefix + "x"]), float(rec[prefix + "y"])
        affine = profile["transform"]
        c, r = (x - affine.c) / affine.a, (y - affine.f) / affine.e
        r, c = math.floor(r), math.floor(c)
    if not 0 <= r < shape[0] or not 0 <= c < shape[1]:
        raise ValueError(f"Location outside raster: {(r,c)}")
    return int(r), int(c)


@dataclass
class Grid:
    z: np.ndarray
    dx: float
    outlets: list
    cover: np.ndarray | None = None
    roofs: list = field(default_factory=list)
    k: np.ndarray | float | None = None
    profile: dict = field(default_factory=dict)
    buildings: np.ndarray | None = None
    refine_outlet_groups: list = field(default_factory=list)

    def __post_init__(self):
        self.z = np.array(self.z, dtype=float, copy=True)
        self.dx = number(self.dx, "cell size", 1e-8)
        if self.z.ndim != 2 or np.isinf(self.z).any():
            raise ValueError("Use a 2D elevation raster with NaN for NoData")
        self.shape = self.z.shape
        z = self.z
        if self.buildings is None:
            self.buildings = np.zeros(self.shape, int)
        b = np.asarray(self.buildings)
        if (
            b.shape != self.shape
            or not np.isfinite(b).all()
            or np.any((b < 0) | (b != np.floor(b)))
        ):
            raise ValueError("Building labels must be nonnegative integers")
        self.buildings = b.astype(int)
        z[b > 0] = np.nan
        self.mask = np.isfinite(z)
        if not self.mask.any():
            raise ValueError("No active ground")
        if self.cover is not None:
            self.cover = np.asarray(self.cover)
            if (
                self.cover.shape != self.shape
                or not np.isin(self.cover[self.mask], [0, 1]).all()
            ):
                raise ValueError(
                    "Cover must align and have 0 (soil) or 1 (pavement) on ground"
                )
        if self.k is not None:
            conductivity = np.asarray(self.k, dtype=float)
            if conductivity.ndim and conductivity.shape != self.shape:
                raise ValueError(
                    "kfs_mm_h must be a scalar or a grid matching the DEM shape "
                    f"{self.shape}, got {conductivity.shape}"
                )
            self.k = np.broadcast_to(conductivity, self.shape)
            chk = self.k[
                self.mask if self.cover is None else self.mask & (self.cover == 0)
            ]
            if not np.isfinite(chk).all() or np.any(chk < 0):
                raise ValueError("Invalid soil Kfs in mm/h")
        self.seeds = np.zeros(self.shape, np.int32)
        self.outlets = [dict(o) for o in self.outlets]
        known = set()
        for i, o in enumerate(self.outlets, 1):
            r, c = coords(o, self.shape, self.profile)
            if not self.mask[r, c] or self.seeds[r, c]:
                raise ValueError("Each outlet requires a distinct ground cell")
            ident = str(o["id"]).strip()
            if not re.fullmatch("[A-Za-z0-9_][A-Za-z0-9_.-]*", ident) or ident in known:
                raise ValueError("Invalid or duplicate outlet id")
            known.add(ident)
            kind = o.get("kind", "inlet")
            if kind not in ("inlet", "boundary"):
                raise ValueError("Unknown outlet kind")
            if "opening_m2" in o:
                if kind != "inlet":
                    raise ValueError("Opening area only applies to an inlet")
                o["opening_m2"] = number(o["opening_m2"], "inlet opening", 1e-9)
            crest = number(o.get("crest_m", z[r, c]), "crest", -np.inf)
            if crest < z[r, c] - 1e-8:
                raise ValueError(
                    "Crest below ground. Correct ground or crest datum first"
                )
            o.update(
                id=ident,
                kind=kind,
                row=r,
                col=c,
                crest_m=crest,
                width_m=number(o.get("width_m", self.dx), "width", 1e-8),
            )
            self.seeds[r, c] = i
        taken = set()
        if not isinstance(self.refine_outlet_groups, list):
            raise ValueError("refine_outlet_groups must be an array")
        for group in self.refine_outlet_groups:
            if (
                not isinstance(group, list)
                or len(group) < 2
                or len(set(group)) != len(group)
                or taken.intersection(group)
                or set(group) - known
            ):
                raise ValueError(
                    "Choose disjoint groups of two or more different known outlet IDs"
                )
            taken.update(group)
        self.roofs = [dict(v) for v in self.roofs]
        roof_ids = set()
        self.roof_map = np.zeros(self.shape, np.int32)
        groups = {}
        for i, t in enumerate(self.roofs, 1):
            if t["id"] in roof_ids:
                raise ValueError("Duplicate roof-zone id")
            roof_ids.add(t["id"])
            if "direct" in t:
                if t["direct"] not in [
                    o["id"] for o in self.outlets if o["kind"] == "inlet"
                ]:
                    raise ValueError("Unknown direct inlet")
                if any(k in t for k in ["row", "col", "x", "y"]):
                    raise ValueError("Choose one roof destination")
            else:
                r, c = coords(t, self.shape, self.profile)
                if not self.mask[r, c]:
                    raise ValueError("Downspout must discharge onto ground")
                t.update(row=r, col=c)
            if "building" in t:
                if "area_m2" in t:
                    raise ValueError("Building areas are derived from cells")
                groups.setdefault(t["building"], []).append(
                    (i, coords(t, self.shape, self.profile, "eave_"))
                )
            else:
                t["area_m2"] = number(t["area_m2"], "additional roof area", 1e-10)
        if set(groups) != set(np.unique(b[b > 0])):
            raise ValueError(
                "Map every building to downspouts, or mask unresolved buildings before processing"
            )
        for key, members in groups.items():
            if len(set(p for _, p in members)) != len(members):
                raise ValueError("Duplicate eave location")
            rr, cc = np.where(b == key)
            dist = np.full(len(rr), np.inf)
            for idx, (r, c) in members:
                d = (rr - r) ** 2 + (cc - c) ** 2
                take = d < dist
                self.roof_map[rr[take], cc[take]] = idx
                dist[take] = d[take]
            for idx, _ in members:
                a = int(np.count_nonzero(self.roof_map[rr, cc] == idx)) * self.dx**2
                if not a:
                    raise ValueError("Downspout has zero contributing roof area")
                self.roofs[idx - 1]["area_m2"] = a

    def locate(self, r, c):
        if not self.profile:
            return {}
        affine = self.profile["transform"]
        x, y = affine.c + affine.a * (c + 0.5), affine.f + affine.e * (r + 0.5)
        return {"x": float(x), "y": float(y)}

    def cells(self, i):
        h, w = self.shape
        r, c = divmod(int(i), w)
        for a, b in NEIGH:
            x = r + a
            y = c + b
            if 0 <= x < h and 0 <= y < w and self.mask[x, y]:
                if a and b and not (self.mask[r, y] and self.mask[x, c]):
                    continue
                yield x * w + y

    @property
    def total_area(self):
        return self.mask.sum() * self.dx**2 + sum(x["area_m2"] for x in self.roofs)


def flow(g, z=None, terminals=None):
    """Steepest descent with a breadth-first solution of exact flats.
    Every cell has a rank strictly downstream of its donors. Pits remain sinks.
    """
    if z is None:
        z = g.z
    if terminals is None:
        terminals = g.seeds
    h, w = g.shape
    ix = np.arange(z.size).reshape(z.shape)
    best = np.zeros(g.shape)
    to = np.full(g.shape, -1, dtype=np.int64)
    for dr, dc in NEIGH:
        a = slice(max(0, -dr), min(h, h - dr))
        b = slice(max(0, -dc), min(w, w - dc))
        x = slice(max(0, dr), min(h, h + dr))
        y = slice(max(0, dc), min(w, w + dc))
        slope = (z[a, b] - z[x, y]) / math.hypot(dr, dc)
        good = (slope > best[a, b]) & (terminals[a, b] == 0)
        if dr and dc:
            good &= g.mask[a, y] & g.mask[x, b]
        to[a, b][good] = ix[x, y][good]
        best[a, b][good] = slope[good]
    to = to.ravel()
    v = z.ravel()
    active = np.isfinite(v)
    linked = (to >= 0) | (terminals.ravel() > 0)
    free = active & ~linked
    q = deque(np.flatnonzero(linked & active))
    depth = np.zeros(len(to), np.int64)

    def resolve(q):
        while q:
            i = q.popleft()
            for j in g.cells(i):
                if free[j] and v[i] == v[j]:
                    to[j] = i
                    depth[j] = depth[i] + 1
                    free[j] = False
                    q.append(j)

    resolve(q)
    for i in np.flatnonzero(free):
        if free[i]:
            free[i] = False
            resolve(deque([i]))
    ids = np.flatnonzero(active)
    order = ids[np.lexsort((ids, depth[ids], v[ids]))]
    return to, order


def load_grid(path):
    path = Path(path)
    cfg = json.loads(path.read_text(encoding="utf-8-sig"))
    expected = {
        "dem",
        "nodata",
        "cell_m",
        "buildings",
        "cover",
        "kfs_mm_h",
        "outlets",
        "roofs",
        "parameters",
        "refine_outlet_groups",
    }
    if set(cfg) - expected:
        raise ValueError("Unknown site settings: " + str(sorted(set(cfg) - expected)))
    if not isinstance(cfg.get("parameters", {}), dict):
        raise ValueError("Parameters must be a JSON object")
    base = path.parent
    profile = {}

    def raster(fname):
        f = base / fname
        if f.suffix.lower() == ".csv":
            if profile:
                raise ValueError("Use the same grid format for all layers")
            return np.loadtxt(f, delimiter=",", ndmin=2)
        if Path(cfg["dem"]).suffix.lower() == ".csv":
            raise ValueError("Use CSV for all layers with a CSV DEM")
        import rasterio

        with rasterio.open(f) as ds:
            if ds.count != 1:
                raise ValueError("Supply a single-band raster for each layer")
            cr = ds.crs
            t = ds.transform
            if (
                not cr
                or not cr.is_projected
                or abs(cr.linear_units_factor[1] - 1) > 1e-8
            ):
                raise ValueError("Projected CRS in metres is required")
            if t.a <= 0 or t.e >= 0 or abs(t.a + t.e) > 1e-8 or t.d or t.b:
                raise ValueError("North-up square grid required")
            meta = dict(crs=cr, transform=t, height=ds.height, width=ds.width)
            if profile and profile != meta:
                raise ValueError(f"Unaligned raster {fname}")
            profile.update(meta)
            return ds.read(1, masked=True).astype(float).filled(np.nan)

    z = raster(cfg["dem"])
    if "nodata" in cfg:
        z[z == cfg["nodata"]] = np.nan
    dx = profile["transform"].a if profile else cfg["cell_m"]
    if "cell_m" in cfg and abs(cfg["cell_m"] - dx) > 1e-9:
        raise ValueError("Cell size differs from raster")
    cover = raster(cfg["cover"]) if cfg.get("cover") else None
    k = cfg.get("kfs_mm_h")
    if isinstance(k, str):
        k = raster(k)
    b = raster(cfg["buildings"]) if cfg.get("buildings") else None
    if b is not None:
        b = np.nan_to_num(b, nan=0.0)
    return (
        Grid(
            z,
            dx,
            cfg.get("outlets", []),
            cover,
            cfg.get("roofs", []),
            k,
            profile,
            b,
            cfg.get("refine_outlet_groups", []),
        ),
        cfg,
    )


def table(path, rows, fields=None):
    with Path(path).open("w", newline="", encoding="utf-8") as f:
        cols = fields or list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def write_map(folder, name, g, v, polygons=False):
    folder = Path(folder)
    if not g.profile:
        np.savetxt(
            folder / (name + ".csv"),
            v,
            delimiter=",",
            fmt="%d" if v.dtype.kind in "iu" else "%.12g",
        )
        return
    import rasterio
    from rasterio.features import shapes
    from rasterio.warp import transform_geom

    integer = v.dtype.kind in "iu"
    a = np.asarray(v, dtype="int32" if integer else "float64")
    with rasterio.open(
        folder / (name + ".tif"),
        "w",
        driver="GTiff",
        count=1,
        dtype=a.dtype,
        nodata=0 if integer else np.nan,
        compress="deflate",
        **g.profile,
    ) as out:
        out.write(a, 1)
    if polygons:
        with (folder / (name + ".geojson")).open("w", encoding="utf8") as dst:
            dst.write('{"type":"FeatureCollection","features":[')
            for i, (geom, code) in enumerate(
                shapes(a, mask=a > 0, transform=g.profile["transform"])
            ):
                feature = {
                    "type": "Feature",
                    "properties": {"code": int(code)},
                    "geometry": transform_geom(
                        g.profile["crs"], "EPSG:4326", geom, precision=10
                    ),
                }
                if i:
                    dst.write(",")
                json.dump(feature, dst, allow_nan=False)
            dst.write("]}")


def areas(g, labels):
    """Attach roof zones by their discharge location, keeping the ground budget separate."""
    labels = labels.copy()
    codes = {o["id"]: i for i, o in enumerate(g.outlets, 1)}
    records = []
    ra = np.zeros(len(g.outlets) + 1)
    for i, r in enumerate(g.roofs, 1):
        code = codes[r["direct"]] if "direct" in r else int(labels[r["row"], r["col"]])
        ra[code] += r["area_m2"]
        records.append(
            {
                "zone": r["id"],
                "code": code,
                "area_m2": r["area_m2"],
                "connection": "direct" if "direct" in r else "surface",
            }
        )
        labels[g.roof_map == i] = code

    def counts(mask):
        return np.bincount(labels[mask], minlength=len(ra)) * g.dx**2

    ground = counts(g.mask)
    imp = counts(g.mask & (g.cover == 1)) if g.cover is not None else None
    rows = []
    for code in range(len(ra)):
        o = g.outlets[code - 1] if code else {"id": "", "kind": "unresolved"}
        if code == 0 and not ground[0] + ra[0]:
            continue
        row = dict(
            code=code,
            outlet=o["id"],
            kind=o["kind"],
            ground_m2=ground[code],
            roof_m2=ra[code],
            total_m2=ground[code] + ra[code],
        )
        if imp is not None:
            row.update(
                impervious_m2=imp[code] + ra[code], pervious_m2=ground[code] - imp[code]
            )
        rows.append(row)
    if not np.isclose(sum(x["total_m2"] for x in rows), g.total_area):
        raise ArithmeticError("Area budget failed")
    return labels, rows, records


def curve(values, cell_area):
    """Stage and volume at terrain breakpoints, before any storage scale."""
    z, count = np.unique(values, return_counts=True)
    vol = np.r_[0.0, np.cumsum(np.diff(z) * np.cumsum(count)[:-1] * cell_area)]
    return z, vol


def groups(labels, n):
    return np.split(
        np.argsort(labels, kind="stable"),
        np.cumsum(np.bincount(labels, minlength=n))[:-1],
    )
