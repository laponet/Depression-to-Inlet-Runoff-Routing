"""Compile a new raster into the numerical model and compute event inflows."""

from dataclasses import dataclass

import numpy as np

from . import depressions, subcatchments
from ._surface import antecedent_pavement_water, simulate_bounded_model
from .curve_number import separated_surface_runoff
from .terrain import curve, groups, number
from .weather import antecedent, direct_roof


@dataclass
class Result:
    volumes: dict
    audit: dict
    edges: list
    storage: np.ndarray


def compiled(g, d, extra, model, options):
    idx = d.order
    area = g.dx**2
    node = d.units[idx]
    comp = d.initial[idx]
    nn = len(d.sinks)
    nc = len(d.contact)
    anchors = np.flatnonzero(g.mask.ravel() & (d.rec < 0))
    cn = d.units[anchors]
    z = g.z.ravel()[idx]
    cover = g.cover.ravel()[idx]
    soil = cover == 0
    ap = np.bincount(comp, weights=soil, minlength=nc) * area
    ai = np.bincount(comp, weights=~soil, minlength=nc) * area
    ks = np.zeros(nc)
    if g.k is not None:
        ks = (
            np.bincount(comp[soil], weights=g.k.ravel()[idx[soil]], minlength=nc)
            * area
            / np.maximum(ap, 1e-25)
            / 3.6e6
        )
    ground = np.bincount(node, minlength=nn) * area
    vol = []
    levels = []
    off = [0]
    for ids in groups(node, nn):
        h, v = curve(z[ids], area)
        levels.extend(h)
        vol.extend(v)
        off.append(len(vol))
    # Time to the unmerged sink under a reference speed. These are explicit
    # portable travel assumptions. Historical runs use supplied lag kernels.
    distance = np.zeros(g.z.size)
    w = g.shape[1]
    for i in idx:
        j = d.rec[i]
        if j >= 0:
            distance[i] = distance[j] + g.dx * np.hypot(i // w - j // w, i % w - j % w)
    cells = groups(comp, nc)

    def lags(mask, speed):
        out = np.zeros((3, nc))
        weights = np.zeros_like(out)
        for i, ids in enumerate(cells):
            a = ids[mask[ids]]
            if not len(a):
                continue
            travel = np.sort(distance[idx[a]]) / speed
            for k, part in enumerate(np.array_split(travel, 3)):
                if part.size:
                    out[k, i] = part.mean()
                    weights[k, i] = len(part) / len(a)
        return out, weights

    vi = number(options.get("pavement_m_s", 0.3), "pavement speed", 1e-6)
    vp = number(options.get("soil_m_s", 0.1), "soil speed", 1e-6)
    ilag, iw = lags(~soil, vi)
    plag, pw = lags(soil, vp)
    sz = []
    ratio = []
    soff = [0]
    for ids in cells:
        soil_z = z[ids[soil[ids]]]
        if len(soil_z):
            h, n = np.unique(soil_z, return_counts=True)
            sz.extend(h)
            ratio.extend(np.cumsum(n) / len(soil_z))
        else:
            sz.append(z[ids].min())
            ratio.append(0.0)
        soff.append(len(sz))
    roofs = []
    direct = []
    ar = np.zeros(nc)
    for r in g.roofs:
        descent = number(r.get("descent_s", 15.0), "descent")
        t = r.get("roof_times_s", [descent] * 5)
        if len(t) != 5:
            raise ValueError("Require five equal-weight roof times in seconds")
        times = [number(a, "roof time", descent) for a in t]
        if "direct" in r:
            direct.append(
                dict(
                    node=r["direct"],
                    area_m2=r["area_m2"],
                    roof_time=times,
                    descent_time=descent,
                )
            )
            continue
        i = r["row"] * w + r["col"]
        c = d.initial[i]
        perv = bool(g.cover.ravel()[i] == 0)
        if perv and ap[c] <= 0:
            raise ValueError("No soil at pervious downspout")
        ar[c] += r["area_m2"]
        roofs.append(
            dict(
                component=int(c),
                area=r["area_m2"],
                pervious=perv,
                roof_time=times,
                descent_time=descent,
                ground_time=distance[i] / (vp if perv else vi),
            )
        )
    es = [e for e in d.primary if e is not None]
    if model in ("D", "D2"):
        es.extend(extra)
    es.sort(key=lambda e: e["src"])
    ns = np.bincount([e["src"] for e in es], minlength=nn)
    co = np.bincount(cn, minlength=nn)
    a = np.asarray
    geom = (
        cn,
        ai + ar,
        ap,
        ar,
        ks,
        ilag,
        iw,
        plag,
        pw,
        ground,
        a(off),
        a(vol),
        a(levels),
        a(soff),
        a(sz),
        a(ratio),
        np.r_[0, np.cumsum(co)],
        np.argsort(cn),
        np.r_[0, np.cumsum(ns)],
        a([e["dst"] for e in es], int),
        a([e["term"] for e in es], int),
        a([e["crest_m"] for e in es], float),
        a([e["width_m"] for e in es], float),
        a(
            [e["term"] >= 0 and g.outlets[e["term"]]["kind"] == "inlet" for e in es],
            bool,
        ),
        np.zeros(len(es) + 1, int),
        np.array([], float),
        np.array([], float),
        np.argsort(-d.ranks),
    )
    default_opening = float(options.get("inlet_area_m2", 0.08))
    openings = np.asarray(
        [
            (
                g.outlets[e["term"]].get("opening_m2", default_opening)
                if e["term"] >= 0
                else default_opening
            )
            for e in es
        ],
        float,
    )
    return (
        geom,
        dict(roofs=roofs, mapped_contact_fraction=d.contact, edge_opening_m2=openings),
        direct,
        es,
    )


def weather(rain, prior):
    rain = np.asarray(rain, float)
    if (
        rain.ndim != 1
        or not rain.size
        or not np.isfinite(rain).all()
        or (rain < 0).any()
    ):
        raise ValueError("Rain must be one nonnegative finite mm depth per minute")
    a = np.zeros((0, 2)) if prior is None else np.asarray(prior, float)
    if a.ndim != 2 or a.shape[1] != 2 or not np.isfinite(a).all() or (a < 0).any():
        raise ValueError(
            "Prior weather must be two columns of nonnegative five-minute depths"
        )
    return dict(rain=rain, prior_rain_mm=a[:, 0], prior_ET_mm=a[:, 1])


def simulate(g, rain, model, options=None, prior=None):
    """Return all terminal volumes in m³ per minute including external exits.
    Options are SI unless units are explicit. No automatic rain tail or padding.
    """
    if model not in ("A", "B", "C", "D", "D1", "D2"):
        raise ValueError("Unknown model")
    if g.cover is None:
        raise ValueError("Supply a land cover grid for simulation")
    if not g.outlets:
        raise ValueError("At least one outlet required")
    if model not in ("A", "B") and g.k is None and np.any(g.mask & (g.cover == 0)):
        raise ValueError("Provide field or scenario kfs_mm_h")
    opt = dict(options or {})
    allowed = {
        "infer_secondary",
        "additional_routes",
        "pavement_m_s",
        "soil_m_s",
        "CN_imp",
        "CN_perv",
        "surface_dt_s",
        "inlet_area_m2",
        "pavement_storage_mm",
        "dispersion_fraction",
        "travel_scale",
        "storage_scale",
    }
    if set(opt) - allowed:
        raise ValueError("Unknown model settings: " + str(sorted(set(opt) - allowed)))
    if "infer_secondary" in opt and type(opt["infer_secondary"]) is not bool:
        raise ValueError("infer_secondary must be true or false")
    e = weather(rain, prior)
    rain = e["rain"]
    nt = len(rain)
    dt = number(opt.get("surface_dt_s", 3.75), "surface time step", 0.01)
    if abs(60 / dt - round(60 / dt)) > 1e-9:
        raise ValueError("Substep must divide 60 seconds")
    p = dict(
        branch="D3" if model == "D" else model,
        window=[0, nt],
        CN_imp=float(opt.get("CN_imp", 98)),
        CN_perv=float(opt.get("CN_perv", 79)),
        travel_scale=float(opt.get("travel_scale", 1)),
        storage_scale=float(opt.get("storage_scale", 1)),
        dispersion_fraction=float(opt.get("dispersion_fraction", 0.35)),
        inlet_scale=float(opt.get("inlet_area_m2", 0.08)) / 0.08,
        pavement_storage_mm=float(opt.get("pavement_storage_mm", 2.5)),
    )
    gross = float(g.total_area * rain.sum() / 1000)
    records = []
    if model == "A":
        labels, _, _ = subcatchments.delineate(g)
        _, rows, _ = subcatchments.areas(g, labels)
        if any(not r["code"] for r in rows):
            raise ValueError("Unresolved drainage area. Check outlets and mask.")
        out = separated_surface_runoff(
            rain,
            np.array([r["impervious_m2"] for r in rows]),
            np.array([r["pervious_m2"] for r in rows]),
            impervious_cn=p["CN_imp"],
            pervious_cn=p["CN_perv"],
            initial_abstraction_ratio=0.2,
        )["total_runoff_m3"]
        audit = dict(
            CN_abstraction_m3=gross - float(out.sum()),
            final_water_in_transit_m3=0.0,
            final_surface_storage_m3=0.0,
        )
        states = np.zeros((nt, 3))
    else:
        d = depressions.delineate(g)
        if np.any(d.terminal == 0):
            raise ValueError(
                "Closed units found. Review units.csv and specify outlets or adjust mask."
            )
        extra = depressions.selected_edges(g, d, opt)
        geom, support, direct, edges = compiled(g, d, extra, model, opt)
        initial = antecedent(e) if model != "B" else {}
        if model != "B":
            initial["pavement_water_mm"] = antecedent_pavement_water(
                e["prior_rain_mm"],
                e["prior_ET_mm"],
                capacity_mm=p["pavement_storage_mm"],
            )
        base = {"D1": "C", "D2": "D"}.get(model, model)
        out, states, audit = simulate_bounded_model(
            rain, geom, support, p, len(g.outlets), model=base, dt=dt, initial=initial
        )
        ix = {r["id"]: j for j, r in enumerate(g.outlets)}
        for rec in direct:
            q, bal = direct_roof(e, rec, base, p, dt, initial)
            out[:, ix[rec["node"]]] += q
            for key, vol in bal.items():
                audit[key] = audit.get(key, 0.0) + vol
        records = depressions.describe_edges(g, edges)
        for i, (r, edge) in enumerate(zip(records, edges)):
            r["route"] = "secondary" if edge in extra else "primary"
            if edge["term"] >= 0 and g.outlets[edge["term"]]["kind"] == "inlet":
                r["opening_m2"] = support["edge_opening_m2"][i] if model == "D" else ""
        for key in [
            "edge_release_m3",
            "active_duration_s",
            "edge_peak_m3s",
            "cap_duration_s",
            "restricted_demand_integral_m3",
        ]:
            for row, val in zip(records, audit.pop(key)):
                row[key] = val
        audit["pool_count"] = len(d.sinks)
        audit["surface_dt_s"] = dt
        audit["surface_rain_m3_excluding_direct_roofs"] = audit.pop("rainfall_m3")
        audit["antecedent_hours"] = len(e["prior_rain_mm"]) / 12
        audit["additional_routes"] = len(extra) if model in ("D", "D2") else 0
    losses = sum(
        audit.get(k, 0.0)
        for k in (
            "texture_storage_m3",
            "roof_texture_storage_m3",
            "interception_storage_m3",
            "CN_abstraction_m3",
            "direct_and_contact_infiltration_m3",
            "ponded_infiltration_m3",
            "direct_roof_loss_m3",
        )
    )
    transit = (
        audit.get("direct_roof_final_transit_m3", 0.0)
        + audit["final_water_in_transit_m3"]
    )
    sewers = sum(
        float(out[:, j].sum()) for j, o in enumerate(g.outlets) if o["kind"] == "inlet"
    )
    ext = sum(
        float(out[:, j].sum())
        for j, o in enumerate(g.outlets)
        if o["kind"] == "boundary"
    )
    residual = (
        gross - losses - transit - audit["final_surface_storage_m3"] - sewers - ext
    )
    if (
        not np.isfinite(residual)
        or np.min(out) < -1e-10
        or abs(residual) > max(1e-7, gross * 1e-9)
    ):
        raise ArithmeticError("Domain water balance failed")
    audit.update(
        model=model,
        rainfall_m3=gross,
        total_losses_and_surface_wetting_m3=losses,
        total_transit_m3=transit,
        inlets_m3=sewers,
        boundary_m3=ext,
        domain_residual_m3=float(residual),
    )
    return Result(
        {o["id"]: out[:, i] for i, o in enumerate(g.outlets)}, audit, records, states
    )
