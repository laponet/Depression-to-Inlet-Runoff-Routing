"""Read a trusted, preprocessed study bundle without any hard-coded sites.
The raster CLI uses its own terrain preparation and the same surface equations.
"""

import json
from pathlib import Path

import numpy as np

from ._surface import antecedent_pavement_water, simulate_bounded_model
from .curve_number import separated_surface_runoff
from .weather import antecedent, direct_roof


def replay(folder, model, *, surface_dt_s=None):
    """Return node → one-minute volumes (m³), metadata and surface audit."""
    folder = Path(folder)
    branch = model
    model = {"D1": "C", "D2": "D"}.get(branch, branch)
    if model not in ("A", "B", "C", "D"):
        raise ValueError("Unknown model")
    v = json.loads((folder / "case.json").read_text(encoding="utf-8-sig"))
    g = json.loads(
        (folder.parent / "routing_data.json").read_text(encoding="utf-8-sig")
    )
    with np.load(folder.parent / "surface_arrays.npz", allow_pickle=False) as src:
        d = dict(src)
    with np.load(folder / "weather.npz", allow_pickle=False) as src:
        e = {**v, **dict(src)}
    config = v["models"][model]
    p = dict(config["params"])
    if branch in ("D1", "D2"):
        p["branch"] = branch
    dt = config["surface_dt"] if surface_dt_s is None else float(surface_dt_s)
    if not np.isfinite(dt) or not 0 < dt <= 60 or abs(60 / dt - round(60 / dt)) > 1e-9:
        raise ValueError("Time step must divide 60 seconds")
    rain = e["rain"]
    initial = antecedent(e) if model in ("C", "D") else {}
    matrix = {}

    def add(node, vs):
        matrix.setdefault(str(node), np.zeros(len(rain)))
        matrix[str(node)] += vs

    if model == "A":
        r = separated_surface_runoff(
            rain,
            d["a_imp"],
            d["a_perv"],
            impervious_cn=p["CN_imp"],
            pervious_cn=p["CN_perv"],
            initial_abstraction_ratio=0.2,
        )["total_runoff_m3"]
        for idx, choices in enumerate(g["a_receivers"]):
            if any(w < 0 for _, w in choices) or not np.isclose(
                sum(w for _, w in choices), 1, rtol=0, atol=1e-10
            ):
                raise ValueError("Invalid receiving shares")
            for node, w in choices:
                add(node, r[:, idx] * w)
        gross = float(rain.sum() / 1000 * (d["a_imp"].sum() + d["a_perv"].sum()))
        audit = {
            "rainfall_m3": gross,
            "CN_abstraction_m3": gross - float(r.sum()),
            "surface_mass_residual_m3": 0.0,
        }
    else:
        if model != "B":
            initial["pavement_water_mm"] = antecedent_pavement_water(
                e["prior_rain_mm"],
                e["prior_ET_mm"],
                capacity_mm=p["pavement_storage_mm"],
            )
        geom = tuple(d[model + str(i)] for i in range(28))
        terms = g["terminals"][model]
        volumes, _, audit = simulate_bounded_model(
            rain,
            geom,
            {"roofs": g["roofs"], "mapped_contact_fraction": d["contact"]},
            p,
            len(terms),
            model=model,
            dt=dt,
            initial=initial,
        )
        audit["external_m3"] = 0.0
        for j, t in enumerate(terms):
            if t["classification"] == "resolved":
                add(t["swmm_node_id"], volumes[:, j])
            elif t["classification"] == "external":
                audit["external_m3"] += float(volumes[:, j].sum())
            else:
                raise ValueError("Unresolved terminal")
    for roof in g["direct_roofs"]:
        q, budget = direct_roof(e, roof, model, p, dt, initial)
        add(roof["node"], q)
        for name, amount in budget.items():
            audit[name] = audit.get(name, 0.0) + amount
    audit["surface_dt_s"] = dt
    audit["model"] = branch
    gross = audit["rainfall_m3"] + audit.get("direct_roof_rainfall_m3", 0.0)
    audit["total_rainfall_m3"] = gross
    delivered = sum(x.sum() for x in matrix.values())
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
    stored = sum(
        audit.get(k, 0.0)
        for k in (
            "final_water_in_transit_m3",
            "final_surface_storage_m3",
            "direct_roof_final_transit_m3",
        )
    )
    residual = gross - losses - stored - audit.get("external_m3", 0.0) - delivered
    if not np.isfinite(residual) or abs(residual) > max(1e-7, gross * 1e-9):
        raise ArithmeticError("Archive ledger failed")
    audit.update(domain_residual_m3=float(residual), inlets_m3=float(delivered))
    return matrix, v, audit
