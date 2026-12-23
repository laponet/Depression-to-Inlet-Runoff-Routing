"""C/D with a bounded, uniform pavement allowance and runoff-driven travel.

No stochastic pavement-capacity distribution. The allowance is an explicit
unmeasured subgrid prior, separate from the unchanged DEM storage geometry.
Zero allowance supports a DEM-only scenario. Rain and roof run-on share one
receiving pavement budget. All runoff still traverses the mapped network.
Ground/roof collection celerity uses generated runoff, not gross rainfall;
the existing Manning exponent, reference travel times and bounds are retained.
"""

from __future__ import annotations

import numpy as np

from .curve_number import separated_surface_runoff


def pavement_capacity(value=2.5):
    value = float(value)
    if not np.isfinite(value) or not 0 <= value <= 3.0:
        raise ValueError("Pavement allowance must be between 0 and 3 mm")
    return value


def antecedent_pavement_water(rain_mm, et_mm, *, capacity_mm=2.5):
    rain = np.asarray(rain_mm, float)
    et = np.asarray(et_mm, float)
    if (
        rain.shape != et.shape
        or not np.isfinite(rain).all()
        or not np.isfinite(et).all()
        or np.any(rain < 0)
        or np.any(et < 0)
    ):
        raise ValueError("Antecedent weather must be paired, finite and nonnegative")
    cap = pavement_capacity(capacity_mm)
    water = 0.0
    for r, e in zip(rain, et):
        water = min(cap, max(water - e, 0.0) + r)
    return water


def runoff_travel_factor(volume_m3, area_m2, dt):
    """Manning travel scaling at equivalent excess intensity, relative to 20 mm/h.

    q ~ h^(5/3), c ~ h^(2/3), hence travel time ~ q^(-2/5).
    This is the existing equivalent-plane approximation, not a 2D flow solver.
    """
    intensity = (
        np.divide(
            volume_m3,
            np.asarray(area_m2) * dt,
            out=np.zeros_like(np.asarray(volume_m3, dtype=float)),
            where=np.asarray(area_m2) > 0,
        )
        * 3600000.0
    )
    return np.clip((np.maximum(intensity, 0.1) / 20.0) ** (-0.4), 0.15, 8.33)


def simulate_bounded_model(
    rain_mm, geom, support, p, nterminal, *, model="C", dt=7.5, initial=None
):
    """Route one-minute rainfall on a compiled graph, in SI units.

    Transfers between pools arrive at the next substep. B/C release storage
    excess. D1, D2 and D3 (D) solve stage implicitly before allocating flow.
    The archive adapter and raster builder share this numerical routine.
    """
    if model not in ["B", "C", "D"]:
        raise ValueError(model)
    if dt <= 0 or abs(60 / dt - round(60 / dt)) > 1e-9:
        raise ValueError("dt must divide one minute")
    rain = np.asarray(rain_mm, float)
    if (
        rain.ndim != 1
        or not rain.size
        or np.any(~np.isfinite(rain))
        or np.any(rain < 0)
    ):
        raise ValueError("Invalid rainfall")
    (
        cn,
        ai,
        ap,
        ar,
        ks,
        ilag,
        iw,
        plag,
        pw,
        area,
        off,
        vol,
        z,
        soff,
        sz,
        sratio,
        coff,
        ci,
        eoff,
        dest,
        term,
        crest,
        width,
        inlet,
        foff,
        fz,
        fw,
        order,
    ) = geom
    initial = initial or {}
    nc = len(cn)
    nn = len(area)
    ne = len(dest)
    nt = len(rain)
    sub = int(round(60 / dt))
    nstep = nt * sub
    capacity_mm = pavement_capacity(p.get("pavement_storage_mm", 2.5))
    runoff_velocity = model != "B" and bool(p.get("runoff_driven_velocity", True))
    travel = float(p["travel_scale"])
    spread = float(p["dispersion_fraction"])
    contact = float(p.get("contact_fraction", 0.0))
    storage = float(p.get("storage_scale", 1.0))
    opening = 0.08 * float(p.get("inlet_scale", 1.0))
    if not (
        np.isfinite(dt)
        and 0.25 <= travel <= 4
        and 0 <= spread < 1
        and 0 <= contact <= 1
        and 0.3 <= storage <= 1.5
        and 0.005 <= opening <= 0.3
    ):
        raise ValueError("Architecture parameter outside bounds")
    if "edge_opening_m2" in support:
        opening = np.asarray(support["edge_opening_m2"], float)
        if (
            opening.shape != (ne,)
            or not np.isfinite(opening).all()
            or (opening <= 0).any()
        ):
            raise ValueError(
                "Each edge requires a positive opening placeholder or inlet area"
            )
    roofs = support["roofs"]
    nr = len(roofs)
    rc = np.array([r["component"] for r in roofs], int)
    ra = np.array([r["area"] for r in roofs], float)
    rp = np.array([r["pervious"] for r in roofs], bool)
    rl = np.array([r["roof_time"] for r in roofs]).T if nr else np.zeros((5, 0))
    rg = np.array([r["ground_time"] for r in roofs])
    rw = np.ones_like(rl) / 5
    descent = np.array([r.get("descent_time", 0.0) for r in roofs])
    expected = np.bincount(rc, weights=ra, minlength=nc)
    if np.any((ra <= 0) | ~np.isfinite(ra)) or not np.allclose(
        expected, ar, atol=0.001, rtol=1e-7
    ):
        raise ValueError("Roof-area partition changed")
    gi = np.maximum(ai - ar, 0.0)
    edge_time = np.zeros_like(dest, dtype=float)
    maximum = max(
        float(ilag.max()),
        float(plag.max()),
        float(edge_time.max(initial=0)),
        float(rl.max(initial=0)),
        float(rg.max(initial=0)),
    )
    maxlag = (maximum * travel * 8.33 + float(descent.max(initial=0))) * (1 + spread)
    qsize = min(int(np.ceil(maxlag / dt)) + 4, nstep + 3)
    queue = np.zeros((qsize, nn + nterminal))
    roofqueue = np.zeros((qsize, nr))
    transit = np.zeros(2)
    water = np.zeros(nn)
    front = np.zeros(nc)
    ground_texture = np.zeros(nc)
    interception = np.zeros(nc)
    roof_texture = np.zeros(nr)
    beyond = 0.0
    out = np.zeros((nt, nterminal))
    states = np.zeros((nt, 3))
    audit = dict(
        rainfall_m3=float(rain.sum() / 1000 * (ai.sum() + ap.sum())),
        texture_storage_m3=0.0,
        roof_texture_storage_m3=0.0,
        interception_storage_m3=0.0,
        CN_abstraction_m3=0.0,
        direct_and_contact_infiltration_m3=0.0,
        ponded_infiltration_m3=0.0,
        maximum_node_root_residual_m3=0.0,
        roof_runon_infiltration_m3=0.0,
        ground_contact_infiltration_m3=0.0,
        roof_runon_texture_storage_m3=0.0,
        direct_rain_texture_storage_m3=0.0,
    )
    source = np.repeat(np.arange(nn), np.diff(eoff))
    inside = dest >= 0
    outside = (dest < 0) & (term >= 0)
    if not np.all(inside | outside):
        raise ValueError("Unclassified drainage edge")
    target = np.where(inside, dest, nn + np.maximum(term, 0))
    reference_area = np.maximum(
        np.bincount(cn, weights=gi + ap + ar, minlength=nn)[source], 1.0
    )
    fedge = np.repeat(np.arange(ne), np.diff(foff))
    attached = np.diff(foff) > 0
    nodek = np.repeat(np.arange(nn), np.diff(off))
    stride = max(float(vol.max()) + 1, 1.0)
    ev = vol + nodek * stride
    shift = np.arange(nn) * stride
    vmin = vol[off[:-1]]
    vmax = vol[off[1:] - 1]
    # Restrict the search to each component's elevation support. Clipping
    # stages above the last sample prevents overflow into the next component.
    compk = np.repeat(np.arange(nc), np.diff(soff))
    zstride = max(float(sz.max() - sz.min()) + 1, 1.0)
    ez = sz + compk * zstride
    cshift = np.arange(nc) * zstride

    def stage(v):
        b = v / storage
        return np.interp(np.clip(b, vmin, vmax) + shift, ev, z) + np.maximum(
            b - vmax, 0
        ) / np.maximum(area, 1e-6)

    # The two intermediate controls separate rate limitation and outlet count.
    variant = p["branch"]
    if (model, variant) not in [
        ("B", "B"),
        ("C", "C"),
        ("C", "D1"),
        ("D", "D2"),
        ("D", "D3"),
    ]:
        raise ValueError("Unknown stage-release configuration")
    limited = variant == "D3"
    window = np.array(p["window"], int)
    delivered = np.zeros(ne)
    cap_s = np.zeros(ne)
    wet_s = np.zeros(ne)
    delta = np.zeros(ne)
    peak_q = np.zeros(ne)

    def rates(h, record=False):
        height = np.maximum(h[source] - crest, 0.0)
        q = 1.45 * width * np.maximum(h[source] - crest, 0.0) ** 1.5
        if len(fedge):
            q = np.where(
                attached,
                np.bincount(
                    fedge,
                    weights=1.45 * fw * np.maximum(h[source[fedge]] - fz, 0.0) ** 1.5,
                    minlength=ne,
                ),
                q,
            )
        if not limited:
            return q
        crit = 0.65 * opening * np.sqrt(19.62 * height)
        if record:
            excess = np.where(inlet, np.maximum(0.0, q - crit), 0.0)
            cap_s[:] += dt * (excess > 1.0e-10)
            delta[:] += dt * excess
        return np.where(inlet, np.minimum(q, crit), q)

    def enqueue(q, v, times, columns, k):
        nonlocal beyond
        keep = v > 0
        if not keep.any():
            return
        v = v[keep]
        columns = columns[keep]
        times = np.asarray(times)[keep]
        for factor, weight in [(1 - spread, 1 / 6), (1.0, 2 / 3), (1 + spread, 1 / 6)]:
            x = times * factor / dt
            i = np.floor(x).astype(np.int64)
            frac = x - i
            for lag, w in [(i, 1 - frac), (i + 1, frac)]:
                take = v * weight * w
                arrival = k + lag
                valid = arrival < nstep
                np.add.at(q, (arrival[valid] % qsize, columns[valid]), take[valid])
                beyond += float(take[~valid].sum())
                transit[1 if q is roofqueue else 0] += float(take[valid].sum())

    def source_packets(q, v, lags, weights, columns, k):
        for lag, w in zip(lags, weights):
            enqueue(q, v * w, lag, columns, k)

    floors = np.zeros(ne)
    if variant in ("B", "C"):
        if np.any(np.diff(eoff) > 1):
            raise ValueError("Primary model has multiple outlets")
        for e, n in enumerate(source):
            a, b = off[n : n + 2]
            floors[e] = storage * (
                np.interp(crest[e], z[a:b], vol[a:b])
                + max(crest[e] - z[b - 1], 0.0) * area[n]
            )
    if model == "B":
        runoff = separated_surface_runoff(
            rain,
            gi,
            ap,
            impervious_cn=p["CN_imp"],
            pervious_cn=p["CN_perv"],
            initial_abstraction_ratio=0.2,
        )
        roofrun = separated_surface_runoff(
            rain,
            ra,
            np.zeros(nr),
            impervious_cn=p["CN_imp"],
            pervious_cn=p["CN_perv"],
            initial_abstraction_ratio=0.2,
        )["impervious_runoff_m3"]
        ground_imp = runoff["impervious_runoff_m3"]
        ground_perv = runoff["pervious_runoff_m3"]
        audit["CN_abstraction_m3"] = audit["rainfall_m3"] - float(
            ground_imp.sum() + ground_perv.sum() + roofrun.sum()
        )
    initial_water = float(initial.get("pavement_water_mm", 0.0))
    if not np.isfinite(initial_water) or not 0 <= initial_water <= capacity_mm:
        raise ValueError("Invalid initial pavement water")
    texture_cap = capacity_mm / 1000
    texture_water = np.full(nc, initial_water / 1000.0)
    roof_cap = float(initial.get("roof_texture_available_mm", 0.3)) / 1000 * ra
    canopy_cap = float(initial.get("interception_available_mm", 2.0)) / 1000 * ap
    capillary = float(initial.get("capillary_mm", 20.0)) / 1000
    safe_ap = np.maximum(ap, 1e-12)
    contact_weight = np.asarray(support["mapped_contact_fraction"], dtype=float)
    if (
        contact_weight.shape != ap.shape
        or np.any(~np.isfinite(contact_weight))
        or np.any((contact_weight < 0) | (contact_weight > 1))
    ):
        raise ValueError("Invalid mapped contact fractions")
    for k in range(nstep):
        t = k // sub
        r = rain[t] / 1000 / sub
        factor = min(8.33, max(0.15, (max(rain[t] * 60, 0.1) / 20.0) ** (-0.4)))
        arrivals = queue[k % qsize].copy()
        queue[k % qsize] = 0.0
        water += arrivals[:nn]
        out[t] += arrivals[nn:]
        transit[0] -= arrivals.sum()
        roof_arrivals = roofqueue[k % qsize].copy()
        roofqueue[k % qsize] = 0.0
        transit[1] -= roof_arrivals.sum()
        if model == "B":
            fast = ground_imp[t] / sub
            slow = ground_perv[t] / sub
            roof_input = roofrun[t] / sub
            roof_remaining = roof_arrivals
            remaining = np.zeros(nc)
        else:
            imp = r * gi
            through = r * ap
            roof_input = r * ra
            # Rain and roof water arriving on pavement compete for the SAME
            # remaining microstorage; ground-level run-on does not refill canopy.
            paved_roof = np.bincount(rc, weights=roof_arrivals * (~rp), minlength=nc)
            wetting = imp + paved_roof
            wetting_depth = np.divide(wetting, gi, out=np.zeros(nc), where=gi > 0)
            retained = np.minimum(
                wetting_depth, np.maximum(texture_cap - texture_water, 0.0)
            )
            texture_water += retained
            take = retained * gi
            texture_fraction = take / np.maximum(wetting, 1e-30)
            rain_retained = imp * texture_fraction
            roof_retained = paved_roof * texture_fraction
            imp -= rain_retained
            roof_arrivals = roof_arrivals * (1 - (~rp) * texture_fraction[rc])
            ground_texture += take
            audit["texture_storage_m3"] += float(take.sum())
            audit["direct_rain_texture_storage_m3"] += float(rain_retained.sum())
            audit["roof_runon_texture_storage_m3"] += float(roof_retained.sum())
            take = np.minimum(through, np.maximum(canopy_cap - interception, 0.0))
            interception += take
            through -= take
            audit["interception_storage_m3"] += float(take.sum())
            take = np.minimum(roof_input, np.maximum(roof_cap - roof_texture, 0.0))
            roof_texture += take
            roof_input -= take
            audit["roof_texture_storage_m3"] += float(take.sum())
            redirected = imp * contact_weight
            fast = imp - redirected
            roof_wet = np.bincount(rc, weights=roof_arrivals * rp, minlength=nc)
            available = through + redirected + roof_wet
            kd = ks * dt
            cap = (
                np.maximum(
                    0.0,
                    0.5
                    * (kd - front + np.sqrt((front + kd) ** 2 + 4 * kd * capillary)),
                )
                * ap
            )
            inf = np.minimum(available, cap)
            fraction = inf / np.maximum(available, 1e-30)
            front += inf / safe_ap
            remaining = np.maximum(cap - inf, 0.0)
            slow = (through + redirected) * (1 - fraction)
            roof_remaining = roof_arrivals * (1 - rp * fraction[rc])
            audit["direct_and_contact_infiltration_m3"] += float(inf.sum())
            audit["roof_runon_infiltration_m3"] += float(
                (roof_arrivals * rp * fraction[rc]).sum()
            )
            audit["ground_contact_infiltration_m3"] += float(
                (redirected * fraction).sum()
            )
        # Roof collection/descent precedes contact with the receiving ground.
        roof_factor = (
            runoff_travel_factor(roof_input, ra, dt) if runoff_velocity else factor
        )
        imp_factor = runoff_travel_factor(fast, gi, dt) if runoff_velocity else factor
        perv_factor = runoff_travel_factor(slow, ap, dt) if runoff_velocity else factor
        source_packets(
            roofqueue,
            roof_input,
            np.maximum(rl - descent, 0) * travel * roof_factor + descent,
            rw,
            np.arange(nr),
            k + 1,
        )
        source_packets(queue, fast, ilag * travel * imp_factor, iw, cn, k + 1)
        source_packets(queue, slow, plag * travel * perv_factor, pw, cn, k + 1)
        # A roof arriving after rainfall still travels using its own discharge
        # intensity, rather than acquiring the dry-weather maximum slowdown.
        roof_intensity = roof_remaining / dt / np.maximum(ra, 1e-12) * 3600000
        roof_factor = np.clip(
            (np.maximum(roof_intensity, 0.1) / 20.0) ** (-0.4), 0.15, 8.33
        )
        enqueue(queue, roof_remaining, rg * travel * roof_factor, cn[rc], k + 1)
        if model != "B" and np.any(water):
            h = stage(water)
            he = np.clip(h[cn], sz.min() - 0.5, sz.max() + 0.5)
            ix = np.searchsorted(ez, he + cshift, side="right") - 1
            valid = (ix >= soff[:-1]) & (ix < soff[1:])
            wet = np.zeros(nc)
            wet[valid] = sratio[ix[valid]]
            possible = remaining * np.clip(wet, 0, 1)
            sink = np.bincount(cn, weights=possible, minlength=nn)
            accepted = np.minimum(sink, water)
            spent = possible * (accepted / np.maximum(sink, 1e-30))[cn]
            front += spent / safe_ap
            remaining -= spent
            water -= accepted
            audit["ponded_infiltration_m3"] += float(accepted.sum())
        if np.any(water) and ne:
            if variant in ("B", "C"):
                flows = np.maximum(water[source] - floors, 0.0)
                water -= np.bincount(source, weights=flows, minlength=nn)
            else:
                q = rates(stage(water))
                active = np.bincount(source, weights=q, minlength=nn) > 1e-20
                if active.any():
                    lo = np.where(active, 0.0, water)
                    hi = water.copy()
                    for _ in range(26):
                        mid = (lo + hi) * 0.5
                        q = rates(stage(mid))
                        f = (
                            mid
                            + dt * np.bincount(source, weights=q, minlength=nn)
                            - water
                        )
                        upper = f > 0
                        hi = np.where(active & upper, mid, hi)
                        lo = np.where(active & ~upper, mid, lo)
                    stored = (lo + hi) * 0.5
                    q = rates(stage(stored), window[0] <= t < window[1])
                    summed = dt * np.bincount(source, weights=q, minlength=nn)
                    audit["maximum_node_root_residual_m3"] = max(
                        audit["maximum_node_root_residual_m3"],
                        float(np.max(np.abs(stored + summed - water))),
                    )
                    flows = (
                        q * dt * ((water - stored) / np.maximum(summed, 1e-30))[source]
                    )
                    water -= np.bincount(source, weights=flows, minlength=nn)
                else:
                    flows = np.zeros(ne)
            if window[0] <= t < window[1]:
                delivered += flows
                wet_s += dt * (flows / dt > 1.0e-10)
                peak_q = np.maximum(peak_q, flows / dt)
            # Upstream runoff controls the speed of an actual routed packet.
            effective_intensity = flows / dt / reference_area * 3600000
            efactor = np.clip(
                (np.maximum(effective_intensity, 0.1) / 20.0) ** (-0.4), 0.15, 8.33
            )
            enqueue(queue, flows, edge_time * travel * efactor, target, k + 1)
        if k % sub == sub - 1:
            states[t] = (
                water.sum(),
                max(float(transit.sum()), 0.0) + beyond,
                np.sum(front * ap),
            )
    final_transit = float(queue.sum() + roofqueue.sum() + beyond)
    if not np.isclose(transit.sum() + beyond, final_transit, atol=1e-7, rtol=1e-9):
        raise ArithmeticError("Transit ledger failed")
    audit.update(
        final_surface_storage_m3=float(water.sum()),
        final_water_in_transit_m3=final_transit,
        source_to_terminal_m3=float(out.sum()),
        roof_collection_storage_at_window_end_m3=float(roofqueue.sum()),
        beyond_window_transit_m3=beyond,
        measured_Kfs_multiplier=1.0,
        pavement_storage_mm=capacity_mm,
        distributed_pavement_storage=False,
        mean_ground_texture_capacity_mm=capacity_mm,
        initial_mean_ground_texture_water_mm=initial_water,
        runoff_driven_velocity=runoff_velocity,
        interface_consistent_transfer=True,
        roof_pavement_texture_budget_shared=True,
    )
    audit["surface_mass_residual_m3"] = (
        audit["rainfall_m3"]
        - sum(
            audit[k]
            for k in [
                "texture_storage_m3",
                "roof_texture_storage_m3",
                "interception_storage_m3",
                "CN_abstraction_m3",
                "direct_and_contact_infiltration_m3",
                "ponded_infiltration_m3",
            ]
        )
        - float(out.sum())
        - float(water.sum())
        - final_transit
    )
    if (
        abs(audit["surface_mass_residual_m3"]) > max(1e-7, audit["rainfall_m3"] * 1e-9)
        or water.min(initial=0) < -1e-9
        or not np.isfinite(out).all()
    ):
        raise ArithmeticError("Path-model water balance failed")
    audit.update(
        edge_release_m3=delivered.tolist(),
        cap_duration_s=cap_s.tolist(),
        active_duration_s=wet_s.tolist(),
        restricted_demand_integral_m3=delta.tolist(),
        edge_peak_m3s=peak_q.tolist(),
    )
    return out, states, audit
