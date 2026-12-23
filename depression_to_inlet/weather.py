"""Prior five-minute wetting and roof bypass to pipes."""

import numpy as np

from .curve_number import separated_surface_runoff


def direct_roof(event, record, model, p, dt, initial):
    """Confirmed pipe connection bypasses surface storage; retain roof losses/timing."""
    rain = np.asarray(event["rain"])
    area = record["area_m2"]
    n = len(rain)
    sub = int(round(60 / dt))
    output = np.zeros(n)
    if model in "AB":
        minute = separated_surface_runoff(
            rain,
            np.array([area]),
            np.array([0.0]),
            impervious_cn=p["CN_imp"],
            pervious_cn=p["CN_perv"],
            initial_abstraction_ratio=0.2,
        )["total_runoff_m3"][:, 0]
        excess = np.repeat(minute / sub, sub)
    else:
        rr = np.repeat(rain / sub, sub)
        cum = np.cumsum(rr)
        allowed = float(initial.get("roof_texture_available_mm", 0.3))
        excess = np.diff(np.r_[0, np.maximum(cum - allowed, 0.0)]) * area / 1000.0
    if model == "A":
        output = np.asarray(minute)
    else:
        # Same fixed roof sheet/gutter/descent hypotheses as surface roof zones.
        times = np.asarray(record["roof_time"])
        k = np.flatnonzero(excess > 0)
        v = excess[k]
        intensity = (
            np.repeat(rain, sub)[k] * 60 if model == "B" else v / area / dt * 3600000.0
        )
        factor = np.clip((np.maximum(intensity, 0.1) / 20.0) ** (-0.4), 0.15, 8.33)
        spread = float(p.get("dispersion_fraction", 0.35))
        travel = float(p.get("travel_scale", 1.0))
        for lag in times:
            descent = float(record.get("descent_time", 15.0))
            delay = (max(lag - descent, 0) * travel * factor + descent) / dt
            for multiplier, weight in [
                (1 - spread, 1 / 6),
                (1.0, 2 / 3),
                (1 + spread, 1 / 6),
            ]:
                arrival = k + 1 + delay * multiplier
                lower = np.floor(arrival).astype(int)
                frac = arrival - lower
                for slots, weights in [(lower, 1 - frac), (lower + 1, frac)]:
                    minute_index = slots // sub
                    valid = minute_index < n
                    np.add.at(
                        output,
                        minute_index[valid],
                        v[valid] * weights[valid] * weight / len(times),
                    )
    generated = float(excess.sum())
    rainvol = float(rain.sum() * area / 1000.0)
    return output, dict(
        direct_roof_rainfall_m3=rainvol,
        direct_roof_loss_m3=rainvol - generated,
        direct_roof_to_pipe_m3=float(output.sum()),
        direct_roof_final_transit_m3=generated - float(output.sum()),
    )


def antecedent(event):
    ground = roof = canopy = api = 0.0
    for r, et in zip(event["prior_rain_mm"], event["prior_ET_mm"]):
        ground = min(3.0, max(0.0, ground - et) + r)
        roof = min(0.3, max(0.0, roof - et) + r)
        canopy = min(2.0, max(0.0, canopy - et) + r)
        api = api * np.exp(-5 / 60 / 48) + r
    return dict(
        ground_texture_available_mm=3.0 - ground,
        roof_texture_available_mm=0.3 - roof,
        interception_available_mm=2.0 - canopy,
        capillary_mm=20.0 * np.exp(-api / 30),
        antecedent_index_mm=api,
        continuous_warmup_hours=len(event["prior_rain_mm"]) / 12,
    )
