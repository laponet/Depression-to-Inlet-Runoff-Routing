"""Optional one-way coupling to a user-supplied, hydraulic-only SWMM network."""

from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def route(inp, volumes, sensor):
    """Apply one-minute inlet volumes as constant flows. Return end-of-minute depth in m.
    Use one PySWMM simulation at a time per process. Input network must use CMS.
    """
    from pyswmm import Nodes, Simulation

    path = Path(inp).resolve()
    section = ""
    options = {}
    disallow = {
        "SUBCATCHMENTS",
        "INFLOWS",
        "DWF",
        "RDII",
        "GROUNDWATER",
        "FILES",
        "LID_USAGE",
        "SNOWPACKS",
    }
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            section = line.strip("[]").upper()
            continue
        if section in disallow:
            raise ValueError(
                f"Use a self-contained hydraulic-only network, found [{section}]"
            )
        if section == "OPTIONS":
            k, v = line.split(maxsplit=1)
            options[k.upper()] = v.upper()
    if options.get("FLOW_UNITS") != "CMS":
        raise ValueError("Set SWMM FLOW_UNITS CMS")
    if not volumes:
        raise ValueError("No inlet forcing")
    data = np.asarray(list(volumes.values()), float).T
    if (
        data.ndim != 2
        or len(data) == 0
        or not np.isfinite(data).all()
        or (data < 0).any()
    ):
        raise ValueError("Bad forcing")

    def stamp(k):
        return datetime.strptime(
            options[k + "_DATE"] + " " + options.get(k + "_TIME", "00:00:00"),
            "%m/%d/%Y %H:%M:%S",
        )

    if (stamp("END") - stamp("START")).total_seconds() < 60 * (len(data) + 1):
        raise ValueError("Provide at least one additional minute beyond the forcing")
    depths = []
    with TemporaryDirectory(prefix="depression_to_inlet_") as folder:
        sim = Simulation(
            str(path), str(Path(folder) / "run.rpt"), str(Path(folder) / "run.out")
        )
        try:
            # Read after swmm_end and before swmm_close. A mid-run query can report zero.
            final = []
            sim.add_after_end(lambda: final.append(float(sim.flow_routing_error)))
            n = Nodes(sim)
            targets = [n[str(key)] for key in volumes]
            obs = n[str(sensor)]
            sim.step_advance(60)
            sim.start()
            for row in data:
                for node, amount in zip(targets, row):
                    node.generated_inflow(float(amount) / 60)
                next(sim)
                depths.append(obs.depth)
            for node in targets:
                node.generated_inflow(0.0)
            # Consume the final minute to close the mass balance.
            while True:
                try:
                    next(sim)
                except StopIteration:
                    break
        finally:
            sim.close()
        error = final[0]
    if not np.isfinite(depths).all() or not np.isfinite(error):
        raise ArithmeticError("Nonfinite SWMM output")
    return np.asarray(depths), error
