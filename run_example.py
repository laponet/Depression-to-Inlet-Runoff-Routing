"""Run both GIS tasks, then validate all synthetic models. Optional --sewer adds SWMM."""

from pathlib import Path
import argparse
import csv
import json
import subprocess
import sys

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path("example_results"), help="New output directory"
    )
    parser.add_argument(
        "--sewer", action="store_true", help="Run the synthetic pipe network too"
    )
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    ex = here / "examples"
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=False)

    def run(cmd, *extra):
        target = dest / cmd
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "depression_to_inlet",
                cmd,
                str(ex / "site.json"),
                "--out",
                str(target),
                *map(str, extra),
            ],
            check=True,
            cwd=here,
        )
        return json.loads((target / "run.json").read_text(encoding="utf8"))

    a = run("subcatchments")
    b = run("depressions")
    if (
        a["area_m2"] != 2016
        or a["unresolved_ground_cells"]
        or b["depressions"] != 7
        or b["closed_units"]
    ):
        raise ArithmeticError("Unexpected terrain results")
    extra = (
        ["--network", ex / "network.inp", "--sensor", "monitor"] if args.sewer else []
    )
    run(
        "simulate",
        "--rain",
        ex / "rain.csv",
        "--prior",
        ex / "prior.csv",
        "--models",
        "A",
        "B",
        "C",
        "D",
        "D1",
        "D2",
        *extra,
    )
    folder = dest / "simulate"
    with (ex / "expected.csv").open(encoding="utf8") as src:
        records = list(csv.DictReader(src))
    summary = []
    for record in records:
        m = record["model"]
        budget = json.loads((folder / f"{m}_budget.json").read_text(encoding="utf8"))
        data = np.loadtxt(folder / f"{m}_volumes_m3.csv", skiprows=1, delimiter=",")
        values = {
            k: budget[k]
            for k in [
                "rainfall_m3",
                "inlets_m3",
                "final_surface_storage_m3",
                "total_transit_m3",
            ]
        }
        values["peak_1min_inlet_m3s"] = data[:, 1:].sum(axis=1).max() / 60
        if args.sewer:
            depth = np.loadtxt(folder / f"{m}_depth.csv", skiprows=1, delimiter=",")
            values["peak_monitor_m"] = depth[:, 1].max()
            values["minute_of_peak"] = int(depth[np.argmax(depth[:, 1]), 0])
            if abs(budget["swmm_continuity_error_pct"]) >= 0.1:
                raise ArithmeticError("Check SWMM continuity")
        if abs(budget["domain_residual_m3"]) > 1.0e-7:
            raise ArithmeticError("Check water balance")
        for name, value in values.items():
            if not np.isclose(float(record[name]), value, rtol=1e-5, atol=1e-7):
                raise ArithmeticError(f"{m} {name} differs from the reference value")
        summary.append({"model": m, **values})
        print(f"{m:2s}  {values['inlets_m3']:.4f} m3 to inlets")
    with (dest / "checked_results.csv").open("w", encoding="utf8", newline="") as dst:
        writer = csv.DictWriter(dst, fieldnames=summary[0].keys())
        writer.writeheader()
        writer.writerows(summary)
    print(f"Verified the synthetic example in {dest}")


if __name__ == "__main__":
    main()
