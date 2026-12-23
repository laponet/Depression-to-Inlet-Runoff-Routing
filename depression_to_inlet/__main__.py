"""Depression-to-Inlet Runoff Routing. Delineate catchments, map depressions and simulate storm runoff."""

import csv
import hashlib
import platform
import json
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from . import __version__, depressions, subcatchments
from .models import simulate
from .terrain import load_grid, table


def write(path, obj):
    def scalar(a):
        if isinstance(a, np.generic):
            return a.item()
        raise TypeError(type(a))

    path.write_text(
        json.dumps(obj, indent=2, allow_nan=False, default=scalar) + "\n",
        encoding="utf8",
    )


def columns(file, names):
    with Path(file).open(encoding="utf-8-sig", newline="") as src:
        rows = csv.DictReader(src)
        if rows.fieldnames != names:
            raise ValueError(f"{file} needs headers {names}")
        values = []
        for i, r in enumerate(rows):
            if None in r or int(r[names[0]]) != i:
                raise ValueError("Rows must be complete, consecutive and start at zero")
            values.append([float(r[k]) for k in names[1:]])
    if not values:
        raise ValueError("Empty weather file")
    return np.asarray(values)


def fingerprint(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="command", required=True)
    for name in ("subcatchments", "depressions", "simulate", "replay"):
        p = sub.add_parser(name)
        p.add_argument(
            "input",
            type=Path,
            help="Site JSON or a preprocessed event folder for replay",
        )
        p.add_argument(
            "--out", type=Path, required=True, help="New or empty output folder"
        )
        if name == "simulate":
            p.add_argument("--rain", type=Path, required=True)
            p.add_argument("--prior", type=Path)
            p.add_argument(
                "--models",
                nargs="+",
                choices=["A", "B", "C", "D", "D1", "D2"],
                default=["A", "B", "C", "D"],
            )
            p.add_argument("--network", type=Path)
            p.add_argument("--sensor")
        if name == "replay":
            p.add_argument(
                "--models",
                nargs="+",
                choices=["A", "B", "C", "D", "D1", "D2"],
                default=list("ABCD"),
            )
    a = ap.parse_args()
    dest = a.out
    if dest.exists() and (not dest.is_dir() or any(dest.iterdir())):
        ap.error("Choose a new or empty output folder")
    dest.mkdir(parents=True, exist_ok=True)
    run = {
        "version": __version__,
        "command": a.command,
        "python": platform.python_version(),
        "numpy": np.__version__,
    }
    files = {}
    if a.command == "replay":
        files.update({n: a.input / n for n in ("case.json", "weather.npz")})
        files.update(
            {n: a.input.parent / n for n in ("surface_arrays.npz", "routing_data.json")}
        )
    if a.command != "replay":
        g, cfg = load_grid(a.input)
        files["site"] = a.input
        for k in ("dem", "cover", "buildings", "kfs_mm_h"):
            if isinstance(cfg.get(k), str):
                files[k] = a.input.parent / cfg[k]
        table(
            dest / "outlets.csv",
            [
                {"code": i + 1, **o, **g.locate(o["row"], o["col"])}
                for i, o in enumerate(g.outlets)
            ],
        )
        opt = cfg.get("parameters", {})
        if a.command == "subcatchments":
            run.update(subcatchments.export(g, dest))
        elif a.command == "depressions":
            run.update(depressions.export(g, dest, opt))
        else:
            if bool(a.network) != bool(a.sensor):
                ap.error("Supply --network and --sensor together")
            files.update(
                {
                    k: getattr(a, k)
                    for k in ("rain", "prior", "network")
                    if getattr(a, k)
                }
            )
            if a.network:
                from importlib.metadata import version

                run["pyswmm"] = version("pyswmm")
                run["swmm_toolkit"] = version("swmm-toolkit")
            rain = columns(a.rain, ["minute", "rain_mm"])[:, 0]
            prior = (
                columns(a.prior, ["interval", "rain_mm", "et_mm"]) if a.prior else None
            )
            run.update(minutes=len(rain), total_mm=rain.sum(), settings=opt)
    if a.command in ("replay", "simulate"):
        run.update(models=a.models)
        for model in a.models:
            if a.command == "replay":
                from .replay import replay

                data, meta, audit = replay(a.input, model)
                start = -meta["begin"]
            else:
                result = simulate(g, rain, model, opt, prior)
                data = result.volumes
                audit = result.audit
                start = 0
                if result.edges:
                    table(dest / f"{model}_edges.csv", result.edges)
                    np.savetxt(
                        dest / f"{model}_states.csv",
                        np.column_stack((np.arange(1, len(rain) + 1), result.storage)),
                        delimiter=",",
                        header="minute_end,pool_m3,transit_excl_direct_m3,cumulative_soil_infiltration_m3",
                        comments="",
                        fmt="%.12g",
                    )
                if a.network:
                    from .swmm import route

                    inlet = {
                        o["id"]: data[o["id"]]
                        for o in g.outlets
                        if o["kind"] == "inlet"
                    }
                    depth, continuity = route(a.network, inlet, a.sensor)
                    np.savetxt(
                        dest / f"{model}_depth.csv",
                        np.column_stack((np.arange(1, len(depth) + 1), depth)),
                        delimiter=",",
                        header="minute_end,depth_m",
                        comments="",
                        fmt="%.12g",
                    )
                    audit.update(
                        swmm_sensor=a.sensor, swmm_continuity_error_pct=continuity
                    )
            with (dest / f"{model}_volumes_m3.csv").open(
                "w", newline="", encoding="utf8"
            ) as file:
                w = csv.writer(file)
                w.writerow(["minute_start", *data])
                w.writerows((i, *v) for i, v in enumerate(zip(*data.values()), start))
            write(dest / f"{model}_budget.json", audit)
    run["sha256"] = {name: fingerprint(path) for name, path in files.items()}
    write(dest / "run.json", run)
    print(f"Completed {a.command} in {dest}")


if __name__ == "__main__":
    main()
