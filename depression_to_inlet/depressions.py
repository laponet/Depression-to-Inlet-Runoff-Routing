"""Unfilled D8 depressions, iterative saddle merging and downstream tracing."""

from dataclasses import dataclass

import numpy as np

from .terrain import areas, curve, flow, groups, table, write_map


@dataclass
class Graph:
    rec: np.ndarray
    order: np.ndarray
    initial: np.ndarray
    units: np.ndarray
    sinks: np.ndarray
    primary: list
    extra: list
    terminal: np.ndarray
    merges: list
    contact: np.ndarray
    ranks: np.ndarray


def boundaries(g, initial):
    """Use a common total order of interface faces to break exact ties.
    Face elevation is the higher of the two adjacent DEM cell elevations.
    """
    h, w = g.shape
    z = g.z.ravel()
    pairs = []
    ix = np.arange(h * w).reshape(g.shape)
    a = initial.reshape(g.shape)
    for dr, dc in [(0, 1), (1, 0), (1, -1), (1, 1)]:
        sy = slice(0, h - dr)
        dy = slice(dr, h)
        sx = slice(max(0, -dc), w - max(0, dc))
        dx = slice(max(0, dc), w - max(0, -dc))
        left = a[sy, sx]
        right = a[dy, dx]
        ok = (left != right) & (left >= 0) & (right >= 0)
        if dr and dc:
            ok &= (a[sy, dx] >= 0) & (a[dy, sx] >= 0)
        for i, j in zip(ix[sy, sx][ok], ix[dy, dx][ok]):
            pairs.append((float(max(z[i], z[j])), int(i), int(j)))
    return sorted(pairs)


def merge(initial, sinks, g, pairs):
    """Merge nonterminal basins selecting the same saddle, recomputing external contacts after each round."""
    owner = np.arange(len(sinks))
    fixed = g.seeds.ravel()[sinks] > 0
    history = []
    step = 0
    while True:
        step += 1
        chosen = {}
        mutual = []
        for crest, i, j in pairs:
            x, y = int(owner[initial[i]]), int(owner[initial[j]])
            if x == y:
                continue
            if not fixed[x] and x not in chosen:
                chosen[x] = (crest, i, j, y)
            if not fixed[y] and y not in chosen:
                chosen[y] = (crest, j, i, x)
            if (
                x in chosen
                and y in chosen
                and chosen[x][1] == i
                and chosen[y][1] == j
                and chosen[x][2] == j
                and chosen[y][2] == i
            ):
                mutual.append((min(x, y), max(x, y), crest, i, j))
        if not mutual:
            break
        remap = np.arange(len(sinks))
        for x, y, crest, i, j in mutual:
            remap[y] = x
            history.append(
                dict(
                    iteration=step,
                    kept_initial_code=x + 1,
                    joined_initial_code=y + 1,
                    crest_m=crest,
                    face_cell_a=i,
                    face_cell_b=j,
                )
            )
        owner = remap[owner]
    final, code = np.unique(owner, return_inverse=True)
    ids = {int(k): v for v, k in enumerate(final)}
    return (
        code,
        {ids[k]: (z, i, j, ids[v]) for k, (z, i, j, v) in chosen.items()},
        history,
    )


def delineate(g):
    """Return a static directed network. Internal unit IDs are zero-based."""
    rec, order = flow(g)
    n = g.z.size
    w = g.shape[1]
    sinks = np.flatnonzero(g.mask.ravel() & (rec < 0))
    init = np.full(n, -1, dtype=int)
    init[sinks] = np.arange(len(sinks))
    hit = np.zeros(n, bool)
    cover = g.cover.ravel() if g.cover is not None else None
    for i in order:
        j = rec[i]
        if j >= 0:
            init[i] = init[j]
            if cover is not None and not g.seeds.ravel()[j]:
                hit[i] = (cover[j] == 0) or hit[j]
    if np.any(init[order] < 0):
        raise RuntimeError("D8 cycle or missing sink")
    pairs = boundaries(g, init)
    remap, chosen, history = merge(init, sinks, g, pairs)
    labels = np.full(n, -1, dtype=int)
    labels[order] = remap[init[order]]
    count = len(np.unique(remap))
    terminal = np.zeros(count, dtype=int)
    terminal[remap] = g.seeds.ravel()[sinks]
    # Pick the lowest physical sink, not the smallest label.
    lowest = np.full(count, -1, dtype=int)
    z = g.z.ravel()
    for i in order:
        if lowest[labels[i]] < 0:
            lowest[labels[i]] = i
    primary = [None] * count
    for a in range(count):
        if terminal[a]:
            o = g.outlets[terminal[a] - 1]
            i = o["row"] * w + o["col"]
            primary[a] = dict(
                src=a,
                dst=-1,
                term=int(terminal[a] - 1),
                crest_m=o["crest_m"],
                width_m=o["width_m"],
                i=i,
                j=-1,
            )
        elif a in chosen:
            crest, i, j, b = chosen[a]
            primary[a] = dict(
                src=a, dst=b, term=-1, crest_m=crest, width_m=g.dx, i=i, j=j
            )
    # A common strict ordering on saddles precludes directed primary cycles.
    # Verify and compute a downstream-first rank regardless of that assumption.
    ranks = np.full(count, -1, int)
    for a in range(count):
        trail = []
        seen = set()
        p = a
        while ranks[p] < 0:
            if p in seen:
                raise ValueError("Cycle in primary drainage")
            if primary[p] is None or primary[p]["dst"] < 0:
                ranks[p] = 0
                break
            trail.append(p)
            seen.add(p)
            p = primary[p]["dst"]
        for i in reversed(trail):
            ranks[i] = ranks[p] + 1
            terminal[i] = terminal[p]
            p = i

    # Candidate alternative saddles are conservative screening estimates.
    # Never infer an outlet for an unresolved unit or a link back upstream.
    def key(k):
        return ranks[k], z[lowest[k]], k

    picked = set()
    extra = []
    for crest, i, j in pairs:
        a, b = int(labels[i]), int(labels[j])
        if a == b or not (terminal[a] and terminal[b]):
            continue

        if key(a) < key(b):
            a, b, i, j = b, a, j, i
        if (a, b) in picked or ranks[a] == 0 or primary[a]["dst"] == b:
            continue
        if crest < primary[a]["crest_m"]:
            continue
        picked.add((a, b))
        extra.append(dict(src=a, dst=b, term=-1, crest_m=crest, width_m=g.dx, i=i, j=j))
    contact = np.zeros(len(sinks))
    if cover is not None:
        idx = order[cover[order] == 1]
        contact = np.bincount(
            init[idx], weights=hit[idx], minlength=len(sinks)
        ) / np.maximum(1, np.bincount(init[idx], minlength=len(sinks)))
    return Graph(
        rec,
        order,
        init,
        labels,
        lowest,
        primary,
        extra,
        terminal,
        history,
        contact,
        ranks,
    )


def selected_edges(g, graph, options):
    """Explicit additional routes replace inferred routes. Validate the supplied DAG."""
    if "infer_secondary" in options and type(options["infer_secondary"]) is not bool:
        raise ValueError("infer_secondary must be true or false")
    if "additional_routes" not in options:
        return graph.extra if options.get("infer_secondary", False) else []
    from graphlib import CycleError, TopologicalSorter

    from .terrain import coords, number

    if options.get("infer_secondary"):
        raise ValueError("Use either mapped or inferred alternatives")
    topo = TopologicalSorter()
    for e in graph.primary:
        if e is not None and e["dst"] >= 0:
            topo.add(e["src"], e["dst"])
    extra = []
    used = set()
    for s in options["additional_routes"]:
        a = coords(s, g.shape, g.profile, "from_")
        b = coords(s, g.shape, g.profile, "to_")
        i = int(np.ravel_multi_index(a, g.shape))
        j = int(np.ravel_multi_index(b, g.shape))
        u, v = int(graph.units[i]), int(graph.units[j])
        if (
            min(u, v) < 0
            or u == v
            or not graph.terminal[u]
            or not graph.terminal[v]
            or j not in set(g.cells(i))
        ):
            raise ValueError("Secondary face must cross adjacent resolved units")
        if float(s["crest_m"]) < graph.primary[u]["crest_m"]:
            raise ValueError(
                "Secondary crest below primary. Check the DEM and mapped controls"
            )
        if (i, j) in used or (i, j) == (graph.primary[u]["i"], graph.primary[u]["j"]):
            raise ValueError("Duplicate spill face")
        used.add((i, j))
        topo.add(u, v)
        extra.append(
            dict(
                src=u,
                dst=v,
                term=-1,
                crest_m=number(s["crest_m"], "spill elevation", max(g.z[a], g.z[b])),
                width_m=number(s["width_m"], "spill width", 1e-8),
                i=i,
                j=j,
            )
        )
    try:
        list(topo.static_order())
    except CycleError as ex:
        raise ValueError("Cycle in user-supplied routes") from ex
    return extra


def describe_edges(g, edges):
    rows = []
    for idx, e in enumerate(edges):
        if e is None:
            continue
        r, c = map(int, divmod(e["i"], g.shape[1]))
        a, b = divmod(e["j"], g.shape[1]) if e["j"] >= 0 else ("", "")
        rows.append(
            dict(
                edge=idx + 1,
                source=e["src"] + 1,
                receiver=e["dst"] + 1 if e["dst"] >= 0 else "",
                outlet=g.outlets[e["term"]]["id"] if e["term"] >= 0 else "",
                from_row=r,
                from_col=c,
                to_row=a,
                to_col=b,
                crest_m=e["crest_m"],
                width_m=e["width_m"],
                **g.locate(r, c)
            )
        )
    return rows


def export(g, folder, cfg):
    d = delineate(g)
    extra = selected_edges(g, d, cfg)
    for n, v in [("initial_basins", d.initial), ("depressions", d.units)]:
        write_map(folder, n, g, (v + 1).reshape(g.shape), True)
    t = np.zeros(g.z.size, dtype=int)
    t[d.order] = d.terminal[d.units[d.order]]
    labels, rows, zones = areas(g, t.reshape(g.shape))
    write_map(folder, "primary_destinations", g, labels, True)
    table(folder / "primary_areas.csv", rows)
    for row, roof in zip(zones, g.roofs):
        if "direct" not in roof:
            row.update(
                depression=int(d.units.reshape(g.shape)[roof["row"], roof["col"]]) + 1
            )
    table(
        folder / "roof_assignments.csv",
        zones,
        ["zone", "code", "area_m2", "connection", "depression"],
    )
    fields = [
        "edge",
        "source",
        "receiver",
        "outlet",
        "from_row",
        "from_col",
        "to_row",
        "to_col",
        "crest_m",
        "width_m",
    ] + (["x", "y"] if g.profile else [])
    for k, es in [
        ("primary", d.primary),
        ("secondary_candidates", d.extra),
        ("secondary_selected", extra),
    ]:
        table(folder / (k + ".csv"), describe_edges(g, es), fields)
    table(
        folder / "merges.csv",
        d.merges,
        [
            "iteration",
            "kept_initial_code",
            "joined_initial_code",
            "crest_m",
            "face_cell_a",
            "face_cell_b",
        ],
    )
    idx = d.units[d.order]
    import csv

    with (folder / "stage_storage.csv").open("w", newline="", encoding="utf8") as file:
        writer = csv.writer(file)
        writer.writerow(["code", "stage_m", "storage_m3", "wetted_m2"])
        for i, ids in enumerate(groups(idx, len(d.sinks))):
            values = g.z.ravel()[d.order[ids]]
            heights, v = curve(values, g.dx**2)
            wet = np.searchsorted(np.sort(values), heights, side="right") * g.dx**2
            writer.writerows((i + 1, z, q, a) for z, q, a in zip(heights, v, wet))
    count = np.bincount(idx)
    zz = g.z.ravel()[d.order]
    crest = np.asarray([e["crest_m"] if e else np.nan for e in d.primary])
    storage = np.bincount(idx, weights=np.maximum(0, crest[idx] - zz)) * g.dx**2
    with (folder / "primary_paths.csv").open("w", newline="", encoding="utf8") as file:
        w = csv.writer(file)
        w.writerow(["origin", "step", "unit", "ultimate_outlet", "status"])
        for origin in range(len(d.primary)):
            cur = origin
            dst = d.terminal[origin]
            step = 0
            while cur >= 0:
                w.writerow(
                    [
                        origin + 1,
                        step,
                        cur + 1,
                        g.outlets[dst - 1]["id"] if dst else "",
                        "resolved" if dst else "closed",
                    ]
                )
                edge = d.primary[cur]
                cur = edge["dst"] if edge is not None else -1
                step += 1
    units = []
    for i, s in enumerate(d.sinks):
        r, c = map(int, divmod(s, g.shape[1]))
        o = d.terminal[i]
        units.append(
            dict(
                code=i + 1,
                sink_row=r,
                sink_col=c,
                sink_m=g.z[r, c],
                ground_m2=count[i] * g.dx**2,
                primary_crest_m=crest[i] if o else "",
                storage_m3=storage[i] if o else "",
                steps_to_terminal=d.ranks[i] if o else "",
                destination=g.outlets[o - 1]["id"] if o else "",
                status="resolved" if o else "closed",
                **g.locate(r, c)
            )
        )
    table(folder / "units.csv", units)
    table(
        folder / "contacts.csv",
        [
            dict(
                initial_code=i + 1,
                depression=int(unit + 1),
                pavement_contact_fraction=d.contact[i] if g.cover is not None else "",
            )
            for i, unit in enumerate(
                d.units[np.flatnonzero(g.mask.ravel() & (d.rec < 0))]
            )
        ],
    )
    return dict(
        initial_basins=len(d.contact),
        depressions=len(units),
        closed_units=int(sum(d.terminal == 0)),
        selected_additional_routes=len(extra),
        candidate_routes=len(d.extra),
    )
