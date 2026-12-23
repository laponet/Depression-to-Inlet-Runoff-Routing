"""Standalone outlet delineation. Does not require the depression model."""

from heapq import heappop, heappush

import numpy as np

from .terrain import areas, flow, table, write_map


def refine_groups(g, labels):
    """Least-cost reverse expansion inside explicitly chosen outlet groups.
    Ground outside the selected initial partitions keeps its D8 assignment.
    """
    if not g.refine_outlet_groups:
        return labels
    z = g.z.ravel()
    result = labels.copy()
    ids = {o["id"]: k for k, o in enumerate(g.outlets, 1)}
    width = g.shape[1]
    for group in g.refine_outlet_groups:
        codes = [ids[name] for name in group]
        eligible = np.isin(labels, codes)
        distance = np.full(len(labels), np.inf)
        queue = []
        for i in np.flatnonzero(eligible & (g.seeds.ravel() > 0)):
            distance[i] = 0.0
            heappush(queue, (0.0, int(g.seeds.ravel()[i]), int(i)))
        while queue:
            cost, owner, i = heappop(queue)
            if cost > distance[i] + 1e-12 or owner != result[i]:
                continue
            r, c = divmod(i, width)
            for j in g.cells(i):
                if not eligible[j]:
                    continue
                rr, cc = divmod(j, width)
                if (
                    r != rr
                    and c != cc
                    and not (eligible[r * width + cc] or eligible[rr * width + c])
                ):
                    continue
                length = g.dx * (2**0.5 if r != rr and c != cc else 1.0)
                # Evaluate rise in the eventual runoff direction j -> i.
                rise = z[i] - z[j]
                candidate = cost + length * (
                    1.0 + 100.0 * max(0.0, rise) + 0.01 * abs(rise)
                )
                if candidate < distance[j] - 1.0e-12:
                    distance[j] = candidate
                    result[j] = owner
                    heappush(queue, (candidate, owner, j))
        if not np.isfinite(distance[eligible]).all():
            raise ValueError(
                "Disconnected refinement group. Review initial terrain and selected outlets."
            )
    return result


def delineate(g, *, refine=True):
    """Boundary exits must be explicit. A disconnected component has code 0."""
    z = g.z.ravel()
    h = np.full(z.size, np.inf)
    owners = g.seeds.ravel().copy()
    heap = []
    for i in np.flatnonzero(owners):
        h[i] = g.outlets[owners[i] - 1]["crest_m"]
        heappush(heap, (h[i], int(i)))
    while heap:
        level, i = heappop(heap)
        for j in g.cells(i):
            if h[j] == np.inf:
                h[j] = max(z[j], level)
                owners[j] = owners[i]
                heappush(heap, (h[j], j))
    h[~np.isfinite(h)] = np.nan
    rec, order = flow(g, h.reshape(g.shape))
    labels = g.seeds.ravel().copy()
    for i in order:
        j = rec[i]
        if j >= 0:
            labels[i] = labels[j]
    need = (labels == 0) & (owners > 0)
    labels[need] = owners[need]
    if refine:
        labels = refine_groups(g, labels)
    return labels.reshape(g.shape), h.reshape(g.shape), int(need.sum())


def export(g, folder):
    units, filled, n = delineate(g, refine=False)
    changed = 0
    if g.refine_outlet_groups:
        write_map(folder, "initial_outlet_codes", g, units)
        revised = refine_groups(g, units.ravel()).reshape(g.shape)
        changed = int(np.count_nonzero(revised != units))
        units = revised
    labels, rows, zones = areas(g, units)
    write_map(folder, "subcatchments", g, labels, True)
    write_map(folder, "filled_for_assignment_m", g, filled)
    write_map(folder, "unresolved_ground", g, (g.mask & (units == 0)).astype("int32"))
    table(folder / "areas.csv", rows)
    table(
        folder / "roof_assignments.csv",
        zones,
        ["zone", "code", "area_m2", "connection"],
    )
    return dict(
        area_m2=float(g.total_area),
        fallback_cells=n,
        cost_refined_cells=changed,
        unresolved_ground_cells=int(np.sum(g.mask & (units == 0))),
        outlets=len(g.outlets),
    )
