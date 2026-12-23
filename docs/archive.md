# Optional preprocessed event reader

For new sites, use `simulate` with the documented raster format. The replay reader is for compatible, previously compiled bundles. The distribution contains no study records. Only open input bundles from a source you trust. All array files use numeric NPZ with object loading disabled.

```text
site/
  routing_data.json
  surface_arrays.npz
  event/
    case.json
    weather.npz
```

Run `python -m depression_to_inlet replay site/event --models A B C D --out recovered`. This command computes surface inputs to sewer nodes. Run the hydraulic adapter separately with the corresponding network and forcing duration if needed. `replay(folder, model, surface_dt_s=...)` also accepts D1 and D2. Keep the same `surface_dt_s` across a control contrast. These control runs may use a different step from the primary reproduction.

* `case.json` supplies `begin` (pre-event minute count), `end_min`, and `models`. Each model uses `params`, `surface_dt` in seconds and a branch identifier within params. A and B require `CN_imp` and `CN_perv`. B, C and D specify `window` [start, stop) in file minutes, `travel_scale`, `dispersion_fraction`, `storage_scale` and `inlet_scale`. C and D also supply `pavement_storage_mm`. D uses internal branch D3.
* `weather.npz` contains `rain` in mm/minute as interval depths, `prior_rain_mm` and `prior_ET_mm` as paired five-minute depths.
* `routing_data.json` supplies `a_receivers` as lists of [node, share] pairs per area, `terminals` keyed by B/C/D, `roofs` (component, area, pervious, roof_time, descent_time, ground_time) and `direct_roofs` (node, area_m2, roof_time). A terminal has `classification` equal to `resolved` with `swmm_node_id` or `external`. Times are in seconds. Each roof time array has five values.
* `surface_arrays.npz` has `a_imp` and `a_perv` in m² excluding direct roofs, `contact` (0 to 1 by component), and numbered arrays with model prefixes B, C and D. See `compiled` in [models.py](../depression_to_inlet/models.py) for the exact interface.

| Array suffix | Contents |
| --- | --- |
| 0 through 4 | Component to pool, impervious including routed roof, pervious, routed roof (m²), conductivity (m/s) |
| 5 through 8 | Pavement delays, weights, soil delays and weights. Rows are travel groups and columns are components |
| 9 through 12 | Ground area by pool, stage-curve offsets, cumulative storage (m³), elevation (m) |
| 13 through 15 | Soil wetting curve offsets, soil elevation, cumulative pervious fraction |
| 16 through 17 | Component offsets by pool and component order |
| 18 through 23 | Edge offsets by pool, destination, terminal, crest (m), width (m), inlet flag |
| 24 through 26 | Face offsets by edge, face elevations (m) and widths (m) |
| 27 | Routing order retained for archive compatibility |

Offsets use a trailing stop index. Indices are zero-based. Negative destination denotes a terminal, while an internal edge has a negative terminal index. Archive replay preserves the prepared source geometry. It cannot reconstruct the source GIS data from these arrays. Its `rainfall_m3` covers the regular domain, and `total_rainfall_m3` includes verified direct connections. `domain_residual_m3` checks the combined event ledger.
