# Read the results

Each command writes into a new or empty directory. A completed `run.json` records software versions, SHA-256 input digests and a run summary. A partially written directory without that file is not a completed analysis. Keep the source JSON, data and code version with any results.

## Spatial outputs

Rasters follow the DEM format. Projected inputs also yield GeoJSON polygons in geographic longitude and latitude with integer `code` attributes. Multiple pieces can share a code. Join by code before dissolving. Calculate area in the source grid's projected CRS, never from degrees. Exported grid labels begin at 1, with 0 reserved for unresolved or masked cells. Internal Python indices start at 0. Flat raster cell index is row × grid width + column.

- `outlets.csv` links outlet IDs to map codes. `roof_assignments.csv` includes direct or ground discharge and roof areas.
- `subcatchments` gives `subcatchments`, `filled_for_assignment_m`, `unresolved_ground` and `areas.csv`. If terrain refinement was requested, inspect the additional initial_outlet_codes map and the count of changed cells. A separate roof area is included once in total area and in the impervious total.
- `depressions` gives `initial_basins`, `depressions`, `primary_destinations`, `primary_areas.csv` and `units.csv`. The latter lists the sink, crest, unscaled storage, ground area, destination and status. `stage_storage.csv` gives elevations at terrain breakpoints, cumulative volume, and area at or below that stage. Above the highest elevation, extrapolate with the entire unit area.
- `merges.csv` records original basin codes and face-cell indices. `primary.csv`, `secondary_candidates.csv` and `secondary_selected.csv` report spill faces, receivers and crests. A blank receiving code with a named outlet indicates a terminal. `contacts.csv` reports pavement contact by initial unit. The primary_paths.csv table traces each origin through successive units to its outlet or a closed store.

## Event outputs

`X` denotes a model. `X_volumes_m3.csv` has one column per terminal. Each row contains volume integrated over the minute starting at `minute_start`. Divide by 60 for mean m³/s. Keep exterior exports separate. In `replay`, pipe-bound contributions are combined by node ID. `X_depth.csv`, when requested, gives SWMM node depth above invert in metres at the **end** of each minute. Baseline subtraction, observation matching and event selection require monitoring data.

For B, C and D and their diagnostic variants, `X_states.csv` gives total ponded surface water, transit excluding direct roof bypass and cumulative soil infiltration. `X_edges.csv` records releases and duration per face. Internal transfers can cross many faces. Summing all edge volumes double-counts water. Use terminal volumes for delivery. The restricted-demand integral is an instantaneous, head-dependent capacity diagnostic. It cannot measure event volume lost to the sewer.

`X_budget.json` separates remaining storage and transit from soil losses and water delivered. For a new grid, verify the identity

```text
rainfall_m3 = total_losses_and_surface_wetting_m3 + final_surface_storage_m3
            + total_transit_m3 + inlets_m3 + boundary_m3 + domain_residual_m3
```

Runon infiltration is already included in `direct_and_contact_infiltration_m3`. Initial wetting affects available capacity. The ledger counts new rainfall, not pre-event stored water. Compare the surface residual with the separate SWMM continuity error in percent. A closed ledger can still describe an inaccurate model.

## Python example

```python
from pathlib import Path
import numpy as np
from depression_to_inlet.terrain import load_grid, areas
from depression_to_inlet import subcatchments, depressions
from depression_to_inlet.models import simulate

site, config = load_grid(Path("examples/site.json"))
labels, filled, fallback_count = subcatchments.delineate(site)
outlet_map, areas_by_outlet, roof_table = areas(site, labels)
network = depressions.delineate(site)
rain = np.loadtxt("examples/rain.csv", delimiter=",", skiprows=1, usecols=1)
prior = np.loadtxt("examples/prior.csv", delimiter=",", skiprows=1, usecols=(1,2))
result = simulate(site, rain, "D", config["parameters"], prior)
print(areas_by_outlet, len(network.sinks), result.audit["inlets_m3"])
```

## Verification

The included numerical checks cover flips in drainage direction, disconnected ground, flats, ties, splits, closed basins, cycle rejection, coordinate alignment, conductivity grid dimensions, CN increments, zero rain, runoff closure and finite inlet capture. Use `python -m pytest -q` in the project root. A clean GIS and SWMM environment runs 57 tests. The SWMM exercise uses the local engine. File outputs are intentionally kept out of the test tree.

For a new application, inspect at least one field-surveyed path in each land-cover class. Compare against known outlet areas and run with a smaller surface step. Verify each SWMM node, interval convention and flow unit independently. Do not assume hydrograph agreement proves the inferred spatial connections.
