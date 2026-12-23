# Site and event inputs

Start with [the example](../examples/site.json). Paths are relative to the JSON file. Supply one common elevation datum, horizontal and vertical units of metres and positive widths. Do not prefill the DEM for the depression analysis.

## Smallest usable terrain case

```json
{
  "dem": "terrain.csv",
  "cell_m": 1,
  "outlets": [
    {"id":"G01","row":0,"col":0,"width_m":0.6},
    {"id":"edge","row":0,"col":4,"kind":"boundary"}
  ]
}
```

A one-row `terrain.csv` containing `0,4,1,3,0` is sufficient here. The depression at column 2 first spills over elevation 3 m toward the boundary. Replace these example values with local data. Input CSV matrices have no header. Rows increase downward and columns to the right. Cell indices start at zero.

| JSON field | Meaning |
| --- | --- |
| `dem` | DEM path. Use `nan` or a specified `nodata` sentinel for holes in CSV. NoData and building cells block ground flow. |
| `cell_m` | Required for CSV. For GeoTIFF it is read from the transform. |
| `cover` | Aligned grid. 0 means soil, 1 pavement. Required to simulate, optional for tracing and area classification. |
| `kfs_mm_h` | Field-saturated hydraulic conductivity in mm/h. Supply one number for the entire site or a grid with exactly the same rows and columns as the DEM. Required for C and D on pervious ground. Zero represents zero conductivity. |
| `buildings` | Optional aligned integer grid. Zero is background. Each positive value identifies one building. |
| `outlets` | Array of physical terminal cells. Exterior exits must be supplied explicitly. |
| `roofs` | Optional list of zones and discharge locations. Every labeled building needs at least one zone. |
| `parameters` | Optional settings below. Use JSON booleans. |

For uniform conductivity, enter a JSON number such as `"kfs_mm_h": 9.5`. For spatially varying conductivity, enter a path such as `"kfs_mm_h": "soil.csv"`. A one-cell file cannot stand in for a uniform value on a larger grid. CSV files contain no georeferencing, so verify the extent and row order before running the model.

All rasters for one site must use the same format. GeoTIFF inputs must be single-band, projected in metres, north-up, square and identically aligned. Geographic degrees are rejected. Do not encode valid soil, a real zero elevation or a conductivity of zero as NoData. Use survey-informed corrections for curbs, bridges, walls and inlet locations where the DEM cannot resolve them.

### Inlets and open edges

Use unique alphanumeric IDs, underscores, periods or hyphens. Begin with a letter, digit or underscore. Set `kind` to `inlet` (default) or `boundary`. Enter one distinct active cell per outlet using `row,col` or projected `x,y`. The latter are converted to the containing pixel. Check the cell centre in `outlets.csv`. The code does not search for a nearby inlet.

`crest_m` defaults to ground elevation and cannot lie below that cell. `width_m` defaults to one cell width. For D, `opening_m2` at an inlet overrides the global opening area. Neither a measured throat area nor a surveyed grate width can be inferred reliably from the DEM. Enter known values when available. Boundary terminals export water without pipe inflow.

### Optional local reassignment
Use the top-level field <code>refine_outlet_groups</code> with an array such as <code>[[&quot;west&quot;,&quot;east&quot;]]</code> to repartition the combined D8 area of selected outlets. Each outlet may appear in one group. Use this only for mapped competing inlets. It changes the outlet partition for A. The independent depression network for B, C and D is unchanged. The default is no refinement.

### Roofs

```json
[
  {"id":"R1","building":12,"eave_row":3,"eave_col":5,"row":4,"col":5},
  {"id":"R2","building":12,"eave_row":3,"eave_col":9,"direct":"G01"}
]
```

Use this as the `roofs` array after adapting the IDs and coordinates. A building cell belongs to its nearest mapped eave in plan distance. Exact ties go to the first zone supplied. Eaves use `eave_row,eave_col` or `eave_x,eave_y`. Assign the discharge cell separately using `row,col` or `x,y`. Use `direct` only for a verified pipe connection to an inlet ID. Supply roof times in seconds as five equal-weight `roof_times_s` values including descent, each at least `descent_s` (default 15 s). Without times, the default is descent only. Check split roofs against plans. The method does not reconstruct gutters.

If assigning known areas instead of building pixels, give `area_m2` instead of `building` and eave fields. Such records **add** area. Mask the corresponding footprint out of the DEM first, or it will be counted twice.

### Model settings

| Parameter | Default | Units or limits |
| --- | ---: | --- |
| `CN_imp`, `CN_perv` | 98, 79 | (0, 100], used by A and B |
| `surface_dt_s` | 3.75 | Seconds, at least 0.01, must divide 60 |
| `pavement_m_s`, `soil_m_s` | 0.30, 0.10 | Positive reference speeds, m/s |
| `travel_scale` | 1 | 0.25 to 4 |
| `dispersion_fraction` | 0.35 | At least zero and less than one |
| `storage_scale` | 1 | 0.3 to 1.5, scales derived storage |
| `pavement_storage_mm` | 2.5 | 0 to 3 mm, unresolved storage in C and D |
| `inlet_area_m2` | 0.08 | Global design value, 0.005 to 0.30 m². Per-inlet values must be positive. |
| `infer_secondary` | false | Enable topographic candidates for D and D2 |
| `additional_routes` | absent | Explicit array of secondary routes in place of automatic inference |

Mapped example on the included DEM, inside `parameters`, with inference disabled:

```json
{"additional_routes":[{"from_row":7,"from_col":7,"to_row":8,"to_col":8,"crest_m":0.02072,"width_m":2.0}]}
```

Faces must join neighboring active cells in distinct resolved units. Provide crest elevation at least as high as both cells and the primary crest. Supply measured effective width in metres. Substitute `from_x,from_y,to_x,to_y` for projected coordinates if desired. Duplicate faces and directed cycles fail. Parallel passages toward the same downstream unit require separate faces. The supplied raster option adds surface-to-surface links. Explicitly compiled archives can represent additional inlet links and multi-face controls.

### Weather

`rain.csv` headers are `minute,rain_mm`, one **depth** per minute starting at 0. Divide a uniform hourly rate by 60 for a one-minute depth. If starting with accumulated totals, difference and quality-check them first. Include consecutive rows even during dry periods. Do not turn missing observations into zeros. The solver does not choose storm boundaries, rescale time, or append a recession. Include an appropriate tail in the file and inspect the final ledger. The example retains 120 dry minutes.

`prior.csv` headers are `interval,rain_mm,et_mm`, one five-minute depth pair per interval, oldest first, ending at event onset. C and D can use this to initialize wetting and capillary storage. Omitting the file assumes a dry start. The example supplies 72 hours. The history does not initialize ponded water or sewer flow.

### Pipe network

Use a self-contained hydraulic-only SWMM input in CMS. Supply the same inlet IDs as node names and a monitoring node with `--sensor`. Define start and end dates in MM/DD/YYYY and times as HH:MM:SS. Provide at least one additional minute of network simulation past the forcing. Use a routing step that resolves inlet flows and check the sensitivity to a smaller step. Avoid weather generators, other inflows and external file dependencies. Curves, hydraulic geometry and boundary conditions remain the user's responsibility.
