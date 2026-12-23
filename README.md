# Depression-to-Inlet Runoff Routing

**Version 0.1.0**

Depression-to-Inlet Runoff Routing (DIRR) estimates how much runoff reaches each stormwater inlet and when it arrives. It compares runoff from lumped inlet subcatchments with runoff routed through connected surface depressions.

The Python package and command are both named `depression_to_inlet`. Run `python -m depression_to_inlet --help` from this folder or `depression_to_inlet --help` after installation.

Use the first two tools independently with a terrain grid and mapped outlets. Supply land cover and weather to simulate runoff. Add a hydraulic network only if you need pipe water levels. The examples contain invented terrain and rainfall, with no monitoring locations or field records.

| Task | Command | Where to start |
| --- | --- | --- |
| Assign land and roof areas to inlet or boundary outlets | `subcatchments` | [Outlet assignment](depression_to_inlet/subcatchments.py) |
| Derive sinks, storage, spill points and directed connections | `depressions` | [Depression network](depression_to_inlet/depressions.py) |
| Compute one-minute runoff and terminal inflows for A, B, C or D | `simulate` | [Model setup](depression_to_inlet/models.py) and [surface equations](depression_to_inlet/_surface.py) |
| Add one-way pipe routing with EPA SWMM | `simulate --network … --sensor …` | [Hydraulic adapter](depression_to_inlet/swmm.py) |
| Rerun a previously compiled event | `replay` | [Archive reader](depression_to_inlet/replay.py) |

## Quick check

From this folder, run <code>python run_example.py</code> in a Python environment with NumPy. Both maps, the four primary models and both routing controls are checked in one run. The default destination is <code>example_results</code>. Add <code>--out another_folder</code> to run again or <code>--sewer</code> to check the example pipe network after installing the sewer dependencies.

## Individual commands

Run commands from this directory using Python 3.10 or above. A fresh virtual environment is recommended. NumPy is the only dependency for CSV terrain and surface routing. Use the extracted source folder for the example data and tests.

```sh
python -m pip install -e ".[test]"
python -m depression_to_inlet subcatchments examples/site.json --out example_sub
python -m depression_to_inlet depressions examples/site.json --out example_dep
python -m depression_to_inlet simulate examples/site.json --rain examples/rain.csv --prior examples/prior.csv --models A B C D --out example_run
python -m pytest -q
```

Each run needs a fresh or empty output directory. See [expected.csv](examples/expected.csv) for totals. The 2,016 m² example has two inlets, a 72 m² roof split across two downspouts and 38 mm of rain. The subcatchments cover 1,060 and 956 m². Eight initial basins yield seven final units with seven candidate alternative connections.

| Model | Rainfall losses | Transfer rule | Example inlet volume (m³) |
| --- | --- | --- | ---: |
| A | Separate curve numbers (CN) for impervious and pervious surfaces | Static inlet contribution | 39.6643 |
| B | Same CN equations | Depression storage and one primary overflow | 39.0437 |
| C | Wetting, interception and infiltration of rainfall, runon and ponded water | One primary overflow | 59.8855 |
| D | Same loss formulation as C | Stage-dependent release, available spill routes and finite inlet capture | 47.7022 |

These are **synthetic regression values**. They carry no information about field accuracy. Python calculates A and B runoff. SWMM receives external flows and routes the pipe network. Enabling internal SWMM runoff too would count rain twice.

### Optional GIS and hydraulic workflows

```sh
python -m pip install -e ".[gis,sewer,test]"
python -m depression_to_inlet simulate examples/site.json --rain examples/rain.csv --prior examples/prior.csv --network examples/network.inp --sensor monitor --models C D1 D2 D --out example_controls
python -m pytest -q
```

D1 adds stage-dependent release on the primary route. D2 adds the D route set. D applies the inlet opening limit. The example has the same D and D2 volumes because the opening limit never binds. A separate test uses a small opening that does limit flow. GIS and sewer tests skip if their dependencies are absent.

## Apply to another site

1. Prepare a bare-earth DEM in metres. Supply a numeric CSV matrix with `cell_m` or a projected GeoTIFF with square cells. Enter surveyed inlets and any out-of-domain exits in a copy of [site.json](examples/site.json).
2. Map roofs to downspouts, provide aligned cover and soil data, and check the units in the [input guide](docs/inputs.md). Either delineation can also run without roofs or cover.
3. Inspect the maps before running an event. Compare `areas.csv` with `primary_areas.csv`. Check closed units, catchment edges, alternative saddles, inlet crests and roof destinations. The algorithms can give different partitions. The study used its archived, reviewed geometry.
4. Supply exactly one rain depth per minute, with dry intervals and an explicit tail. Set the prior wetness series if known. Run one or several models. Check the domain residual, storage, transit, boundary export and hydraulic continuity before interpreting the outputs.
5. Vary the surface time step, terrain resolution, secondary links and uncertain loss parameters. The defaults are reproducible starting assumptions and require local evaluation. No fitting routine is used.

[Methods and limitations](docs/methods.md) · [Outputs, Python API and verification](docs/outputs.md) · [Preprocessed event format](docs/archive.md)

## Reproducing results

The synthetic example tests the calculations from terrain delineation through inlet flows and optional pipe routing. The raster workflow uses D8 travel distances. Reproducing the campus results requires the archived drainage geometry, travel-time distributions, weather series and network inputs. The study data and sensor observations are excluded from this package.

## Citation

Techapinyawat, L., & Zhang, H. *Depression-to-Inlet Runoff Routing* (Version 0.1.0) [Computer software].

Use the [software citation](CITATION.cff) to cite this version.

## License

DIRR is distributed under the [MIT License](LICENSE). Third-party dependencies retain their own licenses. See the [version notes](RELEASE_CANDIDATE.md).
