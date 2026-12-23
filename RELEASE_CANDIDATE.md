# Version 0.1.0

This pre-release includes subcatchment delineation, depression connectivity, event simulation and replay of compatible processed inputs. The examples use synthetic data.

## Conductivity grid validation

Models C and D accept a single field-saturated hydraulic conductivity or a grid aligned with the terrain. Earlier draft code could repeat a single row or column across the terrain. This version rejects grids whose dimensions differ from the DEM. The [input guide](docs/inputs.md) describes both valid formats.

## Verification

The [verification guide](docs/outputs.md) describes the automated tests. Run `python run_example.py --sewer` in the extracted source folder with the optional sewer dependencies installed to check the example against [expected results](examples/expected.csv).

## Distribution

The [MIT License](LICENSE) covers DIRR and its associated documentation. The [software citation](CITATION.cff) identifies the authors and version. Third-party libraries are installed separately and retain their respective licenses.
