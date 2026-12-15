# Examples

Five Jupyter notebooks that show the main ways to use DamageScanner. Each one runs
on the example data in [`data/`](../data) and is saved **with its outputs**, so you
can compare your own run with the expected results below.

| Notebook | What it shows | Data | Expected result |
|---|---|---|---|
| [`01_raster_damage_assessment`](01_raster_damage_assessment.ipynb) | Raster exposure: a land use map | Kampen, 1 in 100 flood | total damage €2,235,699,598 |
| [`02_vector_damage_assessment`](02_vector_damage_assessment.ipynb) | Vector exposure: land use polygons | Kampen, 1 in 100 flood | 6,615 features, total damage €1,165,487,934 |
| [`03_osm_infrastructure_assessment`](03_osm_infrastructure_assessment.ipynb) | Roads read directly from OpenStreetMap | Jamaica, 1 in 1000 flood | 44,143 roads, total road damage €39,684,879 |
| [`04_netcdf_hazard_assessment`](04_netcdf_hazard_assessment.ipynb) | A NetCDF hazard in lon/lat with OSM buildings | Kampen, windstorm | 29,076 buildings, total damage €1,054,909,673 |
| [`05_risk_assessment`](05_risk_assessment.ipynb) | Expected annual damage from five return periods | Kampen, 1 in 10 to 1 in 1000 floods | damage rising from €635,127,399 to €3,112,913,712; expected annual damage €113,373,156 |

Small differences in the last digits can come from different versions of the
dependencies; differences of more than a fraction of a percent point to a problem.

The flood maps for the return periods other than 1 in 100 are **synthetic**: they
are derived from the 1 in 100 map to make the risk example work. See
[`data/kampen/hazard/README.md`](../data/kampen/hazard/README.md).

## Running the notebooks

The notebooks use relative paths to the data, so start Jupyter from the
repository and open them from this `examples` folder.

### With uv

````bash
git clone https://github.com/VU-IVM/DamageScanner.git
cd DamageScanner
uv sync --group examples
uv run --group examples jupyter lab examples
````

The `examples` dependency group adds JupyterLab, the Jupyter kernel and NetCDF
support to DamageScanner and its dependencies.

### With conda

````bash
git clone https://github.com/VU-IVM/DamageScanner.git
cd DamageScanner
conda env create -f environment.yml
conda activate ds-test
pip install -e .
jupyter lab examples
````

`environment.yml` includes JupyterLab, the Jupyter kernel and `libgdal-netcdf`,
which GDAL needs to read the NetCDF file in notebook 04.

### In VS Code

Set up the environment with uv or conda as above, open a notebook and choose that
environment as the kernel: `.venv` for uv, `ds-test` for conda.

### Running all notebooks from the command line

To run all notebooks and save their outputs, for example to check them after a
change to the code:

````bash
cd examples
uv run --group examples jupyter nbconvert --to notebook --execute --inplace *.ipynb
````

This takes a few minutes; notebook 03 reads all roads of Jamaica.