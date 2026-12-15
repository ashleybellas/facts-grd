# facts-grd

FACTS2 gravitational, rotational and deformational (GRD) localization using
Ashley Bellas-Manley's 44 new regional fingerprints: **18 AIS drainage basins,
7 GrIS drainage basins and 19 glacier regions**. The CLI, IO and service
organization follows Emma Marshall's `grd-fingerprint` **prototype** branch;
see [upstream provenance](UPSTREAM.md).

One run reads regional GMSL projections for one budget term, interpolates each
source's fingerprint to the requested locations, scales the projections, sums
the sources and writes their combined local contribution. The default response
is RSL. Optional GSL and upward-positive VLM use the same regional projections.

## Install

Python 3.11 or newer (including the `nc311` environment):

```sh
python -m pip install -e '.[prepare]'
```

Or use `uv sync --extra prepare`. The preparation extra installs pyshtools;
the localization runtime alone does not need it.

## Prepare the new fingerprints once

The supplied `totals.*` files are **Fortran spherical-harmonic responses**,
not Emma's gridded fingerprint NetCDFs. They need expansion and the same
mass-conservation correction used for the reference figures. Preparation
preserves the original selected epoch, 300 km smoothing, rotational-potential
factor, Earth radius and metre-valued helper call. All three prepared fields
are dimensionless **mm of local change per mm of GMSL**.

For a checkout next to `fingerprints/` and `loadinghistories2/` in `FACTS2/`:

```sh
facts-grd-prepare \
  --totals-dir ../fingerprints/data \
  --loading-dir ../loadinghistories2/data \
  --ocean-mask-file /path/to/SALGRD_JPLmsc_all_land.nc \
  --output-dir data/input/fingerprints
```

The supplied `ComputeEustaticSeaLevel` calculation and its methodological
comments are included in the package. The JPL mask path is now an explicit
input. By default, it reads binary `land_mask` with `lat`/`lon` coordinates,
using the original inversion, interpolation and threshold. `--mask-variable`
and `--mask-kind ocean` support an equivalent binary ocean-mask variable.
Use the same JPL mask dataset as your original figures.

The complete set of loads/responses and the actual mask dataset remain external
inputs; only one raw response example was attached to this request.

This writes `fprint_ais_A-Ap.nc`, `fprint_gris_NO.nc`,
`fprint_glaciers_19_subantarctic_antarctic_islands.nc`, etc., plus a CSV manifest.
Use `--case glaciers_19_subantarctic_antarctic_islands` to prepare just that
case. Preparation fixes `epoch_index=1`, the **1 mm** state (Fortran `t=2`);
`--smoothing-km 300` matches the reference plots.

See [the numerical method and input-data requirements](docs/fingerprint_inputs.md)
for the full preparation contract and provenance.

## Projection input contract

Each NetCDF must contain:

| Item | Required value |
| --- | --- |
| Variable | `sea_level_change`, units `mm` |
| Dimensions | `sample`, `year`, `budget_term`, `source_region`, in any order |
| Budget | One of `ais`, `gris`, `glaciers`; one budget term per run |
| Source | Exact suffix after the first underscore of its case name |
| Sample/year coordinates | Identical across files in the run |

Examples: `ais_A-Ap` means `budget_term='ais', source_region='A-Ap'`;
`glaciers_10_north_asia` means `budget_term='glaciers',
source_region='10_north_asia'`. The full glacier long_code is retained.
The [catalog](src/facts_grd/catalog.py) and
[default fingerprint map](src/facts_grd/fingerprintmap.yml) list all 44 pairs.

One input may contain several source regions, or repeat `--projection-files`
for separate files. Duplicate budget/source pairs are rejected to prevent
double counting. Older `icesheets/gis/wais/eais/rgiXX` keys from the ipccar5
example are not aliases for these new basins. Upstream projection modules must
write the new source keys; aggregate ice-sheet projections cannot be assigned
to individual basins without a scientifically specified allocation.

`--scenario` and `--baseyear` describe the supplied projections, as in the
prototype. The module does not rebase or change those projection years.

## Localize

Make a tab-separated site list (`name`, integer `id`, `latitude`, `longitude`):

```sh
printf 'New_York\t12\t40.70\t-74.01\n' > data/input/location.lst
```

Run once per budget term (the default packaged map contains all three):

```sh
facts-grd \
  --projection-files data/input/ais_gmsl.nc \
  --fingerprint-dir data/input/fingerprints \
  --location-file data/input/location.lst \
  --scenario ssp245 --baseyear 2005 --chunksize 50 \
  --output-lslr-file data/output/ais_rsl.nc
```

Repeat with `gris_gmsl.nc` and `glaciers_gmsl.nc` for the other budgets.
Select one or several source regions in the input projections to control
which sources are summed. Only RSL is the default FACTS sea-level output.
For geocentric sea level, add `--response gsl` and choose a different output
filename. For uplift, use `--response vlm`; its output variable is
`vertical_land_motion` (positive upward). RSL and GSL use `sea_level_change`.
All output fields have units **mm**; sample IDs, years and location IDs are
preserved. The fingerprints themselves are **mm/mm**, so localization applies
**no additional factor of 1000**. Prepared fields satisfy `RSL = GSL - VLM`.

`grd-fingerprinting` is also installed as an alias for the reference CLI name.
`--grd-fingerprint-map-file` can override the packaged map; paths in that map
start with `FPRINT/` and are resolved under `--fingerprint-dir`.

## Tests and container

```sh
uv sync --extra prepare
uv run pytest -q
uv run ruff check src tests
uv run ruff format --check src tests --exclude gauss_weights.py
```

Tests cover all 44 mappings, projection scaling in mm, periodic longitudes,
input validation, RSL/GSL/VLM identity, and agreement with the original expansion
code for the supplied real region-19 file. The bundled mass-conservation helper
matches your supplied function exactly, and all three prepared components match
the computation blocks in your original plotting scripts. These checks use a
synthetic load history and mask; the actual JPL dataset, production load histories
and other 43 raw responses have not been verified here.

The Dockerfile runs the localization CLI. Mount the prepared inputs and output
directory under `/data` and pass the same options with container paths. The
production data are not baked into the image. Container publishing remains in
the template's inactive workflow directory until a release target is selected.
