import re
import time
from pathlib import Path

import numpy as np
import xarray as xr
import yaml


def read_map_file(grd_fp_map_file: str) -> dict:
    with open(grd_fp_map_file, "r") as file:
        grd_fp_dict = yaml.safe_load(file)

    return grd_fp_dict


def ReadLocationFile(location_file):
    # Initialize variables to hold data and site information
    names = []
    ids = []
    lats = []
    lons = []

    # Compile the regex for finding commented lines
    comment_regex = re.compile(r"^#")

    # Open the rate file
    with open(location_file, "r") as f:
        # Loop over the lines of the file
        for line in f:
            # Skip commented lines
            if not line.strip() or re.search(comment_regex, line.lstrip()):
                continue

            # Split the line into components
            (this_name, this_id, this_lat, this_lon) = line.split("\t")

            # Store the information
            names.append(this_name)
            ids.append(int(this_id))
            lats.append(float(this_lat))
            lons.append(float(this_lon))

    # Cast everything as numpy arrays
    names = np.array(names)
    ids = np.array(ids)
    lats = np.array(lats)
    lons = np.array(lons)

    if ids.size == 0 or np.unique(ids).size != ids.size:
        raise ValueError("Location IDs must be nonempty and unique.")
    if (
        not np.all(np.isfinite(lats))
        or not np.all(np.isfinite(lons))
        or np.any(np.abs(lats) > 90.0)
    ):
        raise ValueError(
            "Location coordinates must be finite, with latitude in [-90,90]."
        )

    # Return variables
    return (names, ids, lats, lons)


def read_gmsl_projections(projection_files):
    # Load every GMSL projection file and stack their 'budget_term'/
    # 'source_region' dims into a single 'combo' dimension carrying a
    # (budget_term, source_region) MultiIndex, then concatenate along that
    # dimension. Unlike combining along 'budget_term' and 'source_region' as
    # two independent dimensions, this keeps the sparse budget_term/
    # source_region pairing intact instead of expanding it into a mostly-NaN
    # budget_term x source_region grid.
    combo_datasets = []
    seen = set()
    reference = None
    for gmsl_file in projection_files:
        with xr.open_dataset(gmsl_file) as source:
            ds = source.load()
        if "sea_level_change" not in ds or set(ds["sea_level_change"].dims) != {
            "sample",
            "year",
            "budget_term",
            "source_region",
        }:
            raise ValueError(
                f"{gmsl_file}: sea_level_change must have sample, year, budget_term, source_region dimensions."
            )
        if ds["sea_level_change"].attrs.get("units") != "mm":
            raise ValueError(f"{gmsl_file}: sea_level_change must have units mm.")
        if not np.all(np.isfinite(ds["sea_level_change"].values)):
            raise ValueError(
                f"{gmsl_file}: sea_level_change contains non-finite values."
            )
        for dim in ("sample", "year", "budget_term", "source_region"):
            if (
                dim not in ds.coords
                or ds.sizes[dim] == 0
                or ds.indexes[dim].has_duplicates
            ):
                raise ValueError(
                    f"{gmsl_file}: {dim} coordinates must be nonempty and unique."
                )
        if reference is None:
            reference = ds
        elif not np.array_equal(
            ds["sample"].values, reference["sample"].values
        ) or not np.array_equal(ds["year"].values, reference["year"].values):
            raise ValueError(
                "Every projection file must have identical sample and year coordinates."
            )
        for budget in ds["budget_term"].values.tolist():
            for region in ds["source_region"].values.tolist():
                pair = (str(budget), str(region))
                if pair in seen:
                    raise ValueError(
                        f"Duplicate budget/source pair {pair}; overlapping projections would be counted twice."
                    )
                seen.add(pair)
        combo_datasets.append(ds.stack(combo=("budget_term", "source_region")))

    if not combo_datasets:
        raise ValueError("At least one projection file is required.")
    return xr.concat(combo_datasets, dim="combo", join="exact")


def write_localized_projections(
    rsl,
    site_ids,
    site_lats,
    site_lons,
    scenario,
    baseyear,
    budget_term,
    targyears,
    output_path,
    sample_ids=None,
    response="rsl",
    source_regions=(),
):
    # Define the missing value for the netCDF files
    nc_missing_value = np.nan  # np.iinfo(np.int16).min

    # Create the xarray data structures for the localized projections
    ncvar_attributes = {
        "description": f"Local {response.upper()} contributions from FACTS2 regional GRD fingerprints",
        "history": "Created " + time.ctime(time.time()),
        "source": "FACTS2: facts-grd (Bellas-Manley fingerprints; Marshall module structure)",
        "scenario": scenario,
        "baseyear": baseyear,
        "budget_term": budget_term,
        "response": response,
        "source_regions": ",".join(source_regions),
    }

    (nsamps, _nyears, _nregions) = rsl.shape
    variable = "vertical_land_motion" if response == "vlm" else "sea_level_change"
    if sample_ids is None:
        sample_ids = np.arange(nsamps)
    rsl_out = xr.Dataset(
        {
            variable: (
                ("samples", "years", "locations"),
                rsl,
                {"units": "mm", "missing_value": nc_missing_value, "positive": "up"},
            ),
            "lat": (("locations"), site_lats),
            "lon": (("locations"), site_lons),
        },
        coords={
            "samples": sample_ids,
            "years": targyears,
            "locations": site_ids,
        },
        attrs=ncvar_attributes,
    )

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    rsl_out.to_netcdf(
        output_path,
        encoding={
            variable: {
                "dtype": "f4",
                "zlib": True,
                "complevel": 4,
                "_FillValue": nc_missing_value,
            }
        },
    )
