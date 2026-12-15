from pathlib import Path

import dask.array as da
import numpy as np
import xarray as xr
from scipy import interpolate as interp

from facts_grd.io import (
    ReadLocationFile,
    read_gmsl_projections,
    read_map_file,
    write_localized_projections,
)


def run_fingerprinting(
    location_file,
    chunksize,
    projection_files,
    grd_fingerprint_map_file,
    fingerprint_dir,
    output_lslr_file,
    scenario,
    baseyear,
    response="rsl",
):

    # Load the region -> fingerprint-file mapping, and all GMSL projection
    # files into a single dataset with a (budget_term, source_region)
    # MultiIndex 'combo' dimension.
    grd_fp_dict = read_map_file(grd_fp_map_file=grd_fingerprint_map_file)
    gmsl_ds = read_gmsl_projections(projection_files)
    check_single_budget_term(gmsl_ds.indexes["combo"].get_level_values("budget_term"))

    # Read location file
    (_, site_ids, site_lats, site_lons) = ReadLocationFile(location_file=location_file)

    # Make dict of rsl projections, keyed by budget_term
    rsl_dict, targyears = scale_projections_by_fingerprint(
        gmsl_ds=gmsl_ds,
        grd_fp_dict=grd_fp_dict,
        fingerprint_dir=fingerprint_dir,
        site_lats=site_lats,
        site_lons=site_lons,
        chunksize=chunksize,
        response=response,
    )

    for budget_term, rsl in rsl_dict.items():
        if len(rsl):
            print(budget_term)
            write_localized_projections(
                rsl=rsl,
                site_ids=site_ids,
                site_lats=site_lats,
                site_lons=site_lons,
                scenario=scenario,
                baseyear=baseyear,
                budget_term=budget_term,
                targyears=targyears,
                output_path=output_lslr_file,
                sample_ids=gmsl_ds["sample"].values,
                response=response,
                source_regions=sorted(set(gmsl_ds["source_region"].values.tolist())),
            )


def check_single_budget_term(budget_terms):
    # Each run localizes one budget term and writes it to --output-lslr-file;
    # with more than one, each would overwrite the last.
    found = sorted(set(budget_terms))
    if len(found) > 1:
        raise ValueError(
            f"Projection files contain multiple budget terms {found}. "
            "grd-fingerprinting must be run once per budget term."
        )


def find_fingerprint_file(
    grd_fp_dict, source_region, fingerprint_dir, budget_term=None
):
    # grd_fp_dict is nested budget_category -> source_region -> {"fingerprint": path}.
    # Select the budget term as well as the source key; the yml's
    # fingerprint paths are of the form "FPRINT/<file>.nc", so swap the
    # "FPRINT" prefix for the actual --fingerprint-dir.
    if budget_term is None:
        raise ValueError(
            "Fingerprint lookup requires both budget_term and source_region."
        )
    for regions in [grd_fp_dict.get(budget_term, {})]:
        if source_region in regions:
            relative = regions[source_region]["fingerprint"]
            if not relative.startswith("FPRINT/"):
                raise ValueError("Fingerprint map paths must start with FPRINT/.")
            suffix = Path(relative[len("FPRINT/") :])
            if suffix.is_absolute() or ".." in suffix.parts:
                raise ValueError(
                    "Fingerprint map paths must stay inside fingerprint-dir."
                )
            return str(Path(fingerprint_dir) / suffix)

    return None


def scale_projections_by_fingerprint(
    gmsl_ds,
    grd_fp_dict,
    fingerprint_dir,
    site_lats,
    site_lons,
    chunksize,
    response="rsl",
):
    # Initialize the dictionary to store the scaled and summed projections,
    # accumulated per budget_term across all of its source_regions.
    if response not in ("rsl", "gsl", "vlm"):
        raise ValueError("response must be rsl, gsl or vlm.")
    if chunksize is None:
        chunksize = 50
    if chunksize < 1:
        raise ValueError("chunksize must be positive.")
    scaled_dict = {}

    targyears = gmsl_ds["year"].values

    # Loop over every distinct (budget_term, source_region) pair present in
    # the GMSL projections.
    combos = sorted(set(gmsl_ds.indexes["combo"].tolist()))
    for budget_term, source_region in combos:
        # Look up this source_region's fingerprint file in the map; skip any
        # source_region with no matching entry (an error, rather than a silent omission).
        fp_filename = find_fingerprint_file(
            grd_fp_dict, source_region, fingerprint_dir, budget_term
        )
        if fp_filename is None:
            raise ValueError(
                f"Source region {source_region} for budget {budget_term} has no matching entry in the fingerprint map."
            )

        print(source_region + ": " + budget_term + " -> " + fp_filename)

        # Load the fingerprint for that region
        regionfp = da.array(
            AssignFP(
                fp_filename,
                site_lats,
                site_lons,
                response=response,
                expected_budget=budget_term,
                expected_source=source_region,
            )
        )
        regionfp = regionfp.rechunk(chunksize)

        # Select this budget_term/source_region's sea level change samples
        samps = (
            gmsl_ds["sea_level_change"]
            .sel(combo=(budget_term, source_region))
            .transpose("sample", "year")
        )

        # Scale the projection by the fingerprint
        # NOT SURE WHY NP CONVERSIONS HERE ARE NEEDED, IT WORKED IN OTHER MODULES WITHOUT
        local_sl = np.multiply.outer(samps.values, np.array(regionfp))

        # Add the resulting scaled projection to the array for this
        # budget_term, summing contributions across all of its source_regions.
        if len(scaled_dict.setdefault(budget_term, [])):
            scaled_dict[budget_term] += local_sl
        else:
            scaled_dict[budget_term] = local_sl

    return scaled_dict, targyears


def AssignFP(
    fp_filename,
    qlats,
    qlons,
    response="rsl",
    expected_budget=None,
    expected_source=None,
):
    ## Open this region's fingerprint file directly
    variable = {"rsl": "fp", "gsl": "fp_gsl", "vlm": "fp_vlm"}[response]
    with xr.open_dataset(fp_filename) as fp_ds:
        if variable not in fp_ds:
            raise ValueError(
                f"{fp_filename} has no {response} fingerprint ({variable})."
            )
        if fp_ds[variable].attrs.get("units") not in ("1", "mm/mm", "dimensionless"):
            raise ValueError(
                f"{fp_filename}: {variable} must be dimensionless mm/mm; run facts-grd-prepare."
            )
        for key, expected in [
            ("budget_term", expected_budget),
            ("source_region", expected_source),
        ]:
            if expected is not None and fp_ds.attrs.get(key) != expected:
                raise ValueError(
                    f"{fp_filename}: {key} metadata does not match {expected}."
                )
        fp = fp_ds[variable].transpose("lat", "lon").values
        fp_lats = fp_ds["lat"].values
        fp_lons = fp_ds["lon"].values

    qlats = np.asarray(qlats, dtype=float)
    qlons = np.asarray(qlons, dtype=float)
    if (
        qlats.shape != qlons.shape
        or not np.all(np.isfinite(qlats))
        or not np.all(np.isfinite(qlons))
    ):
        raise ValueError("Location latitude/longitude arrays must match and be finite.")
    if (
        not np.all(np.isfinite(fp))
        or not np.all(np.isfinite(fp_lats))
        or not np.all(np.isfinite(fp_lons))
    ):
        raise ValueError(f"{fp_filename}: fingerprint grid contains non-finite values.")

    # Interpolate the fingerprint to these locations
    lat_sort = np.argsort(fp_lats)
    fp_lats = fp_lats[lat_sort]
    fp = fp[lat_sort, :]
    # Make the longitude seam periodic even when a grid omits its duplicate 360-degree column.
    fp_lons = np.mod(fp_lons, 360.0)
    lon_sort = np.argsort(fp_lons, kind="stable")
    fp_lons = fp_lons[lon_sort]
    fp = fp[:, lon_sort]
    unique, first = np.unique(fp_lons, return_index=True)
    for j in range(fp_lons.size):
        k = np.searchsorted(unique, fp_lons[j])
        if not np.allclose(fp[:, j], fp[:, first[k]], rtol=1.0e-6, atol=1.0e-10):
            raise ValueError(f"{fp_filename}: duplicate longitude columns disagree.")
    fp_lons, fp = unique, fp[:, first]
    if fp_lats.size < 2 or fp_lons.size < 2 or np.any(np.diff(fp_lats) <= 0):
        raise ValueError(
            f"{fp_filename}: grid coordinates must be distinct and increasing after sorting."
        )
    if np.any(qlats < fp_lats[0]) or np.any(qlats > fp_lats[-1]):
        raise ValueError("A requested latitude lies outside the fingerprint grid.")
    fp_lons = np.concatenate(([fp_lons[-1] - 360.0], fp_lons, [fp_lons[0] + 360.0]))
    fp = np.concatenate((fp[:, -1:], fp, fp[:, :1]), axis=1)
    fp_interp = interp.RectBivariateSpline(fp_lats, fp_lons, fp, kx=1, ky=1)
    # fp is already mm of local change per mm GMSL. No additional factor of 1000.
    fp_sites = fp_interp.ev(qlats, np.mod(qlons, 360))

    return fp_sites
