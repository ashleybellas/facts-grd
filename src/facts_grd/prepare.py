"""Prepare FACTS2 NetCDF fingerprints from Ashley's Fortran totals files.

The numerical sequence follows the supplied RSL/GSL/VLM plotting scripts.
The supplied mass-conservation calculation is bundled with the package;
the original JPL mask is provided as an explicit NetCDF input.
"""

import csv
import hashlib
import re
from datetime import UTC, datetime
from pathlib import Path

import click
import numpy as np
import xarray as xr

from facts_grd.catalog import CASES, CASES_BY_NAME
from facts_grd.eustatic import ComputeEustaticSeaLevel
from facts_grd.gauss_weights import gauss_weights
from facts_grd.ocean_mask import JPLOceanMask


def read_totals(filename, lmax=100):
    """Read all epochs and the geoid, vertical and horizontal C/S columns.

    A complete lmax=100 epoch has 5151 (degree, order) rows and six response
    coefficients. A truncated/in-progress totals file is an error.
    """
    blocks = []
    epochs = []
    current = None
    expected = [(l, m) for l in range(lmax + 1) for m in range(l + 1)]
    with open(filename) as stream:
        for line in stream:
            if not line.strip():
                continue
            match = re.fullmatch(r"\s*t\s*=\s*(\d+)\s*", line)
            if match:
                epochs.append(int(match[1]))
                current = []
                blocks.append(current)
            elif current is None:
                raise ValueError(
                    f"{filename}: coefficient data precedes the first epoch."
                )
            else:
                current.append(line.replace("D", "E").replace("d", "e").split())
    if not blocks or epochs != list(range(1, len(epochs) + 1)):
        raise ValueError(f"{filename}: expected sequential epochs starting at 1.")
    coefficients = np.zeros((len(blocks), 3, 2, lmax + 1, lmax + 1))
    for t, block in enumerate(blocks):
        if len(block) != len(expected) or any(len(row) != 8 for row in block):
            raise ValueError(
                f"{filename}: epoch {epochs[t]} is incomplete or not lmax={lmax}."
            )
        for row, (l, m) in zip(block, expected):
            if (int(row[0]), int(row[1])) != (l, m):
                raise ValueError(
                    f"{filename}: duplicate, missing or out-of-order degree/order."
                )
            coefficients[t, :, :, l, m] = np.asarray(row[2:], dtype=float).reshape(3, 2)
    if not np.all(np.isfinite(coefficients)):
        raise ValueError(f"{filename}: non-finite SH coefficients.")
    return np.asarray(epochs), coefficients


def expand_totals(filename, epoch_index=1, smoothing_km=300.0, lmax=100):
    """Expand the selected epoch to uncorrected GSL and VLM, both in metres."""
    try:
        import pyshtools as pysh
    except ImportError as exc:
        raise ImportError(
            "Preparation needs pyshtools; install facts-grd[prepare]."
        ) from exc
    epochs, coefficients = read_totals(filename, lmax=lmax)
    if not 0 <= epoch_index < len(epochs):
        raise ValueError(f"{filename}: epoch_index {epoch_index} is unavailable.")
    Yg = coefficients[epoch_index, 0].copy()
    Yvz = coefficients[epoch_index, 1].copy()

    # add back rot. pot. to get gsl from geoid (e.g., Tamisiea 2011, see Appendix)
    Yg[:, 2, 1] *= 2.06865

    # %% apply some modest smoothing (resonance caused by lmax=100)
    # smoothing radius in [km]; the supplied gauss_weights has wl[0] = 1.
    if smoothing_km < 0:
        raise ValueError("smoothing_km must not be negative.")
    if smoothing_km > 0:
        wl = gauss_weights(hw=smoothing_km, LMAX=lmax, CUTOFF=1e-5)
        Yg *= wl[None, :, None]
        Yvz *= wl[None, :, None]

    # %% SH expand
    a = 6371.0 * 1.0e3  # Earth radius (m)
    # create SHcoeff class from array data
    gsl_lm = pysh.SHCoeffs.from_array(Yg, csphase=1)
    vz_lm = pysh.SHCoeffs.from_array(Yvz, csphase=1)
    gsl_xy = gsl_lm.expand()
    vz_xy = vz_lm.expand()
    gsl_map = a * gsl_xy.data
    vz_map = a * vz_xy.data
    lat = gsl_xy.lats()
    lon = gsl_xy.lons()
    return epochs, gsl_map, vz_map, lat, lon


def prepare_fingerprint(
    totals_file,
    load_file,
    case,
    ocean_mask_loader,
    epoch_index=1,
    smoothing_km=300.0,
    lmax=100,
):
    """Return all three mm/mm responses, preserving the original normalization."""
    if epoch_index != 1:
        raise ValueError(
            "The catalog's 1 mm fingerprints require epoch_index=1 (Fortran t=2)."
        )
    epochs, gsl_map, vz_map, lat, lon = expand_totals(
        totals_file, epoch_index=epoch_index, smoothing_km=smoothing_km, lmax=lmax
    )
    grid_lon, grid_lat = np.meshgrid(lon, lat)
    with np.load(load_file) as loadfile:
        if loadfile["t"].size != len(epochs):
            raise ValueError(
                "The load history and totals file have different epoch counts."
            )
        if loadfile["load"].shape[0] != len(epochs):
            raise ValueError("Invalid loading history epoch dimension.")
        # %% compute mass conserving term
        # this ensures the difference in volume contained between the sea surface and the ocean floor is equal to the difference in water volume on land
        # gsl & dz must have units [m], and the loadfile must have units m of ice
        # for function: ComputeEustaticSeaLevel.
        c = ComputeEustaticSeaLevel(
            loadfile,
            gsl_map,
            vz_map,
            grid_lon,
            grid_lat,
            epoch_index,
            ocean_mask_loader=ocean_mask_loader,
        )
    if np.size(c) != 1 or not np.all(np.isfinite(c)):
        raise ValueError(
            "ComputeEustaticSeaLevel must return one finite metre-valued offset."
        )
    gsl_map += float(np.asarray(c).item())
    rsl_map = gsl_map - vz_map

    # convert from m per 1 mm GMSL to mm of local change per mm of GMSL
    fields = {
        "fp": rsl_map * 1.0e3,
        "fp_gsl": gsl_map * 1.0e3,
        "fp_vlm": vz_map * 1.0e3,
    }
    descriptions = {
        "fp": "relative sea level",
        "fp_gsl": "geocentric sea level",
        "fp_vlm": "vertical land motion (positive upward)",
    }
    dataset = xr.Dataset(
        {
            name: (
                ("lat", "lon"),
                array,
                {
                    "units": "1",
                    "units_description": "mm of local change per mm of GMSL",
                    "long_name": descriptions[name] + " fingerprint",
                },
            )
            for name, array in fields.items()
        },
        coords={"lat": lat, "lon": lon},
        attrs={
            "Conventions": "CF-1.8",
            "budget_term": case.budget_term,
            "source_region": case.source_region,
            "source_case": case.case_name,
            "source_totals_filename": Path(totals_file).name,
            "source_totals_sha256": hashlib.sha256(
                Path(totals_file).read_bytes()
            ).hexdigest(),
            "source_load_filename": Path(load_file).name,
            "source_load_sha256": hashlib.sha256(
                Path(load_file).read_bytes()
            ).hexdigest(),
            "load_epoch_index": epoch_index,
            "fortran_epoch": int(epochs[epoch_index]),
            "input_gmsl_mm": 1.0,
            "lmax": lmax,
            "smoothing_radius_km": smoothing_km,
            "rotational_potential_factor": 2.06865,
            "earth_radius_m": 6371.0e3,
            "mass_conservation_offset_m": float(np.asarray(c).item()),
            "mass_conservation_method": "Supplied ComputeEustaticSeaLevel: median static load and ocean-weighted GSL-VLM, metre inputs",
            "mass_conservation_helper_sha256": hashlib.sha256(
                Path(__file__).with_name("eustatic.py").read_bytes()
            ).hexdigest(),
            "loading_method": (
                "Uniform occupied Rounce cells, Gaussian-smoothed and area-normalized"
                if case.budget_term == "glaciers"
                else "Uniform IMBIE drainage-basin loading"
            ),
            "history": "Prepared " + datetime.now(UTC).isoformat(),
        },
    ).sortby("lat")
    dataset["lat"].attrs["units"] = "degrees_north"
    dataset["lon"].attrs["units"] = "degrees_east"
    return dataset


@click.command()
@click.option(
    "--totals-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
)
@click.option(
    "--loading-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
)
@click.option(
    "--ocean-mask-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="The same JPL mask NetCDF used by LoadPresentDayJPLOceanMask.",
)
@click.option(
    "--mask-variable",
    default="land_mask",
    show_default=True,
    help="Binary mask variable in the NetCDF.",
)
@click.option(
    "--mask-kind",
    type=click.Choice(["land", "ocean"]),
    default="land",
    show_default=True,
    help="Whether 1 identifies land or ocean in the source mask.",
)
@click.option(
    "--output-dir", type=click.Path(file_okay=False, path_type=Path), required=True
)
@click.option(
    "--case",
    "case_names",
    type=click.Choice(list(CASES_BY_NAME)),
    multiple=True,
    help="Prepare selected full case keys; default: all 44.",
)
@click.option(
    "--smoothing-km", type=click.FloatRange(min=0.0), default=300.0, show_default=True
)
def main(
    totals_dir,
    loading_dir,
    ocean_mask_file,
    mask_variable,
    mask_kind,
    output_dir,
    case_names,
    smoothing_km,
):
    cases = [CASES_BY_NAME[name] for name in case_names] if case_names else list(CASES)
    if len({case.case_name for case in cases}) != len(cases):
        raise click.ClickException("A case was requested more than once.")
    try:
        missing = [
            str(path)
            for case in cases
            for path in (
                totals_dir / case.totals_filename,
                loading_dir / case.load_filename,
            )
            if not path.is_file()
        ]
        if missing:
            raise FileNotFoundError(
                "Missing preparation inputs:\n" + "\n".join(missing)
            )
        ocean_mask_loader = JPLOceanMask(
            ocean_mask_file, variable=mask_variable, kind=mask_kind
        )
        output_dir.mkdir(parents=True, exist_ok=True)
        manifest = []
        for case in cases:
            dataset = prepare_fingerprint(
                totals_dir / case.totals_filename,
                loading_dir / case.load_filename,
                case,
                ocean_mask_loader,
                epoch_index=1,
                smoothing_km=smoothing_km,
            )
            dataset.attrs.update(
                {
                    "ocean_mask_filename": ocean_mask_file.name,
                    "ocean_mask_sha256": ocean_mask_loader.sha256,
                    "ocean_mask_variable": mask_variable,
                    "ocean_mask_kind": mask_kind,
                }
            )
            output_file = output_dir / case.fingerprint_filename
            dataset.to_netcdf(
                output_file,
                encoding={
                    name: {"zlib": True, "complevel": 4, "dtype": "f8"}
                    for name in dataset.data_vars
                },
            )
            manifest.append(
                {
                    "budget_term": case.budget_term,
                    "source_region": case.source_region,
                    "totals_file": case.totals_filename,
                    "load_file": case.load_filename,
                    "fingerprint_file": case.fingerprint_filename,
                }
            )
            click.echo(str(output_file))
        with (output_dir / "prepared_cases.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(manifest[0]))
            writer.writeheader()
            writer.writerows(manifest)
    except (ValueError, KeyError, FileNotFoundError, ImportError) as exc:
        raise click.ClickException(str(exc)) from exc


if __name__ == "__main__":
    main()
