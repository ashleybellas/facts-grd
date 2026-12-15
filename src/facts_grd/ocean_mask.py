"""Portable JPL mask reader following LoadPresentDayJPLOceanMask.

The reference uses a binary land_mask on a regular lat/lon grid: invert it,
interpolate with RegularGridInterpolator (including the same extrapolation
at coordinate edges), then threshold at >0.5. The NetCDF path is an explicit
input instead of a private absolute path.
"""

import hashlib
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.interpolate import RegularGridInterpolator


class JPLOceanMask:
    def __init__(self, filename, variable="land_mask", kind="land"):
        if kind not in ("land", "ocean"):
            raise ValueError("Mask kind must be land or ocean.")
        self.filename = Path(filename)
        self.variable = variable
        self.kind = kind
        self.sha256 = hashlib.sha256(self.filename.read_bytes()).hexdigest()
        with xr.open_dataset(self.filename) as datafile:
            lat = datafile["lat"].values
            lon = datafile["lon"].values
            field = datafile[variable]
            if set(field.dims) != {"lat", "lon"} or lat.ndim != 1 or lon.ndim != 1:
                raise ValueError(
                    "The JPL mask must have one-dimensional lat/lon coordinates and a two-dimensional mask."
                )
            values = field.transpose("lat", "lon").values.copy()
        if not np.all(np.isfinite(values)) or not np.all(np.isin(values, [0, 1])):
            raise ValueError("The JPL mask must contain finite binary values 0 and 1.")
        if (
            not np.all(np.isfinite(lat))
            or not np.all(np.isfinite(lon))
            or lat.size < 2
            or lon.size < 2
        ):
            raise ValueError(
                "Mask coordinates must be finite and have at least two entries."
            )
        if lon.min() < 0.0 or lon.max() > 360.0:
            raise ValueError(
                "Use the reference JPL mask with longitudes in 0..360 degrees."
            )
        # get ocean mask from inverting land mask
        ocean_mask = np.copy(values)
        if kind == "land":
            ocean_mask[values == 0] = 1
            ocean_mask[values == 1] = 0
        # interpolate onto the desired grid
        self.interp_omask = RegularGridInterpolator(
            (lat, lon), ocean_mask, bounds_error=False, fill_value=None
        )

    def __call__(self, grid_lat, grid_lon):
        if (
            grid_lat.shape != grid_lon.shape
            or np.any(grid_lon < 0.0)
            or np.any(grid_lon > 360.0)
        ):
            raise ValueError(
                "Mask query grids must match and use longitudes in 0..360 degrees."
            )
        omaski = self.interp_omask((grid_lat, grid_lon))
        # make binary; a tie at exactly 0.5 is not ocean in the original helper
        omaski[omaski > 0.5] = 1
        omaski[omaski <= 0.5] = 0
        if not np.all(np.isfinite(omaski)) or not np.any(omaski):
            raise ValueError(
                "The interpolated mask must be finite and contain ocean cells."
            )
        return omaski
