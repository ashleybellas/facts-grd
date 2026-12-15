import gzip
from pathlib import Path

import numpy as np
import pytest
import xarray as xr


@pytest.fixture
def sample_totals(tmp_path):
    source = (
        Path(__file__).parent
        / "data"
        / "totals.glaciers_19_subantarctic_antarctic_islands.gz"
    )
    target = tmp_path / "totals.glaciers_19_subantarctic_antarctic_islands"
    target.write_bytes(gzip.decompress(source.read_bytes()))
    return target


def make_projection(
    path, budget, sources, values=None, samples=(17, 42), years=(2005, 2030, 2100)
):
    if values is None:
        values = np.ones((len(samples), len(years), 1, len(sources)))
    ds = xr.Dataset(
        {
            "sea_level_change": (
                ("sample", "year", "budget_term", "source_region"),
                values,
                {"units": "mm"},
            )
        },
        coords={
            "sample": list(samples),
            "year": list(years),
            "budget_term": [budget],
            "source_region": sources,
        },
    )
    ds.to_netcdf(path)
    return path


def make_fingerprint(path, budget, source, factor=1.0, units="1"):
    lat = [-90.0, 0.0, 90.0]
    lon = [0.0, 120.0, 240.0, 360.0]
    field = np.full((3, 4), factor)
    ds = xr.Dataset(
        {
            "fp": (("lat", "lon"), field, {"units": units}),
            "fp_gsl": (("lat", "lon"), field + 2.0, {"units": units}),
            "fp_vlm": (("lat", "lon"), np.full_like(field, 2.0), {"units": units}),
        },
        coords={"lat": lat, "lon": lon},
        attrs={"budget_term": budget, "source_region": source},
    )
    ds.to_netcdf(path)
    return path
