import ast
import importlib.util
import sys
import types
from pathlib import Path

import numpy as np
import pyshtools as pysh
import pytest
import xarray as xr
from conftest import make_ocean_mask, make_unit_loading

from facts_grd.catalog import CASES_BY_NAME
from facts_grd.eustatic import ComputeEustaticSeaLevel
from facts_grd.gauss_weights import gauss_weights
from facts_grd.ocean_mask import JPLOceanMask
from facts_grd.prepare import prepare_fingerprint

REFERENCE = Path(__file__).parent / "reference"


def load_reference(path):
    spec = importlib.util.spec_from_file_location("reference_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def original_eustatic(monkeypatch):
    dependency = types.ModuleType("fun_LoadPresentDayJPLOceanMask")
    dependency.LoadPresentDayJPLOceanMask = lambda *args: None
    monkeypatch.setitem(sys.modules, "fun_LoadPresentDayJPLOceanMask", dependency)
    original_path = list(sys.path)
    try:
        module = load_reference(REFERENCE / "fun_ComputeEustaticSeaLevel.py")
    finally:
        sys.path[:] = original_path

    def bind(mask_loader):
        module.LoadPresentDayJPLOceanMask = mask_loader
        return module.ComputeEustaticSeaLevel

    return bind


def test_mask_matches_original_interpolation_and_threshold(tmp_path):
    filename = make_ocean_mask(tmp_path / "mask.nc")
    loader = JPLOceanMask(filename)
    with xr.open_dataset(filename) as data:
        source = data.load()
    reference = load_reference(REFERENCE / "fun_LoadPresentDayJPLOceanMask.py")
    reference.xr = types.SimpleNamespace(open_dataset=lambda path: source)
    lon, lat = np.meshgrid(np.linspace(0.0, 360.0, 41), np.linspace(90.0, -90.0, 23))
    # Includes the same edge extrapolation beyond mask-cell centers as the supplied helper.
    expected = reference.LoadPresentDayJPLOceanMask(lat, lon)
    np.testing.assert_array_equal(loader(lat, lon), expected)
    ocean_loader = JPLOceanMask(filename, variable="ocean_mask", kind="ocean")
    np.testing.assert_array_equal(ocean_loader(lat, lon), expected)


def test_mask_threshold_excludes_exact_half(tmp_path):
    path = tmp_path / "mask.nc"
    xr.Dataset(
        {"land_mask": (("lat", "lon"), [[1.0, 1.0], [0.0, 0.0]])},
        coords={"lat": [0.0, 1.0], "lon": [0.0, 360.0]},
    ).to_netcdf(path)
    mask = JPLOceanMask(path)
    np.testing.assert_array_equal(
        mask(np.array([[0.5, 0.75]]), np.array([[180.0, 180.0]])), [[0.0, 1.0]]
    )


def test_supplied_mass_formula_matches_exactly(tmp_path, original_eustatic):
    mask = JPLOceanMask(make_ocean_mask(tmp_path / "mask.nc"))
    longitude, latitude = np.meshgrid(
        np.linspace(0.0, 360.0, 41), np.linspace(90.0, -90.0, 23)
    )
    rng = np.random.default_rng(17)
    geoid = rng.normal(0.0, 0.002, longitude.shape)
    dz = rng.normal(0.0, 0.001, longitude.shape)
    load_path = make_unit_loading(tmp_path / "load.npz")
    with np.load(load_path) as load:
        expected = original_eustatic(mask)(load, geoid, dz, longitude, latitude, 1)
        actual = ComputeEustaticSeaLevel(
            load, geoid, dz, longitude, latitude, 1, ocean_mask_loader=mask
        )
    assert actual == expected


def test_static_load_remains_metres_of_ice_until_density_conversion(tmp_path):
    mask = JPLOceanMask(make_ocean_mask(tmp_path / "mask.nc"))
    longitude, latitude = np.meshgrid(
        np.linspace(0.0, 360.0, 41), np.linspace(90.0, -90.0, 23)
    )
    load_path = make_unit_loading(tmp_path / "load.npz")
    # Equal geoid/uplift remove the second term, isolating rho_i/rho_w and the median difference.
    geoid = np.full_like(longitude, 0.0017)
    with np.load(load_path) as load:
        actual = ComputeEustaticSeaLevel(
            load, geoid, geoid, longitude, latitude, 1, ocean_mask_loader=mask
        )
    np.testing.assert_allclose(actual, 0.001, rtol=0.0, atol=1.0e-18)


@pytest.mark.parametrize(
    "response,map_name",
    [("RSL", "rsl_map_mm"), ("GSL", "gsl_map_mm"), ("VLM", "vz_map_mm")],
)
def test_prepared_components_match_supplied_scripts(
    sample_totals, tmp_path, original_eustatic, response, map_name
):
    case = CASES_BY_NAME["glaciers_19_subantarctic_antarctic_islands"]
    load_path = make_unit_loading(tmp_path / case.load_filename)
    mask = JPLOceanMask(make_ocean_mask(tmp_path / "mask.nc"))
    dataset = prepare_fingerprint(sample_totals, load_path, case, mask)
    script = REFERENCE / f"run_ExpandPlot_{response}_Totals_FACTS2.py"
    tree = ast.parse(script.read_text())

    def assigns(node, name):
        return isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == name for t in node.targets
        )

    for owner in ast.walk(tree):
        body = getattr(owner, "body", None)
        if not isinstance(body, list):
            continue
        starts = [i for i, node in enumerate(body) if assigns(node, "loadfile")]
        ends = [i for i, node in enumerate(body) if assigns(node, map_name)]
        if starts and ends:
            statements = body[starts[0] : ends[0] + 1]
            break
    else:
        raise AssertionError("Could not find the original component computation block.")
    env = {
        "np": np,
        "pysh": pysh,
        "gauss_weights": gauss_weights,
        "ComputeEustaticSeaLevel": original_eustatic(mask),
        "path": str(sample_totals.parent) + "/",
        "loadpath": str(load_path.parent) + "/",
        "string1": "surfaceload_mice_1mmGMSL_",
        "casenames_loadfiles": [case.load_stem],
        "icase": 0,
        "casename": case.case_name,
    }
    # Execute only the trusted, checked-in reference arithmetic, excluding plotting.
    exec(  # noqa: S102
        compile(ast.Module(body=statements, type_ignores=[]), str(script), "exec"), env
    )
    expected = xr.DataArray(
        env[map_name],
        dims=("lat", "lon"),
        coords={"lat": env["lat"], "lon": env["lon"]},
    ).sortby("lat")
    actual = dataset[{"RSL": "fp", "GSL": "fp_gsl", "VLM": "fp_vlm"}[response]]
    np.testing.assert_allclose(actual, expected, rtol=0.0, atol=1.0e-12)
    env["loadfile"].close()


@pytest.mark.parametrize("value", [np.nan, 0.5, 2.0])
def test_nonbinary_mask_is_rejected(tmp_path, value):
    file = make_ocean_mask(tmp_path / "mask.nc")
    with xr.open_dataset(file) as source:
        dataset = source.load()
    dataset.land_mask.values[0, 0] = value
    dataset.to_netcdf(file)
    with pytest.raises(ValueError, match="finite binary"):
        JPLOceanMask(file)
