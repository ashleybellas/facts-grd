from pathlib import Path

import numpy as np
import pytest
import xarray as xr
from click.testing import CliRunner
from conftest import make_fingerprint, make_projection

from facts_grd.catalog import CASES, fingerprint_map
from facts_grd.cli import main
from facts_grd.io import read_gmsl_projections, read_map_file
from facts_grd.service import AssignFP, find_fingerprint_file, run_fingerprinting


def test_catalog_and_packaged_map_cover_exactly_44_sources():
    import facts_grd
    from facts_grd.catalog import AIS_SOURCES, GLACIER_SOURCES, GRIS_SOURCES

    assert (len(AIS_SOURCES), len(GRIS_SOURCES), len(GLACIER_SOURCES)) == (18, 7, 19)
    assert len(CASES) == len({case.case_name for case in CASES}) == 44
    assert sum(case.source_region == "10_north_asia" for case in CASES) == 1
    assert not any(case.source_region.startswith("20_") for case in CASES)
    assert (
        read_map_file(Path(facts_grd.__file__).with_name("fingerprintmap.yml"))
        == fingerprint_map()
    )
    for case in CASES:
        assert case.case_name.split("_", 1) == [case.budget_term, case.source_region]


def test_budget_and_source_are_both_used_for_lookup(tmp_path):
    mapping = {
        "ais": {"same": {"fingerprint": "FPRINT/antarctica.nc"}},
        "gris": {"same": {"fingerprint": "FPRINT/greenland.nc"}},
    }
    assert find_fingerprint_file(mapping, "same", tmp_path, "gris") == str(
        tmp_path / "greenland.nc"
    )
    assert find_fingerprint_file(mapping, "same", tmp_path, "glaciers") is None


@pytest.mark.parametrize(
    "response,expected", [("rsl", 1.0), ("gsl", 3.0), ("vlm", 2.0)]
)
def test_dimensionless_fingerprint_has_no_extra_factor_1000(
    tmp_path, response, expected
):
    file = make_fingerprint(tmp_path / "fp.nc", "ais", "A-Ap")
    result = AssignFP(
        file,
        [0.0, 45.0],
        [-74.0, 286.0],
        response=response,
        expected_budget="ais",
        expected_source="A-Ap",
    )
    np.testing.assert_allclose(result, expected)


def test_legacy_metre_fingerprints_are_rejected(tmp_path):
    file = make_fingerprint(tmp_path / "fp.nc", "ais", "A-Ap", units="m per mm GMSL")
    with pytest.raises(ValueError, match="dimensionless"):
        AssignFP(file, [0.0], [0.0])


def test_incorrect_fingerprint_identity_is_rejected(tmp_path):
    file = make_fingerprint(tmp_path / "fp.nc", "gris", "NO")
    with pytest.raises(ValueError, match="budget_term metadata"):
        AssignFP(file, [0.0], [0.0], expected_budget="ais")


def test_interpolation_is_periodic_at_longitude_seam(tmp_path):
    file = tmp_path / "fp.nc"
    lat = np.array([-90.0, 0.0, 90.0])
    lon = np.arange(0.0, 360.0, 30.0)
    field = np.cos(np.deg2rad(lon))[None, :] + lat[:, None] / 90.0
    xr.Dataset(
        {"fp": (("lat", "lon"), field, {"units": "1"})}, coords={"lat": lat, "lon": lon}
    ).to_netcdf(file)
    result = AssignFP(file, np.zeros(6), [-1.0, 359.0, 0.0, 360.0, -180.0, 180.0])
    np.testing.assert_allclose(result[::2], result[1::2])
    np.testing.assert_allclose(result[[2, 4]], [1.0, -1.0])


def test_all_44_mapping_entries_localize_and_preserve_sample_ids(tmp_path):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    locations = tmp_path / "locations.lst"
    locations.write_text("New_York\t12\t40.70\t-74.01\nSydney\t14\t-33.87\t151.21\n")
    case_factors = {}
    for i, case in enumerate(CASES, 1):
        factor = i / 10.0
        case_factors[case.case_name] = factor
        make_fingerprint(
            inputs / case.fingerprint_filename,
            case.budget_term,
            case.source_region,
            factor,
        )
    import facts_grd

    for budget in ("ais", "gris", "glaciers"):
        cases = [case for case in CASES if case.budget_term == budget]
        global_file = make_projection(
            tmp_path / (budget + ".nc"), budget, [case.source_region for case in cases]
        )
        output = tmp_path / (budget + "_rsl.nc")
        run_fingerprinting(
            locations,
            1,
            [global_file],
            Path(facts_grd.__file__).with_name("fingerprintmap.yml"),
            inputs,
            output,
            "ssp245",
            2005,
        )
        with xr.open_dataset(output) as ds:
            np.testing.assert_allclose(
                ds.sea_level_change,
                sum(case_factors[c.case_name] for c in cases),
                rtol=1.0e-6,
            )
            np.testing.assert_array_equal(ds.samples, [17, 42])
            np.testing.assert_array_equal(ds.locations, [12, 14])
            assert ds.attrs["budget_term"] == budget
            assert ds.attrs["response"] == "rsl"
            assert ds.sea_level_change.attrs["units"] == "mm"


@pytest.mark.parametrize(
    "response,variable,expected",
    [("gsl", "sea_level_change", 3.0), ("vlm", "vertical_land_motion", 2.0)],
)
def test_cli_response_selection(tmp_path, response, variable, expected):
    case = CASES[0]
    make_fingerprint(
        tmp_path / case.fingerprint_filename, case.budget_term, case.source_region
    )
    global_file = make_projection(tmp_path / "gmsl.nc", "ais", ["A-Ap"])
    locations = tmp_path / "sites.lst"
    locations.write_text("site\t1\t0\t0\n")
    output = tmp_path / "localized.nc"
    result = CliRunner().invoke(
        main,
        [
            "--location-file",
            str(locations),
            "--projection-files",
            str(global_file),
            "--fingerprint-dir",
            str(tmp_path),
            "--output-lslr-file",
            str(output),
            "--scenario",
            "ssp245",
            "--baseyear",
            "2005",
            "--response",
            response,
        ],
    )
    assert result.exit_code == 0, result.output
    with xr.open_dataset(output) as ds:
        np.testing.assert_allclose(ds[variable], expected)
        assert ds.attrs["response"] == response


def test_overlapping_sources_are_rejected(tmp_path):
    p1 = make_projection(tmp_path / "p1.nc", "ais", ["A-Ap"])
    p2 = make_projection(tmp_path / "p2.nc", "ais", ["A-Ap"])
    with pytest.raises(ValueError, match="counted twice"):
        read_gmsl_projections([p1, p2])


def test_different_sample_coordinates_are_rejected(tmp_path):
    p1 = make_projection(tmp_path / "p1.nc", "ais", ["A-Ap"])
    p2 = make_projection(tmp_path / "p2.nc", "ais", ["Ap-B"], samples=(9, 42))
    with pytest.raises(ValueError, match="identical sample and year"):
        read_gmsl_projections([p1, p2])


def test_projection_units_are_checked(tmp_path):
    path = make_projection(tmp_path / "gmsl.nc", "ais", ["A-Ap"])
    with xr.open_dataset(path) as source:
        ds = source.load()
    ds.sea_level_change.attrs["units"] = "m"
    ds.to_netcdf(path)
    with pytest.raises(ValueError, match="units mm"):
        read_gmsl_projections([path])
