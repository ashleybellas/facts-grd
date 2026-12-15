import numpy as np
import pyshtools as pysh
import pytest
import xarray as xr
from click.testing import CliRunner
from conftest import make_ocean_mask, make_unit_loading

from facts_grd.catalog import CASES_BY_NAME
from facts_grd.gauss_weights import gauss_weights
from facts_grd.ocean_mask import JPLOceanMask
from facts_grd.prepare import expand_totals, main, prepare_fingerprint, read_totals


def test_sample_totals_columns_and_epochs(sample_totals):
    epochs, coefficients = read_totals(sample_totals)
    np.testing.assert_array_equal(epochs, [1, 2, 3])
    assert coefficients.shape == (3, 3, 2, 101, 101)
    assert np.count_nonzero(coefficients[0]) == 0
    assert coefficients[1, 0, 0, 2, 1] == 0.56271e-11
    assert coefficients[1, 1, 0, 1, 0] == -0.42868e-10
    assert coefficients[1, 2, 0, 1, 0] == -0.29855e-10


def test_truncated_totals_is_not_accepted(sample_totals, tmp_path):
    path = tmp_path / "totals.incomplete"
    path.write_text(sample_totals.read_text()[:-200])
    with pytest.raises(ValueError, match="incomplete"):
        read_totals(path)


def test_fortran_d_exponents_are_accepted(sample_totals, tmp_path):
    path = tmp_path / "totals.double"
    path.write_text(sample_totals.read_text().replace("E", "D"))
    np.testing.assert_array_equal(read_totals(path)[1], read_totals(sample_totals)[1])


def reference_expansion(filename):
    # Literal numerical method from Ashley's previous plotting code, including
    # its original column parsing and selected nt=1 (the second epoch).
    with open(filename) as stream:
        f0 = stream.readlines()
    lmax = 101
    Cg = np.zeros((3, lmax, lmax))
    Sg = np.zeros_like(Cg)
    Cvz = np.zeros_like(Cg)
    Svz = np.zeros_like(Cg)
    kk = 0
    for ii in range(3):
        kk += 2
        t = int(f0[kk].split("=")[1]) - 1
        kk += 1
        for nn in range(lmax * (lmax + 1) // 2):
            row = f0[kk].split("   ")
            l = int(row[1])
            m = int(row[2])
            Cg[t, l, m] = row[3]
            Sg[t, l, m] = row[4]
            Cvz[t, l, m] = row[5]
            Svz[t, l, m] = row[6]
            kk += 1
    Cg[:, 2, 1] *= 2.06865
    Sg[:, 2, 1] *= 2.06865
    wl = gauss_weights(hw=300, LMAX=100, CUTOFF=1e-5)
    for ll in range(lmax):
        Cg[:, ll, :] *= wl[ll]
        Sg[:, ll, :] *= wl[ll]
        Cvz[:, ll, :] *= wl[ll]
        Svz[:, ll, :] *= wl[ll]
    Yg = np.array([Cg[1], Sg[1]])
    Yvz = np.array([Cvz[1], Svz[1]])
    g = pysh.SHCoeffs.from_array(Yg, csphase=1).expand()
    v = pysh.SHCoeffs.from_array(Yvz, csphase=1).expand()
    return 6371.0e3 * g.data, 6371.0e3 * v.data, g.lats(), g.lons()


def test_real_sample_matches_original_expansion(sample_totals):
    actual = expand_totals(sample_totals)
    expected = reference_expansion(sample_totals)
    for a, e in zip(actual[1:], expected):
        np.testing.assert_allclose(a, e, rtol=0.0, atol=1.0e-15)


def test_preparation_mass_offset_and_mm_ratio(sample_totals, tmp_path):
    load = make_unit_loading(tmp_path / "load.npz")
    mask = JPLOceanMask(make_ocean_mask(tmp_path / "mask.nc"))
    case = CASES_BY_NAME["glaciers_19_subantarctic_antarctic_islands"]
    dataset = prepare_fingerprint(sample_totals, load, case, mask)
    np.testing.assert_allclose(
        dataset.fp, dataset.fp_gsl - dataset.fp_vlm, rtol=0.0, atol=1.0e-14
    )
    grid_lon, grid_lat = np.meshgrid(dataset.lon.values, dataset.lat.values)
    weights = np.cos(np.deg2rad(grid_lat)) * mask(grid_lat, grid_lon)
    # Retain the original helper's full rectangular grid, including the 360-degree column.
    mean = np.sum(dataset.fp.values * weights) / np.sum(weights)
    np.testing.assert_allclose(mean, 1.0, atol=1.0e-12)
    assert dataset.fp.attrs["units"] == "1"
    assert dataset.attrs["source_region"] == case.source_region
    assert dataset.attrs["fortran_epoch"] == 2
    assert len(dataset.attrs["mass_conservation_helper_sha256"]) == 64


def test_prepare_requires_ocean_mask_file(sample_totals, tmp_path):
    case = CASES_BY_NAME["glaciers_19_subantarctic_antarctic_islands"]
    loading = tmp_path / "loads"
    loading.mkdir()
    make_unit_loading(loading / case.load_filename)
    output = tmp_path / "prepared"
    result = CliRunner().invoke(
        main,
        [
            "--totals-dir",
            str(sample_totals.parent),
            "--loading-dir",
            str(loading),
            "--output-dir",
            str(output),
            "--case",
            case.case_name,
        ],
    )
    assert result.exit_code != 0
    assert "--ocean-mask-file" in result.output
    assert not output.exists()


def test_prepare_cli_writes_all_fields_and_provenance(sample_totals, tmp_path):
    case = CASES_BY_NAME["glaciers_19_subantarctic_antarctic_islands"]
    loading = tmp_path / "loads"
    loading.mkdir()
    make_unit_loading(loading / case.load_filename)
    mask_file = make_ocean_mask(tmp_path / "mask.nc")
    output = tmp_path / "prepared"
    result = CliRunner().invoke(
        main,
        [
            "--totals-dir",
            str(sample_totals.parent),
            "--loading-dir",
            str(loading),
            "--ocean-mask-file",
            str(mask_file),
            "--output-dir",
            str(output),
            "--case",
            case.case_name,
        ],
    )
    assert result.exit_code == 0, result.output
    with xr.open_dataset(output / case.fingerprint_filename) as dataset:
        assert set(dataset.data_vars) == {"fp", "fp_gsl", "fp_vlm"}
        np.testing.assert_allclose(
            dataset.fp, dataset.fp_gsl - dataset.fp_vlm, atol=1.0e-14
        )
        assert dataset.attrs["source_region"] == case.source_region
        for field in [
            "source_totals_sha256",
            "mass_conservation_helper_sha256",
            "ocean_mask_sha256",
        ]:
            assert len(dataset.attrs[field]) == 64
        assert dataset.attrs["ocean_mask_filename"] == mask_file.name
        assert dataset.attrs["ocean_mask_variable"] == "land_mask"
        assert all(dataset[name].attrs["units"] == "1" for name in dataset.data_vars)
    assert case.case_name in result.output
    assert (output / "prepared_cases.csv").exists()


def test_two_mm_epoch_cannot_be_mislabeled_as_one_mm(sample_totals, tmp_path):
    case = CASES_BY_NAME["glaciers_19_subantarctic_antarctic_islands"]
    with pytest.raises(ValueError, match="1 mm fingerprints require epoch_index=1"):
        prepare_fingerprint(
            sample_totals, tmp_path / "load.npz", case, lambda *args: 0.0, epoch_index=2
        )
