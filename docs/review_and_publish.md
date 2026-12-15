# Review this draft

The implementation is available in
[draft pull request #1](https://github.com/ashleybellas/facts-grd/pull/1), on
`feature/imbie-gtng-fingerprints`. Your Mac's possible local checkout was not
inspected or changed. Keeping the existing repository name is sufficient;
the module adapts Emma's prototype while preserving your repository's history.

Review or run it in a fresh checkout:

```sh
git clone --branch feature/imbie-gtng-fingerprints https://github.com/ashleybellas/facts-grd.git facts-grd-review
cd facts-grd-review
uv sync --extra prepare
uv run pytest -q
```

## Validation and remaining inputs

- 34 tests pass on both Python 3.11 and Python 3.12.
- Wheel and source-distribution builds pass; the default 44-source YAML map is
  included in the wheel. Lint and formatting checks pass.
- The real supplied glacier-region-19 file matches the original expansion
  method to an absolute tolerance of 1e-15 metres on the expanded grid.
- Prepared RSL, GSL and VLM match the actual computation blocks in the supplied
  plotting scripts to 1e-12 mm/mm, using synthetic load histories and a mask.
- The bundled mass-conservation routine matches the supplied helper exactly.
  Mask interpolation, inversion, extrapolation and threshold match the original
  mask helper on a synthetic dataset.
- Full 44-source localization is tested with synthetic dimensionless grids;
  the other 43 real totals files were not provided.
- Production normalization still needs the actual JPL mask dataset and matching
  surface-load histories. Use the preparation command in the README with your
  existing local data; the helper code itself is now included.
- Docker is unavailable in this execution environment, so the container build
  has not been executed here.

The draft does not merge into main or publish a container image or data archive.
Use the repository's branch and pull-request views for current GitHub publication
status. The module's production NetCDF fingerprint archive and DOI still need
to be prepared from the complete inputs.
