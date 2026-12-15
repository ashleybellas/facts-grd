# Review and publish this draft

The GitHub version of `ashleybellas/facts-grd` was still the module template at
base commit `70ea07a3190f654156138eb8d44572c3cc66fc10`. This draft was prepared
on a separate branch, `feature/imbie-gtng-fingerprints`. Your Mac's possible
local checkout was not inspected or changed.

Keeping the existing repository name is sufficient; the module has been
adapted from Emma's prototype while preserving your repository's history.
The source ZIP is a review copy without a `.git` directory or virtual
environment. The accompanying Git patch applies the complete change,
including the compressed real-data test fixture.

To avoid overwriting any uncommitted Mac changes, apply the patch in a fresh
clone rather than copying the ZIP over an uncertain working checkout:

```sh
git clone https://github.com/ashleybellas/facts-grd.git facts-grd-review
cd facts-grd-review
git switch -c feature/imbie-gtng-fingerprints
git am /path/to/facts-grd-imbie-gtng.patch
uv sync --extra prepare
uv run pytest -q
```

When ready to publish the review branch:

```sh
git push -u origin feature/imbie-gtng-fingerprints
```

Then open a draft pull request against `main`. If the remote template has
changed since the base commit, review any patch conflict instead of replacing
the remote's files wholesale.

## Validation and remaining inputs

- 24 tests pass on both Python 3.11 and Python 3.12.
- Wheel and source-distribution builds pass; the default 44-source YAML map is
  included in the wheel. Lint and formatting checks pass.
- The real supplied glacier-region-19 file matches the original expansion
  method to an absolute tolerance of 1e-15 metres on the expanded grid.
- Full 44-source localization is tested with synthetic dimensionless grids;
  the other 43 real totals files were not provided.
- Actual production mass-conservation normalization cannot be reproduced here
  until the original helper and its mask dependencies are supplied.
- Docker is unavailable in this execution environment, so the container build
  has not been executed here.

The draft does not merge into main or publish a container image or data archive.
Use the repository's branch and pull-request views for current GitHub publication
status. The module's production NetCDF fingerprint archive and DOI still need
to be prepared from the complete inputs.
