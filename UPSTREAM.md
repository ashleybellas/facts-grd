# Upstream provenance

This module adapts Emma Marshall's `prototype` implementation of
https://github.com/fact-sealevel/grd-fingerprint at commit
`674d284cc24a22bd5cff17aeb7ae63f3fafef835`.

The `cli.py`, `io.py`, and `service.py` organization and the workflow of reading
GMSL projections, selecting a regional fingerprint, interpolating to sites,
scaling projections, and summing within a budget term follow that implementation.
Original methodological comments are retained where the corresponding code is
used. The original integration guide is at
https://github.com/fact-sealevel/grd-fingerprint/blob/prototype/wiring_a_gmsl_module.md.

Ashley Bellas-Manley supplied the 44 regional loads, Fortran GRD response files,
and RSL/GSL/VLM expansion method. This adaptation adds their source catalog,
an explicit preparation step, dimensionless mm/mm fingerprints, and budget-aware
lookup. The preparation step bundles her supplied `ComputeEustaticSeaLevel`
calculation, retaining its original method, notes and comments. Its mask-loader
dependency is injected explicitly, and the portable JPL mask reader retains the
original inversion, interpolation and threshold. The actual JPL mask NetCDF is
an external preparation input.

The Gaussian-weight implementation retains the Swenson/Sutterley/Jekeli notes
and Ashley's degree-zero normalization as supplied in `gauss_weights.py`.
