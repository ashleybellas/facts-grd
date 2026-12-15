# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Marshall-style FACTS2 localization for 18 AIS basins, 7 GrIS basins and 19
  glacier regions, with full budget/source keys.
- Explicit Fortran totals-to-NetCDF preparation using Bellas-Manley's expansion
  method and original mass-conservation helper.
- RSL, GSL and upward-positive VLM fingerprints in mm/mm and a default RSL CLI.
- Checks for projection units, matching sample/year coordinates, duplicate
  sources, correct budget/source lookup and periodic longitude interpolation.
- Scientific-method comparison against the supplied real region-19 totals file.
- Bundled supplied mass-conservation calculation with original methodological
  notes, an explicit JPL mask NetCDF input and mask/helper provenance hashes.
- Regression comparisons against the supplied RSL/GSL/VLM computation blocks
  and the original JPL mask interpolation and threshold.
