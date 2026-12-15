# Fingerprint preparation and input-data provenance

## Catalog

`src/facts_grd/catalog.py` defines all 44 exact file stems and projection keys.
`src/facts_grd/fingerprintmap.yml` is the corresponding packaged map. The tests
require them to agree. The raw input is `totals.<budget_term>_<source_region>`.
The prepared input is `fprint_<budget_term>_<source_region>.nc`.

- `ais`: 18 IMBIE basins, from `A-Ap` through `K-A`.
- `gris`: **7** IMBIE basins: `NO, NW, NE, CW, CE, SW, SE`.
- `glaciers`: 19 GTN-G `long_code` keys, `01_alaska` through
  `19_subantarctic_antarctic_islands`. The two `10_north_asia` polygons are
  combined. There is no `20_antarctic_mainland` glacier load.

Only the smoothed Rounce-footprint glacier histories are used. The older
`Uniform_glaciers_...` full-region polygon loads are not preparation inputs.
The occupied source-grid cells are an approximation of glacier footprints,
not exact glacier outlines. The source construction uses uniform loss in those
occupied cells, smoothing and area normalization; it does not use Rounce's
spatially non-uniform mass trends.

## Exact expansion sequence

The raw file contains three epochs. Each epoch has 5151 rows for degrees
0 through 100; each row contains `l m Cg Sg Cvz Svz Ch Sh`. The last pair is
not used for RSL/GSL/VLM. The default selects zero-based index 1 (Fortran
`t=2`), representing the 1 mm GMSL-equivalent source load. Index 2 represents
the 2 mm state and must not be substituted for index 1 without changing the
normalization.

1. Restore rotational potential by multiplying only geoid degree-2/order-1
   cosine and sine coefficients by **2.06865**, as in the reference scripts.
2. Apply the same 300 km Gaussian weights (`CUTOFF=1e-5`, degree-zero weight
   one) to geoid and vertical-displacement coefficients.
3. Expand with `pyshtools.SHCoeffs.from_array(..., csphase=1).expand()`, retaining
   the original 4-pi normalization and grid. Multiply by Earth radius
   `6371e3 m`.
4. Call the original `ComputeEustaticSeaLevel(loadfile, gsl_map, vz_map,
   grid_lon, grid_lat, nt)` with **metre** fields and **metres of ice** loads.
   Add its scalar offset only to GSL; compute `RSL = GSL - VLM`.
5. Multiply all three maps by 1000 to obtain **mm of local change per mm of
   GMSL**. Store `fp` (RSL), `fp_gsl`, `fp_vlm` in NetCDF with units `1` and a
   descriptive mm/mm attribute.

The bundled helper retains the supplied calculation and comments: `c1` is the
change in the median static ocean load multiplied by `917/1000` to convert
metres of ice to metres of water; `c2` is the ocean-area-weighted mean of
`-(GSL - VLM)`. Their sum is added to GSL. The full expanded grid, including
its duplicate 360-degree column, is retained in this integration as in the
original scripts. VLM receives no scalar offset.

The mask reader inverts the binary JPL land mask, interpolates with
`RegularGridInterpolator(bounds_error=False, fill_value=None)`, and thresholds
at `>0.5`, preserving the original edge extrapolation and tie behavior.

The file's epoch numbering is a load-history basis, not future projection years.
The localization stage uses these static fingerprints to scale regional GMSL
projections; it does not run a new time-dependent SLE calculation.

For the usual Love-number notation, h-prime describes vertical displacement,
k-prime gravitational potential, and l-prime horizontal displacement. The
horizontal/vertical labels on slide 4 of the supplied slides are interchanged;
the established raw-file column selection above is preserved.

## Files needed to prepare the real data

- All 44 raw `totals.*` files (only region 19 was supplied with this request).
- Their 44 matching `surfaceload_mice_1mmGMSL_..._xyt.npz` histories, as listed
  by the catalog. They are required for the existing mass-conservation method.
- The same JPL mask NetCDF used for the original figures (normally
  `SALGRD_JPLmsc_all_land.nc`, with binary `land_mask` on `lat`/`lon`). Supply
  its path using `--ocean-mask-file`; the helper code is bundled.

The supplied mass-conservation helper is included as `facts_grd/eustatic.py`.
A constant offset cannot be recovered from the zero geoid monopole in
`totals.*` alone; the matching load history and JPL mask remain necessary.
The runtime localization stage needs only the prepared NetCDFs.

Prepared NetCDFs record their input filenames and SHA256 hashes, helper and mask hashes,
selected epoch, smoothing radius, Earth radius, rotational factor and the
mass-conservation offset. Keep the helper and mask provenance with the final
data archive so that those files can be reproduced. Checked-in reference scripts
under `tests/reference/` validate the supplied arithmetic against the packaged
implementation. The mask reference's personal absolute path is replaced by a
neutral placeholder; preparation uses the explicit mask path instead.

## Distribution

Production data belong in a separately versioned data archive, as in the
reference module. The repository ignores only its root `data/` directory.
No DOI or download URL for the new 44-fingerprint archive has been supplied;
the README therefore uses local data paths instead of inventing an archive.
The compressed region-19 fixture under `tests/data/` is the supplied raw file,
used for parser and expansion regression tests. It is not a complete production
fingerprint dataset and does not replace the preparation inputs above.
