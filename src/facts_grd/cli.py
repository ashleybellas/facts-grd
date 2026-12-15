from pathlib import Path

import click

from facts_grd.service import run_fingerprinting


@click.command()
@click.option(
    "--location-file",
    type=str,
    required=True,
    help="path to file holding location info",
)
@click.option(
    "--chunksize",
    type=click.IntRange(min=1),
    default=50,
    show_default=True,
    help="number of locations to process at once",
)
@click.option(
    "--projection-files",
    multiple=True,
    required=True,
    help="Paths to GMSL projection netcdfs, each with 'budget_term' and 'source_region' dimensions, to be converted to RSL",
)
@click.option(
    "--grd-fingerprint-map-file",
    type=str,
    default=str(Path(__file__).with_name("fingerprintmap.yml")),
    show_default=True,
    help="Path to the grd fingerprint region mapping yml. Each projection file's source_region is looked up in this file to find its matching fingerprint netcdf.",
)
@click.option(
    "--fingerprint-dir",
    type=str,
    required=True,
    help="Path to directory containing the fingerprint netcdf files referenced by --grd-fingerprint-map-file",
)
@click.option(
    "--output-lslr-file", type=str, required=True, help="name of output file to write"
)
@click.option("--scenario", type=str, required=True, help="emissions scenario")
@click.option(
    "--baseyear",
    type=int,
    required=True,
    help="Base year to which projections are centered",
)
@click.option(
    "--response",
    type=click.Choice(["rsl", "gsl", "vlm"]),
    default="rsl",
    show_default=True,
    help="Local field to produce. VLM is positive upward.",
)
def main(
    location_file,
    chunksize,
    projection_files,
    grd_fingerprint_map_file,
    fingerprint_dir,
    output_lslr_file,
    scenario,
    baseyear,
    response,
):
    click.echo("FACTS2 GRD Fingerprinting")

    try:
        run_fingerprinting(
            location_file=location_file,
            chunksize=chunksize,
            projection_files=projection_files,
            grd_fingerprint_map_file=grd_fingerprint_map_file,
            fingerprint_dir=fingerprint_dir,
            output_lslr_file=output_lslr_file,
            scenario=scenario,
            baseyear=baseyear,
            response=response,
        )
    except (ValueError, KeyError, FileNotFoundError) as exc:
        raise click.ClickException(str(exc)) from exc


if __name__ == "__main__":
    main()
