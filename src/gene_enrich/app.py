"""Gene Enrichment Application"""

import itertools

import pathlib
import sys

import click
import pandas as pd
from scipy import stats

from gene_enrich.enrichment import calculate_enrichment
from gene_enrich.extract import EXTRACT_FUNCTIONS


@click.group()
def cli():
    pass


@click.command()
@click.option(
    "-b", "--background", help="File with the Background Genes (all genes expected)"
)
@click.option(
    "-i",
    "--interest",
    help="File with genes of interest (csv or xlsx file with single column of genes)",
)
@click.option(
    "-p",
    "--pathways",
    help="Directory containing pathways (individual csv or xlsx files with single column of genes in pathway)",
)
@click.option(
    "-o",
    "--output",
    help="Output file location (defaults to current directory enrichment.csv)",
    default="enrichment.csv",
)
@click.option(
    "-c",
    "--minimum-count",
    help="Minimum number of genes in a pathway to perform enrichment on",
    default=5,
)
@click.option(
    "-a",
    "--alternative",
    help="Which alternative to use for the Fisher exact tests (two-sided, less, greater)",
    default="greater",
)
@click.option(
    "-f",
    "--false-discovery-method",
    help="Which method to use to correct for False Discovery Rate (e.g. 'bh', 'by')",
    default="bh",
)
@click.option(
    "--case-sensitive",
    help="Should the genes identifiers be case sensitive? (default is to be case-insentitive)",
    is_flag=True,
)
@click.option("-v", "--verbose", count=True)
def enrich(
    background,
    interest,
    pathways,
    minimum_count,
    output,
    alternative,
    false_discovery_method,
    case_sensitive,
    verbose: int,
):
    if verbose > 0:
        click.echo(
            f"Finding the Enrichment of genes in {interest} in pathways in {pathways} directory "
            f"with background genes in {background} and writing it to {output}"
        )
    # Convert the paths to pathlib
    background_path = pathlib.Path(background)
    interest_path = pathlib.Path(interest)
    pathways_path = pathlib.Path(pathways)
    output_path = pathlib.Path(output)
    # Read in the background genes
    match background_path.suffix:
        case ".xlsx":
            background_series = pd.read_excel(
                background_path, header=None, names=["gene"]
            )
        case ".csv":
            background_series = pd.read_csv(
                background_path, header=None, names=["gene"]
            )["gene"]
        case s:
            raise RuntimeError(
                f"Background genes file has invalid extension, exptected .csv or .xlsx but received {s}"
            )
    if not case_sensitive:
        background_series = background_series.str.lower()
    background_gene_set = set(background_series)
    if verbose > 2:
        click.echo(f"Background gene set: {background_gene_set}")
    # Read in the genes of interest
    match interest_path.suffix:
        case ".xlsx":
            genes_of_interest_series = pd.read_excel(
                interest_path, header=None, names=["gene"]
            )["gene"]
        case ".csv":
            genes_of_interest_series = pd.read_csv(
                interest_path, header=None, names=["gene"]
            )["gene"]
        case s:
            raise RuntimeError(
                f"Genes of interest file has invalid extension, exptected .csv or .xlsx but received {s}"
            )
    if not case_sensitive:
        genes_of_interest_series = genes_of_interest_series.str.lower()
    genes_of_interest_set = set(genes_of_interest_series)
    if verbose > 2:
        click.echo(f"Genes of Interest before filtering: {genes_of_interest_set}")
    genes_of_interest_set &= background_gene_set
    if verbose > 2:
        click.echo(f"Genes of Interest after filtering: {genes_of_interest_set}")
    # Now, for each pathway file, find the enrichment
    if verbose > 0:
        click.echo("Scanning pathways in csv and xlsx files")
    enrichment_result_list = []
    with click.progressbar(
        itertools.chain(pathways_path.glob("*.csv"), pathways_path.glob("*.xlsx")),
        hidden=verbose == 0,
    ) as bar:
        for pathway_file in bar:
            pathway_name = pathway_file.stem
            pathway_ext = pathway_file.suffix
            match pathway_ext:
                case ".csv":
                    pathway_series = pd.read_csv(
                        pathway_file, header=None, names=["gene"]
                    )["gene"]
                case ".xlsx":
                    pathway_series = pd.read_excel(
                        pathway_file, header=None, names=["gene"]
                    )["gene"]
                case _:
                    assert False, (
                        "File is neither csv or xlsx, but globbing should garuntee this is impossible"
                    )
            if not case_sensitive:
                pathway_series = pathway_series.str.lower()
            pathway_gene_set = set(pathway_series)
            if verbose > 2:
                click.echo(
                    f"Pathway {pathway_name} Genes before filtering: {pathway_gene_set}"
                )
            pathway_gene_set = pathway_gene_set & background_gene_set
            if (path_count := len(pathway_gene_set)) < minimum_count:
                if verbose > 1:
                    click.echo(
                        f"Pathway {pathway_name} has too few genes: {path_count}<{minimum_count}"
                    )
                continue
            if verbose > 2:
                click.echo(
                    f"Pathway {pathway_name} Genes after filtering: {pathway_gene_set}"
                )
            enrichment_result_list.append(
                pd.Series(
                    calculate_enrichment(
                        pathway_gene_set=pathway_gene_set,
                        genes_of_interest_set=genes_of_interest_set,
                        background_gene_set=background_gene_set,
                        alternative=alternative,
                    ),
                    name=pathway_name,
                )
            )
    # Combine the results
    enrichment_results_df = pd.concat(enrichment_result_list, axis=1).T
    # Perform FDR Correction
    if verbose > 0:
        click.echo(f"Performing FDR correction using {false_discovery_method} method")
    enrichment_results_df["P-value (FDR)"] = stats.false_discovery_control(
        enrichment_results_df["P-value"], method=false_discovery_method
    )
    # Reorder the columns
    enrichment_results_df = enrichment_results_df[
        [
            "Genes of Interest",
            "Genes in Pathway",
            "Background Genes",
            "Overlap",
            "Odds-Ratio",
            "P-value",
            "P-value (FDR)",
        ]
    ]

    # Now just need to save the output
    if verbose > 0:
        click.echo(f"Saving results to {output_path}")
    match output_path.suffix:
        case ".csv":
            enrichment_results_df.to_csv(output_path, index=True)
        case ".xlsx":
            enrichment_results_df.to_excel(
                output_path, index=True, sheet_name="Enrichment Results"
            )
        case s:
            raise RuntimeError(
                f"Output file must be either csv or xlsx, but requested output file is {s}"
            )
    if verbose > 0:
        click.echo("Finished! ;-)")


@click.command()
@click.option("-i", "--input-file", help="File with pathways to extract gene sets from")
@click.option(
    "-o",
    "--output",
    help="Directory to write the pathway files to (if it already exists new pathways will be added)",
    default="pathways",
)
@click.option(
    "-f",
    "--format",
    help=f"Format of the input file (available: {','.join(EXTRACT_FUNCTIONS.keys())}), case-insensitive",
)
@click.option(
    "--filter",
    help="Regex filter which matches pathways of interest (default matches all pathways)",
    default=".*",
)
@click.option("-v", "--verbose", count=True)
def extract(input_file: str, output: str, format: str, filter: str, verbose: int):
    # Convert the files into paths
    input_path = pathlib.Path(input_file)
    output_dir = pathlib.Path(output)
    # Create the output directory if it doesn't exist
    if verbose > 0:
        click.echo("Trying to create output directory")
    output_dir.mkdir(parents=True, exist_ok=True)
    if verbose > 1:
        click.echo("Getting extraction function")
    try:
        extract_fn = EXTRACT_FUNCTIONS[format.lower()]
    except KeyError:
        click.echo(
            f"Unrecognized format, allowed formats (case insensitive) are {EXTRACT_FUNCTIONS.keys()}"
        )
    with click.progressbar(extract_fn(input_path, filter), hidden=verbose < 1) as bar:
        for name, pathway_series in bar:
            pathway_series.to_csv(output_dir / f"{name}.csv", index=False, header=False)


cli.add_command(enrich)
cli.add_command(extract)
