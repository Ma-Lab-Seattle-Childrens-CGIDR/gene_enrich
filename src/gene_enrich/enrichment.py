"""
Function for performing enrichment
"""

import pathlib

import click
import pandas as pd
from scipy import stats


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
def gene_enrich(
    background,
    interest,
    pathways,
    output,
    alternative,
    false_discovery_method,
):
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
            background_gene_set = set(
                pd.read_excel(background_path, header=None, names=["gene"])["gene"]
            )
        case ".csv":
            background_gene_set = set(
                pd.read_csv(background_path, header=None, names=["gene"])["gene"]
            )
        case s:
            raise RuntimeError(
                f"Background genes file has invalid extension, exptected .csv or .xlsx but received {s}"
            )
    # Read in the genes of interest
    match interest_path.suffix:
        case ".xlsx":
            genes_of_interest_set = set(
                pd.read_excel(interest_path, header=None, names=["gene"])["gene"]
            )
        case ".csv":
            genes_of_interest_set = set(
                pd.read_csv(interest_path, header=None, names=["gene"])["gene"]
            )
        case s:
            raise RuntimeError(
                f"Genes of interest file has invalid extension, exptected .csv or .xlsx but received {s}"
            )
    genes_of_interest_set &= background_gene_set
    # Now, for each pathway file, find the enrichment
    enrichment_odds_ratio = {}
    enrichment_pvalues = {}
    click.echo("Scanning pathways in csv files")
    with click.progressbar(pathways_path.glob("*.csv")) as bar:
        for pathway_file in bar:
            pathway_name = pathway_file.stem
            pathway_gene_set = (
                set(pd.read_csv(pathway_file, header=None, names=["gene"])["gene"])
                & background_gene_set
            )
            _calculate_enrichment(
                pathway_name=pathway_name,
                pathway_gene_set=pathway_gene_set,
                enrichment_odds_ratio_dict=enrichment_odds_ratio,
                enrichment_pvalues_dict=enrichment_pvalues,
                genes_of_interest_set=genes_of_interest_set,
                background_gene_set=background_gene_set,
                alternative=alternative,
            )
    with click.progressbar(pathways_path.glob("*.xlsx")) as bar:
        for pathway_file in bar:
            pathway_name = pathway_file.stem
            pathway_gene_set = (
                set(pd.read_excel(pathway_file, header=None, names=["gene"])["gene"])
                & background_gene_set
            )
            _calculate_enrichment(
                pathway_name=pathway_name,
                pathway_gene_set=pathway_gene_set,
                enrichment_odds_ratio_dict=enrichment_odds_ratio,
                enrichment_pvalues_dict=enrichment_pvalues,
                genes_of_interest_set=genes_of_interest_set,
                background_gene_set=background_gene_set,
                alternative=alternative,
            )
    # Create the output dataframe
    enrichment_results_df = pd.DataFrame(
        {
            "Odds-Ratio": pd.Series(enrichment_odds_ratio),
            "P-value": pd.Series(enrichment_pvalues),
        }
    )
    # Perform FDR Correction
    click.echo(f"Performing FDR correction using {false_discovery_method} method")
    enrichment_results_df["P-value (FDR)"] = stats.false_discovery_control(
        enrichment_results_df["P-value"], method=false_discovery_method
    )

    # Now just need to save the output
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
    click.echo("Finished! ;-)")


def _calculate_enrichment(
    pathway_name,
    pathway_gene_set,
    enrichment_odds_ratio_dict,
    enrichment_pvalues_dict,
    genes_of_interest_set,
    background_gene_set,
    alternative,
) -> None:
    enrichment_odds_ratio_dict[pathway_name], enrichment_pvalues_dict[pathway_name] = (
        stats.fisher_exact(
            [
                [
                    len(pathway_gene_set & genes_of_interest_set),
                    len(genes_of_interest_set - pathway_gene_set),
                ],
                [
                    len(pathway_gene_set - genes_of_interest_set),
                    len(
                        background_gene_set - (pathway_gene_set | genes_of_interest_set)
                    ),
                ],
            ],
            alternative=alternative,
        )
    )
