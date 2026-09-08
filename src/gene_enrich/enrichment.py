"""
Function for performing enrichment
"""

from scipy import stats


def calculate_enrichment(
    pathway_gene_set,
    genes_of_interest_set,
    background_gene_set,
    alternative,
) -> dict[str, float]:
    fisher_res = stats.fisher_exact(
        [
            [
                len(pathway_gene_set & genes_of_interest_set),
                len(genes_of_interest_set - pathway_gene_set),
            ],
            [
                len(pathway_gene_set - genes_of_interest_set),
                len(background_gene_set - (pathway_gene_set | genes_of_interest_set)),
            ],
        ],
        alternative=alternative,
    )
    return {
        "P-value": fisher_res.pvalue,
        "Odds-Ratio": fisher_res.statistic,
        "Genes in Pathway": len(pathway_gene_set),
        "Genes of Interest": len(genes_of_interest_set),
        "Background Genes": len(background_gene_set),
        "Overlap": len(pathway_gene_set & genes_of_interest_set),
    }
