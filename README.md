# Gene Enrichment

<!--toc:start-->

- [Gene Enrichment](#gene-enrichment)
  - [Introduction](#introduction)
  - [Installation](#installation)
  - [Usage](#usage)
    - [Extract](#extract)
    - [Enrich](#enrich)

<!--toc:end-->

## Introduction

This repository contains a simple script for performing gene enrichment
analysis. It uses a Fisher's exact test to perform the enrichment, using a
provided list of genes of interest, a set of background genes, and any number
of pathways to test enrichment for.

## Installation

The easiest way to use this script is with
[uv](https://docs.astral.sh/uv/getting-started/installation/), once uv is
installed you can install this repository as a tool with

```{bash}
uv tool install git+https://github.com/Ma-Lab-Seattle-Childrens-CGIDR/gene_enrich.git 

```

alternatively you can install it with [pipx](https://pipx.pypa.io/stable/)
(same command, just replace `uv tool` with `pipx`)

## Usage

Once you have installed the script you'll be able to run the script just by
calling gene-enrich on the command line, run `gene-enrich --help` for usage
information.

The `gene-enrich` command includes two sub-commands, namely [`enrich`](#enrich)
and [`extract`](#extract). The [`enrich`](#enrich) command will actually
perform the enrichment, while the [`extract`](#extract) command can be used to
extract pathway definitions into the expected format.

For actually inputting genes of interest, background genes, and pathways, the
expected format is a csv or xlsx file with a single column of gene
names/identifiers and no header. The background and genes of interest should be
two csv/xlsx files, and the pathways should be a directory where the files are
named some-pathway-name.csv or some-pathway-name.xlsx.

### Extract

The format described above for the pathways to check for enrichment is can be
generated from alternative formats by using the `extract` command. Currently
this can only extract JSON files from MSigDB, but more formats will be
supported in the future (if you have one that you want, please open an issue on
this repository requesting it :)).

To actually perform the extraction, run

```{bash}
gene-enrich extract --input-file <msigdb-pathway-file>.json --output <output-directory-path> -f <format-of-pathways-file> --filter <substring-to-filter-pathway-names-by>
```

which will create a directory at `output-directory-path` (if it doesn't exist),
and then extract the pathways from the MSigDB file and write csv files to that
directory, named after the pathway with a single column of the genes in that
pathway (i.e. the expected format for input into the `enrich` subcommand).

### Enrich

Once you have the pathways directory in the expected format (either from the
[`extract`](#extract) command or manually), then you can perform the enrichment
analysis.

So, if you have files 'background.csv' and 'genes_of_interest.csv', along with
a directory of pathways to test for enrichment called pathways, the command to
perform enrichment would be

```{bash}
gene-enrich enrich --background /path/to/background.csv --interest /path/to/genes_of_interest.csv --pathways /path/to/pathways

```

by default the script will write the results to the directory the script is run
in, creating a file called 'enrichment.csv'. If you want the results in a
different file or format, you can provide a '-o' option to the command,
specifying where to save the results, i.e. (using the shorthand option format)

```{bash}
gene-enrich enrich -b /path/to/background.csv -i /path/to/genes_of_interest.csv -p /path/to/pathways -o /path/to/output.csv

```

note that you can use csv or xlsx for all the files, whichever is more
convinient. However, they should have the same format, i.e. a single column
without a header, and each row containing a gene name/identifier.

Currently, this script doesn't perform any identifier translation (other than
being case insensitive, which can be turned off with the `--case-sensitive`
option), so the gene names/ids must all be in the same form (so all uniprot for
example), but they can be any identifier as long as they match between the
files.
