# Gene Enrichment

<!--toc:start-->

- [Gene Enrichment](#gene-enrichment)
  - [Introduction](#introduction)
  - [Installation](#installation)
  - [Usage](#usage)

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

For actually inputting genes of interest, background genes, and pathways, the
expected format is a csv or xlsx file with a single column of gene
names/identifiers and no header. The background and genes of interest should be
two csv/xlsx files, and the pathways should be a directory where the files are
named some-pathway-name.csv or some-pathway-name.xlsx.

So, if you have files 'background.csv' and 'genes_of_interest.csv', along with
a directory of pathways to test for enrichment called pathways, the command to
perform enrichment would be

```{bash}
gene-enrich -b /path/to/background.csv -i /path/to/genes_of_interest.csv -p /path/to/pathways

```

by default the script will write the results to the directory the script is run
in, creating a file called 'enrichment.csv'. If you want the results in a
different file or format, you can provide a '-o' option to the command,
specifying where to save the results, i.e.

```{bash}
gene-enrich -b /path/to/background.csv -i /path/to/genes_of_interest.csv -p /path/to/pathways -o /path/to/output.csv

```

note that you can use csv or xlsx for all the files, whichever is more
convinient. However, they should have the same format, i.e. a single column
without a header, and each row containing a gene name/identifier.

Currently, this script doesn't perform any identifier translation, so the gene
names/ids must all be in the same form (so all uniprot for example), but they
can be any identifier as long as they match between the files.
