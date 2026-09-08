"""Functions to extract gene sets from different input formats"""

import json
import pathlib
import re
from collections.abc import Iterable

import pandas as pd


def extract_msigdb(
    input_file: pathlib.Path, filter: str
) -> Iterable[tuple[str, pd.Series]]:
    filter_re = re.compile(filter)
    # Read the input file as json
    with open(input_file, "r") as in_file:
        pathways = json.load(in_file)
    pathway_dict = {}
    for pathway_name, sub_dict in pathways.items():
        if filter_re.search(pathway_name) is None:
            continue
        pathway_dict[pathway_name] = pd.Series(sub_dict["geneSymbols"])
    return pathway_dict.items()


EXTRACT_FUNCTIONS = {"msigdb": extract_msigdb}
