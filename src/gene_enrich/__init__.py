from importlib.metadata import version

__author__ = "Braden Griebel"
__version__ = version("gene-enrich")

from .app import cli


def main() -> None:
    cli()
