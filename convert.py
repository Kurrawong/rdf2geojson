"""Convert an RDF file to a GeoJSON file alongside the input."""

import argparse
from pathlib import Path

import geojson
from rdflib import Graph

from rdf2geojson import convert


def main() -> None:
    """Read the input RDF file and write GeoJSON with the same stem."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="RDF file to convert")
    source = parser.parse_args().input
    result = convert(Graph().parse(source))
    destination = source.with_suffix(".geojson")
    with destination.open("w", encoding="utf-8") as output:
        geojson.dump(result, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
