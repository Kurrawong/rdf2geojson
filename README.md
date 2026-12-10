# RDF 2 GeoJSON

Convert geospatial RDF to GeoJSON using RDFLib and GeoSPARQL. Requires Python 3.12 or newer.

## Install from a checkout

Create a uv environment and install the package with its optional Oxigraph integration:

```sh
uv venv --python 3.12
uv pip install -e '.[oxigraph]'
```

Omit `[oxigraph]` if you only need RDFLib. The commands below use the checkout's `.venv` directly.
This project uses Poetry metadata; use `uv pip install` rather than `uv sync` to install its dependencies.

## Convert a file

The top-level script accepts one input file and lets RDFLib infer its RDF format from the filename:

```sh
.venv/bin/python convert.py path/to/data.ttl
```

This writes `path/to/data.geojson`, replacing an existing file at that path. Turtle is not required: RDF/XML,
N-Triples, JSON-LD, and other RDFLib-supported formats can also be used when their format can be inferred.
For files with an unrecognized extension, use the Python API and pass `format=` to `Graph.parse()` explicitly.

## Python API

```python
from geojson import dumps
from rdflib import Graph

from rdf2geojson import convert

graph = Graph().parse("path/to/data.ttl")
result = convert(graph)
print(dumps(result, indent=2))
```

`convert()` validates the graph against GeoSPARQL SHACL shapes by default and returns:

- A `geojson.FeatureCollection` when an RDF feature collection is selected or several features are found.
- A single `geojson.Feature` when exactly one feature is found without a selected collection.
- An empty `geojson.FeatureCollection` when no geospatial features are found in a conforming graph.
- An empty dictionary when SHACL validation fails; the validation report is printed.

The empty dictionary is a failure result, not valid GeoJSON. The file-conversion script currently writes this result
as `{}` too, so check validation messages when processing invalid input. RDF parsing errors raise exceptions.

Use `kind="human"` for display labels and flattened observation properties instead of the default machine-oriented
properties. Generated Feature labels use the top-level `name` member, with hyphenated UUIDs preserved; labels with
space-separated UUID groups are normalized back to hyphenated UUIDs. FeatureCollection titles still use `title`.
The human view does not generate an `ewkt` property alongside the GeoJSON geometry.

To put all typed features into a generated collection, pass `collection_label="My collection"`.
This also forces a FeatureCollection for a single feature. Without this option, only the first matching collection
is converted when the graph contains several feature collections; selection order is not guaranteed.
Pass `fc_uri=URIRef(...)` to select a known collection. If it is not found, conversion falls back to all typed features.

`iri2id=` accepts a callback that maps feature IRIs to IDs. Unique IDs are retained. Collisions fall back to full source
IRIs and, if necessary, numeric suffixes so distinct features keep unique IDs.

An Oxigraph `Store` can be passed instead of an RDFLib `Graph` when the `oxigraph` extra is installed. Supply an RDFLib
`namespace_manager` and set `do_validate=False`: SHACL validation of an Oxigraph store is not supported directly.
For RDFLib graphs, `do_validate=False` also skips SHACL validation when that is appropriate for the input.

## Geometry handling

- GeoSPARQL features become GeoJSON Features, with RDF properties mapped to GeoJSON properties.
- Standalone RDF geometry resources are not automatically turned into features.
- Point, MultiPoint, LineString, MultiLineString, Polygon, MultiPolygon, and GeometryCollection literals are supported.
- Geometry serializations must be GeoSPARQL WKT or GeoJSON literals. GML and KML are not implemented.
- A feature uses its default geometry when present, otherwise its first available geometry, bounding box, or centroid.
  Multiple geometries are not emitted as separate features.
- Polygon exteriors follow the GeoJSON right-hand rule: exterior rings are counterclockwise and holes are clockwise.
  This also applies inside MultiPolygons and GeometryCollections.
- GeoJSON coordinates are longitude/latitude. For EPSG:4326, EPSG:4283, and EPSG:7844 WKT, the parser accepts an
  unambiguous longitude-first position even when latitude-first ordering is declared. Ambiguous positions follow
  the declared order. CRS handling does not provide general coordinate reprojection.

The `rdf2geojson.convert.unconvert()` function provides basic GeoJSON-to-RDF conversion for round-trip testing.
It preserves geometry and a limited set of descriptive properties; it is not a lossless inverse of `convert()`.

## Tests and checks

Install pytest into the uv environment, including the Oxigraph extra so the complete suite can run:

```sh
uv pip install -e '.[oxigraph]' 'pytest>=9.2.0,<10'
.venv/bin/python -m pytest -ra
```

Run Ruff formatting, import-order, and lint checks with:

```sh
uv tool run ruff format --check .
uv tool run ruff check --select I .
uv tool run ruff check .
```

Existing conversion tests write generated JSON and round-trip Turtle files under `tests/data`; running them can
modify tracked fixtures. The compliance regressions also check axis order, polygon winding, and unique feature IDs.

Poetry is also supported. The Taskfile uses Poetry, so install its development dependencies and Oxigraph extra first:

```sh
poetry install --with dev --extras oxigraph
task tests
```

The Taskfile command requires [Task](https://taskfile.dev/). Without Task, run `poetry run pytest -ra` directly.

## PyPI metadata and signed provenance

Package metadata records the maintainer contact and links to the project homepage, source repository, documentation,
issue tracker, and release history. These links are included in both the wheel metadata and source distribution.

[The publishing workflow](.github/workflows/publish.yml) builds and checks distributions from a published GitHub
release tag, then uploads them to PyPI using Trusted Publishing and signed PyPI Publish attestations. The tag must
exactly match the package version, for example `0.10.3`. Prereleases are excluded. Build and publish jobs are separate;
only the publish job can request an OIDC identity. Actions are pinned to commit SHAs.

Before using the workflow, register a GitHub Trusted Publisher for the existing `rdf2geojson` project in PyPI's
Publishing settings with these values:

| Setting | Value |
| --- | --- |
| Repository owner | `Kurrawong` |
| Repository name | `rdf2geojson` |
| Workflow filename | `publish.yml` |
| Environment name | `pypi` |

See [PyPI's Trusted Publisher setup instructions](https://docs.pypi.org/trusted-publishers/adding-a-publisher/).
The workflow must be committed and pushed before creating a new release. Use it instead of a separate local
`poetry publish` upload: attestations are attached during upload, and this workflow cannot add them to files that
have already been published. The existing 0.10.2 distributions were published locally without these attestations.

On future releases, PyPI's file details will show the signed publisher identity and repository/workflow information.
These cryptographic attestations are distinct from the descriptive project links in package metadata.
See [PyPI's attestation documentation](https://docs.pypi.org/attestations/producing-attestations/).

## License and contributing

Licensed under the [BSD 3-Clause License](https://opensource.org/license/BSD-3-clause). See [LICENSE](LICENSE).
Copyright KurrawongAI, 2024.

See the [issue tracker](https://github.com/Kurrawong/rdf2geojson/issues) and `TODO` comments for development work.

## Contact

[Nicholas J. Car, KurrawongAI](https://kurrawong.ai) — <nick@kurrawong.net>
