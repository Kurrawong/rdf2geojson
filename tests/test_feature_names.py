"""Regression tests for Feature names and geometry-only serialization output."""

import json

import pytest
from rdflib import BNode, Graph, Literal, URIRef, namespace

from rdf2geojson import convert

EXAMPLE = "https://example.org/"
UUID = "3482f2ec-0d81-2eb4-717c-c04953b0f6d8"
SPACED_UUID = UUID.replace("-", " ")


def point_graph(geometry_link="hasGeometry", serialization="wkt"):
    """Build a typed point Feature with one of the supported geometry links."""
    graph = Graph()
    feature = URIRef(EXAMPLE + "feature/" + UUID)
    geometry = BNode()
    graph.add((feature, namespace.RDF.type, namespace.GEO.Feature))
    graph.add((feature, namespace.GEO[geometry_link], geometry))
    if serialization == "wkt":
        predicate = namespace.GEO.asWKT
        literal = Literal("POINT (141 -36)", datatype=namespace.GEO.wktLiteral)
    else:
        predicate = namespace.GEO.asGeoJSON
        literal = Literal(
            json.dumps({"type": "Point", "coordinates": [141, -36]}),
            datatype=namespace.GEO.geoJSONLiteral,
        )
    graph.add((geometry, predicate, literal))
    return graph, feature


@pytest.mark.parametrize("kind", ["machine", "human"])
@pytest.mark.parametrize(
    "label_predicate",
    [
        str(namespace.RDFS.label),
        str(namespace.SKOS.prefLabel),
        "https://prez.dev/label",
    ],
)
@pytest.mark.parametrize(
    "label,expected",
    [
        (
            f"feature of interest for plant occurrence {SPACED_UUID}",
            f"feature of interest for plant occurrence {UUID}",
        ),
        (
            f"feature of interest for plant occurrence {UUID}",
            f"feature of interest for plant occurrence {UUID}",
        ),
        (SPACED_UUID.upper(), UUID.upper()),
        (
            "feature of interest for animal occurrence 13861",
            "feature of interest for animal occurrence 13861",
        ),
        ("unrelated words with hyphens", "unrelated words with hyphens"),
        ("1234567 abcd abcd abcd abcdef123456", "1234567 abcd abcd abcd abcdef123456"),
    ],
)
def test_feature_names_preserve_uuid_hyphens(kind, label_predicate, label, expected):
    """Use name for label-derived Feature names and repair only UUID-shaped groups."""
    graph, feature = point_graph()
    graph.add((feature, URIRef(label_predicate), Literal(label)))
    result = convert(graph, do_validate=False, kind=kind)
    assert result["type"] == "Feature"
    assert result["name"] == expected
    assert "title" not in result
    assert list(graph.objects(feature, URIRef(label_predicate))) == [Literal(label)]


@pytest.mark.parametrize("kind", ["machine", "human"])
@pytest.mark.parametrize("serialization", ["wkt", "geojson"])
@pytest.mark.parametrize(
    "geometry_link",
    ["hasDefaultGeometry", "hasGeometry", "hasBoundingBox", "hasCentroid"],
)
def test_feature_properties_do_not_generate_ewkt(kind, serialization, geometry_link):
    """Keep geometry in the GeoJSON geometry member without a generated EWKT copy."""
    graph, _ = point_graph(geometry_link, serialization)
    result = convert(graph, do_validate=False, kind=kind)
    assert result["geometry"]["type"] == "Point"
    assert result["geometry"]["coordinates"] == [141, -36]
    assert "ewkt" not in result["properties"]


@pytest.mark.parametrize("kind", ["machine", "human"])
def test_feature_collection_titles_remain_titles(kind):
    """Rename only Feature labels while leaving collection titles intact."""
    graph, feature = point_graph()
    graph.add((feature, namespace.RDFS.label, Literal("A feature")))
    collection = URIRef(EXAMPLE + "collection")
    graph.add((collection, namespace.RDF.type, namespace.GEO.FeatureCollection))
    graph.add((collection, namespace.RDFS.member, feature))
    graph.add((collection, namespace.RDFS.label, Literal("A collection")))
    result = convert(graph, do_validate=False, kind=kind)
    assert result["title"] == "A collection"
    assert result["features"][0]["name"] == "A feature"
    assert "title" not in result["features"][0]
    assert "ewkt" not in result["features"][0]["properties"]
    generated = convert(
        graph, do_validate=False, kind=kind, collection_label="Generated collection"
    )
    assert generated["title"] == "Generated collection"
    assert generated["features"][0]["name"] == "A feature"
