"""Regression coverage for polygon winding and unique feature identifiers."""

import json
from copy import deepcopy
from pathlib import Path

import pytest
from rdflib import BNode, Graph, Literal, URIRef, namespace

from rdf2geojson import convert
from rdf2geojson.contrib.geomet import wkt
from rdf2geojson.convert import parse_geometry

DATA = Path(__file__).parent / "data"
CLOCKWISE_EXTERIOR = [[0, 0, 5], [0, 4, 6], [4, 4, 7], [4, 0, 8], [0, 0, 5]]
COUNTERCLOCKWISE_HOLE = [[1, 1, 9], [3, 1, 10], [3, 3, 11], [1, 3, 12], [1, 1, 9]]


def polygon_rings(geometry):
    """Yield polygon rings, including members of nested geometry collections."""
    if geometry["type"] == "Polygon":
        yield geometry["coordinates"]
    elif geometry["type"] == "MultiPolygon":
        yield from geometry["coordinates"]
    elif geometry["type"] == "GeometryCollection":
        for child in geometry["geometries"]:
            yield from polygon_rings(child)


@pytest.mark.parametrize(
    "datatype", [namespace.GEO.wktLiteral, namespace.GEO.geoJSONLiteral]
)
@pytest.mark.parametrize(
    "geometry_type", ["Polygon", "MultiPolygon", "GeometryCollection"]
)
def test_right_hand_rule_for_exteriors_and_holes(datatype, geometry_type):
    """Normalize exterior and interior rings while preserving closure and Z values."""
    polygon = {
        "type": "Polygon",
        "coordinates": [CLOCKWISE_EXTERIOR, COUNTERCLOCKWISE_HOLE],
    }
    if geometry_type == "Polygon":
        geometry = polygon
    elif geometry_type == "MultiPolygon":
        geometry = {
            "type": "MultiPolygon",
            "coordinates": [polygon["coordinates"], polygon["coordinates"]],
        }
    else:
        geometry = {
            "type": "GeometryCollection",
            "geometries": [
                polygon,
                {"type": "GeometryCollection", "geometries": [polygon]},
            ],
        }
    original = deepcopy(geometry)
    text = (
        wkt.dumps(geometry)
        if datatype == namespace.GEO.wktLiteral
        else json.dumps(geometry)
    )
    result = parse_geometry(Literal(text, datatype=datatype))
    for rings in polygon_rings(result):
        assert rings[0] == CLOCKWISE_EXTERIOR[::-1]
        assert rings[1] == COUNTERCLOCKWISE_HOLE[::-1]
        assert all(ring[0] == ring[-1] for ring in rings)
    assert geometry == original
    # Reprocessing a compliant geometry must leave it unchanged.
    assert (
        parse_geometry(
            Literal(json.dumps(result), datatype=namespace.GEO.geoJSONLiteral)
        )
        == result
    )


@pytest.mark.parametrize(
    "geometry",
    [
        {"type": "Point", "coordinates": [141, -36, 10]},
        {"type": "LineString", "coordinates": [[0, 0], [1, 1]]},
        {"type": "Polygon", "coordinates": []},
        {"type": "MultiPolygon", "coordinates": []},
        {"type": "GeometryCollection", "geometries": []},
        {"type": "Polygon", "coordinates": [[[0, 0], [1, 1], [2, 2], [0, 0]]]},
    ],
)
def test_nonpolygon_empty_and_degenerate_geometries_are_unchanged(geometry):
    """Avoid changing lines, points, empty geometries, and zero-area rings."""
    assert (
        parse_geometry(
            Literal(json.dumps(geometry), datatype=namespace.GEO.geoJSONLiteral)
        )
        == geometry
    )


def feature_graph(subjects):
    """Build a graph with one point feature per source IRI, without writing fixtures."""
    graph = Graph()
    for subject in subjects:
        feature = URIRef(subject)
        geometry = BNode()
        graph.add((feature, namespace.RDF.type, namespace.GEO.Feature))
        graph.add((feature, namespace.GEO.hasGeometry, geometry))
        graph.add(
            (
                geometry,
                namespace.GEO.asWKT,
                Literal("POINT (141 -36)", datatype=namespace.GEO.wktLiteral),
            )
        )
    return graph


@pytest.mark.parametrize("kind", ["machine", "human"])
@pytest.mark.parametrize("custom_ids", [False, True])
def test_colliding_ids_preserve_distinct_features(kind, custom_ids):
    """Use source IRIs for collisions while keeping every feature and unique ID."""
    subjects = [
        "https://example.org/a/shared",
        "https://example.org/b/shared",
        "https://example.org/a/unique",
    ]
    graph = feature_graph(subjects)
    mapper = (
        (lambda iri: "collision" if str(iri).endswith("shared") else "unique")
        if custom_ids
        else None
    )
    result = convert(
        graph, do_validate=False, kind=kind, iri2id=mapper, collection_label="Test"
    )
    source_key = "rdf:subject" if kind == "machine" else "uri"
    identifiers = {
        feature["properties"][source_key]: feature["id"]
        for feature in result["features"]
    }
    assert identifiers == {
        subjects[0]: subjects[0],
        subjects[1]: subjects[1],
        subjects[2]: "unique",
    }
    assert len(result["features"]) == len(set(identifiers.values())) == 3
    # Collisions must resolve identically regardless of source insertion order.
    reordered = convert(
        feature_graph(subjects[::-1]),
        do_validate=False,
        kind=kind,
        iri2id=mapper,
        collection_label="Test",
    )
    assert {
        feature["properties"][source_key]: feature["id"]
        for feature in reordered["features"]
    } == identifiers


@pytest.mark.parametrize("kind", ["machine", "human"])
def test_collision_fallback_reserves_custom_unique_ids(kind):
    """A full-IRI fallback must not steal a different feature's custom unique ID."""
    subjects = [
        "https://example.org/a/shared",
        "https://example.org/b/shared",
        "https://example.org/unique",
    ]
    result = convert(
        feature_graph(subjects),
        do_validate=False,
        kind=kind,
        iri2id=lambda iri: subjects[0] if str(iri).endswith("unique") else "collision",
        collection_label="Test",
    )
    source_key = "rdf:subject" if kind == "machine" else "uri"
    identifiers = {
        feature["properties"][source_key]: feature["id"]
        for feature in result["features"]
    }
    assert identifiers == {
        subjects[0]: subjects[0] + "#2",
        subjects[1]: subjects[1],
        subjects[2]: subjects[0],
    }


@pytest.mark.parametrize("kind", ["machine", "human"])
@pytest.mark.parametrize(
    "fixture",
    [
        "test_07_observation_collection.ttl",
        "test_big_observation_collection.ttl",
        "test_big_observation_collection_attributes.ttl",
    ],
)
def test_observation_fixtures_have_unique_feature_ids(kind, fixture):
    """Convert all fixture features without duplicate IDs or discarded source IRIs."""
    graph = Graph().parse(DATA / fixture)
    result = convert(graph, do_validate=False, kind=kind, collection_label="Test")
    identifiers = [feature["id"] for feature in result["features"]]
    source_key = "rdf:subject" if kind == "machine" else "uri"
    sources = {feature["properties"][source_key] for feature in result["features"]}
    expected = set(graph.subjects(namespace.RDF.type, namespace.GEO.Feature))
    assert len(identifiers) == len(set(identifiers)) == len(expected)
    assert sources == {str(subject) for subject in expected}
