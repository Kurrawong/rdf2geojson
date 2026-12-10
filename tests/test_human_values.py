"""Regression tests for literal and vocabulary values in the human view."""

import pytest
from rdflib import BNode, Graph, Literal, URIRef, namespace

from rdf2geojson import convert
from rdf2geojson.convert import SourceGraph, make_json_representation_of_obj

EXAMPLE = "https://example.org/"
SOSA = "http://www.w3.org/ns/sosa/"
TERN = "https://w3id.org/tern/ontologies/tern/"


@pytest.mark.parametrize("labelled", [False, True])
def test_custom_literal_has_no_datatype_suffix(labelled):
    """Flatten only the lexical value, whether or not the datatype has a label."""
    graph = Graph()
    datatype = URIRef(EXAMPLE + "Identifier")
    if labelled:
        graph.add((datatype, namespace.RDFS.label, Literal("Identifier")))
    literal = Literal("ABC123", datatype=datatype)
    source = SourceGraph(graph)
    assert make_json_representation_of_obj(source, literal, flatten=True) == "ABC123"
    assert make_json_representation_of_obj(source, literal) == {
        "datatype": str(datatype),
        "value": "ABC123",
    }


def display_graph():
    """Build a feature collection with vocabulary links and custom literal values."""
    graph = Graph()
    feature = URIRef(EXAMPLE + "feature")
    collection = URIRef(EXAMPLE + "collection")
    geometry = BNode()
    graph.add((feature, namespace.RDF.type, namespace.GEO.Feature))
    graph.add((collection, namespace.RDF.type, namespace.GEO.FeatureCollection))
    graph.add((collection, namespace.RDFS.member, feature))
    graph.add((feature, namespace.GEO.hasGeometry, geometry))
    graph.add(
        (
            geometry,
            namespace.GEO.asWKT,
            Literal("POINT (141 -36)", datatype=namespace.GEO.wktLiteral),
        )
    )
    for subject in (feature, collection):
        graph.add(
            (
                subject,
                URIRef(EXAMPLE + "identifier"),
                Literal("ABC123", datatype=URIRef(EXAMPLE + "Identifier")),
            )
        )
        graph.add(
            (
                subject,
                URIRef(EXAMPLE + "vocabulary"),
                URIRef(TERN + "ObservationCollection"),
            )
        )
        graph.add(
            (subject, URIRef(EXAMPLE + "activity"), Literal(SOSA + "Observation"))
        )
        graph.add((subject, URIRef(EXAMPLE + "multiple"), URIRef(SOSA + "Sampling")))
        graph.add((subject, URIRef(EXAMPLE + "multiple"), URIRef(TERN + "Sample")))
        graph.add((subject, URIRef(EXAMPLE + "other"), URIRef(EXAMPLE + "Observation")))
        graph.add(
            (subject, URIRef(EXAMPLE + "text"), Literal("See " + SOSA + "Observation"))
        )
    return graph


def test_human_feature_and_collection_values():
    """Shorten vocabulary property values in both features and collection metadata."""
    result = convert(display_graph(), do_validate=False, kind="human")
    for props in (result["metadata"], result["features"][0]["properties"]):
        assert props["identifier"] == "ABC123"
        assert props["vocabulary"] == "ObservationCollection"
        assert props["activity"] == "Observation"
        assert set(props["multiple"].split("; ")) == {"Sampling", "Sample"}
        assert props["other"] == EXAMPLE + "Observation"
        assert props["text"] == "See " + SOSA + "Observation"
        assert props["uri"].startswith(EXAMPLE)


def test_machine_values_keep_datatypes_and_full_iris():
    """Human display changes must not remove semantic information from machine output."""
    graph = display_graph()
    result = convert(graph, do_validate=False)
    props = result["features"][0]["properties"]
    values = list(props.values())
    assert {"datatype": EXAMPLE + "Identifier", "value": "ABC123"} in values
    assert TERN + "ObservationCollection" in values
    assert SOSA + "Observation" in values
