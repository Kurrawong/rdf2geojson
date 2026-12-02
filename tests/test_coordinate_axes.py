"""Regression coverage for geographic WKT with mixed axis conventions."""

from pathlib import Path

import pytest
from rdflib import Graph

from rdf2geojson import convert
from rdf2geojson.contrib.geomet import wkt

DATA = Path(__file__).parent / "data"


@pytest.mark.parametrize("srid", [4326, 4283, 7844])
@pytest.mark.parametrize(
    "prefix",
    [
        "SRID={};",
        "<http://www.opengis.net/def/crs/EPSG/0/{}> ",
        "<urn:ogc:def:crs:EPSG::{}> ",
    ],
)
@pytest.mark.parametrize(
    "position", ["141.3016669 -36.8319451", "-36.8319451 141.3016669"]
)
def test_geographic_point_axis_orders(srid, prefix, position):
    """Normalize both unambiguous axis orders for supported geographic CRSs."""
    geometry = wkt.loads(prefix.format(srid) + f"POINT ({position})")
    assert geometry["coordinates"] == [141.3016669, -36.8319451]


@pytest.mark.parametrize(
    "prefix", ["", "<http://www.opengis.net/def/crs/OGC/1.3/CRS84> "]
)
def test_longitude_first_defaults(prefix):
    """Keep default WKT and CRS84 longitude-first, even for ambiguous values."""
    assert wkt.loads(prefix + "POINT (12 45)")["coordinates"] == [12, 45]


def test_ambiguous_epsg_point_uses_declared_order():
    """Do not guess axis order when both ordinates fall within latitude bounds."""
    assert wkt.loads("SRID=4326;POINT (45 12)")["coordinates"] == [12, 45]


@pytest.mark.parametrize(
    "position", ["141 -36 20", "-36 141 20", "141 -36 20 7", "-36 141 20 7"]
)
def test_extra_ordinates_are_preserved(position):
    """Only longitude and latitude change; elevation and measures stay in place."""
    coordinates = wkt.loads(f"SRID=7844;POINT ({position})")["coordinates"]
    assert coordinates == [141, -36, *map(float, position.split()[2:])]


@pytest.mark.parametrize(
    "text,expected",
    [
        ("POINT (141 -36)", [141, -36]),
        ("LINESTRING (141 -36, 142 -37)", [[141, -36], [142, -37]]),
        ("MULTIPOINT ((141 -36), (142 -37))", [[141, -36], [142, -37]]),
        (
            "POLYGON ((141 -36, 142 -36, 142 -37, 141 -36))",
            [[[141, -36], [142, -36], [142, -37], [141, -36]]],
        ),
        ("MULTILINESTRING ((141 -36, 142 -37))", [[[141, -36], [142, -37]]]),
        (
            "MULTIPOLYGON (((141 -36, 142 -36, 142 -37, 141 -36)))",
            [[[[141, -36], [142, -36], [142, -37], [141, -36]]]],
        ),
    ],
)
def test_nested_geographic_coordinates(text, expected):
    """Repair positions at every nesting depth used by GeoJSON geometries."""
    assert wkt.loads("SRID=4326;" + text)["coordinates"] == expected


def test_geometry_collection_mixed_axis_orders():
    """Normalize each member of a collection, including nested collections."""
    geometry = wkt.loads(
        "SRID=4326;GEOMETRYCOLLECTION (POINT (141 -36), "
        "GEOMETRYCOLLECTION (POINT (-37 142)))"
    )
    assert geometry["geometries"][0]["coordinates"] == [141, -36]
    assert geometry["geometries"][1]["geometries"][0]["coordinates"] == [142, -37]


@pytest.mark.parametrize(
    "text", ["POINT EMPTY", "POLYGON EMPTY", "GEOMETRYCOLLECTION EMPTY"]
)
def test_empty_geometries(text):
    """Leave empty geometries empty without attempting coordinate repair."""
    geometry = wkt.loads("SRID=4326;" + text)
    assert geometry.get("coordinates", geometry.get("geometries")) == []


@pytest.mark.parametrize(
    "fixture", ["test_01b_crs.ttl", "test_01c_srid.ttl", "test_01d_gda94.ttl"]
)
def test_crs_fixtures_match_longitude_first_baseline(fixture):
    """CRS-tagged fixture geometries must match the equivalent CRS84 fixture."""
    baseline = convert(Graph().parse(DATA / "test_01.ttl"))
    expected = {
        feature["id"]: feature["geometry"]["coordinates"]
        for feature in baseline["features"]
    }
    result = convert(Graph().parse(DATA / fixture))
    actual = {
        feature["id"]: feature["geometry"]["coordinates"]
        for feature in result["features"]
    }
    assert actual == expected


def test_monitor_coordinates_remain_in_australia():
    """Preserve the known monitor location rather than generating latitude 141."""
    result = convert(
        Graph().parse(DATA / "monitor-ca382f68-cb68-4fbe-a2ef-751ab2028fc7.ttl"),
        collection_label="Monitor",
    )
    assert len(result["features"]) == 140
    for feature in result["features"]:
        assert feature["geometry"]["type"] == "Point"
        assert feature["geometry"]["coordinates"] == pytest.approx(
            [141.3016669, -36.8319451], abs=1e-6
        )
