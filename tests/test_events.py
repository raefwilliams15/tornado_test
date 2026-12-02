"""Offline tests for events.py using a tiny synthetic SPC-like table."""
import geopandas as gpd
import pytest
from shapely.geometry import LineString

from tornadotrace.events import build_buffer, candidates, to_utc


def _fake_spc():
    rows = [
        dict(om="A-01", date="2024-05-21", time="13:59:00", edat="2024-05-21", etime="14:45:00",
             tz=3, st="IA", mag=4, len=40.0, geometry=LineString([(-94.93, 40.90), (-94.39, 41.33)])),
        dict(om="B-01", date="2024-05-21", time="06:10:00", edat="2024-05-21", etime="06:11:00",
             tz=3, st="IA", mag=0, len=0.7, geometry=LineString([(-95.29, 40.94), (-95.27, 40.94)])),
        dict(om="C-01", date="2024-05-21", time="13:00:00", edat="2024-05-21", etime="13:10:00",
             tz=3, st="NE", mag=2, len=5.0, geometry=LineString([(-96.0, 41.0), (-95.9, 41.0)])),
    ]
    return gpd.GeoDataFrame(rows, crs="EPSG:4326")


def test_to_utc_cst_all_year():
    # May is CDT locally, but SPC tz=3 is CST, so +6 h.
    assert to_utc("2024-05-21", "13:59:00", 3).isoformat() == "2024-05-21T19:59:00+00:00"


def test_candidates_filters_state_and_mag():
    sel = candidates(_fake_spc(), "2024-05-21", "IA", days=0, min_mag=1)
    assert list(sel["om"]) == ["A-01"]


def test_buffer_area_matches_geometry():
    buf = build_buffer(_fake_spc(), ["A-01"], "greenfield", 1000)
    r = buf.iloc[0]
    # Buffer of a line: ~ 2 * r * L + pi r^2
    expected = 2 * 1.0 * r.path_len_km + 3.14159 * 1.0
    assert r.area_km2 == pytest.approx(expected, rel=0.01)
    assert r.start_utc == "2024-05-21T19:59:00+00:00"
    assert buf.crs.to_epsg() == 4326


def test_buffer_unknown_om():
    with pytest.raises(ValueError):
        build_buffer(_fake_spc(), ["nope"], "greenfield", 1000)
