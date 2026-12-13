"""Download per-event vector inputs for the building-level analysis.

Subcommands
  dat-points  NWS DAT damage points (layer 0) within the event's strata grid, storm date
              within --days of the event -> data/dat_raw/<event>_points.geojson
  overture    Overture Maps building footprints inside the town window, read directly from the
              public S3 GeoParquet (the overturemaps CLI needs a host that may be blocked)
              -> data/overture/<event>_buildings.geojson

Both need <out>/<event>/strata/grid.json and event.json (run events.py and strata.py first).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
import requests
from pyproj import Transformer
from rasterio.transform import Affine

DAT_POINTS_URL = ("https://services.dat.noaa.gov/arcgis/rest/services/"
                  "nws_damageassessmenttoolkit/DamageViewer/FeatureServer/0/query")
OVERTURE_BUCKET = "overturemaps-us-west-2"


def window_bbox(grid: dict, window: list[int] | None = None) -> tuple[float, float, float, float]:
    """lon/lat bbox of a pixel window (col, row, w, h) of the 10 m grid, or of the whole grid."""
    t = Affine(*grid["transform_10m"])
    if window is None:
        h, w = grid["shape_10m"]
        window = [0, 0, w, h]
    c, r, w, h = window
    t = t * Affine.translation(c, r)
    tr = Transformer.from_crs(grid["crs"], 4326, always_xy=True)
    pts = [tr.transform(*(t * (i, j))) for i in (0, w) for j in (0, h)]
    return (min(p[0] for p in pts), min(p[1] for p in pts),
            max(p[0] for p in pts), max(p[1] for p in pts))


def dat_points(bbox, event_utc: pd.Timestamp, days: float) -> gpd.GeoDataFrame:
    feats, offset = [], 0
    while True:
        r = requests.get(DAT_POINTS_URL, timeout=120, params=dict(
            where="1=1", geometry=",".join(map(str, bbox)), geometryType="esriGeometryEnvelope",
            inSR=4326, outSR=4326, spatialRel="esriSpatialRelIntersects", outFields="*",
            returnGeometry="true", f="geojson", resultOffset=offset, resultRecordCount=2000))
        r.raise_for_status()
        page = r.json().get("features", [])
        feats += page
        if len(page) < 2000:
            break
        offset += len(page)
    g = gpd.GeoDataFrame.from_features(feats, crs=4326)
    if g.empty:
        return g
    g["stormdate"] = pd.to_datetime(g["stormdate"], unit="ms", utc=True)
    return g[(g["stormdate"] - event_utc).abs() <= pd.Timedelta(days=days)].reset_index(drop=True)


def overture(bbox, release: str) -> gpd.GeoDataFrame:
    import pyarrow.compute as pc
    import pyarrow.dataset as ds
    import pyarrow.fs as pfs
    import shapely
    xmin, ymin, xmax, ymax = bbox
    fs = pfs.S3FileSystem(anonymous=True, region="us-west-2")
    d = ds.dataset(f"{OVERTURE_BUCKET}/release/{release}/theme=buildings/type=building/",
                   filesystem=fs, format="parquet")
    f = ((pc.field("bbox", "xmin") < xmax) & (pc.field("bbox", "xmax") > xmin)
         & (pc.field("bbox", "ymin") < ymax) & (pc.field("bbox", "ymax") > ymin))
    cols = [c for c in ["id", "geometry", "sources", "subtype", "class", "height", "num_floors"]
            if c in d.schema.names]
    df = d.to_table(filter=f, columns=cols).to_pandas()
    df["geometry"] = df["geometry"].apply(shapely.from_wkb)
    first = lambda s, k: s[0].get(k) if s is not None and len(s) else None  # noqa: E731
    df["source_dataset"] = df["sources"].apply(lambda s: first(s, "dataset"))
    df["source_update"] = df["sources"].apply(lambda s: first(s, "update_time"))
    g = gpd.GeoDataFrame(df.drop(columns="sources"), geometry="geometry", crs=4326)
    g["overture_release"] = release
    return g


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.fetch", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("dat-points", "overture"):
        s = sub.add_parser(name)
        s.add_argument("--event", required=True)
        s.add_argument("--out", default="outputs")
        s.add_argument("--dest", help="output GeoJSON (default under data/)")
    sub.choices["dat-points"].add_argument("--days", type=float, default=1.0,
                                           help="keep points whose storm time is within this many days")
    sub.choices["overture"].add_argument("--release", default="2026-11-18.0")
    a = p.parse_args(argv)

    ev = Path(a.out) / a.event
    grid = json.loads((ev / "strata" / "grid.json").read_text())
    if a.cmd == "dat-points":
        bbox = window_bbox(grid)
        event = pd.Timestamp(json.loads((ev / "event.json").read_text())["start_utc"])
        g = dat_points(bbox, event, a.days)
        dest = Path(a.dest or f"data/dat_raw/{a.event}_points.geojson")
        print(f"{len(g)} DAT points in {tuple(round(v, 4) for v in bbox)}")
        if len(g):
            print(g["efscale"].value_counts().sort_index().to_string())
    else:
        bbox = window_bbox(grid, grid["town_window_10m"])
        g = overture(bbox, a.release)
        dest = Path(a.dest or f"data/overture/{a.event}_buildings.geojson")
        print(f"{len(g)} buildings in town window {tuple(round(v, 4) for v in bbox)}")
        print(g["source_dataset"].value_counts().to_string())
    dest.parent.mkdir(parents=True, exist_ok=True)
    g.to_file(dest, driver="GeoJSON")
    print(f"-> {dest}")


if __name__ == "__main__":
    sys.exit(main())
