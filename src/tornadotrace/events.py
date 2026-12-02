"""Load NOAA SPC tornado paths, list candidate segments for an event, build study-area buffers.

Subcommands:
  inspect        print CRS, schema and row count of the SPC path shapefile
  candidates     list SPC rows matching an event's date/state (and nearby days)
  dat-fetch      download NWS Damage Assessment Toolkit (DAT) surveyed tracks near an event
  buffer         buffer the chosen track and write <out>/<event_id>/buffer.geojson
                 (--source dat: DAT surveyed line [default]; --source spc: SPC straight line)

Path geometry decision (2026-12-02): the DAT surveyed track is the primary geometry.
SPC lines are only start->end straight segments; for Greenfield the SPC line runs a median
1.05 km (max 2.4 km) from the surveyed track and misses the town.  The SPC line is still
written (spc_path.geojson) for comparison.

SPC notes (verified against 1950-2025-torn-aspath, 2026-12-02):
  * CRS is EPSG:4326; geometry is a line from (slat, slon) to (elat, elon).
  * Fields: om yr mo dy date time tz st stf stn mag inj fat loss closs
    slat slon elat elon len wid fc edat etime.  (No ns/sn/sg/f1-f4 in this release.)
  * om is a string id like "2405211359-01".
  * tz == 3 means CST (UTC-6) all year, including summer.  len is miles, wid is yards.
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import geopandas as gpd
import pandas as pd
import requests

DAT_LINES_URL = ("https://services.dat.noaa.gov/arcgis/rest/services/"
                 "nws_damageassessmenttoolkit/DamageViewer/FeatureServer/1/query")

# Known events.  The SPC row(s) for each are chosen by the user, then recorded here.
EVENTS = {
    "greenfield": {"name": "Greenfield, IA", "date": "2024-05-21", "state": "IA", "mag": 4},
    "rolling_fork": {"name": "Rolling Fork, MS", "date": "2023-03-24", "state": "MS", "mag": 4},
    "mayfield": {"name": "Mayfield, KY", "date": "2021-12-10", "state": "KY", "mag": 4},
}

TZ_OFFSETS_HOURS = {3: -6, 9: 0}  # SPC tz codes: 3 = CST, 9 = GMT/UTC

EQUAL_AREA_CRS = "EPSG:5070"  # CONUS Albers, metres
SHOW_COLS = ["om", "date", "time", "tz", "st", "mag", "inj", "fat", "len", "wid",
             "slat", "slon", "elat", "elon", "edat", "etime", "fc", "n_vertices"]


def load_spc(path: str | Path) -> gpd.GeoDataFrame:
    gdf = gpd.read_file(path)
    if gdf.crs is None:
        raise ValueError(f"{path} has no CRS")
    gdf["om"] = gdf["om"].astype(str)
    gdf["n_vertices"] = gdf.geometry.apply(
        lambda g: 0 if g is None else sum(len(p.coords) for p in getattr(g, "geoms", [g])))
    return gdf


def to_utc(date: str, time: str, tz: int) -> datetime:
    if tz not in TZ_OFFSETS_HOURS:
        raise ValueError(f"unknown SPC tz code {tz}")
    local = datetime.strptime(f"{date} {time}", "%Y-%m-%d %H:%M:%S")
    return (local - timedelta(hours=TZ_OFFSETS_HOURS[tz])).replace(tzinfo=timezone.utc)


def candidates(gdf: gpd.GeoDataFrame, date: str, state: str, days: int = 1,
               min_mag: int = 0) -> gpd.GeoDataFrame:
    d = pd.Timestamp(date)
    dates = {(d + pd.Timedelta(days=k)).strftime("%Y-%m-%d") for k in range(-days, days + 1)}
    sel = gdf[gdf["date"].isin(dates) & (gdf["st"] == state) & (gdf["mag"] >= min_mag)].copy()
    sel["start_utc"] = [to_utc(r.date, r.time, r.tz).isoformat() for r in sel.itertuples()]
    return sel.sort_values(["mag", "len"], ascending=False)


def spc_rows(gdf: gpd.GeoDataFrame, oms: list[str]) -> gpd.GeoDataFrame:
    rows = gdf[gdf["om"].isin(oms)]
    missing = set(oms) - set(rows["om"])
    if missing:
        raise ValueError(f"om not found: {sorted(missing)}")
    return rows


def spc_times(rows) -> tuple[datetime, datetime]:
    start = min(to_utc(r.date, r.time, r.tz) for r in rows.itertuples())
    end = max(to_utc(r.edat, r.etime, r.tz) for r in rows.itertuples())
    return start, end


def fetch_dat(bbox: tuple[float, float, float, float], date: str, days: int = 1,
              timeout: int = 60) -> gpd.GeoDataFrame:
    """DAT surveyed track lines intersecting bbox (lon/lat) with stormdate within +/- days."""
    params = {
        "where": "1=1", "geometry": ",".join(map(str, bbox)),
        "geometryType": "esriGeometryEnvelope", "inSR": 4326,
        "spatialRel": "esriSpatialRelIntersects", "outFields": "*", "outSR": 4326,
        "f": "geojson",
    }
    r = requests.get(DAT_LINES_URL, params=params, timeout=timeout)
    r.raise_for_status()
    js = r.json()
    if "error" in js:
        raise RuntimeError(f"DAT query failed: {js['error']}")
    if js.get("properties", {}).get("exceededTransferLimit") or js.get("exceededTransferLimit"):
        raise RuntimeError("DAT result truncated (exceededTransferLimit); use a smaller bbox")
    g = gpd.GeoDataFrame.from_features(js["features"], crs="EPSG:4326")
    if g.empty:
        return g
    for c in ("stormdate", "starttime", "endtime"):
        if c in g:
            g[c] = pd.to_datetime(g[c], unit="ms", utc=True, errors="coerce")
    d = pd.Timestamp(date, tz="UTC")
    keep = (g["starttime"] >= d - pd.Timedelta(days=days)) & \
           (g["starttime"] < d + pd.Timedelta(days=days + 1))
    return g[keep].sort_values("efnum", ascending=False)


def build_buffer(gdf: gpd.GeoDataFrame, oms: list[str], event_id: str,
                 buffer_m: float) -> gpd.GeoDataFrame:
    """Buffer of SPC straight-line row(s)."""
    rows = spc_rows(gdf, oms)
    start, end = spc_times(rows)
    return buffer_line(rows, event_id, buffer_m, start, end,
                       {"source": "spc", "spc_om": ",".join(sorted(oms))})


def buffer_line(lines: gpd.GeoDataFrame, event_id: str, buffer_m: float,
                start: datetime, end: datetime, meta: dict) -> gpd.GeoDataFrame:
    path = lines.to_crs(EQUAL_AREA_CRS).geometry.union_all()
    buf = path.buffer(buffer_m)
    out = gpd.GeoDataFrame({
        "event_id": [event_id],
        **{k: [v] for k, v in meta.items()},
        "buffer_m": [buffer_m],
        "start_utc": [start.isoformat()],
        "end_utc": [end.isoformat()],
        "path_len_km": [path.length / 1000],
        "area_km2": [buf.area / 1e6],
    }, geometry=[buf], crs=EQUAL_AREA_CRS)
    return out.to_crs("EPSG:4326")


def _cmd_inspect(a):
    gdf = load_spc(a.spc)
    print(f"file: {a.spc}\nCRS: {gdf.crs.to_string()}\nrows: {len(gdf)}")
    print(f"years: {gdf['yr'].min()}-{gdf['yr'].max()}")
    print("geometry types:", gdf.geom_type.value_counts().to_dict())
    print("\nschema:")
    print(gdf.dtypes.to_string())


def _cmd_candidates(a):
    ev = EVENTS[a.event]
    gdf = load_spc(a.spc)
    sel = candidates(gdf, a.date or ev["date"], a.state or ev["state"], a.days, a.min_mag)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(f"{ev['name']}: {len(sel)} rows on {a.date or ev['date']} +/-{a.days} d "
              f"in {a.state or ev['state']}, mag >= {a.min_mag}")
        print(sel[SHOW_COLS + ["start_utc"]].to_string(index=False))


def _cmd_dat_fetch(a):
    bbox = tuple(float(x) for x in a.bbox.split(","))
    g = fetch_dat(bbox, a.date or EVENTS[a.event]["date"], a.days)
    out = Path(a.dat_file)
    out.parent.mkdir(parents=True, exist_ok=True)
    g.to_file(out, driver="GeoJSON")
    m = g.to_crs(EQUAL_AREA_CRS)
    g = g.assign(len_km=(m.length / 1000).round(2),
                 n_vertices=g.geometry.apply(lambda x: sum(len(p.coords) for p in getattr(x, "geoms", [x]))))
    cols = ["objectid", "event_id", "wfo", "starttime", "endtime", "efscale", "length", "len_km",
            "width", "fatalities", "injuries", "startlat", "startlon", "endlat", "endlon", "qc",
            "n_vertices"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(f"{len(g)} DAT tracks -> {out}")
        print(g[[c for c in cols if c in g]].to_string(index=False))


def _cmd_buffer(a):
    gdf = load_spc(a.spc)
    oms = [s.strip() for s in a.om.split(",") if s.strip()]
    spc = spc_rows(gdf, oms)
    if a.source == "spc":
        buf = build_buffer(gdf, oms, a.event, a.buffer_m)
        line = spc[["geometry"]]
    else:
        if not (a.dat_file and a.dat_objectid):
            sys.exit("--source dat needs --dat-file and --dat-objectid")
        dat = gpd.read_file(a.dat_file)
        ids = {int(x) for x in str(a.dat_objectid).split(",")}
        line = dat[dat["objectid"].astype(int).isin(ids)]
        if len(line) != len(ids):
            sys.exit(f"objectid(s) not found in {a.dat_file}: {ids}")
        start = pd.to_datetime(line["starttime"], utc=True).min().to_pydatetime()
        end = pd.to_datetime(line["endtime"], utc=True).max().to_pydatetime()
        meta = {"source": "dat", "dat_objectid": ",".join(map(str, sorted(ids))),
                "dat_globalid": ",".join(line["globalid"].astype(str)),
                "spc_om": ",".join(sorted(oms))}
        buf = buffer_line(line, a.event, a.buffer_m, start, end, meta)
        s_start, s_end = spc_times(spc)
        if abs((s_start - start).total_seconds()) > 3600:
            print(f"WARNING: DAT start {start} vs SPC start {s_start} differ by > 1 h")
        line = line[["objectid", "geometry"]]
    out_dir = Path(a.out) / a.event
    out_dir.mkdir(parents=True, exist_ok=True)
    buf.to_file(out_dir / "buffer.geojson", driver="GeoJSON")
    line.to_file(out_dir / "path_line.geojson", driver="GeoJSON")
    spc.drop(columns="n_vertices").to_file(out_dir / "spc_path.geojson", driver="GeoJSON")
    if a.source == "dat":
        sl = spc.to_crs(EQUAL_AREA_CRS).geometry.union_all()
        dl = line.to_crs(EQUAL_AREA_CRS).geometry.union_all()
        import numpy as np
        d = np.array([sl.distance(dl.interpolate(f, normalized=True))
                      for f in np.linspace(0, 1, 401)])
        buf["dat_to_spc_median_m"] = float(np.median(d))
        buf["dat_to_spc_max_m"] = float(d.max())
    info = buf.drop(columns="geometry").iloc[0].to_dict()
    info["bounds_wgs84"] = list(buf.total_bounds)
    (out_dir / "event.json").write_text(json.dumps(info, indent=2, default=str))
    print(json.dumps(info, indent=2, default=str))


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.events", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("inspect", help="print CRS and schema")
    s.add_argument("--spc", required=True, help="SPC tornado path shapefile")
    s.set_defaults(func=_cmd_inspect)

    s = sub.add_parser("candidates", help="list candidate SPC rows for an event")
    s.add_argument("--spc", required=True)
    s.add_argument("--event", required=True, choices=sorted(EVENTS))
    s.add_argument("--date", help="override event date (YYYY-MM-DD, SPC local date)")
    s.add_argument("--state", help="override state code")
    s.add_argument("--days", type=int, default=1, help="also show +/- this many days")
    s.add_argument("--min-mag", type=int, default=0)
    s.set_defaults(func=_cmd_candidates)

    s = sub.add_parser("dat-fetch", help="download DAT surveyed tracks near an event")
    s.add_argument("--event", required=True, choices=sorted(EVENTS))
    s.add_argument("--bbox", required=True, help="lon_min,lat_min,lon_max,lat_max")
    s.add_argument("--date", help="override event date (YYYY-MM-DD)")
    s.add_argument("--days", type=int, default=1)
    s.add_argument("--dat-file", required=True, help="output GeoJSON (e.g. data/dat_raw/<event>.geojson)")
    s.set_defaults(func=_cmd_dat_fetch)

    s = sub.add_parser("buffer", help="buffer the chosen track into a study area")
    s.add_argument("--spc", required=True)
    s.add_argument("--event", required=True, choices=sorted(EVENTS))
    s.add_argument("--om", required=True,
                   help="comma-separated SPC om id(s) (always kept for comparison)")
    s.add_argument("--source", choices=["dat", "spc"], default="dat")
    s.add_argument("--dat-file", help="GeoJSON written by dat-fetch")
    s.add_argument("--dat-objectid", help="DAT objectid(s) of the chosen track")
    s.add_argument("--buffer-m", type=float, default=1000.0)
    s.add_argument("--out", default="outputs")
    s.set_defaults(func=_cmd_buffer)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
