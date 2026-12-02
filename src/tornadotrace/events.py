"""Load NOAA SPC tornado paths, list candidate segments for an event, build study-area buffers.

Subcommands:
  inspect     print CRS, schema and row count of the SPC path shapefile
  candidates  list SPC rows matching an event's date/state (and nearby days)
  buffer      buffer the chosen SPC row(s) and write <out>/<event_id>/buffer.geojson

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


def build_buffer(gdf: gpd.GeoDataFrame, oms: list[str], event_id: str,
                 buffer_m: float) -> gpd.GeoDataFrame:
    rows = gdf[gdf["om"].isin(oms)]
    missing = set(oms) - set(rows["om"])
    if missing:
        raise ValueError(f"om not found: {sorted(missing)}")
    path = rows.to_crs(EQUAL_AREA_CRS).geometry.union_all()
    buf = path.buffer(buffer_m)
    start = min(to_utc(r.date, r.time, r.tz) for r in rows.itertuples())
    end = max(to_utc(r.edat, r.etime, r.tz) for r in rows.itertuples())
    out = gpd.GeoDataFrame({
        "event_id": [event_id],
        "spc_om": [",".join(sorted(oms))],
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


def _cmd_buffer(a):
    gdf = load_spc(a.spc)
    oms = [s.strip() for s in a.om.split(",") if s.strip()]
    buf = build_buffer(gdf, oms, a.event, a.buffer_m)
    out_dir = Path(a.out) / a.event
    out_dir.mkdir(parents=True, exist_ok=True)
    buf.to_file(out_dir / "buffer.geojson", driver="GeoJSON")
    gdf[gdf["om"].isin(oms)].drop(columns="n_vertices").to_file(
        out_dir / "spc_path.geojson", driver="GeoJSON")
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

    s = sub.add_parser("buffer", help="buffer chosen SPC row(s) into a study area")
    s.add_argument("--spc", required=True)
    s.add_argument("--event", required=True, choices=sorted(EVENTS))
    s.add_argument("--om", required=True, help="comma-separated SPC om id(s) to use")
    s.add_argument("--buffer-m", type=float, default=1000.0)
    s.add_argument("--out", default="outputs")
    s.set_defaults(func=_cmd_buffer)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
