"""Search Sentinel-2 L2A on Earth Search for an event's observation windows and write a manifest.

For every candidate scene the SCL band is read over the study-area buffer (windowed read, 20 m)
to get `coverage` (share of the buffer inside the tile's data footprint) and `valid_fraction`
(share of covered pixels not masked as cloud/shadow/cirrus/saturated/snow).

Windows (relative to the event start, UTC):
  baseline  [-baseline_days, event)         rule: closest qualifying scene to the event
  post      (event end, +post_days]         rule: FIRST qualifying scene after the event
  recovery  +365 d +/- recovery_halfwidth   rule: closest qualifying scene to +365 d
"Closest" allows a tolerance: among qualifying scenes within --tie-days of the closest one,
the one with the highest valid_fraction wins.

A scene qualifies if coverage >= --min-coverage and valid_fraction >= --min-valid.
All scenes are restricted to one primary MGRS tile (the tile with the best buffer coverage)
so before/after rasters share one pixel grid.  Alternatives are logged in the manifest.

Outputs in <out>/<event_id>/:  manifest_candidates.csv (every scene), manifest.csv (selected).
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timedelta
from pathlib import Path

import geopandas as gpd
import pandas as pd
from pystac_client import Client

from .masking import scl_stats

STAC_URL = "https://earth-search.aws.element84.com/v1"
ASSETS = ["red", "green", "blue", "nir", "swir16", "scl"]


def windows_for(start: datetime, end: datetime, baseline_days: int, post_days: int,
                recovery_halfwidth: int) -> dict:
    rec_target = start + timedelta(days=365)
    return {
        "baseline": dict(lo=start - timedelta(days=baseline_days), hi=start - timedelta(seconds=1),
                         target=start, rule="closest"),
        "post": dict(lo=end, hi=end + timedelta(days=post_days), target=end, rule="first"),
        "recovery": dict(lo=rec_target - timedelta(days=recovery_halfwidth),
                         hi=rec_target + timedelta(days=recovery_halfwidth),
                         target=rec_target, rule="closest"),
    }


def item_row(item, window: str) -> dict:
    p = item.properties
    row = {
        "window": window,
        "item_id": item.id,
        "datetime": p["datetime"],
        "tile": p.get("grid:code", "").replace("MGRS-", ""),
        "platform": p.get("platform"),
        "eo_cloud_cover": p.get("eo:cloud_cover"),
        "nodata_pixel_pct": p.get("s2:nodata_pixel_percentage"),
        "processing_baseline": p.get("s2:processing_baseline"),
        "boa_offset_applied": p.get("earthsearch:boa_offset_applied"),
        "epsg": p.get("proj:epsg") or p.get("proj:code"),
    }
    for k in ASSETS:
        a = item.assets.get(k)
        row[f"href_{k}"] = a.href if a else None
        rb = (a.extra_fields.get("raster:bands") or [{}])[0] if a else {}
        if k != "scl":
            row[f"scale_{k}"] = rb.get("scale")
            row[f"offset_{k}"] = rb.get("offset")
    return row


def search(collection: str, geom, lo: datetime, hi: datetime, max_cloud: float):
    client = Client.open(STAC_URL)
    s = client.search(collections=[collection], intersects=geom.__geo_interface__,
                      datetime=f"{lo:%Y-%m-%dT%H:%M:%SZ}/{hi:%Y-%m-%dT%H:%M:%SZ}",
                      query={"eo:cloud_cover": {"lt": max_cloud}}, max_items=500)
    return list(s.items())


def select(cands: pd.DataFrame, windows: dict, min_cov: float, min_valid: float,
           tile: str, tie_days: float = 7.0) -> pd.DataFrame:
    rows = []
    for name, w in windows.items():
        c = cands[(cands.window == name) & (cands.tile == tile)].copy()
        c["dt"] = pd.to_datetime(c["datetime"], utc=True)
        q = c[(c.coverage >= min_cov) & (c.valid_fraction >= min_valid)]
        n_tot, n_q = len(c), len(q)
        if q.empty:
            rows.append({"window": name, "item_id": None,
                         "selection_reason": f"no qualifying scene ({n_tot} candidates on {tile})"})
            continue
        if w["rule"] == "first":
            pick = q.sort_values("dt").iloc[0]
            why = "first scene after event"
        else:
            q = q.assign(dist=(q.dt - pd.Timestamp(w["target"])).abs())
            near = q[q.dist <= q.dist.min() + pd.Timedelta(days=tie_days)]
            pick = near.sort_values(["valid_fraction", "dist"], ascending=[False, True]).iloc[0]
            why = (f"clearest of {len(near)} qualifying scene(s) within {tie_days:g} d of the "
                   f"closest to target {w['target']:%Y-%m-%d}")
        r = pick.drop(labels=[x for x in ("dt", "dist") if x in pick.index]).to_dict()
        r["selection_reason"] = (f"{why}; {n_q}/{n_tot} candidates qualified "
                                 f"(coverage>={min_cov}, valid>={min_valid})")
        rows.append(r)
    return pd.DataFrame(rows)


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.stac_search", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--event", required=True, help="event id (folder under --out)")
    p.add_argument("--out", default="outputs")
    p.add_argument("--collection", default="sentinel-2-c1-l2a",
                   help="Earth Search collection (default: reprocessed C1, uniform baseline)")
    p.add_argument("--max-cloud", type=float, default=60.0, help="scene eo:cloud_cover prefilter")
    p.add_argument("--min-valid", type=float, default=0.8)
    p.add_argument("--min-coverage", type=float, default=0.98)
    p.add_argument("--baseline-days", type=int, default=90)
    p.add_argument("--post-days", type=int, default=60)
    p.add_argument("--recovery-halfwidth", type=int, default=45)
    p.add_argument("--tie-days", type=float, default=7.0,
                   help="tolerance for the 'closest' rule (see above)")
    p.add_argument("--tile", help="force the primary MGRS tile (default: best coverage)")
    p.add_argument("--no-snow-mask", action="store_true")
    p.add_argument("--reuse-candidates", action="store_true",
                   help="re-run selection from an existing manifest_candidates.csv")
    a = p.parse_args(argv)

    ev_dir = Path(a.out) / a.event
    info = json.loads((ev_dir / "event.json").read_text())
    buf = gpd.read_file(ev_dir / "buffer.geojson")
    geom = buf.geometry.iloc[0]
    start = datetime.fromisoformat(info["start_utc"])
    end = datetime.fromisoformat(info["end_utc"])
    windows = windows_for(start, end, a.baseline_days, a.post_days, a.recovery_halfwidth)

    cand_path = ev_dir / "manifest_candidates.csv"
    if a.reuse_candidates and cand_path.exists():
        cands = pd.read_csv(cand_path, dtype={"processing_baseline": str})
        print(f"reusing {cand_path} ({len(cands)} scenes)")
    else:
        cands = _score_candidates(a, buf, geom, windows)
        cands.to_csv(cand_path, index=False)
    _select_and_write(a, cands, windows, ev_dir)


def _score_candidates(a, buf, geom, windows) -> pd.DataFrame:
    rows = []
    for name, w in windows.items():
        items = search(a.collection, geom, w["lo"], w["hi"], a.max_cloud)
        print(f"{name}: {len(items)} items {w['lo']:%Y-%m-%d} .. {w['hi']:%Y-%m-%d}", flush=True)
        for it in items:
            r = item_row(it, name)
            geom_src = buf.to_crs(r["epsg"]).geometry.iloc[0]
            try:
                r.update(scl_stats(r["href_scl"], geom_src, mask_snow=not a.no_snow_mask))
            except Exception as e:  # record, don't hide
                r.update(coverage=None, valid_fraction=None, error=repr(e))
            print(f"  {r['item_id']:45s} cc={r['eo_cloud_cover']:6.2f} "
                  f"cov={r.get('coverage') or 0:.3f} valid={r.get('valid_fraction') or 0:.3f}",
                  flush=True)
            rows.append(r)

    cands = pd.DataFrame(rows)
    cands.insert(0, "collection", a.collection)
    return cands


def _select_and_write(a, cands, windows, ev_dir):
    by_tile = cands.groupby("tile")["coverage"].median().sort_values(ascending=False)
    print("\nmedian buffer coverage by tile:\n" + by_tile.to_string())
    tile = a.tile or by_tile.index[0]

    sel = select(cands, windows, a.min_coverage, a.min_valid, tile, a.tie_days)
    sel.insert(0, "event_id", a.event)
    sel.to_csv(ev_dir / "manifest.csv", index=False)
    cols = ["window", "item_id", "datetime", "coverage", "valid_fraction",
            "processing_baseline", "selection_reason"]
    print(f"\nprimary tile: {tile}\n" + sel[[c for c in cols if c in sel]].to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
