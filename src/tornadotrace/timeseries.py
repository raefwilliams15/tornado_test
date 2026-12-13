"""Sentinel-2 time series for the recovery analysis.

Subcommands
  search   list every scene on the event tile from --start to --end, score cloud cover over the
           analysis zones with SCL, write <out>/<event>/ts/scenes.csv (one row per usable scene,
           ordered so that a partial run already spans the whole period).
  extract  extract scenes [--index K --count N] (strided) -> one .npz per scene in ts/scenes/
  run      extract all scenes with a local process pool (--workers)

Collections: sentinel-2-c1-l2a everywhere it exists; sentinel-2-l2a fills dates C1 lacks
(mainly 2022). l2a scenes with processing baseline >= 04.00 and
earthsearch:boa_offset_applied == False are EXCLUDED: their metadata is contradictory
(offset -0.1 listed but flagged "not applied"), so their reflectance offset is unknown.

Per-scene .npz (reflectance stored as int16 = round(reflectance * 10000), nodata -32768):
  corridor   (7, Npix)  20 m, pixels with zone_20m > 0, bands BANDS
  corridor_scl (Npix)   uint8 SCL (20 m native)
  town       (7, H, W)  10 m town window (20 m bands bilinear to 10 m)
  town_scl   (H, W)     uint8 SCL nearest to 10 m
  meta       JSON string: item id, datetime, collection, baseline, scale/offset used, timings
10 m bands are read at 20 m for the corridor with out_shape (GDAL may use the COG overview).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pystac_client import Client
from rasterio.enums import Resampling
from rasterio.transform import Affine
from rasterio.windows import Window

from .masking import SCL_MASK_ALWAYS, SCL_SNOW, gdal_env

STAC_URL = "https://earth-search.aws.element84.com/v1"
BANDS = ["blue", "green", "red", "nir", "nir08", "swir16", "swir22"]
NODATA = -32768


# ----------------------------------------------------------------------------- search
def _rows(items, collection):
    out = []
    for it in items:
        p = it.properties
        r = {"item_id": it.id, "collection": collection, "datetime": p["datetime"],
             "date": p["datetime"][:10], "tile": p.get("grid:code", "").replace("MGRS-", ""),
             "platform": p.get("platform"), "eo_cloud_cover": p.get("eo:cloud_cover"),
             "processing_baseline": p.get("s2:processing_baseline"),
             "boa_offset_applied": p.get("earthsearch:boa_offset_applied")}
        for b in BANDS + ["scl"]:
            a = it.assets[b]
            r[f"href_{b}"] = a.href
            if b != "scl":
                rb = (a.extra_fields.get("raster:bands") or [{}])[0]
                r[f"scale_{b}"], r[f"offset_{b}"] = rb.get("scale"), rb.get("offset")
        out.append(r)
    return pd.DataFrame(out)


def _ambiguous_offset(df):
    pb = pd.to_numeric(df["processing_baseline"], errors="coerce")
    return (df["collection"] == "sentinel-2-l2a") & (pb >= 4.0) & (df["boa_offset_applied"] == False)  # noqa: E712


def scl_score(href: str, grid: dict, zone20: np.ndarray) -> dict:
    with gdal_env(), rasterio.open(href) as s:
        r0, c0 = grid["tile_row_off"] // 2, grid["tile_col_off"] // 2
        h, w = grid["shape_20m"]
        scl = s.read(1, window=Window(c0, r0, w, h), boundless=True, fill_value=0)
    m = zone20 > 0
    has = m & (scl != 0)
    good = has & ~np.isin(scl, SCL_MASK_ALWAYS + (SCL_SNOW,))
    out = {"coverage": has.sum() / m.sum(), "valid_fraction": good.sum() / max(has.sum(), 1)}
    for z, name in ((1, "core"), (4, "control")):
        zm = zone20 == z
        out[f"valid_{name}"] = (zm & good).sum() / zm.sum()
    return out


def spread_order(n: int) -> list[int]:
    """Order 0..n-1 so any prefix is spread over the whole range (bit-reversal style)."""
    order, seen, step = [], set(), 1 << max(n - 1, 1).bit_length()
    while step >= 1:
        for i in range(0, n, step):
            if i not in seen:
                seen.add(i); order.append(i)
        step //= 2
    return order


def cmd_search(a):
    ev = Path(a.out) / a.event
    grid = json.loads((ev / "strata" / "grid.json").read_text())
    with rasterio.open(ev / "strata" / "zone_20m.tif") as s:
        zone20 = s.read(1)
    all_csv = ev / "ts" / "scenes_all.csv"
    if a.reuse_scores and all_csv.exists():
        df = pd.read_csv(all_csv, dtype={"processing_baseline": str})
        print(f"reusing scores from {all_csv}")
        return _select(a, ev, df)
    import geopandas as gpd
    aoi = gpd.read_file(ev / "buffer.geojson").geometry.iloc[0].__geo_interface__
    cl = Client.open(STAC_URL)
    dfs = []
    for col in ("sentinel-2-c1-l2a", "sentinel-2-l2a"):
        items = list(cl.search(collections=[col], intersects=aoi, datetime=f"{a.start}/{a.end}",
                               query={"eo:cloud_cover": {"lt": a.max_cloud}},
                               max_items=5000).items())
        df = _rows(items, col)
        print(f"{col}: {len(df)} items", flush=True)
        dfs.append(df)
    c1, l2a = dfs
    tile = a.tile or c1["tile"].mode().iloc[0]
    c1, l2a = c1[c1.tile == tile], l2a[l2a.tile == tile]
    # l2a only fills (date, platform) pairs that C1 lacks
    key = lambda d: d["date"] + "_" + d["platform"].astype(str)  # noqa: E731
    l2a = l2a[~key(l2a).isin(set(key(c1)))]
    amb = _ambiguous_offset(l2a)
    print(f"tile {tile}: C1 {len(c1)}, l2a fill {len(l2a)} "
          f"(excluding {int(amb.sum())} with ambiguous offset)", flush=True)
    df = pd.concat([c1, l2a[~amb]], ignore_index=True)
    df = df.drop_duplicates(subset=["date", "platform"], keep="first")

    with ThreadPoolExecutor(a.threads) as ex:
        futs = {ex.submit(scl_score, h, grid, zone20): i for i, h in df["href_scl"].items()}
        for k, f in enumerate(as_completed(futs), 1):
            i = futs[f]
            try:
                for kk, vv in f.result().items():
                    df.loc[i, kk] = vv
            except Exception as e:
                df.loc[i, "error"] = repr(e)
            if k % 50 == 0:
                print(f"  scored {k}/{len(df)}", flush=True)
    df = df.sort_values("datetime").reset_index(drop=True)
    (ev / "ts").mkdir(exist_ok=True)
    df.to_csv(all_csv, index=False)
    _select(a, ev, df)


def _select(a, ev, df):
    df["usable"] = (df["coverage"] >= a.min_coverage) & (df["valid_core"] >= a.min_valid_core)
    use = df[df.usable].reset_index(drop=True)
    use = use.iloc[spread_order(len(use))].reset_index(drop=True)
    use.insert(0, "scene_idx", range(len(use)))
    use.to_csv(ev / "ts" / "scenes.csv", index=False)
    print(f"usable: {len(use)} of {len(df)} (coverage>={a.min_coverage}, "
          f"valid_core>={a.min_valid_core})")
    print(df.assign(year=df.date.str[:4]).groupby(["year", "collection"])["usable"]
          .agg(["count", "sum"]).to_string())


# ----------------------------------------------------------------------------- extract
def effective_offset(row: pd.Series, band: str) -> float:
    """Offset to apply to DN*scale.

    Earth Search `sentinel-2-l2a` items flagged earthsearch:boa_offset_applied == True already
    have the -1000 DN BOA offset removed from the pixel values, yet still list offset -0.1 in
    raster:bands.  Applying it again makes dark pixels negative (verified for Greenfield 2022:
    86% of clear blue values < 0 and water at -0.065 vs ~0.04 in every C1 year; with offset 0
    the 1st-percentile blue is 0.027, matching C1's 0.025-0.027).  So: offset 0 for those items,
    otherwise the listed raster:bands offset.  C1 items carry no flag and need the listed offset.
    """
    if row.get("collection") == "sentinel-2-l2a" and str(row.get("boa_offset_applied")) == "True":
        return 0.0
    off = row[f"offset_{band}"]
    return 0.0 if off is None or pd.isna(off) else float(off)


def _refl(dn, scale, offset):
    r = np.full(dn.shape, NODATA, np.int16)
    ok = dn > 0
    off = 0.0 if offset is None or pd.isna(offset) else float(offset)
    v = (dn[ok].astype("float32") * float(scale) + off) * 10000.0
    r[ok] = np.clip(np.round(v), -32767, 32767).astype(np.int16)
    return r


def extract_scene(row: pd.Series, grid: dict, corridor_idx: np.ndarray, out_path: Path) -> dict:
    t0 = time.perf_counter()
    r0, c0 = grid["tile_row_off"], grid["tile_col_off"]
    h10, w10 = grid["shape_10m"]
    h20, w20 = grid["shape_20m"]
    tc, tr, tw, th = grid["town_window_10m"]
    corr = np.empty((len(BANDS), corridor_idx.size), np.int16)
    town = np.empty((len(BANDS), th, tw), np.int16)
    nbytes = 0
    with gdal_env():
        for k, b in enumerate(BANDS + ["scl"]):
            with rasterio.open(row[f"href_{b}"]) as s:
                native10 = s.res[0] == 10
                if native10:
                    a20 = s.read(1, window=Window(c0, r0, w10, h10), out_shape=(h20, w20),
                                 resampling=Resampling.average, boundless=True, fill_value=0)
                    a10 = s.read(1, window=Window(c0 + tc, r0 + tr, tw, th),
                                 boundless=True, fill_value=0)
                else:
                    a20 = s.read(1, window=Window(c0 // 2, r0 // 2, w20, h20),
                                 boundless=True, fill_value=0)
                    rs = Resampling.nearest if b == "scl" else Resampling.bilinear
                    a10 = s.read(1, window=Window((c0 + tc) / 2, (r0 + tr) / 2, tw / 2, th / 2),
                                 out_shape=(th, tw), resampling=rs, boundless=True, fill_value=0)
                nbytes += a20.nbytes + a10.nbytes
            if b == "scl":
                scl20, scl10 = a20.ravel()[corridor_idx], a10
            else:
                sc, of = row[f"scale_{b}"], effective_offset(row, b)
                corr[k] = _refl(a20.ravel()[corridor_idx], sc, of)
                town[k] = _refl(a10, sc, of)
    t1 = time.perf_counter()
    meta = {k: (None if pd.isna(row[k]) else row[k]) for k in
            ("item_id", "datetime", "collection", "processing_baseline", "boa_offset_applied")}
    meta["scale_offset"] = {b: [row[f"scale_{b}"], effective_offset(row, b)] for b in BANDS}
    meta["listed_offset"] = {b: row[f"offset_{b}"] for b in BANDS}
    tmp = out_path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, corridor=corr, corridor_scl=scl20, town=town, town_scl=scl10,
                        meta=json.dumps(meta, default=str))
    os.replace(tmp, out_path)
    t2 = time.perf_counter()
    return {"item_id": row["item_id"], "read_s": t1 - t0, "write_s": t2 - t1,
            "bytes_decoded": nbytes, "pid": os.getpid()}


_G = {}


def _init(ev_dir: str):
    ev = Path(ev_dir)
    _G["grid"] = json.loads((ev / "strata" / "grid.json").read_text())
    with rasterio.open(ev / "strata" / "zone_20m.tif") as s:
        _G["idx"] = np.flatnonzero(s.read(1).ravel() > 0)
    _G["ev"] = ev


def _task(row_dict):
    row = pd.Series(row_dict)
    out = _G["ev"] / "ts" / "scenes" / f"{row['item_id']}.npz"
    if out.exists():
        return {"item_id": row["item_id"], "skipped": True}
    try:
        return extract_scene(row, _G["grid"], _G["idx"], out)
    except Exception as e:
        return {"item_id": row["item_id"], "error": repr(e)}


def _load(a):
    ev = Path(a.out) / a.event
    (ev / "ts" / "scenes").mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(ev / "ts" / "scenes.csv", dtype={"processing_baseline": str})
    if a.limit:
        df = df.head(a.limit)
    np.save(ev / "ts" / "corridor_index.npy", np.flatnonzero(
        rasterio.open(ev / "strata" / "zone_20m.tif").read(1).ravel() > 0))
    return ev, df


def cmd_extract(a):
    ev, df = _load(a)
    _init(str(ev))
    n_err = 0
    for _, r in df.iloc[a.index::a.count].iterrows():
        res = _task(r.to_dict())
        n_err += "error" in res
        print(json.dumps(res, default=str), flush=True)
    if n_err:  # non-zero exit so a Kubernetes Job retries; finished scenes are skipped on retry
        print(f"{n_err} scene(s) failed", flush=True)
        return 1


def cmd_run(a):
    ev, df = _load(a)
    log = ev / "ts" / "extract_log.jsonl"
    t0 = time.time()
    n_ok = n_err = 0
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(str(ev),)) as ex:
        futs = [ex.submit(_task, r) for r in df.to_dict("records")]
        with open(log, "a") as fh:
            for k, f in enumerate(as_completed(futs), 1):
                res = f.result()
                res["t_done_epoch"] = time.time()
                fh.write(json.dumps(res, default=str) + "\n"); fh.flush()
                n_err += "error" in res
                n_ok += "error" not in res
                if k % 10 == 0 or "error" in res:
                    print(f"{k}/{len(futs)} done, {n_err} errors, "
                          f"{(time.time() - t0) / 60:.1f} min  {res.get('error', '')}", flush=True)
    print(f"finished: {n_ok} ok, {n_err} errors in {(time.time() - t0) / 60:.1f} min")


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.timeseries", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("search", "extract", "run"):
        s = sub.add_parser(name)
        s.add_argument("--event", required=True)
        s.add_argument("--out", default="outputs")
        if name == "search":
            s.add_argument("--start", default="2021-01-01")
            s.add_argument("--end", default="2026-12-01")
            s.add_argument("--max-cloud", type=float, default=80)
            s.add_argument("--min-coverage", type=float, default=0.85,
                           help="share of analysis-zone pixels inside the scene footprint")
            s.add_argument("--reuse-scores", action="store_true",
                           help="reselect from an existing ts/scenes_all.csv")
            s.add_argument("--min-valid-core", type=float, default=0.3,
                           help="share of core-zone pixels that must be clear")
            s.add_argument("--tile")
            s.add_argument("--threads", type=int, default=8)
            s.set_defaults(func=cmd_search)
        else:
            s.add_argument("--limit", type=int, help="only the first N scenes of scenes.csv")
            if name == "extract":
                s.add_argument("--index", type=int, default=0)
                s.add_argument("--count", type=int, default=1)
                s.set_defaults(func=cmd_extract)
            else:
                s.add_argument("--workers", type=int, default=4)
                s.set_defaults(func=cmd_run)
    a = p.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
