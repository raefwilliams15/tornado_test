"""Building-level table: DAT damage per structure + per-lot Sentinel-2 recovery signal.

Joins NWS DAT damage points (EF rating and degree of damage per structure) to building
footprints (Overture; pre-event Microsoft ML outlines dominate), then for each building's LOT
(footprint buffered by --lot-buffer-m, rasterized on the 10 m town grid, all touched pixels)
computes the per-date median z-score of each index from the harmonic model (harmonic.py fit +
reference-class correction) and the same recovery-day rule as the pixel maps.

IMPORTANT: at 10 m a house is ~1-2 pixels, so this is LOT SURFACE CHANGE (house + yard +
trees), not "house rebuilt". Reference buildings (no DAT point, > --ref-dist-m from the track)
give the false-alarm rate of the per-lot signal.

Output: recovery/buildings.csv (+ .geojson)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.transform import Affine

from .harmonic import SIGN, design, recovery_days, zscores
from .recovery import MILESTONES


def lot_ids(bld: gpd.GeoDataFrame, shape, transform, buffer_m: float) -> np.ndarray:
    """Raster of building row numbers (+1) on the town grid; 0 = no lot.
    Overlapping lots: the later (smaller-index-last) building wins; lots are small, overlap rare."""
    shapes = [(g.buffer(buffer_m), i + 1) for i, g in enumerate(bld.geometry)]
    return rasterize(shapes, out_shape=shape, transform=transform, all_touched=True,
                     dtype="int32")


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.buildings", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--event", required=True)
    p.add_argument("--out", default="outputs")
    p.add_argument("--footprints", required=True)
    p.add_argument("--dat-points", required=True)
    p.add_argument("--match-m", type=float, default=30)
    p.add_argument("--lot-buffer-m", type=float, default=5)
    p.add_argument("--ref-dist-m", type=float, default=1000)
    p.add_argument("--indices", nargs="+", default=["ndvi", "ndmi", "bsi"])
    p.add_argument("--z", type=float, default=2.0)
    p.add_argument("--damage-days", type=int, default=30)
    p.add_argument("--window-days", type=int, default=60)
    p.add_argument("--milestone-window", type=int, default=15)
    p.add_argument("--season", type=int, nargs=2, default=[135, 260], metavar=("DOY0", "DOY1"),
                   help="leaf-on day-of-year window (same as harmonic maps)")
    a = p.parse_args(argv)

    ev = Path(a.out) / a.event
    cd, rd = ev / "ts" / "cube", ev / "recovery"
    grid = json.loads((ev / "strata" / "grid.json").read_text())
    crs = grid["crs"]
    event = pd.Timestamp(json.loads((ev / "event.json").read_text())["start_utc"])

    bld = gpd.read_file(a.footprints).to_crs(crs).reset_index(drop=True)
    pts = gpd.read_file(a.dat_points).to_crs(crs)
    xmin, ymin, xmax, ymax = bld.total_bounds
    pts = pts.cx[xmin:xmax, ymin:ymax]
    # one row per building: worst DAT rating among matched points
    j = gpd.sjoin_nearest(pts, bld[["geometry"]], how="inner", max_distance=a.match_m,
                          distance_col="dat_dist_m")
    j["efnum"] = pd.to_numeric(j["efscale"].str.extract(r"EF(\d)")[0], errors="coerce")
    worst = (j.sort_values("efnum", ascending=False)
             .drop_duplicates("index_right").set_index("index_right"))
    for c in ("efscale", "efnum", "damage_txt", "dod_txt", "dat_dist_m"):
        bld[c] = worst[c].reindex(bld.index)
    bld["dat_rated"] = bld["efscale"].notna()

    c0, r0, w, h = grid["town_window_10m"]
    tr = Affine(*grid["transform_10m"]) * Affine.translation(c0, r0)
    win = (slice(r0, r0 + h), slice(c0, c0 + w))
    dist = rasterio.open(ev / "strata" / "dist_10m.tif").read(1)[win]
    lc = rasterio.open(ev / "strata" / "landcover_10m.tif").read(1)[win].ravel()
    lots = lot_ids(bld, (h, w), tr, a.lot_buffer_m).ravel()
    cx = np.array([g.centroid.x for g in bld.geometry])
    cy = np.array([g.centroid.y for g in bld.geometry])
    col, row = ~tr * (cx, cy)
    inside = (col >= 0) & (col < w) & (row >= 0) & (row < h)
    bld["dist_track_m"] = np.where(inside, dist[np.clip(row.astype(int), 0, h - 1),
                                                np.clip(col.astype(int), 0, w - 1)], np.nan)
    bld["lot_px"] = np.bincount(lots, minlength=len(bld) + 1)[1:]
    bld["group"] = np.where(bld.dat_rated, "DAT-rated",
                            np.where(bld.dist_track_m > a.ref_dist_m, "reference", "unrated-near"))

    dates = pd.read_csv(cd / "dates.csv")
    dt = pd.to_datetime(dates["datetime"], utc=True)
    days = ((dt - event).dt.total_seconds() / 86400).values
    X = design(dt)
    order = np.argsort(lots, kind="stable")
    bounds = np.searchsorted(lots[order], np.arange(len(bld) + 2))
    for ix in a.indices:
        cube = np.load(cd / f"town_{ix}.npy", mmap_mode="r")
        fit = np.load(cd / f"fit_town_{ix}.npz")
        z = next(zscores(cube, fit, X, lc, dist.ravel() > 2000, chunk=cube.shape[1]))[1]
        lotz = np.full((z.shape[0], len(bld)), np.nan, np.float32)
        for b in range(len(bld)):
            px = order[bounds[b + 1]:bounds[b + 2]]
            if px.size:
                with np.errstate(all="ignore"):
                    lotz[:, b] = np.nanmedian(z[:, px], 1)
        rec, dmg, early = recovery_days(lotz, days, SIGN[ix], a.z, a.damage_days, a.window_days,
                                        doy=dt.dt.day_of_year.values, season=tuple(a.season))
        bld[f"{ix}_early_z"] = early
        bld[f"{ix}_anomalous_1mo"] = dmg
        bld[f"{ix}_recovery_days"] = rec
        for lab, day in MILESTONES:
            sel = np.abs(days - day) <= a.milestone_window
            with np.errstate(all="ignore"):
                bld[f"{ix}_z_{lab}"] = np.nanmedian(lotz[sel], 0) if sel.any() else np.nan
        print(f"{ix}: done", flush=True)

    rd.mkdir(exist_ok=True)
    bld.to_file(rd / "buildings.geojson", driver="GeoJSON")
    bld.drop(columns="geometry").to_csv(rd / "buildings.csv", index=False)

    with pd.option_context("display.width", 220):
        g = bld.groupby(["group", "efscale"], dropna=False)
        cols = {"n": ("id", "size")}
        for ix in a.indices:
            cols[f"{ix}_anom1mo_%"] = (f"{ix}_anomalous_1mo", lambda s: round(100 * s.mean()))
            cols[f"{ix}_med_rec_d"] = (f"{ix}_recovery_days",
                                       lambda s: np.nanmedian(np.where(s > 0, s, np.nan)) if (s > 0).any() else np.nan)
            cols[f"{ix}_not_rec"] = (f"{ix}_recovery_days", lambda s: int((s == -1).sum()))
        print(g.agg(**cols).to_string())


if __name__ == "__main__":
    sys.exit(main())
