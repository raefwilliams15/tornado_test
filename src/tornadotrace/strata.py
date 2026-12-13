"""Analysis grid and strata for the recovery time series.

Builds, for one event, on the Sentinel-2 tile grid:
  grid.json            CRS, 10 m transform/shape, 20 m transform/shape, town window (10 m)
  landcover_10m.tif    ESA WorldCover 2021 v200 classes, nearest-resampled to the 10 m grid
  landcover_20m.tif    20 m class where >= 3 of the 4 underlying 10 m pixels agree, else 0 (mixed)
  dist_10m.tif / dist_20m.tif   distance (m) to the DAT track line (pixel centres)
  zone_10m.tif / zone_20m.tif   zone codes, see ZONES
  strata_summary.csv   pixel counts per zone x class (20 m)

Zones (distance to the DAT track):
  1 core     0-250 m
  2 mid      250-1000 m
  3 gap      1000-2000 m  (not used: transition)
  4 control  2000-5000 m, excluding pixels within --other-track-m of any OTHER DAT track that day
  0 outside / excluded
The grid covers the track buffered by 5 km plus a margin; the town window is a square of
--town-half-m around --town-lon/--town-lat.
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
from pyproj import Transformer
from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.transform import Affine
from rasterio.warp import reproject
from scipy import ndimage

from .masking import gdal_env

WORLDCOVER_URL = ("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
                  "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")
WC_CLASSES = {10: "tree", 20: "shrub", 30: "grass", 40: "crop", 50: "built", 60: "bare",
              70: "snow", 80: "water", 90: "wetland", 95: "mangrove", 100: "moss"}
ZONES = {1: "core", 2: "mid", 3: "gap", 4: "control"}


def worldcover_tile(lon: float, lat: float) -> str:
    """3x3-degree tile name containing (lon, lat), e.g. N39W096."""
    la = int(np.floor(lat / 3) * 3)
    lo = int(np.floor(lon / 3) * 3)
    return f"{'N' if la >= 0 else 'S'}{abs(la):02d}{'E' if lo >= 0 else 'W'}{abs(lo):03d}"


def make_grid(ref_href: str, line_geom, outer_m: float, margin_m: float,
              town_lonlat, town_half_m: float) -> dict:
    """10 m grid aligned to the S2 tile (and to its 20 m grid: even offsets/sizes)."""
    with gdal_env(), rasterio.open(ref_href) as s:
        crs, t, W, H = s.crs, s.transform, s.width, s.height
    g = gpd.GeoSeries([line_geom], crs="EPSG:4326").to_crs(crs).iloc[0]
    xmin, ymin, xmax, ymax = g.buffer(outer_m + margin_m).bounds
    c0 = int(np.floor((xmin - t.c) / t.a / 2) * 2)
    c1 = int(np.ceil((xmax - t.c) / t.a / 2) * 2)
    r0 = int(np.floor((ymax - t.f) / t.e / 2) * 2)
    r1 = int(np.ceil((ymin - t.f) / t.e / 2) * 2)
    c0, r0, c1, r1 = max(c0, 0), max(r0, 0), min(c1, W), min(r1, H)
    t10 = t * Affine.translation(c0, r0)
    tx, ty = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(*town_lonlat)
    tc, tr = ~t10 * (tx, ty)
    h = int(round(town_half_m / 10 / 2) * 2)
    town = [int(tc) // 2 * 2 - h, int(tr) // 2 * 2 - h, 2 * h, 2 * h]  # col, row, w, h (10 m)
    return {"crs": crs.to_string(), "tile_col_off": c0, "tile_row_off": r0,
            "transform_10m": list(t10)[:6], "shape_10m": [r1 - r0, c1 - c0],
            "transform_20m": list(t10 * Affine.scale(2))[:6],
            "shape_20m": [(r1 - r0) // 2, (c1 - c0) // 2],
            "town_window_10m": town, "town_lonlat": list(town_lonlat)}


def worldcover_tiles(grid: dict) -> list[str]:
    """All 3x3-degree WorldCover tiles touched by the grid (an area can straddle tile edges,
    e.g. Rolling Fork sits just south of 33N)."""
    from rasterio.warp import transform_bounds
    h, w = grid["shape_10m"]
    t = Affine(*grid["transform_10m"])
    x0, y1 = t * (0, 0)
    x1, y0 = t * (w, h)
    lo0, la0, lo1, la1 = transform_bounds(grid["crs"], "EPSG:4326", x0, y0, x1, y1)
    return sorted({worldcover_tile(lo, la)
                   for lo in np.arange(np.floor(lo0 / 3) * 3, lo1, 3) + 0.5
                   for la in np.arange(np.floor(la0 / 3) * 3, la1, 3) + 0.5})


def landcover(grid: dict) -> np.ndarray:
    shape = tuple(grid["shape_10m"])
    out = np.zeros(shape, np.uint8)
    for tile in worldcover_tiles(grid):
        with gdal_env(), rasterio.open(WORLDCOVER_URL.format(tile=tile)) as src:
            reproject(rasterio.band(src, 1), out, dst_transform=Affine(*grid["transform_10m"]),
                      dst_crs=grid["crs"], resampling=Resampling.nearest,
                      src_nodata=0, dst_nodata=0, init_dest_nodata=False)
    return out


def majority_20m(lc10: np.ndarray, min_agree: int = 3) -> np.ndarray:
    h, w = lc10.shape[0] // 2, lc10.shape[1] // 2
    b = lc10[:2 * h, :2 * w].reshape(h, 2, w, 2).transpose(0, 2, 1, 3).reshape(h, w, 4)
    out = np.zeros((h, w), np.uint8)
    for k in range(4):  # candidate = each sub-pixel's class; keep if >= min_agree match it
        cand = b[..., k]
        n = (b == cand[..., None]).sum(-1)
        out = np.where((out == 0) & (n >= min_agree), cand, out)
    return out


def distance_to(geom, shape, transform, res: float) -> np.ndarray:
    """Euclidean distance (m) from pixel centres to rasterized geometry."""
    burned = rasterize([(geom, 1)], out_shape=shape, transform=transform, all_touched=True,
                       dtype="uint8")
    return ndimage.distance_transform_edt(burned == 0).astype("float32") * res


def zones(dist: np.ndarray, dist_other: np.ndarray, core_m, mid_m, gap_m, outer_m,
          other_m) -> np.ndarray:
    z = np.zeros(dist.shape, np.uint8)
    z[dist <= core_m] = 1
    z[(dist > core_m) & (dist <= mid_m)] = 2
    z[(dist > mid_m) & (dist <= gap_m)] = 3
    ctrl = (dist > gap_m) & (dist <= outer_m) & (dist_other > other_m)
    z[ctrl] = 4
    return z


def write(path, arr, transform, crs, nodata=None):
    prof = dict(driver="GTiff", width=arr.shape[1], height=arr.shape[0], count=1,
                dtype=arr.dtype, crs=crs, transform=Affine(*transform), compress="deflate",
                tiled=True, blockxsize=256, blockysize=256, nodata=nodata)
    with rasterio.open(path, "w", **prof) as d:
        d.write(arr, 1)


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.strata", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--event", required=True)
    p.add_argument("--out", default="outputs")
    p.add_argument("--dat-file", required=True, help="all DAT tracks of the day (dat-fetch output)")
    p.add_argument("--ref-href", help="any S2 10 m asset on the event tile (default: manifest red)")
    p.add_argument("--core-m", type=float, default=250)
    p.add_argument("--mid-m", type=float, default=1000)
    p.add_argument("--gap-m", type=float, default=2000)
    p.add_argument("--outer-m", type=float, default=5000)
    p.add_argument("--other-track-m", type=float, default=1500,
                   help="exclude control pixels this close to other DAT tracks")
    p.add_argument("--margin-m", type=float, default=500)
    p.add_argument("--town-lon", type=float, default=-94.461)
    p.add_argument("--town-lat", type=float, default=41.305)
    p.add_argument("--town-half-m", type=float, default=4000)
    a = p.parse_args(argv)

    ev = Path(a.out) / a.event
    sd = ev / "strata"
    sd.mkdir(parents=True, exist_ok=True)
    info = json.loads((ev / "event.json").read_text())
    line = gpd.read_file(ev / "path_line.geojson")
    ref = a.ref_href or pd.read_csv(ev / "manifest.csv").iloc[0]["href_red"]

    grid = make_grid(ref, line.geometry.union_all(), a.outer_m, a.margin_m,
                     (a.town_lon, a.town_lat), a.town_half_m)
    grid.update({k: getattr(a, k) for k in ("core_m", "mid_m", "gap_m", "outer_m", "other_track_m")})
    crs = grid["crs"]

    dat = gpd.read_file(a.dat_file)
    own = {int(x) for x in str(info.get("dat_objectid", "")).split(",") if x}
    others = dat[~dat["objectid"].astype(int).isin(own)].to_crs(crs)
    own_geom = line.to_crs(crs).geometry.union_all()
    other_geom = others.geometry.union_all() if len(others) else None
    grid["other_tracks_excluded"] = others["objectid"].astype(int).tolist()

    grid["worldcover_tiles"] = worldcover_tiles(grid)
    lc10 = landcover(grid)
    lc20 = majority_20m(lc10)

    out = {}
    for res, key in ((10, "10m"), (20, "20m")):
        shape, tr = tuple(grid[f"shape_{key}"]), Affine(*grid[f"transform_{key}"])
        d = distance_to(own_geom, shape, tr, res)
        do = (distance_to(other_geom, shape, tr, res) if other_geom is not None
              else np.full(shape, np.inf, "float32"))
        z = zones(d, do, a.core_m, a.mid_m, a.gap_m, a.outer_m, a.other_track_m)
        write(sd / f"dist_{key}.tif", d, grid[f"transform_{key}"], crs)
        write(sd / f"zone_{key}.tif", z, grid[f"transform_{key}"], crs, nodata=0)
        out[key] = z
    write(sd / "landcover_10m.tif", lc10, grid["transform_10m"], crs, nodata=0)
    write(sd / "landcover_20m.tif", lc20, grid["transform_20m"], crs, nodata=0)
    (sd / "grid.json").write_text(json.dumps(grid, indent=2))

    z20 = out["20m"]
    df = pd.crosstab(pd.Series(z20.ravel(), name="zone").map(ZONES).fillna("outside"),
                     pd.Series(lc20.ravel(), name="class").map(WC_CLASSES).fillna("mixed"))
    df.to_csv(sd / "strata_summary.csv")
    print(json.dumps({k: grid[k] for k in ("crs", "shape_10m", "shape_20m", "town_window_10m",
                                           "other_tracks_excluded")}, indent=1))
    with pd.option_context("display.width", 200):
        print("\n20 m pixel counts (zone x WorldCover class):\n" + df.to_string())


if __name__ == "__main__":
    sys.exit(main())
