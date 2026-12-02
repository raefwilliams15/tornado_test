"""Per-scene processing: windowed read, SCL mask, reflectance scaling, NDVI/NDBI, GeoTIFFs + stats.

Reads only the study-area bounding box (plus --pad-m) from the Sentinel-2 COGs:
  * red/green/blue/nir at 10 m
  * swir16 (B11) and SCL at 20 m, read onto the same 10 m grid
    - B11: bilinear resampling (continuous reflectance)
    - SCL: nearest (categorical classes)
Reflectance = DN * scale + offset, with scale/offset taken per asset from the manifest
(STAC raster:bands), never hard-coded.  DN == 0 is nodata.

Zones used for stats (all in the scene CRS):
  path     the study-area buffer (buffer.geojson)
  control  ring around the SPC path line between --ring-inner-m and --ring-outer-m,
           used to estimate background (seasonal / atmospheric) change

Outputs in <out>/<event>/scenes/<window>/:
  ndvi.tif, ndbi.tif (float32, NaN = masked), rgb.tif (uint16 reflectance*10000),
  valid.tif (uint8 1 = usable), stats.json, timing in stats.json["timing"]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
from rasterio.windows import Window, from_bounds

from .masking import bad_mask, gdal_env

BANDS_10M = ["red", "green", "blue", "nir"]


def zones(ev_dir: Path, crs, inner_m: float, outer_m: float) -> dict:
    buf = gpd.read_file(ev_dir / "buffer.geojson").to_crs(crs).geometry.iloc[0]
    line = gpd.read_file(ev_dir / "path_line.geojson").to_crs(crs).geometry.union_all()
    ring = line.buffer(outer_m).difference(line.buffer(inner_m))
    return {"path": buf, "control": ring}


def grid_window(src10, bounds, pad_m: float) -> Window:
    """10 m window with even offsets/size so it lines up exactly with the 20 m grid."""
    xmin, ymin, xmax, ymax = bounds
    w = from_bounds(xmin - pad_m, ymin - pad_m, xmax + pad_m, ymax + pad_m, src10.transform)
    c0 = int(np.floor(w.col_off / 2) * 2)
    r0 = int(np.floor(w.row_off / 2) * 2)
    c1 = int(np.ceil((w.col_off + w.width) / 2) * 2)
    r1 = int(np.ceil((w.row_off + w.height) / 2) * 2)
    return Window(c0, r0, c1 - c0, r1 - r0).intersection(Window(0, 0, src10.width, src10.height))


def read_scene(row: pd.Series, bounds, pad_m: float) -> dict:
    """Read all bands for one scene over bounds (scene CRS). Returns arrays + georef + bytes."""
    out = {}
    with gdal_env():
        with rasterio.open(row["href_red"]) as s:
            win = grid_window(s, bounds, pad_m)
            transform = s.window_transform(win)
            crs = s.crs
            shape = (int(win.height), int(win.width))
            bounds_win = rasterio.windows.bounds(win, s.transform)
        nbytes = 0
        for b in BANDS_10M + ["swir16", "scl"]:
            with rasterio.open(row[f"href_{b}"]) as s:
                if s.res[0] == 10:
                    w = Window(win.col_off, win.row_off, win.width, win.height)
                    arr = s.read(1, window=w)
                else:  # 20 m band onto the 10 m grid
                    w = from_bounds(*bounds_win, transform=s.transform).round_offsets().round_lengths()
                    rs = Resampling.nearest if b == "scl" else Resampling.bilinear
                    arr = s.read(1, window=w, out_shape=shape, resampling=rs)
                    nbytes += int(w.width * w.height * arr.dtype.itemsize)
                if s.res[0] == 10:
                    nbytes += arr.nbytes
            out[b] = arr
    return {"bands": out, "transform": transform, "crs": crs, "shape": shape,
            "bytes_read_uncompressed": nbytes}


def to_reflectance(dn: np.ndarray, scale, offset) -> np.ndarray:
    if scale is None or pd.isna(scale):
        raise ValueError("missing scale in manifest; refusing to guess")
    off = 0.0 if offset is None or pd.isna(offset) else float(offset)
    r = dn.astype("float32") * float(scale) + off
    r[dn == 0] = np.nan
    return r


def norm_diff(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        d = (a - b) / (a + b)
    d[~np.isfinite(d)] = np.nan
    return d


def compute(scene: dict, row: pd.Series, mask_snow: bool = True) -> dict:
    b = scene["bands"]
    refl = {k: to_reflectance(b[k], row[f"scale_{k}"], row[f"offset_{k}"])
            for k in BANDS_10M + ["swir16"]}
    valid = ~bad_mask(b["scl"], mask_snow)
    for k in ("red", "nir", "swir16"):
        valid &= np.isfinite(refl[k])
    ndvi = norm_diff(refl["nir"], refl["red"])
    ndbi = norm_diff(refl["swir16"], refl["nir"])
    ndvi[~valid] = np.nan
    ndbi[~valid] = np.nan
    return {"ndvi": ndvi, "ndbi": ndbi, "valid": valid, "refl": refl}


def zone_stats(arr: np.ndarray, zmask: np.ndarray) -> dict:
    v = arr[zmask]
    n = int(zmask.sum())
    v = v[np.isfinite(v)]
    if v.size == 0:
        return {"n_px": n, "valid_fraction": 0.0}
    return {"n_px": n, "valid_fraction": v.size / n if n else 0.0,
            "mean": float(v.mean()), "median": float(np.median(v)),
            "p10": float(np.percentile(v, 10)), "p90": float(np.percentile(v, 90))}


def write_tif(path: Path, arr: np.ndarray, transform, crs, nodata=None):
    arr = arr if arr.ndim == 3 else arr[None]
    prof = dict(driver="GTiff", width=arr.shape[2], height=arr.shape[1], count=arr.shape[0],
                dtype=arr.dtype, crs=crs, transform=transform, compress="deflate",
                tiled=True, blockxsize=512, blockysize=512, nodata=nodata)
    if arr.dtype == np.float32:
        prof["predictor"] = 3
    with rasterio.open(path, "w", **prof) as dst:
        dst.write(arr)


def process_scene(row: pd.Series, ev_dir: Path, out_dir: Path, pad_m: float,
                  inner_m: float, outer_m: float, mask_snow: bool = True) -> dict:
    t0 = time.perf_counter()
    with gdal_env(), rasterio.open(row["href_red"]) as s:
        crs = s.crs
    z = zones(ev_dir, crs, inner_m, outer_m)
    bounds = z["control"].union(z["path"]).bounds
    scene = read_scene(row, bounds, pad_m)
    t1 = time.perf_counter()

    res = compute(scene, row, mask_snow)
    zm = {k: ~geometry_mask([g], out_shape=scene["shape"], transform=scene["transform"])
          for k, g in z.items()}
    stats = {
        "item_id": row["item_id"], "window": row["window"], "datetime": row["datetime"],
        "crs": str(crs), "shape": list(scene["shape"]),
        "transform": list(scene["transform"])[:6],
        "scale_offset": {k: [row[f"scale_{k}"], row[f"offset_{k}"]]
                         for k in BANDS_10M + ["swir16"]},
        "resampling": {"swir16": "bilinear", "scl": "nearest"},
        "zones": {k: {"ndvi": zone_stats(res["ndvi"], m), "ndbi": zone_stats(res["ndbi"], m)}
                  for k, m in zm.items()},
    }
    t2 = time.perf_counter()

    out_dir.mkdir(parents=True, exist_ok=True)
    tr, c = scene["transform"], scene["crs"]
    write_tif(out_dir / "ndvi.tif", res["ndvi"].astype("float32"), tr, c, nodata=np.nan)
    write_tif(out_dir / "ndbi.tif", res["ndbi"].astype("float32"), tr, c, nodata=np.nan)
    write_tif(out_dir / "valid.tif", res["valid"].astype("uint8"), tr, c)
    rgb = np.stack([res["refl"][k] for k in ("red", "green", "blue")])
    rgb = np.clip(np.nan_to_num(rgb, nan=0) * 10000, 0, 65535).astype("uint16")
    write_tif(out_dir / "rgb.tif", rgb, tr, c, nodata=0)
    t3 = time.perf_counter()

    stats["timing"] = {"read_s": t1 - t0, "compute_s": t2 - t1, "write_s": t3 - t2,
                       "bytes_read_uncompressed": scene["bytes_read_uncompressed"]}
    (out_dir / "stats.json").write_text(json.dumps(stats, indent=2, default=str))
    return stats


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.process", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--event", required=True)
    p.add_argument("--out", default="outputs")
    p.add_argument("--windows", default="baseline,post,recovery",
                   help="comma-separated windows from manifest.csv to process")
    p.add_argument("--pad-m", type=float, default=500.0, help="margin around the zones' bbox")
    p.add_argument("--ring-inner-m", type=float, default=2000.0)
    p.add_argument("--ring-outer-m", type=float, default=5000.0)
    p.add_argument("--no-snow-mask", action="store_true")
    a = p.parse_args(argv)

    ev_dir = Path(a.out) / a.event
    man = pd.read_csv(ev_dir / "manifest.csv", dtype={"processing_baseline": str})
    for w in a.windows.split(","):
        sel = man[man.window == w]
        if sel.empty or pd.isna(sel.iloc[0]["item_id"]):
            print(f"{w}: no selected scene in manifest, skipping")
            continue
        row = sel.iloc[0]
        st = process_scene(row, ev_dir, ev_dir / "scenes" / w, a.pad_m,
                           a.ring_inner_m, a.ring_outer_m, not a.no_snow_mask)
        zp, zc = st["zones"]["path"], st["zones"]["control"]
        print(f"{w:9s} {row['item_id']}  shape={st['shape']}  "
              f"NDVI path={zp['ndvi'].get('mean', float('nan')):.3f} "
              f"control={zc['ndvi'].get('mean', float('nan')):.3f}  "
              f"NDBI path={zp['ndbi'].get('mean', float('nan')):.3f} "
              f"control={zc['ndbi'].get('mean', float('nan')):.3f}  "
              f"timing={ {k: round(v, 2) for k, v in st['timing'].items()} }", flush=True)


if __name__ == "__main__":
    sys.exit(main())
