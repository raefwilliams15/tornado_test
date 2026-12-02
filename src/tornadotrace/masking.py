"""SCL cloud masking and buffer-window helpers shared by stac_search and process."""
from __future__ import annotations

import os

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.windows import Window, from_bounds

# SCL classes (Sentinel-2 L2A Scene Classification)
SCL_NODATA = 0
SCL_MASK_ALWAYS = (0, 1, 3, 8, 9, 10)  # no data, saturated, cloud shadow, cloud med/high, cirrus
SCL_SNOW = 11

GDAL_ENV = {
    "AWS_NO_SIGN_REQUEST": "YES",
    "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
    "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif",
    "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
    "GDAL_HTTP_MULTIPLEX": "YES",
    "GDAL_NUM_THREADS": "1",
    "VSI_CACHE": "TRUE",
}


def gdal_env(**extra):
    """rasterio.Env with settings for anonymous public S3 COG reads."""
    opts = dict(GDAL_ENV)
    ca = os.environ.get("SSL_CERT_FILE") or os.environ.get("REQUESTS_CA_BUNDLE")
    if ca:
        opts["CURL_CA_BUNDLE"] = ca
    opts.update(extra)
    return rasterio.Env(**opts)


def bad_mask(scl: np.ndarray, mask_snow: bool = True) -> np.ndarray:
    classes = SCL_MASK_ALWAYS + ((SCL_SNOW,) if mask_snow else ())
    return np.isin(scl, classes)


def buffer_window(src, geom_in_src_crs, pad: int = 0) -> Window:
    """Integer-aligned window of `src` covering the geometry bounds, clipped to the raster."""
    w = from_bounds(*geom_in_src_crs.bounds, transform=src.transform)
    w = w.round_offsets(op="floor").round_lengths(op="ceil")
    w = Window(w.col_off - pad, w.row_off - pad, w.width + 2 * pad, w.height + 2 * pad)
    return w.intersection(Window(0, 0, src.width, src.height))


def scl_stats(scl_href: str, geom_in_src_crs, mask_snow: bool = True) -> dict:
    """Coverage and valid fraction of the SCL band over a geometry (already in the raster CRS).

    coverage       = buffer pixels with SCL != 0 (inside the tile's data footprint) / buffer pixels
    valid_fraction = buffer pixels not masked / buffer pixels with SCL != 0
    """
    with gdal_env(), rasterio.open(scl_href) as src:
        win = buffer_window(src, geom_in_src_crs)
        scl = src.read(1, window=win)
        inside = ~geometry_mask([geom_in_src_crs], out_shape=scl.shape,
                                transform=src.window_transform(win))
    n_buf = int(inside.sum())
    has_data = inside & (scl != SCL_NODATA)
    n_data = int(has_data.sum())
    n_valid = int((has_data & ~bad_mask(scl, mask_snow)).sum())
    return {
        "buffer_px_20m": n_buf,
        "coverage": n_data / n_buf if n_buf else 0.0,
        "valid_fraction": n_valid / n_data if n_data else 0.0,
    }
