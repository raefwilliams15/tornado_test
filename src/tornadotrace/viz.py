"""Before/after figures for one event from process.py outputs.

Figures written to <out>/<event>/figures/:
  overview_<a>_vs_<b>.png   RGB before/after, valid-pixel mask, dNDVI and dNDBI (b - a)
  zoom_<a>_vs_<b>.png       same panels around --zoom-lon/--zoom-lat (default: Greenfield town)
  profile_<a>_vs_<b>.png    mean dNDVI / dNDBI by distance from the SPC path line
and profile_<a>_vs_<b>.csv with the numbers behind the profile.

Both scenes must share one pixel grid (same tile, same window); this is checked.
Colour maps: diverging BrBG for dNDVI (brown = loss), PuOr_r for dNDBI (orange = increase),
both centred on 0 with a neutral midpoint.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from pyproj import Transformer  # noqa: E402
from rasterio.features import geometry_mask  # noqa: E402
from rasterio.windows import Window  # noqa: E402

INK = "#1f2328"
MUTED = "#6b7280"
GRID = "#e5e7eb"


def load(scene_dir: Path):
    out = {}
    for k in ("ndvi", "ndbi", "valid", "rgb"):
        with rasterio.open(scene_dir / f"{k}.tif") as s:
            out[k] = s.read() if k == "rgb" else s.read(1)
            out["transform"], out["crs"] = s.transform, s.crs
    out["stats"] = json.loads((scene_dir / "stats.json").read_text())
    return out


def rgb_img(rgb: np.ndarray, vmax: float = 0.25, gamma: float = 0.8) -> np.ndarray:
    x = np.moveaxis(rgb.astype("float32") / 10000.0, 0, -1)
    return np.clip(x / vmax, 0, 1) ** gamma


def extent(transform, shape):
    x0, y0 = transform.c, transform.f
    return [x0, x0 + transform.a * shape[1], y0 + transform.e * shape[0], y0]


def panels(axs, A, B, sl, tr, shape, path_geom, line_geom, la, lb, step, spc_geom=None):
    ext = extent(tr, shape)
    s = (slice(sl[0].start, sl[0].stop, step), slice(sl[1].start, sl[1].stop, step))
    dndvi = B["ndvi"][s] - A["ndvi"][s]
    dndbi = B["ndbi"][s] - A["ndbi"][s]
    both = (A["valid"][s] & B["valid"][s]).astype(float)
    items = [
        (rgb_img(A["rgb"][(slice(None),) + s]), f"{la} RGB  {A['stats']['datetime'][:10]}", None),
        (rgb_img(B["rgb"][(slice(None),) + s]), f"{lb} RGB  {B['stats']['datetime'][:10]}", None),
        (both, f"valid in both ({100 * both.mean():.1f}%)", dict(cmap="gray", vmin=0, vmax=1)),
        (dndvi, f"ΔNDVI ({lb} − {la})", dict(cmap="BrBG", vmin=-0.4, vmax=0.4)),
        (dndbi, f"ΔNDBI ({lb} − {la})", dict(cmap="PuOr_r", vmin=-0.3, vmax=0.3)),
    ]
    for ax, (img, title, kw) in zip(axs, items):
        im = ax.imshow(img, extent=ext, interpolation="nearest", **(kw or {}))
        gpd.GeoSeries([path_geom]).boundary.plot(ax=ax, color="#d1242f", lw=0.8)
        gpd.GeoSeries([line_geom]).plot(ax=ax, color="#d1242f", lw=0.5, ls="--")
        if spc_geom is not None:
            gpd.GeoSeries([spc_geom]).plot(ax=ax, color="#6b7280", lw=0.9, ls=":")
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        ax.set_title(title, fontsize=9, color=INK)
        ax.set_xticks([]); ax.set_yticks([])
        if kw and kw.get("cmap") != "gray":
            cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
            cb.ax.tick_params(labelsize=7, colors=MUTED)


def profile(A, B, line_geom, max_m=5000, step_m=250, decim=2):
    tr = A["transform"] * A["transform"].scale(decim, decim)
    s = (slice(None, None, decim), slice(None, None, decim))
    dndvi = B["ndvi"][s] - A["ndvi"][s]
    dndbi = B["ndbi"][s] - A["ndbi"][s]
    shape = dndvi.shape
    rows, prev = [], np.zeros(shape, bool)
    for d in range(step_m, max_m + step_m, step_m):
        inside = ~geometry_mask([line_geom.buffer(d)], out_shape=shape, transform=tr)
        ring = inside & ~prev
        prev = inside
        v1, v2 = dndvi[ring], dndbi[ring]
        ok = np.isfinite(v1) & np.isfinite(v2)
        rows.append({"dist_lo_m": d - step_m, "dist_hi_m": d, "n_px_20m": int(ok.sum()),
                     "dndvi_mean": float(v1[ok].mean()), "dndvi_p10": float(np.percentile(v1[ok], 10)),
                     "dndbi_mean": float(v2[ok].mean()), "dndbi_p90": float(np.percentile(v2[ok], 90)),
                     "frac_dndvi_lt_-0.1": float((v1[ok] < -0.1).mean())})
    return pd.DataFrame(rows)


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.viz", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--event", required=True)
    p.add_argument("--out", default="outputs")
    p.add_argument("--a", default="baseline", help="earlier window")
    p.add_argument("--b", default="post", help="later window")
    p.add_argument("--zoom-lon", type=float, default=-94.461)
    p.add_argument("--zoom-lat", type=float, default=41.305)
    p.add_argument("--zoom-half-m", type=float, default=3000)
    p.add_argument("--dpi", type=int, default=150)
    a = p.parse_args(argv)

    ev = Path(a.out) / a.event
    A, B = load(ev / "scenes" / a.a), load(ev / "scenes" / a.b)
    if A["transform"] != B["transform"] or A["ndvi"].shape != B["ndvi"].shape or A["crs"] != B["crs"]:
        sys.exit("scenes are not on the same grid; refusing to difference them")
    crs, tr, shape = A["crs"], A["transform"], A["ndvi"].shape
    path_geom = gpd.read_file(ev / "buffer.geojson").to_crs(crs).geometry.iloc[0]
    line_geom = gpd.read_file(ev / "path_line.geojson").to_crs(crs).geometry.union_all()
    spc_file = ev / "spc_path.geojson"
    spc_geom = (gpd.read_file(spc_file).to_crs(crs).geometry.union_all()
                if spc_file.exists() else None)
    src = json.loads((ev / "event.json").read_text()).get("source", "spc").upper()
    figs = ev / "figures"; figs.mkdir(exist_ok=True)
    tag = f"{a.a}_vs_{a.b}"

    # overview
    fig, axs = plt.subplots(1, 5, figsize=(22, 5.2), constrained_layout=True)
    panels(axs, A, B, (slice(0, shape[0]), slice(0, shape[1])), tr, shape,
           path_geom, line_geom, a.a, a.b, step=4, spc_geom=spc_geom)
    fig.suptitle(f"{a.event}: {a.a} vs {a.b} (red = study-area buffer around {src} track, "
                 f"grey dotted = SPC straight line)",
                 fontsize=11, color=INK)
    fig.savefig(figs / f"overview_{tag}.png", dpi=a.dpi); plt.close(fig)

    # zoom
    x, y = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(a.zoom_lon, a.zoom_lat)
    inv = ~tr
    c, r = inv * (x, y)
    h = int(a.zoom_half_m / tr.a)
    r0, r1 = max(0, int(r) - h), min(shape[0], int(r) + h)
    c0, c1 = max(0, int(c) - h), min(shape[1], int(c) + h)
    ztr = rasterio.windows.transform(Window(c0, r0, c1 - c0, r1 - r0), tr)
    fig, axs = plt.subplots(1, 5, figsize=(22, 4.9), constrained_layout=True)
    panels(axs, A, B, (slice(r0, r1), slice(c0, c1)), ztr, (r1 - r0, c1 - c0),
           path_geom, line_geom, a.a, a.b, step=1, spc_geom=spc_geom)
    fig.suptitle(f"{a.event}: zoom {2 * a.zoom_half_m / 1000:.0f} km around "
                 f"({a.zoom_lat:.3f}, {a.zoom_lon:.3f})", fontsize=11, color=INK)
    fig.savefig(figs / f"zoom_{tag}.png", dpi=a.dpi); plt.close(fig)

    # distance profile
    prof = profile(A, B, line_geom)
    prof.to_csv(figs / f"profile_{tag}.csv", index=False)
    mid = (prof.dist_lo_m + prof.dist_hi_m) / 2000
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), constrained_layout=True)
    for ax, col, lab in [(axs[0], "dndvi_mean", "mean ΔNDVI"), (axs[1], "dndbi_mean", "mean ΔNDBI")]:
        ax.plot(mid, prof[col], color="#2563eb", lw=2, marker="o", ms=4)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.axvspan(0, 1, color="#d1242f", alpha=0.08, lw=0)
        ax.text(0.5, ax.get_ylim()[1], "buffer", ha="center", va="top", fontsize=8, color=MUTED)
        ax.set_xlabel(f"distance from {src} track (km)", color=INK)
        ax.set_ylabel(f"{lab} ({a.b} − {a.a})", color=INK)
        ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle(f"{a.event}: change vs distance from the track (250 m rings, 20 m pixels)",
                 fontsize=11, color=INK)
    fig.savefig(figs / f"profile_{tag}.png", dpi=a.dpi); plt.close(fig)

    with pd.option_context("display.width", 200):
        print(prof.round(4).to_string(index=False))
    print(f"figures in {figs}")


if __name__ == "__main__":
    sys.exit(main())
