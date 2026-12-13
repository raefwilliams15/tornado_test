"""Town maps from the harmonic recovery outputs.

  town_milestones_<index>.png  z-score (damage direction negative) at each milestone, 10 m
  town_recovery_<index>.png    when each damaged pixel returned to normal (binned by months)
Both overlay the DAT track and DAT damage points on a pre-event true-colour background.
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
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from rasterio.transform import Affine  # noqa: E402

from .harmonic import SIGN  # noqa: E402

INK, MUTED = "#1f2328", "#6b7280"
# months-to-recovery bins (sequential, one hue light->dark) + not recovered
BINS = [(0, 3, "< 3 mo"), (3, 6, "3-6 mo"), (6, 12, "6-12 mo"), (12, 18, "12-18 mo"),
        (18, 24, "18-24 mo"), (24, 99, "> 24 mo")]
SEQ = ["#dbeafe", "#bfdbfe", "#93c5fd", "#60a5fa", "#3b82f6", "#1d4ed8"]
NOT_REC = "#b91c1c"


def background(ev: Path, date_prefix: str):
    files = sorted((ev / "ts" / "scenes").glob(f"*{date_prefix.replace('-', '')}*.npz"))
    if not files:
        return None
    with np.load(files[0]) as z:
        t = z["town"].astype("float32") / 10000
    rgb = np.moveaxis(t[[2, 1, 0]], 0, -1)
    return np.clip(rgb / 0.25, 0, 1) ** 0.8


def overlays(ax, ev, crs, extent, pts=None):
    line = gpd.read_file(ev / "path_line.geojson").to_crs(crs)
    line.plot(ax=ax, color="#111827", lw=0.6, ls="--")
    if pts is not None and Path(pts).exists():
        p = gpd.read_file(pts).to_crs(crs)
        p.plot(ax=ax, color="none", edgecolor="#111827", markersize=5, lw=0.4)
    ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
    ax.set_xticks([]); ax.set_yticks([])


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.mapviz", description=__doc__)
    p.add_argument("--event", required=True)
    p.add_argument("--out", default="outputs")
    p.add_argument("--indices", nargs="+", default=["ndmi", "ndvi"])
    p.add_argument("--background-date", default="2024-05-18",
                   help="pre-event scene date (YYYY-MM-DD) for the true-colour background")
    p.add_argument("--dat-points", help="DAT damage points GeoJSON to overlay")
    p.add_argument("--not-rec-label", default="not recovered by Nov 2026")
    p.add_argument("--zlim", type=float, default=6)
    p.add_argument("--core-m", type=float, default=250, help="zone for legend percentages")
    p.add_argument("--keep-crop", action="store_true", help="also show cropland pixels")
    a = p.parse_args(argv)

    ev = Path(a.out) / a.event
    rd = ev / "recovery"
    grid = json.loads((ev / "strata" / "grid.json").read_text())
    c, r, w, h = grid["town_window_10m"]
    tr = Affine(*grid["transform_10m"]) * Affine.translation(c, r)
    extent = [tr.c, tr.c + w * tr.a, tr.f + h * tr.e, tr.f]
    bg = background(ev, a.background_date)
    win = (slice(r, r + h), slice(c, c + w))
    lc = rasterio.open(ev / "strata" / "landcover_10m.tif").read(1)[win]
    dist = rasterio.open(ev / "strata" / "dist_10m.tif").read(1)[win]
    crop = (lc == 40) if not a.keep_crop else np.zeros(lc.shape, bool)
    core = (dist <= a.core_m) & ~crop

    for ix in a.indices:
        snap = np.load(rd / f"town_zsnap_{ix}.npz")
        z = snap["z"] * (-SIGN[ix])  # damage negative for every index
        z[:, crop] = np.nan  # cropland: rotation dominates, per-pixel model not meaningful
        labels = list(snap["labels"])
        keep = [k for k in range(len(labels)) if np.isfinite(z[k]).any()]  # milestones with data
        z, labels = z[keep], [labels[k] for k in keep]
        ncol = 3 if len(labels) <= 9 else 4
        nrow = int(np.ceil(len(labels) / ncol))
        fig, axs = plt.subplots(nrow, ncol, figsize=(4.33 * ncol, 4.53 * nrow + 0.5),
                                constrained_layout=True, squeeze=False)
        for ax in axs.ravel()[len(labels):]:
            ax.axis("off")
        for ax, zi, lab in zip(axs.ravel(), z, labels):
            if bg is not None:
                ax.imshow(bg, extent=extent, alpha=0.35)
            im = ax.imshow(np.ma.masked_invalid(zi), extent=extent, cmap="RdBu",
                           vmin=-a.zlim, vmax=a.zlim, interpolation="nearest", alpha=0.9)
            overlays(ax, ev, grid["crs"], extent, a.dat_points)
            ax.set_title(lab, fontsize=11, color=INK)
        cb = fig.colorbar(im, ax=axs, shrink=0.5, location="bottom")
        cb.set_label(f"{ix.upper()} departure from the pixel's normal seasonal value "
                     f"(units of pre-event variation; red = worse than normal)", color=INK)
        fig.suptitle(f"{a.event}: town, {ix.upper()} by milestone after the tornado "
                     f"(dashed = DAT track, dots = DAT damage points)", fontsize=12, color=INK)
        fig.savefig(rd / f"town_milestones_{ix}.png", dpi=110)
        plt.close(fig)

        with rasterio.open(rd / f"town_recovery_days_{ix}.tif") as s:
            rec = s.read(1)
        rec[crop] = np.nan
        cat = np.full(rec.shape, np.nan)
        months = rec / 30.44
        for k, (lo, hi, _) in enumerate(BINS):
            cat[(rec > 0) & (months >= lo) & (months < hi)] = k
        cat[rec == -1] = len(BINS)
        cmap = ListedColormap(SEQ + [NOT_REC])
        fig, ax = plt.subplots(figsize=(10, 10.6), constrained_layout=True)
        if bg is not None:
            ax.imshow(bg, extent=extent)
        ax.imshow(np.ma.masked_invalid(cat), extent=extent, cmap=cmap,
                  norm=BoundaryNorm(np.arange(-0.5, len(BINS) + 1), cmap.N), interpolation="nearest")
        overlays(ax, ev, grid["crs"], extent, a.dat_points)
        dmg_core = np.isfinite(rec) & core
        n_d = int(dmg_core.sum())
        counts = [int(((cat == k) & core).sum()) for k in range(len(BINS) + 1)]
        handles = [Patch(color=SEQ[k], label=f"recovered {lab}  ({100 * counts[k] / n_d:.0f}%)")
                   for k, (_, _, lab) in enumerate(BINS)]
        handles.append(Patch(color=NOT_REC, label=f"{a.not_rec_label}  "
                                                  f"({100 * counts[-1] / n_d:.0f}%)"))
        ax.legend(handles=handles, loc="lower right", fontsize=9, framealpha=0.92,
                  title=f"within {a.core_m:g} m of track: {n_d:,} damaged px\n"
                        f"({100 * n_d / core.sum():.0f}% of non-crop px)")
        ax.set_title(f"{a.event}: time for each damaged pixel's {ix.upper()} to return to its "
                     f"normal seasonal range\n(recovery accepted only if normal through a later "
                     f"leaf-on season; uncoloured = not flagged; cropland not shown)", fontsize=11, color=INK)
        fig.savefig(rd / f"town_recovery_{ix}.png", dpi=120)
        plt.close(fig)
        print(f"{ix}: damaged {n_d} px; " + ", ".join(
            f"{h.get_label()}" for h in handles), flush=True)


if __name__ == "__main__":
    sys.exit(main())
