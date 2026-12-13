"""Matched-control recovery curves from the time-series extracts (method 1).

For every extracted scene and every land-cover class c, compute the mean of each index over
clear pixels of class c in the CORE zone (<= 250 m from the DAT track) and in the CONTROL zone
(2-5 km, other tornado tracks excluded):

    delta(t)   = core_mean(t) - control_mean(t)          (removes the shared seasonal cycle)
    baseline   = pre-event delta, seasonal: mean delta of pre-event scenes whose day-of-year is
                 within --doy-window days of t (falls back to all pre-event scenes)
    anomaly(t) = delta(t) - baseline(t)                  (tornado effect; 0 = like before)

The pre-event noise band is +/- 2 SD of the pre-event anomalies (leave-one-out not applied).
Recovery at a milestone = 1 - anomaly(milestone) / anomaly(first week), using the median of
scenes within --milestone-window days of the milestone date.

Stratum statistic: median (robust to stray pixels); --stat mean is available.
Indices: NDVI (greenness), NDMI (canopy/leaf moisture; note NDBI with B11/B08 == -NDMI),
NBR (nir vs swir22, woody structure), BSI (bare soil / debris / construction).

Subcommands
  stats    per-scene zone x class means  -> ts/scene_stats.csv (incremental, skips done scenes)
  curves   anomalies, milestone table, figures -> recovery/
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402

from .masking import SCL_MASK_ALWAYS, SCL_SNOW  # noqa: E402
from .strata import WC_CLASSES  # noqa: E402
from .timeseries import BANDS, NODATA  # noqa: E402

B = {b: i for i, b in enumerate(BANDS)}
CLASSES = {10: "tree", 30: "grass", 40: "crop", 50: "built"}
ZONE_NAMES = {1: "core", 2: "mid", 4: "control"}
INDICES = ["ndvi", "ndmi", "nbr", "bsi"]
MILESTONES = [("1 wk", 7), ("1 mo", 30), ("2 mo", 61), ("3 mo", 92), ("6 mo", 183),
              ("12 mo", 365), ("18 mo", 548), ("24 mo", 730), ("30 mo", 913),
              ("36 mo", 1096), ("42 mo", 1278)]


def indices(refl: np.ndarray) -> dict:
    """refl: (7, N) float reflectance with NaN for masked."""
    bl, re, ni, s1, s2 = (refl[B[k]] for k in ("blue", "red", "nir", "swir16", "swir22"))
    phys = (bl > 0) & (re > 0) & (ni > 0) & (s1 > 0) & (s2 > 0)  # non-physical -> masked
    with np.errstate(divide="ignore", invalid="ignore"):
        out = {
            "ndvi": (ni - re) / (ni + re),
            "ndmi": (ni - s1) / (ni + s1),
            "nbr": (ni - s2) / (ni + s2),
            "bsi": ((s1 + re) - (ni + bl)) / ((s1 + re) + (ni + bl)),
        }
    for k, v in out.items():
        out[k] = np.where(phys & (np.abs(v) <= 1), v, np.nan)
    return out


def load_refl(npz_path: Path, key="corridor"):
    z = np.load(npz_path)
    a = z[key].astype("float32")
    scl = z[f"{key}_scl"]
    bad = np.isin(scl, SCL_MASK_ALWAYS + (SCL_SNOW,)) | (a == NODATA).any(0)
    a /= 10000.0
    a[:, bad] = np.nan
    return a, json.loads(str(z["meta"])), ~bad


def cmd_stats(a):
    ev = Path(a.out) / a.event
    ts = ev / "ts"
    idx = np.load(ts / "corridor_index.npy")
    zone = rasterio.open(ev / "strata" / "zone_20m.tif").read(1).ravel()[idx]
    lc = rasterio.open(ev / "strata" / "landcover_20m.tif").read(1).ravel()[idx]
    out_csv = ts / "scene_stats.csv"
    done = set(pd.read_csv(out_csv)["item_id"]) if out_csv.exists() else set()
    files = sorted((ts / "scenes").glob("*.npz"))
    files = [f for f in files if f.stem not in done and not f.name.endswith(".tmp.npz")]
    print(f"{len(done)} scenes already summarized, {len(files)} new")
    strata = {(zc, cc): (zone == zc) & (lc == cc) for zc in ZONE_NAMES for cc in CLASSES}
    rows = []
    for k, f in enumerate(files, 1):
        refl, meta, ok = load_refl(f)
        ix = indices(refl)
        for (zc, cc), m in strata.items():
            n = int(m.sum())
            v = ok & m
            r = {"item_id": meta["item_id"], "datetime": meta["datetime"],
                 "collection": meta["collection"], "zone": ZONE_NAMES[zc], "cls": CLASSES[cc],
                 "n_px": n, "clear_frac": float(v.sum() / n) if n else 0.0}
            for name, arr in ix.items():
                x = arr[v]
                x = x[np.isfinite(x)]
                r[f"{name}_mean"] = float(x.mean()) if x.size else np.nan
                r[f"{name}_median"] = float(np.median(x)) if x.size else np.nan
            rows.append(r)
        if k % 25 == 0 or k == len(files):
            df = pd.DataFrame(rows)
            df.to_csv(out_csv, mode="a", header=not out_csv.exists(), index=False)
            rows = []
            print(f"  {k}/{len(files)}", flush=True)


def anomalies(st: pd.DataFrame, event: pd.Timestamp, min_clear: float, doy_window: int,
              stat: str = "median"):
    st = st.copy()
    st["dt"] = pd.to_datetime(st["datetime"], utc=True)
    st = st[st.clear_frac >= min_clear]
    rows = []
    for (cls,), g in st.groupby(["cls"]):
        piv = g.pivot_table(index="dt", columns="zone",
                            values=[f"{i}_{stat}" for i in INDICES])
        for ind in INDICES:
            col = f"{ind}_{stat}"
            if ("core" not in piv[col]) or ("control" not in piv[col]):
                continue
            d = (piv[col]["core"] - piv[col]["control"]).dropna()
            pre = d[d.index < event]
            doy = d.index.day_of_year.values
            pdoy = pre.index.day_of_year.values
            base = np.empty(len(d))
            for k, t in enumerate(doy):
                dd = np.abs(((pdoy - t) + 182) % 365 - 182)
                sel = pre.values[dd <= doy_window]
                base[k] = sel.mean() if sel.size >= 3 else pre.mean()
            an = d.values - base
            pre_an = an[d.index < event]
            sd = float(np.std(pre_an, ddof=1)) if pre_an.size > 2 else np.nan
            for t, dv, bv, av in zip(d.index, d.values, base, an):
                rows.append({"cls": cls, "index": ind, "dt": t, "delta": dv, "baseline": bv,
                             "anomaly": av, "pre_sd": sd,
                             "core": piv[col]["core"].get(t), "control": piv[col]["control"].get(t)})
    out = pd.DataFrame(rows)
    out["days"] = (out.dt - event).dt.total_seconds() / 86400
    return out


def milestone_table(an: pd.DataFrame, window: int) -> pd.DataFrame:
    rows = []
    for (cls, ind), g in an.groupby(["cls", "index"]):
        first = g[(g.days > 0) & (g.days <= 7 + window)]
        a0 = first.anomaly.median() if len(first) else np.nan
        sd = g.pre_sd.iloc[0]
        for lab, day in MILESTONES:
            s = g[(g.days - day).abs() <= window]
            if not len(s):
                continue
            am = s.anomaly.median()
            rows.append({"cls": cls, "index": ind, "milestone": lab, "n_scenes": len(s),
                         "anomaly": am, "anomaly_in_pre_sd": am / sd if sd else np.nan,
                         "within_2sd": abs(am) <= 2 * sd,
                         "recovered_pct": 100 * (1 - am / a0) if a0 and abs(a0) > 2 * sd else np.nan})
    return pd.DataFrame(rows)


def plot_curves(an, ms, event, out_dir: Path, event_id: str):
    INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
    order = [c for c in ("tree", "built", "grass", "crop") if c in set(an.cls)]
    for ind in INDICES:
        fig, axs = plt.subplots(len(order), 1, figsize=(12, 2.6 * len(order)), sharex=True,
                                constrained_layout=True)
        axs = np.atleast_1d(axs)
        for ax, cls in zip(axs, order):
            g = an[(an.cls == cls) & (an["index"] == ind)].sort_values("dt")
            if g.empty:
                continue
            sd = g.pre_sd.iloc[0]
            ax.axhspan(-2 * sd, 2 * sd, color="#9ca3af", alpha=0.18, lw=0)
            ax.axhline(0, color=MUTED, lw=0.8)
            ax.plot(g.dt, g.anomaly, color="#2563eb", lw=0.8, alpha=0.5)
            ax.plot(g.dt, g.anomaly, "o", color="#2563eb", ms=3)
            post = g[g.dt >= event].set_index("dt").anomaly
            if len(post) > 5:
                sm = post.rolling("45D", center=True, min_periods=3).median()
                ax.plot(sm.index, sm.values, color="#1d4ed8", lw=2)
            ax.axvline(event, color="#d1242f", lw=1.2)
            for lab, day in MILESTONES:
                if event + pd.Timedelta(days=day) > g.dt.max():
                    continue
                ax.axvline(event + pd.Timedelta(days=day), color=GRID, lw=0.8, zorder=0)
                if cls == order[0]:
                    ax.text(event + pd.Timedelta(days=day), 1.02, lab, transform=ax.get_xaxis_transform(),
                            ha="center", va="bottom", fontsize=7, color=MUTED)
            ax.set_ylabel(f"{cls}\n{ind.upper()} anomaly", color=INK, fontsize=9)
            ax.grid(axis="y", color=GRID, lw=0.6)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        fig.suptitle(f"{event_id}: {ind.upper()} core (<=250 m) minus matched control, relative to "
                     f"pre-event seasonal baseline. Grey band = pre-event +/-2 SD; red = tornado; "
                     f"line = 45-day running median", fontsize=9, color=INK)
        fig.savefig(out_dir / f"curve_{ind}.png", dpi=130)
        plt.close(fig)


def cmd_curves(a):
    ev = Path(a.out) / a.event
    info = json.loads((ev / "event.json").read_text())
    event = pd.Timestamp(info["start_utc"])
    st = pd.read_csv(ev / "ts" / "scene_stats.csv")
    an = anomalies(st, event, a.min_clear, a.doy_window, a.stat)
    rd = ev / "recovery"
    rd.mkdir(exist_ok=True)
    an.to_csv(rd / "anomalies.csv", index=False)
    ms = milestone_table(an, a.milestone_window)
    ms.to_csv(rd / "milestones.csv", index=False)
    plot_curves(an, ms, event, rd, a.event)
    n_scenes = st.item_id.nunique()
    n_pre = (pd.to_datetime(st.drop_duplicates("item_id").datetime, utc=True) < event).sum()
    print(f"{n_scenes} scenes summarized ({n_pre} pre-event)")
    with pd.option_context("display.width", 220, "display.max_rows", 400):
        t = ms.pivot_table(index=["cls", "index"], columns="milestone", values="anomaly_in_pre_sd",
                           sort=False)
        print("\nanomaly at each milestone, in units of pre-event SD (|x| <= 2 ~ normal):")
        print(t[[m for m, _ in MILESTONES if m in t.columns]].round(1).to_string())


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.recovery", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stats"); s.set_defaults(func=cmd_stats)
    s.add_argument("--event", required=True); s.add_argument("--out", default="outputs")
    s = sub.add_parser("curves"); s.set_defaults(func=cmd_curves)
    s.add_argument("--event", required=True); s.add_argument("--out", default="outputs")
    s.add_argument("--min-clear", type=float, default=0.5,
                   help="min clear share of a zone x class stratum for a scene to count")
    s.add_argument("--doy-window", type=int, default=30)
    s.add_argument("--stat", choices=["median", "mean"], default="median")
    s.add_argument("--milestone-window", type=int, default=15)
    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
