"""Summary tables per event, results folder, and the cross-event comparison.

Subcommands
  event    town_recovery_summary.csv (per-pixel recovery-time bins by zone x class, from
           town_recovery_days_<index>.tif) and buildings_summary.csv (per EF group, NDMI) in
           outputs/<event>/recovery/; then copies the figures and tables worth keeping into
           results/<event>/ (small files only; raw scenes and cubes stay on the volume).
  compare  results/comparison/: milestone NDMI anomalies of all events side by side
           (comparison_milestones.csv + comparison_ndmi.png) and one row per event and zone
           of the per-pixel and building summaries.

Definitions (same as the Greenfield results of 2026-12-02):
  damaged_%      share of the stratum's pixels flagged damaged (first-month median z beyond -2)
  rec_<a-b>_%    share of the DAMAGED pixels whose recovery date falls in that bin (months)
  not_rec_%      share of the damaged pixels still anomalous in the last leaf-on season
  building group DAT-rated lots by EF rating; "unrated-near" = no DAT point, <= 1 km from the
                 track; "reference" = no DAT point, > 1 km from the track (false-alarm check)
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

MO = 30.44
CLASSES = {10: "tree", 30: "grass", 50: "built"}
KEEP = ["curve_ndmi.png", "curve_ndvi.png", "curve_nbr.png", "curve_bsi.png",
        "town_recovery_ndmi.png", "town_recovery_ndvi.png", "town_milestones_ndmi.png",
        "town_milestones_ndvi.png", "milestones.csv", "harmonic_summary.csv",
        "town_recovery_summary.csv", "buildings_summary.csv", "buildings.csv"]


def town_summary(ev: Path, indices=("ndmi", "ndvi")) -> pd.DataFrame:
    g = json.loads((ev / "strata" / "grid.json").read_text())
    c, r, w, h = g["town_window_10m"]
    win = (slice(r, r + h), slice(c, c + w))
    with rasterio.open(ev / "strata" / "dist_10m.tif") as s:
        dist = s.read(1)[win]
    with rasterio.open(ev / "strata" / "landcover_10m.tif") as s:
        lc = s.read(1)[win]
    rows = []
    for ix in indices:
        with rasterio.open(ev / "recovery" / f"town_recovery_days_{ix}.tif") as s:
            rec = s.read(1)
        zones = (("core <=250 m", dist <= 250), ("250-500 m", (dist > 250) & (dist <= 500)),
                 ("far >2 km", dist > 2000))
        for zone, m in zones:
            for cc, cn in list(CLASSES.items()) + [(None, "tree+grass+built")]:
                sel = m & (np.isin(lc, list(CLASSES)) if cc is None else (lc == cc))
                n = int(sel.sum())
                d = np.isfinite(rec) & sel
                nd = int(d.sum())
                mo = rec[d] / MO
                pct = (lambda k: 100 * k / nd) if nd else (lambda k: np.nan)
                rows.append({
                    "index": ix, "zone": zone, "class": cn, "px": n,
                    "damaged_%": 100 * nd / n if n else np.nan,
                    "rec_<6mo_%": pct(((mo > 0) & (mo < 6)).sum()),
                    "rec_6-12_%": pct(((mo >= 6) & (mo < 12)).sum()),
                    "rec_12-24_%": pct(((mo >= 12) & (mo < 24)).sum()),
                    "rec_>24_%": pct((mo >= 24).sum()),
                    "not_rec_%": pct((rec[d] == -1).sum()),
                    "median_rec_mo": float(np.median(mo[mo > 0])) if (mo > 0).any() else np.nan})
    return pd.DataFrame(rows)


def buildings_summary(ev: Path) -> pd.DataFrame:
    b = pd.read_csv(ev / "recovery" / "buildings.csv")
    b["grp"] = np.where(b.group == "DAT-rated", b.efscale, b.group)
    rows = []
    for g, d in b.groupby("grp"):
        an = d.ndmi_anomalous_1mo.astype(bool)
        rec = d.ndmi_recovery_days
        rows.append({"group": g, "buildings": len(d), "anomalous_1mo_%": 100 * an.mean(),
                     "recovered_%_of_anom": 100 * (rec > 0).sum() / an.sum() if an.sum() else np.nan,
                     "not_recovered_%_of_anom": 100 * (rec == -1).sum() / an.sum() if an.sum() else np.nan,
                     "median_recovery_mo": float(np.median(rec[rec > 0] / MO)) if (rec > 0).any() else np.nan})
    s = pd.DataFrame(rows).set_index("group")
    order = [g for g in ["EF0", "EF1", "EF2", "EF3", "EF4", "unrated-near", "reference"] if g in s.index]
    return s.loc[order + [g for g in s.index if g not in order]]


def cmd_event(a):
    ev = Path(a.out) / a.event
    rd = ev / "recovery"
    t = town_summary(ev)
    t.to_csv(rd / "town_recovery_summary.csv", index=False)
    bs = buildings_summary(ev)
    bs.to_csv(rd / "buildings_summary.csv")
    with pd.option_context("display.width", 220):
        print(t[t["index"] == "ndmi"].round(1).to_string(index=False))
        print(bs.round(1).to_string())
    dest = Path(a.results) / a.event
    dest.mkdir(parents=True, exist_ok=True)
    for f in KEEP:
        if (rd / f).exists():
            shutil.copy2(rd / f, dest / f)
    shutil.copy2(ev / "ts" / "scenes.csv", dest / "scenes_used.csv")
    shutil.copy2(ev / "strata" / "strata_summary.csv", dest / "strata_summary.csv")
    print(f"-> {dest}")


def _leaf_on(event: str, day_offsets: pd.Series, configs: str) -> np.ndarray:
    """True where the milestone date falls in the event's leaf-on season (configs/<event>.json)."""
    c = json.loads((Path(configs) / f"{event}.json").read_text())
    ev_date = pd.Timestamp(json.loads((Path("outputs") / event / "event.json").read_text())["start_utc"]) \
        if (Path("outputs") / event / "event.json").exists() else pd.Timestamp(c.get("date"))
    doy = (ev_date + pd.to_timedelta(day_offsets.values, unit="D")).day_of_year
    lo, hi = c["season"]
    return np.asarray((doy >= lo) & (doy <= hi))


def cmd_compare(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .recovery import MILESTONES
    res = Path(a.results)
    out = res / "comparison"
    out.mkdir(parents=True, exist_ok=True)
    rows, town, bld = [], [], []
    for e in a.events:
        m = pd.read_csv(res / e / "milestones.csv")
        rows.append(m[m["index"] == "ndmi"].assign(event=e))
        t = pd.read_csv(res / e / "town_recovery_summary.csv")
        town.append(t[(t["index"] == "ndmi")].assign(event=e))
        b = pd.read_csv(res / e / "buildings_summary.csv")
        bld.append(b.assign(event=e))
    m = pd.concat(rows)
    order = [lab for lab, _ in MILESTONES]
    tab = m.pivot_table(index=["cls", "event"], columns="milestone", values="anomaly")
    tab = tab[[o for o in order if o in tab.columns]]
    tab.round(3).to_csv(out / "comparison_milestones.csv")
    pd.concat(town).to_csv(out / "comparison_town_recovery.csv", index=False)
    pd.concat(bld).to_csv(out / "comparison_buildings.csv", index=False)

    days = dict(MILESTONES)
    classes = [c for c in ("built", "tree", "grass", "crop") if c in set(m.cls)]
    colors = ["#2563eb", "#d97706", "#059669", "#7c3aed"]
    fig, axs = plt.subplots(1, len(classes), figsize=(4 * len(classes), 3.6), sharey=True,
                            constrained_layout=True)
    for ax, cls in zip(np.atleast_1d(axs), classes):
        for k, e in enumerate(a.events):
            g = m[(m.cls == cls) & (m.event == e)].copy()
            g["d"] = g.milestone.map(days) / MO
            g = g.sort_values("d")
            col = colors[k % 4]
            ax.plot(g.d, g.anomaly, "-", color=col, lw=1.2, alpha=0.6, label=e)
            on = _leaf_on(e, g.milestone.map(days), a.configs)
            ax.plot(g.d[on], g.anomaly[on], "o", color=col, ms=5)
            ax.plot(g.d[~on], g.anomaly[~on], "o", mfc="white", mec=col, ms=5)
        ax.axhline(0, color="#6b7280", lw=0.8)
        ax.set_title(cls)
        ax.set_xlabel("months after tornado")
        ax.grid(color="#e5e7eb", lw=0.6)
    np.atleast_1d(axs)[0].set_ylabel("NDMI anomaly (core minus control)")
    np.atleast_1d(axs)[-1].legend(frameon=False, fontsize=8)
    fig.suptitle("Recovery after EF4 tornadoes: milestone NDMI anomaly (0 = like before). "
                 "Filled = leaf-on milestone, hollow = leaf-off (tree contrast vanishes)", fontsize=9)
    fig.savefig(out / "comparison_ndmi.png", dpi=130)
    plt.close(fig)
    with pd.option_context("display.width", 220):
        print(tab.round(3).to_string())
    print(f"-> {out}")


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.summary", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("event")
    s.add_argument("--event", required=True)
    s.add_argument("--out", default="outputs")
    s.add_argument("--results", default="results")
    s.set_defaults(func=cmd_event)
    s = sub.add_parser("compare")
    s.add_argument("--events", nargs="+", required=True)
    s.add_argument("--configs", default="configs", help="folder with <event>.json (leaf-on season)")
    s.add_argument("--results", default="results")
    s.set_defaults(func=cmd_compare)
    a = p.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
