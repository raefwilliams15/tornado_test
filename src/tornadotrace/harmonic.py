"""Per-pixel seasonal (harmonic) model and recovery-time maps (method 2).

Subcommands
  cube   stack every extracted scene into on-disk float16 cubes per index, time-sorted:
         ts/cube/<area>_<index>.f16 with shape (T, N); ts/cube/dates.csv
         area = town (10 m window, N = H*W) or corridor (20 m, N = zone pixels)
  fit    per pixel, least squares on PRE-event clear observations (Jan 2021 -> event):
           y = c0 + a1 cos(2 pi t) + b1 sin(2 pi t) + a2 cos(4 pi t) + b2 sin(4 pi t)
         (t in years). Writes coefficients, pre-event RMSE and n_pre.
  maps   z(t) = (y - yhat) / rmse_pre per pixel and date, then minus the per-date median z of
         same-class REFERENCE pixels (> --ref-dist-m from the track) to remove region-wide
         interannual anomalies. For each pixel:
           damaged   = median z over days 1..--damage-days after the event beyond -/+ --z
           recovered = first post-event date after which the --window-days running median of z
                       never again goes beyond -/+ --z;  recovery_days = that date - event
         Direction: NDVI/NDMI/NBR losses are negative z; BSI damage is positive z.
         Writes recovery_days_<index>.tif (town, 10 m; -1 = damaged, not recovered;
         nodata = not damaged / not fitted), z-score snapshot maps at the milestones, and
         per-class summaries for the corridor.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import Affine

from .recovery import INDICES, MILESTONES, indices, load_refl
from .strata import WC_CLASSES

SIGN = {"ndvi": -1, "ndmi": -1, "nbr": -1, "bsi": +1}  # sign of damage


def _paths(ev: Path):
    cd = ev / "ts" / "cube"
    cd.mkdir(parents=True, exist_ok=True)
    return cd


def cmd_cube(a):
    ev = Path(a.out) / a.event
    cd = _paths(ev)
    files = sorted((ev / "ts" / "scenes").glob("*.npz"))
    files = [f for f in files if not f.name.endswith(".tmp.npz")]
    metas = []
    for f in files:
        with np.load(f) as z:
            m = json.loads(str(z["meta"]))
        metas.append({"file": f.name, "item_id": m["item_id"], "datetime": m["datetime"],
                      "collection": m["collection"]})
    dates = pd.DataFrame(metas)
    dates["dt"] = pd.to_datetime(dates["datetime"], utc=True)
    dates = dates.sort_values("dt").reset_index(drop=True)
    T = len(dates)
    shapes = {}
    with np.load(files[0]) as z:
        shapes["town"] = int(np.prod(z["town"].shape[1:]))
        shapes["corridor"] = z["corridor"].shape[1]
    mm = {(ar, ix): np.lib.format.open_memmap(cd / f"{ar}_{ix}.npy", mode="w+", dtype=np.float16,
                                              shape=(T, shapes[ar]))
          for ar in a.areas for ix in INDICES}
    for k, r in dates.iterrows():
        for ar in a.areas:
            refl, _, _ = load_refl(ev / "ts" / "scenes" / r["file"], key=ar)
            refl = refl.reshape(refl.shape[0], -1)
            for ix, v in indices(refl).items():
                mm[(ar, ix)][k] = v.astype(np.float16)
        if (k + 1) % 50 == 0:
            print(f"  {k + 1}/{T}", flush=True)
    for m in mm.values():
        m.flush()
    dates.drop(columns="dt").to_csv(cd / "dates.csv", index=False)
    print(f"cubes: T={T}, " + ", ".join(f"{ar} N={shapes[ar]}" for ar in a.areas))


def design(dt: pd.Series) -> np.ndarray:
    t = ((dt - pd.Timestamp("2021-01-01", tz="UTC")).dt.total_seconds() / (365.25 * 86400)).values
    w = 2 * np.pi * t
    return np.stack([np.ones_like(t), np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)], 1)


def fit_chunk(X: np.ndarray, Y: np.ndarray, min_obs: int):
    """X (T,k), Y (T,n) with NaN. Returns coef (n,k), rmse (n), nobs (n)."""
    W = np.isfinite(Y)
    Y0 = np.where(W, Y, 0.0)
    Wf = W.astype(np.float64)
    XtWX = np.einsum("tk,tn,tl->nkl", X, Wf, X)
    XtWy = np.einsum("tk,tn->nk", X, Y0)
    n = W.sum(0)
    ok = n >= min_obs
    coef = np.full((Y.shape[1], X.shape[1]), np.nan)
    if ok.any():
        A = XtWX[ok] + np.eye(X.shape[1]) * 1e-6
        coef[ok] = np.linalg.solve(A, XtWy[ok][..., None])[..., 0]
    pred = X @ np.nan_to_num(coef).T
    res = np.where(W, Y - pred, np.nan)
    with np.errstate(invalid="ignore"):
        rmse = np.sqrt(np.nanmean(res ** 2, 0) * n / np.maximum(n - X.shape[1], 1))
    rmse[~ok] = np.nan
    return coef, rmse, n


def cmd_fit(a):
    ev = Path(a.out) / a.event
    cd = _paths(ev)
    event = pd.Timestamp(json.loads((ev / "event.json").read_text())["start_utc"])
    dates = pd.read_csv(cd / "dates.csv")
    dt = pd.to_datetime(dates["datetime"], utc=True)
    pre = (dt < event).values
    X = design(dt)
    for ar in a.areas:
        for ix in INDICES:
            cube = np.load(cd / f"{ar}_{ix}.npy", mmap_mode="r")
            N = cube.shape[1]
            coef = np.empty((N, X.shape[1]), np.float32)
            rmse = np.empty(N, np.float32)
            nobs = np.empty(N, np.int16)
            for s in range(0, N, a.chunk):
                Y = np.asarray(cube[pre, s:s + a.chunk], np.float64)
                c, r, n = fit_chunk(X[pre], Y, a.min_obs)
                coef[s:s + a.chunk], rmse[s:s + a.chunk], nobs[s:s + a.chunk] = c, r, n
            np.savez(cd / f"fit_{ar}_{ix}.npz", coef=coef, rmse=rmse, nobs=nobs)
            print(f"{ar} {ix}: fitted {np.isfinite(rmse).sum()}/{N} px, "
                  f"median pre-event RMSE {np.nanmedian(rmse):.3f}, median n_pre {np.median(nobs):.0f}",
                  flush=True)


def zscores(cube, fit, X, cls, ref_mask, chunk=200_000):
    """Yield (slice, z) with reference-class median removed per date."""
    T, N = cube.shape
    coef, rmse = fit["coef"], fit["rmse"]
    # per-date reference medians by class
    ref_med = {}
    for c in np.unique(cls[ref_mask]):
        sel = np.flatnonzero(ref_mask & (cls == c))
        if sel.size > 20000:
            sel = np.random.default_rng(0).choice(sel, 20000, replace=False)
        sel.sort()
        Y = np.asarray(cube[:, sel], np.float32)
        zz = (Y - X @ coef[sel].T) / rmse[sel]
        ref_med[c] = np.nanmedian(zz, 1)
    for s in range(0, N, chunk):
        sl = slice(s, min(s + chunk, N))
        Y = np.asarray(cube[:, sl], np.float32)
        z = (Y - X @ coef[sl].T) / rmse[sl]
        for c, med in ref_med.items():
            m = cls[sl] == c
            z[:, m] -= np.nan_to_num(med)[:, None]
        yield sl, z


def recovery_days(z: np.ndarray, days: np.ndarray, sign: int, zthr: float, damage_days: int,
                  window_days: int, min_obs: int = 2, doy=None, season=(135, 260)):
    """Per-pixel recovery day (NaN = not damaged, -1 = not recovered by the end), damage flag,
    early (first-month) median z.  A running-median window counts only with >= min_obs clear obs.
    If doy (day of year per observation) is given, a recovery date is accepted only if at least one
    valid window lying entirely in the leaf-on season (doy within `season`) follows it; otherwise the pixel
    was still anomalous in the most recent leaf-on season and is reported as not recovered (-1).
    Without this, leaf-off months (when undamaged vegetation is bare too) fake a late "recovery"."""
    zs = z * (-sign)  # damage -> negative for all indices
    post = days > 0
    first = post & (days <= damage_days)
    with np.errstate(all="ignore"):
        early = np.nanmedian(zs[first], 0)
    damaged = early < -zthr
    tpost = np.flatnonzero(post)
    # running median over window_days, evaluated at each post observation
    run = np.full((tpost.size, zs.shape[1]), np.nan, np.float32)
    for k, ti in enumerate(tpost):
        w = post & (days >= days[ti]) & (days < days[ti] + window_days)
        if w.sum() >= 3:
            with np.errstate(all="ignore"):
                cnt = np.isfinite(zs[w]).sum(0)
                med = np.nanmedian(zs[w], 0)
            run[k] = np.where(cnt >= min_obs, med, np.nan)
    valid = np.isfinite(run)
    bad = valid & (run < -zthr)  # still anomalous
    n = tpost.size
    # last anomalous window per pixel (-1 if none)
    last_bad = np.where(bad.any(0), n - 1 - np.argmax(bad[::-1], 0), -1)
    # recovery = first VALID, non-anomalous window after the last anomalous one
    after = np.arange(n)[:, None] > last_bad[None, :]
    good_after = valid & ~bad & after
    has = good_after.any(0)
    first_good = np.argmax(good_after, 0)
    if doy is not None:
        lo, hi = season
        dpost = np.asarray(doy)[tpost]
        # whole running-median window inside the leaf-on season
        in_season = ((dpost >= lo) & (dpost + window_days <= hi))[:, None]
        sv = (valid & in_season).astype(np.int32)
        exists_from = np.flip(np.cumsum(np.flip(sv, 0), 0), 0) > 0  # any leaf-on valid window at k..end
        has &= exists_from[first_good, np.arange(zs.shape[1])]
    rec = np.full(zs.shape[1], -1.0, np.float32)  # -1: anomalous until the end / last leaf-on season
    rec[has] = days[tpost[first_good[has]]]
    rec[~damaged] = np.nan
    return rec, damaged, early


def cmd_maps(a):
    ev = Path(a.out) / a.event
    cd = _paths(ev)
    rd = ev / "recovery"
    rd.mkdir(exist_ok=True)
    event = pd.Timestamp(json.loads((ev / "event.json").read_text())["start_utc"])
    grid = json.loads((ev / "strata" / "grid.json").read_text())
    dates = pd.read_csv(cd / "dates.csv")
    dt = pd.to_datetime(dates["datetime"], utc=True)
    days = ((dt - event).dt.total_seconds() / 86400).values
    doy = dt.dt.day_of_year.values
    X = design(dt)

    c, r, w, h = grid["town_window_10m"]
    win = (slice(r, r + h), slice(c, c + w))
    lc_t = rasterio.open(ev / "strata" / "landcover_10m.tif").read(1)[win].ravel()
    dist_t = rasterio.open(ev / "strata" / "dist_10m.tif").read(1)[win].ravel()
    tr = Affine(*grid["transform_10m"]) * Affine.translation(c, r)
    prof = dict(driver="GTiff", width=w, height=h, count=1, crs=grid["crs"], transform=tr,
                compress="deflate")

    idx = np.load(ev / "ts" / "corridor_index.npy")
    lc_c = rasterio.open(ev / "strata" / "landcover_20m.tif").read(1).ravel()[idx]
    zone_c = rasterio.open(ev / "strata" / "zone_20m.tif").read(1).ravel()[idx]
    dist_c = rasterio.open(ev / "strata" / "dist_20m.tif").read(1).ravel()[idx]

    summary = []
    for ix in a.indices:
        # --- town maps (10 m)
        cube = np.load(cd / f"town_{ix}.npy", mmap_mode="r")
        fit = np.load(cd / f"fit_town_{ix}.npz")
        z = next(zscores(cube, fit, X, lc_t, dist_t > a.ref_dist_m, chunk=cube.shape[1]))[1]
        rec, dmg, early = recovery_days(z, days, SIGN[ix], a.z, a.damage_days, a.window_days,
                                        doy=doy, season=tuple(a.season))
        with rasterio.open(rd / f"town_recovery_days_{ix}.tif", "w", dtype="float32",
                           nodata=np.nan, **prof) as d:
            d.write(rec.reshape(h, w), 1)
        snaps = []
        for lab, day in MILESTONES:
            sel = np.abs(days - day) <= a.milestone_window
            with np.errstate(all="ignore"):
                snaps.append(np.nanmedian(z[sel], 0) if sel.any() else np.full(z.shape[1], np.nan))
        np.savez_compressed(rd / f"town_zsnap_{ix}.npz", z=np.stack(snaps).reshape(-1, h, w),
                            labels=[m for m, _ in MILESTONES], early=early.reshape(h, w))
        print(f"town {ix}: damaged px {int(dmg.sum())}, recovered {int((rec > 0).sum())}, "
              f"not recovered {int((rec == -1).sum())}", flush=True)

        # --- corridor summaries (20 m)
        cube = np.load(cd / f"corridor_{ix}.npy", mmap_mode="r")
        fit = np.load(cd / f"fit_corridor_{ix}.npz")
        recs, dmgs = [], []
        zone_med = {}
        for sl, zz in zscores(cube, fit, X, lc_c, zone_c == 4):
            rr, dd, _ = recovery_days(zz, days, SIGN[ix], a.z, a.damage_days, a.window_days,
                                      doy=doy, season=tuple(a.season))
            recs.append(rr); dmgs.append(dd)
            for cc in np.unique(lc_c[sl]):
                for zn in (1, 2, 4):
                    m = (lc_c[sl] == cc) & (zone_c[sl] == zn)
                    if m.any():
                        zone_med.setdefault((cc, zn), []).append(zz[:, m])
        rec_c, dmg_c = np.concatenate(recs), np.concatenate(dmgs)
        np.savez_compressed(rd / f"corridor_recovery_{ix}.npz", rec=rec_c, damaged=dmg_c)
        for cc in (10, 30, 40, 50):
            for zn, zname in ((1, "core"), (2, "mid"), (4, "control")):
                m = (lc_c == cc) & (zone_c == zn)
                if not m.any():
                    continue
                zz = np.concatenate(zone_med[(cc, zn)], 1) * (-SIGN[ix])
                row = {"index": ix, "cls": WC_CLASSES[cc], "zone": zname, "n_px": int(m.sum()),
                       "damaged_pct": 100 * dmg_c[m].mean(),
                       "recovered_pct_of_damaged": 100 * np.mean(rec_c[m & dmg_c] > 0)
                       if (m & dmg_c).any() else np.nan,
                       "median_recovery_days": float(np.nanmedian(np.where(rec_c[m] > 0, rec_c[m], np.nan)))
                       if (m & (rec_c > 0)).any() else np.nan}
                for lab, day in MILESTONES:
                    sel = np.abs(days - day) <= a.milestone_window
                    with np.errstate(all="ignore"):
                        row[f"z_{lab}"] = float(np.nanmedian(zz[sel])) if sel.any() else np.nan
                summary.append(row)
        print(f"corridor {ix}: damaged {int(dmg_c.sum())} px", flush=True)
    sm = pd.DataFrame(summary)
    sm.to_csv(rd / "harmonic_summary.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(sm[sm.zone != "mid"].round(2).to_string(index=False))


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.harmonic", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name, fn in (("cube", cmd_cube), ("fit", cmd_fit), ("maps", cmd_maps)):
        s = sub.add_parser(name)
        s.set_defaults(func=fn)
        s.add_argument("--event", required=True)
        s.add_argument("--out", default="outputs")
        if name in ("cube", "fit"):
            s.add_argument("--areas", nargs="+", default=["town", "corridor"])
        if name == "fit":
            s.add_argument("--min-obs", type=int, default=20)
            s.add_argument("--chunk", type=int, default=100_000)
        if name == "maps":
            s.add_argument("--indices", nargs="+", default=INDICES)
            s.add_argument("--z", type=float, default=2.0)
            s.add_argument("--damage-days", type=int, default=30)
            s.add_argument("--window-days", type=int, default=60)
            s.add_argument("--milestone-window", type=int, default=15)
            s.add_argument("--ref-dist-m", type=float, default=2000)
            s.add_argument("--season", type=int, nargs=2, default=[135, 260], metavar=("DOY0", "DOY1"),
                           help="leaf-on day-of-year window for recovery confirmation "
                                "(Iowa default 135-260; set per region)")
    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
