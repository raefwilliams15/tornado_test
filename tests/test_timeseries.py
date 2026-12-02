"""Offline tests for time-series helpers (no network)."""
import numpy as np
import pandas as pd

from tornadotrace.recovery import anomalies, indices
from tornadotrace.strata import majority_20m, worldcover_tile, zones
from tornadotrace.timeseries import NODATA, _refl, spread_order


def test_spread_order_is_permutation_and_spreads():
    o = spread_order(13)
    assert sorted(o) == list(range(13))
    assert o[0] == 0 and max(o[:4]) >= 8  # early prefix already reaches the end


def test_refl_scale_offset_and_nodata():
    dn = np.array([0, 1000, 2000], np.uint16)
    r = _refl(dn, 0.0001, -0.1)
    assert r[0] == NODATA and r[1] == 0 and r[2] == 1000


def test_ndmi_is_minus_ndbi():
    refl = np.random.default_rng(0).uniform(0.02, 0.5, (7, 50)).astype("float32")
    ix = indices(refl)
    ndbi = (refl[5] - refl[3]) / (refl[5] + refl[3])
    np.testing.assert_allclose(ix["ndmi"], -ndbi, rtol=1e-5)


def test_majority_20m():
    lc = np.array([[10, 10, 40, 50], [10, 40, 50, 40]], np.uint8)
    out = majority_20m(lc)
    assert out.tolist() == [[10, 0]]


def test_zones_excludes_other_tracks():
    d = np.array([100, 500, 1500, 3000, 3000], float)
    other = np.array([9e9, 9e9, 9e9, 9e9, 500], float)
    assert zones(d, other, 250, 1000, 2000, 5000, 1500).tolist() == [1, 2, 3, 4, 0]


def test_worldcover_tile_name():
    assert worldcover_tile(-94.46, 41.30) == "N39W096"


def test_anomaly_zero_without_event_effect():
    # core = control + constant offset with the same seasonal cycle -> anomaly ~ 0 after event
    dates = pd.date_range("2021-01-01", "2025-12-31", freq="10D", tz="UTC")
    rows = []
    for t in dates:
        s = 0.3 + 0.2 * np.sin(2 * np.pi * t.dayofyear / 365)
        for zone, off in (("core", 0.05), ("control", 0.0)):
            rows.append({"item_id": str(t), "datetime": t.isoformat(), "zone": zone, "cls": "tree",
                         "clear_frac": 1.0, **{f"{i}_{st}": s + off for st in ("mean", "median") for i in ("ndvi", "ndmi", "nbr", "bsi")}})
    an = anomalies(pd.DataFrame(rows), pd.Timestamp("2024-05-21", tz="UTC"), 0.5, 30)
    assert an["anomaly"].abs().max() < 0.02


def test_harmonic_fit_and_recovery_synthetic():
    from tornadotrace.harmonic import design, fit_chunk, recovery_days
    rng = np.random.default_rng(1)
    dt = pd.Series(pd.date_range("2021-01-05", "2026-11-30", freq="6D", tz="UTC"))
    X = design(dt)
    event = pd.Timestamp("2024-05-21T20:00", tz="UTC")
    days = ((dt - event).dt.total_seconds() / 86400).values
    true = X @ np.array([0.5, -0.2, 0.05, 0.03, 0.0])
    n = 3
    Y = np.repeat(true[:, None], n, 1) + rng.normal(0, 0.02, (len(dt), n))
    # pixel 1: drop of 0.2 that recovers linearly over 400 days; pixel 2: permanent drop
    ramp = np.clip(1 - days / 400, 0, 1) * (days > 0)
    Y[:, 1] -= 0.2 * ramp
    Y[:, 2] -= 0.2 * (days > 0)
    pre = days < 0
    coef, rmse, nobs = fit_chunk(X[pre], Y[pre], 20)
    np.testing.assert_allclose(coef[0], [0.5, -0.2, 0.05, 0.03, 0.0], atol=0.01)
    assert 0.015 < rmse[0] < 0.025
    z = (Y - X @ coef.T) / rmse
    rec, dmg, _ = recovery_days(z, days, sign=-1, zthr=2, damage_days=30, window_days=60)
    assert not dmg[0] and dmg[1] and dmg[2]
    assert 250 < rec[1] < 450      # recovers when the drop falls below ~2 SD (~0.04 of 0.2)
    assert rec[2] == -1            # never recovers


def test_effective_offset_rule():
    from tornadotrace.timeseries import effective_offset
    base = {"offset_red": -0.1}
    assert effective_offset(pd.Series({**base, "collection": "sentinel-2-l2a", "boa_offset_applied": True}), "red") == 0.0
    assert effective_offset(pd.Series({**base, "collection": "sentinel-2-l2a", "boa_offset_applied": "True"}), "red") == 0.0
    assert effective_offset(pd.Series({**base, "collection": "sentinel-2-c1-l2a", "boa_offset_applied": None}), "red") == -0.1
    assert effective_offset(pd.Series({"offset_red": 0, "collection": "sentinel-2-l2a", "boa_offset_applied": False}), "red") == 0.0


def test_indices_mask_nonphysical():
    refl = np.full((7, 3), 0.1, "float32")
    refl[0, 1] = -0.05          # negative blue -> all indices masked for that pixel
    refl[3, 2] = 0.5
    ix = indices(refl)
    assert np.isnan(ix["ndvi"][1]) and np.isfinite(ix["ndvi"][2])


def test_leaf_off_does_not_fake_recovery():
    from tornadotrace.harmonic import recovery_days
    dt = pd.Series(pd.date_range("2024-05-25", "2026-11-30", freq="5D", tz="UTC"))
    event = pd.Timestamp("2024-05-21T20:00", tz="UTC")
    days = ((dt - event).dt.total_seconds() / 86400).values
    doy = dt.dt.day_of_year.values
    leaf_on = (doy >= 135) & (doy <= 260)
    # pixel 0: anomalous every summer (damaged trees), normal in leaf-off months
    # pixel 1: anomalous only until the end of summer 2025, then normal (truly recovered)
    z = np.zeros((len(dt), 2))
    z[leaf_on, 0] = -5
    z[leaf_on & (days < 480), 1] = -5
    rec_naive, _, _ = recovery_days(z, days, -1, 2, 30, 60)
    rec, dmg, _ = recovery_days(z, days, -1, 2, 30, 60, doy=doy)
    assert dmg.all()
    assert rec_naive[0] > 0          # without the rule: fake late recovery in autumn 2026
    assert rec[0] == -1              # with the rule: not recovered
    assert 400 < rec[1] < 560        # recovered after summer 2025
