# Greenfield, IA (EF4, 2024-05-21): recovery results

**Computed on Nautilus** (NRP Kubernetes, namespace gp-engine-mizzou-dsa-cloud, 2026-12-14;
Job logs in `../nautilus_logs/`). The Nautilus run reproduced the development run of 2026-12-02
exactly: same 438 scenes, same per-pixel damage counts, and the same summary and building
tables. Generated from 438 Sentinel-2 scenes (Jan 2021 - Dec 2026, tile 15TUF; 234 before
the tornado). Every number here comes from the files in this folder; commands are in
`CLAUDE.md` / module `--help`.

## Study design (short)
- **Track:** NWS DAT surveyed track (SPC straight line misses the damage by up to 2.4 km).
- **Zones:** core <= 250 m from the track; control 2-5 km (other tornado tracks that day excluded).
- **Land cover:** ESA WorldCover 2021 (pre-event): tree, built, grass, crop.
- **Indices:** NDMI (leaf/surface moisture; most sensitive), NDVI, NBR, BSI.
  NDBI(B11,B08) = -NDMI exactly, so it is not reported separately.
- **Method 1, matched-control curves:** core minus control per date, minus the pre-event
  seasonal difference -> anomaly. Pre-event SD of the anomaly is ~0.007-0.010 for all classes.
- **Method 2, per-pixel seasonal model:** 2-harmonic fit per pixel on Jan 2021-May 2024,
  post-event z-scores minus the median of far-from-track pixels of the same class; damaged =
  first-month median z < -2; recovered = first date after which the 60-day running median stays
  within +/-2, confirmed through a later leaf-on season.

## 1. Matched-control curves (NDMI anomaly, index units)
`curve_ndmi.png`, `milestones.csv` (6-10 clear scenes within +/-15 days of most milestones; 3-4 at 1 and 3 mo)

| class | 1 wk | 1 mo | 2 mo | 3 mo | 6 mo* | 12 mo | 18 mo* | 24 mo | 30 mo* |
|---|---|---|---|---|---|---|---|---|---|
| built | -0.074 | -0.063 | -0.052 | -0.021 | -0.009 | -0.033 | -0.011 | -0.018 | -0.021 |
| tree  | -0.096 | -0.082 | -0.066 | -0.040 | +0.007 | -0.032 | -0.003 | -0.053 | +0.009 |
| grass | -0.016 | -0.009 | -0.023 | -0.022 | +0.008 | -0.009 | -0.005 | -0.012 | -0.010 |
| crop  | -0.019 | -0.058 | -0.011 | +0.009 | -0.002 | +0.001 | -0.006 | -0.006 | -0.002 |

\* November milestones: leaf-off, so tree/yard contrast disappears; not evidence of recovery.

- **Built-up (town):** 72% of the first-week anomaly gone by 3 months; then a plateau at
  -0.02 to -0.03 (about 2-3 pre-event SD) through 30 months. Not back to pre-tornado state.
- **Trees:** in leaf-on season the anomaly is still a third to a half of the initial drop at
  12 months (-0.032) and 24 months (-0.053). No net tree recovery between year 1 and year 2.
- **Cropland:** normal by 3 months (replanting); serves as a check that the method works.
- **Before the tornado** every class stays inside its normal band for 3+ years (no false alarms).

## 2. Per-pixel model, town window (10 m, non-crop land)
`town_recovery_ndmi.png`, `town_recovery_summary.csv`, `harmonic_summary.csv`

| zone | damaged | of damaged: recovered < 6 mo | 6-12 mo | 12-24 mo | > 24 mo | not recovered (Nov 2026) |
|---|---|---|---|---|---|---|
| core <= 250 m, all non-crop | 26.5% | 29% | 8% | 21% | 9% | 33% |
| core, trees | 54.4% | 24% | 6% | 24% | 13% | 34% |
| core, built | 26.9% | 27% | 12% | 18% | 5% | 38% |
| 250-500 m, non-crop | 1.9% | | | | | |
| far > 2 km, non-crop (false-alarm level) | 2.6% | | | | | |

The damage signal is confined to ~250 m; 250-500 m is at background. Cropland is excluded:
crop rotation makes its per-pixel seasonal model too noisy (pre-event RMSE ~0.1).

## 3. Building level (lot = footprint + 5 m, 10 m pixels; NDMI)
`buildings.csv`, `buildings_summary.csv`. 2,040 Overture footprints (mostly pre-event Microsoft
outlines); 140 matched to DAT damage points.

| group | lots | anomalous at 1 mo | not recovered by Nov 2026 (of anomalous) | median months to recover (recovered lots) |
|---|---|---|---|---|
| EF0 | 3 | 33% | 0% | 0.5 |
| EF1 | 24 | 58% | 43% | 7.1 |
| EF2 | 41 | 71% | 62% | 14.5 |
| EF3 | 41 | 90% | 60% | 15.7 |
| EF4 | 31 | 100% | 32% | 14.7 |
| reference (no DAT point, > 1 km from track) | 327 | 0% | - | - |

- Detection rises with EF rating and the reference false-alarm rate is 0/327: the per-lot
  signal is real.
- Recovery here means the **lot surface** (house + yard + trees) is back in its normal range,
  not that the house is rebuilt. 10 m pixels cannot see individual houses.
- EF4 lots recover more often than EF2/EF3. One possible reading (not tested): fully destroyed
  lots were cleared and re-landscaped, while EF2/EF3 lots kept houses but lost mature trees,
  which do not grow back in two years.

## Limitations
- No post-event aerial imagery found (Iowa NAIP stops at Oct 2023), so "rebuilt" cannot be
  verified per house.
- Single event; one tile; 20 m corridor / 10 m town; WorldCover 2021 classes are pre-event.
- Milestone values use the median of the scenes within +/-15 days (3-10 scenes); no bootstrap
  confidence intervals yet.
- 2022 scenes come from the original collection with an offset correction (see CLAUDE.md);
  dark-pixel reflectance matches the reprocessed collection after correction.
