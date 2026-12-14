# Rolling Fork, MS (EF4, 2023-03-24): recovery results

**Computed on Nautilus** (NRP Kubernetes, namespace gp-engine-mizzou-dsa-cloud, 2026-12-13/14;
Job logs in `../nautilus_logs/`): prep Job, 8-pod Indexed extraction Job, analyze Job. The
Nautilus run reproduced the development run in the container image exactly. 256 Sentinel-2 scenes,
Jan 2020 - Dec 2026, tile 15SXS (104 before the tornado, 152 after). Config:
`configs/rolling_fork.json`. Every number below comes from the files in this folder.

## Study design: what differs from Greenfield
- **Track:** NWS DAT 1734283 (= SPC 2303241857-01). The 95 km track crosses three Sentinel-2
  tiles; tile 15SXS covers the town of Rolling Fork and the first ~25 km, with ~490 of 645 DAT
  points and every EF4 point. The rest of the track (Silver City, Midnight) is not analysed.
- **Season:** the tornado struck in early spring. Leaf-on window for the recovery rule is
  day-of-year 110-285 (Mississippi), vs 135-260 for Iowa.
- **Noise:** fewer clear scenes (1-4 per milestone vs 3-10 for Greenfield) and a more variable
  landscape (Delta cropland, bayous, woodland) make the pre-event noise 2-5x larger:
  pre-event SD of the NDMI anomaly is 0.020 (built), 0.023 (tree), 0.045 (grass), 0.048 (crop),
  vs 0.007-0.010 for Greenfield. Smaller lasting effects are harder to see here.
- **Footprints:** 1,405 Overture footprints, 95% from OpenStreetMap (current map, not pre-event
  outlines). 27 of 33 EF4 and 48 of 50 EF3 DAT points still match a footprint within 30 m.

## 1. Matched-control curves (NDMI anomaly, index units)
`curve_ndmi.png`, `milestones.csv`. Milestone = median of scenes within +/-15 days.

| class | 1 wk | 1 mo | 2 mo | 3 mo | 6 mo | 12 mo* | 18 mo | 24 mo* | 30 mo | 36 mo* | 42 mo |
|---|---|---|---|---|---|---|---|---|---|---|---|
| built | -0.019 | -0.051 | -0.044 | -0.031 | -0.013 | +0.001 | -0.008 | +0.007 | -0.010 | +0.011 | +0.002 |
| tree  | -0.058 | -0.188 | -0.126 | -0.082 | -0.117 | -0.020 | -0.093 | +0.028 | -0.074 | +0.020 | -0.012 |
| grass | +0.059 | -0.002 | -0.062 | +0.005 | +0.041 | +0.078 | +0.028 | +0.164 | +0.018 | +0.080 | +0.031 |
| crop  | +0.006 | -0.017 | -0.098 | -0.047 | -0.050 | -0.000 | -0.041 | +0.001 | -0.062 | -0.018 | -0.034 |

\* March milestones: trees are not yet in full leaf, so tree contrast largely disappears; not
evidence of recovery. The 1 wk value is a single scene two days after the tornado.

- **Trees: the clearest and longest signal.** In leaf-on season the anomaly goes -0.188 (1 mo)
  -> -0.117 (6 mo) -> -0.093 (18 mo) -> -0.074 (30 mo) -> -0.012 (42 mo, 3 scenes): a slow
  recovery over about three and a half years, still outside the normal band at 30 months.
- **Built-up:** the drop (-0.05, about 2.5 pre-event SD) is back inside the normal band by
  about 6 months and stays there. Because the noise band here is about +/-0.04, a small lasting
  effect like Greenfield's -0.02 plateau could not be detected.
- **Grass:** repeated positive anomalies in spring (up to +0.16 at 24 months). Not explained;
  the class is small near the track (1,716 px at 20 m) and noisy before the tornado too.
- **Cropland:** large swings (crop rotation in a few big fields near the track); not
  interpretable as recovery.
- **Before the tornado** tree and built stay inside their normal bands for 3 years.

## 2. Per-pixel model, town window (10 m, non-crop land, NDMI)
`town_recovery_ndmi.png`, `town_recovery_summary.csv`, `harmonic_summary.csv`

| zone | damaged | of damaged: recovered < 6 mo | 6-12 mo | 12-24 mo | > 24 mo | not recovered (Dec 2026) |
|---|---|---|---|---|---|---|
| core <= 250 m, all non-crop | 49.9% | 12% | 2% | 7% | 20% | 59% |
| core, trees | 68.1% | 12% | 2% | 5% | 20% | 61% |
| core, built | 21.7% | 17% | 1% | 12% | 27% | 43% |
| 250-500 m, non-crop | 7.9% | | | | | |
| far > 2 km, non-crop (false-alarm level) | 2.0% | | | | | |

- The damage reaches further from the track than in Greenfield (7.9% at 250-500 m vs 1.9%).
- The woodland where the tornado entered the map (lower left of `town_recovery_ndmi.png`) is
  almost entirely "not recovered".

## 3. Building level (lot = footprint + 5 m; NDMI)
`buildings.csv`, `buildings_summary.csv`

| group | lots | anomalous at 1 mo | not recovered by Dec 2026 (of anomalous) | median months to recover (recovered lots) |
|---|---|---|---|---|
| EF0 | 21 | 29% | 50% | 27.9 |
| EF1 | 142 | 51% | 40% | 22.8 |
| EF2 | 106 | 48% | 39% | 16.6 |
| EF3 | 46 | 48% | 59% | 30.1 |
| EF4 | 26 | 42% | 45% | 17.5 |
| unrated, <= 1 km from track | 986 | 26% | 36% | 16.6 |
| reference (no DAT point, > 1 km) | 78 | 1% | 0% | - |

- The per-lot signal is real (1 of 78 reference lots flagged), but unlike Greenfield,
  **detection does not rise with EF rating** (42-51% for EF1-EF4, vs 58% -> 100% in Greenfield).
- Possible reasons, not tested: the tornado struck before green-up (dormant lawns, bare trees,
  so less NDMI contrast in the first month); only 2 clear scenes in the first month; current
  OSM footprints may outline rebuilt houses. Missing footprints are not the main cause (above).

## Limitations
- One tile: only the first ~25 km of the 95 km track, though that includes all EF4 damage.
- Few scenes per milestone; 2022 from the original collection with the offset correction.
- 10 m pixels: "recovery" means the surface signal is back to normal, not that houses are rebuilt.
