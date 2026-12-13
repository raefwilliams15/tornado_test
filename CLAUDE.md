# TornadoTrace: Claude Code Handoff Brief (2-week version)

## 0. Decisions log

**2026-12-02**
- **First event: Greenfield, IA (May 21, 2024)** instead of Mayfield. Reason: leaf-on season gives a clear NDVI signal, and all its scenes come after the Sentinel-2 baseline 04.00 offset change. Mayfield follows once the pipeline works.
- ~~Path geometry: SPC primary, DAT as a check.~~ Superseded the same day, see below.
- **Path geometry: NWS DAT surveyed track is primary**, SPC straight line kept for comparison.
  Reason: for Greenfield the SPC line (start->end, 2 vertices) runs a median 1.06 km and up to
  2.37 km from the DAT track (135 vertices) and misses the town; the damage scar in Sentinel-2
  sat entirely outside the SPC buffer. DAT source: `services.dat.noaa.gov` DamageViewer
  FeatureServer layer 1 (Damage Lines). Greenfield = DAT objectid 2076745 (SPC rows
  2405211357-01 + 2405211359-01; their combined start matches the DAT start).
- **Collection:** `sentinel-2-c1-l2a` (uniform processing baseline; scale/offset read per asset).
- **Scene selection:** baseline and recovery = closest qualifying scene to the target, with a
  7-day tolerance in which the clearest wins (`--tie-days`); post = first qualifying scene.
  Qualifying = buffer coverage >= 0.98 and valid_fraction >= 0.8.
- **Local benchmark** runs in the Claude Code cloud container (4 cores, 15 GB). It is a "does it work" test. N=8 is oversubscribed there and must be labeled that way; it is not a scaling result.
- Planned additions to the method (from review):
  - Control ring (for example 2-5 km outside the path) to separate seasonal change from damage; report path change minus control change.
  - Post-event window: take the **first** scene that meets the valid-fraction threshold, not the one with the highest valid fraction.
  - Compute `valid_fraction` only over the part of the buffer inside the tile's data footprint.
  - SPC: handle `sn`/`sg` segment fields (whole-track row vs. per-state rows) to avoid double counting; SPC times are CST all year.
  - Check Earth Search collection `sentinel-2-c1-l2a` (reprocessed, uniform baseline) as an alternative to `sentinel-2-l2a`.
  - Benchmark: single-threaded GDAL/BLAS per worker, record node names on Nautilus, consider the Karp-Flatt metric for the serial fraction, and let workers also print timing JSON to stdout.

**2026-12-02 (later): scope change to a recovery time series.** Supersedes the 3-window
design and the "cut" list in Section 1 where they conflict.
- **Question:** how does Greenfield recover over time (1 wk, 1 mo, 2 mo, 3, 6, 12, 18, 24 mo,
  and now ~30 mo), for trees/greenery, buildings, debris/ground and cropland (cropland mainly a
  sanity check: it is replanted every year).
- **Imagery:** every usable Sentinel-2 scene Jan 2021 -> now (C1 collection; 2022 is nearly
  missing from C1, so 2022 is filled from `sentinel-2-l2a`; check for a step at the seam).
  Indices: NDVI, NDMI, NDBI, BSI (bare soil), tasseled-cap brightness/greenness/wetness.
- **Strata:** ESA WorldCover 2021 (pre-event, 10 m) classes x zones: core (<=250 m from DAT
  track), mid (250-1000 m), control (same class, 2-5 km from the track), town box.
- **Methods (both, compared):** (1) matched-control curves: damaged minus control per class and
  index per scene; (2) per-pixel harmonic (seasonal) model fitted on Jan 2021 - May 2024,
  post-event residuals, recovery = residual back within normal variation -> recovery-time map.
- **Buildings (back in scope):** DAT damage points (layer 0, EF per structure; 147 near town,
  100 single-family homes) + Overture building footprints + NAIP 2023 (0.3 m, pre-event) +
  post-event high-res imagery if a source is verified (USDA NAIP service, NOAA emergency imagery).
  Earth Search NAIP is requester-pays and has nothing after Oct 2023.
- **Deliverables:** recovery curves, recovery maps, building-level table, summary table.
- **Validation:** DAT damage points.
- **Priority:** recovery analysis and the Nautilus benchmark weigh equally; the time-series
  extraction (hundreds of scenes) is the benchmark workload. Deadline: end of semester.
- **Order:** strata + matched-control curves on a pilot set -> full time series -> harmonic
  model -> buildings. Greenfield only until the analysis is settled.
- **Reflectance offset correction (overrides Section 4 "read scale/offset from raster:bands"):**
  Earth Search `sentinel-2-l2a` items with `earthsearch:boa_offset_applied == True` already have
  the -1000 DN offset removed but still list offset -0.1. Applying it again made 86% of clear
  blue values negative in Greenfield 2022 scenes. Rule (`timeseries.effective_offset`): offset 0
  for those items; the listed offset otherwise (C1 items). l2a items with baseline >= 04.00 and
  flag False are excluded (contradictory metadata). Verified: 2022 dark-pixel blue p1 = 0.027 vs
  C1 0.030. Mayfield (2021-2022) has the same mix of flags; apply the same rule there.
- **NDBI (B11/B08) is exactly -NDMI**; report NDMI, NBR, BSI, NDVI instead. Indices are masked
  where any band reflectance <= 0 or |index| > 1; curves use stratum medians.
- **Leaf-off caveat:** tree contrast vanishes in Nov (6/18/30 mo milestones) because control trees
  are leafless too; judge tree recovery on leaf-on milestones (May-Sep).

---

## 1. Goal and scope

Build a reproducible pipeline that, for 3 significant tornadoes (EF4), retrieves Sentinel-2 L2A imagery before and after the event, computes NDVI and NDBI over the tornado-path buffer, and runs the processing in parallel on the Nautilus Kubernetes cluster. The central HPC result is a **measured** scaling benchmark (1, 2, 4, 8 workers).

**Events (candidates, verify against data):**
| Event | Date | Rating |
|---|---|---|
| Mayfield, KY | Dec 10-11, 2021 (evening local on the 10th = Dec 11 UTC) | EF4 |
| Rolling Fork, MS | Mar 24, 2023 | EF4 |
| Greenfield, IA | May 21, 2024 | EF4 |

**In scope:** NOAA SPC paths, Sentinel-2 via STAC, cloud masking with the SCL band, NDVI/NDBI, before/after maps, parallel benchmark, Nautilus Job deployment.

**Cut for the 2-week version (future work only):** NAIP, building footprints, Census/ACS, EF2 expansion, and the 3-month, 6-month and 24-month recovery windows.

**Observation windows kept (per event):**
1. Baseline: 1-3 months before, same season preferred
2. Initial post-event: first usable clear scene after the event
3. Recovery: about 12 months after, same season as the baseline where possible

## 2. Ground rules for Claude Code

- **Never fabricate data or runtimes.** Every number in the benchmark must come from an actual run. If a run fails, report the failure.
- Verify before assuming: SPC field names, CRS, STAC asset keys, collection ID, scene availability.
- Keep scope small. Get the first event (Greenfield, see Section 0) working end to end before touching the other events.
- Every script is a CLI with `--help`, takes paths as arguments, and writes outputs under `outputs/<event_id>/`.
- Commit small and often. Keep secrets and kubeconfig out of the repo.
- When something is ambiguous (for example, which SPC segment is "the" tornado), show candidates and ask.

## 3. Repo layout

```
tornadotrace/
├── CLAUDE.md                  # this file
├── environment.yml / requirements.txt
├── Dockerfile
├── data/                      # git-ignored; SPC shapefile lives here
├── src/tornadotrace/
│   ├── events.py              # load/filter SPC paths, build buffers
│   ├── stac_search.py         # STAC search + manifest of scenes
│   ├── tasks.py               # build the task list (scene x chunk)
│   ├── process.py             # per-task: read windows, mask, indices, write
│   ├── worker.py              # CLI: run a slice of the task list, write timing JSON
│   ├── bench.py               # run 1/2/4/8 workers, aggregate, plot speedup
│   └── viz.py                 # side-by-side RGB, NDVI/NDBI difference maps
├── jobs/
│   └── tornado_indexed_job.yaml
├── outputs/
├── tests/                     # includes a synthetic-data mode (no network)
└── notebooks/analysis.ipynb
```

## 4. Data decisions

**NOAA SPC tornado paths**
- Source: https://www.spc.noaa.gov/gis/svrgis/ (the line/path shapefile, not the points).
- Expected fields (verify): `om, yr, mo, dy, date, time, tz, st, stf, stn, mag, inj, fat, loss, closs, slat, slon, elat, elon, len, wid` (plus `ns, sn, sg, f1-f4` segment/county fields). Confirm the CRS (likely EPSG:4326).
- Check that 2023 and 2024 events are in the release you download. Recent years may be in a separate or preliminary file.
- An event can appear as several segments. Select by date, state and `mag`, then dissolve, and show the candidates.
- Convert event time to **UTC** before building before/after windows.

**Buffer:** project to EPSG:5070, buffer 1 km (make it a CLI parameter), reproject to EPSG:4326 for STAC. Treat it as a study area, not a damage footprint.

**STAC**
- Catalog: `https://earth-search.aws.element84.com/v1`, collection `sentinel-2-l2a`.
- Asset keys expected (verify): `red` (B04), `nir` (B08), `swir16` (B11), `green`, `blue`, `scl`. Assets are COGs on public S3. Use `AWS_NO_SIGN_REQUEST=YES` and windowed reads with rasterio; do not download whole scenes.
- Search on `intersects`, a date range, and `eo:cloud_cover < 60`. Scene-level cloud cover is only a prefilter.
- Record in the manifest: item id, datetime, tile id, cloud cover, processing baseline, asset hrefs, window label.

**Reflectance scaling (important for Mayfield):** Sentinel-2 processing baseline 04.00 (from 25 Jan 2022) added a -1000 DN offset. A Dec 2021 baseline and a 2022 recovery scene sit on different sides of that change. Read scale/offset from the asset's `raster:bands` metadata (or the item properties) and apply it per scene. Do not hard-code 0.0001. Otherwise NDVI/NDBI differences will include an artifact.

**Cloud masking:** use the SCL band over the buffer. Mask classes 0 (no data), 1 (saturated), 3 (cloud shadow), 8 and 9 (cloud), 10 (cirrus). Also mask 11 (snow) for NDVI. Record `valid_fraction` over the buffer. Require at least 80% valid to accept a scene as a window candidate, and make that a parameter.

**Indices**
- NDVI = (NIR - Red) / (NIR + Red), from B08 and B04
- NDBI = (SWIR1 - NIR) / (SWIR1 + NIR), from B11 and B08. B11 is 20 m, so resample to 10 m (bilinear or nearest, document the choice) or compute both at 20 m.

**Scene selection per window:** pick the scene with the highest `valid_fraction`, ties broken by closeness to the target date (except the post-event window; see Section 0). Save the choice and the reason in the manifest.

## 5. Pipeline order (first event first)

1. `events.py`: load SPC, print the schema, CRS and candidate rows for the event. User picks one.
2. Build the buffer and save it as GeoJSON in `outputs/<event_id>/`.
3. `stac_search.py`: search the baseline, post and 12-month windows. Write `manifest.csv`.
4. `process.py`: for one baseline scene and one post scene, read windowed bands, mask clouds, compute NDVI/NDBI, write GeoTIFFs and a stats JSON.
5. `viz.py`: side-by-side RGB, NDVI difference, NDBI difference, and the valid-pixel mask. Confirm both images cover the same area.

**Milestone 1 (acceptance):** a side-by-side before/after figure with plausible NDVI loss along the path, and a readable manifest. Stop and show the user before scaling out.

## 6. Parallelization design (scenes and tiles, not events)

**Why:** with only 3-5 events, 8 workers would mostly idle. The unit of work is smaller than an event.

**Task = (event_id, scene_id, chunk_id)**
- `scene_id` comes from the manifest (all selected scenes for all events and windows).
- `chunk_id` is a spatial block (for example 1024x1024 px at 10 m) of the buffer's bounding box, keeping only blocks that intersect the buffer.
- `tasks.py` writes `tasks.jsonl` with a stable order and a task id. The same file is used for every benchmark configuration.
- Each task: windowed read of red/nir/swir/scl, mask, compute indices, write a small chunk output plus summary stats, and record `read_s`, `compute_s`, `write_s`, `bytes_read`.
- Merging chunk outputs into per-scene rasters is a separate, cheap step after the benchmark. It is **not** part of the timed region unless the user says so.

**Task count:** aim for at least 10x more tasks than the largest worker count (at least 80 tasks for 8 workers). If the buffer is small and tasks finish in under about 1 s, flattening speedup is the honest result and should be reported. `--granularity` options:
- `chunk` (default): scene x spatial block
- `scene`: one task per scene over the buffer bbox
- `fullscene` (benchmark-only): read the full 10980x10980 tile for heavier tasks

**Worker (`worker.py`)**
- `python -m tornadotrace.worker --tasks tasks.jsonl --index K --count N --out outputs/bench/<run_id>/worker_K.json`
- Takes tasks `tasks[K::N]` (strided static partition). Order the task file by estimated cost (for example, valid area) before striping to reduce imbalance.
- Writes a JSON with start/end timestamps (UTC, epoch seconds), per-task timings, peak RSS and mean CPU (psutil).

**Local benchmark (`bench.py`)**
- Runs N = 1, 2, 4, 8 via `multiprocessing` (separate processes, not threads) using the same worker function.
- Also supports a dynamic mode (`Pool.imap_unordered`, chunksize 1) for comparison with the static partition.

**Kubernetes (`jobs/tornado_indexed_job.yaml`)**
- One Job with `completionMode: Indexed`, `completions: N`, `parallelism: N`. Each pod reads `JOB_COMPLETION_INDEX` as K and `N` from an env var.
- One Job per configuration (N = 1, 2, 4, 8), labeled with a `run_id`.
- Each pod writes its worker JSON plus outputs to the agreed storage (see Section 7).
- Requests and limits should be about equal, and small (for example 2 CPU, 4 Gi) to stay within the cluster's usage policy.

**Benchmark protocol**
1. Same `tasks.jsonl` for every configuration. Record its hash.
2. One discarded warm-up run per configuration. Then **3 timed repetitions**. Report median with min and max.
3. Timed region = earliest worker task-start to latest worker task-end. Report pod scheduling, image pull and container start **separately**.
4. Metrics: wall-clock, mean time per task, speedup `S(N) = T1 / TN`, efficiency `S(N) / N`, CPU utilization, peak memory, and read vs compute vs write time split.
5. Run local and Nautilus benchmarks separately and label them. Do not mix them in one plot without saying so.
6. Interpret honestly. S3 reads can be network-bound, so efficiency may fall at high N. Say so in the write-up. Use Amdahl's law to discuss the serial fraction (manifest build, merge).

## 7. Nautilus setup checklist

The user is verifying access (class account). Help work through this; do not guess at anything cluster-specific. Check the current Nautilus (NRP) docs and the class instructions for each item.

- [ ] `kubectl config get-contexts`: a Nautilus context and the **namespace** exist
- [ ] `kubectl get pods -n <ns>` works (no RBAC error)
- [ ] Resource quota: `kubectl describe quota -n <ns>` (CPU, memory, pods, storage)
- [ ] Which registry can be pushed to (NRP GitLab registry, GHCR, or Docker Hub public). Confirm the cluster can pull from it.
- [ ] Output storage: a PVC in the namespace, or the S3-compatible object store. Confirm what the class provides.
- [ ] JupyterHub (https://jupyterhub-west.nrp-nautilus.io) login works. Optional, for interactive checking.
- [ ] Smoke test: a tiny Job that prints `JOB_COMPLETION_INDEX` and exits
- [ ] Outbound access to the Earth Search STAC API and the public Sentinel-2 S3 bucket from inside a pod

Do not leave idle or sleeping pods running. Use Jobs, set TTL (`ttlSecondsAfterFinished`) so finished pods get cleaned up, and delete resources when done.

## 8. 14-day timeline

| Days | Work | Acceptance |
|---|---|---|
| **Today** | Start verifying Nautilus access (kubeconfig, namespace, quota, registry) | Smoke test Job runs |
| 1-2 | Local env, SPC data, first event and buffer, STAC search, manifest | Manifest for first event |
| 3-4 | Per-scene processing, masks, NDVI/NDBI, figures (**Milestone 1**) | Before/after figure |
| 5 | Add the other two events; selection rules; manifests for all 3 | 3 manifests |
| 6-7 | `tasks.py`, `worker.py`, local `bench.py`, synthetic tests; Dockerfile and local container run | Local speedup table (real timings) |
| 8 | Push image, Indexed Job YAML, run N=1 on Nautilus | One real Nautilus run |
| 9-10 | Nautilus benchmark N=1,2,4,8 with warm-up and 3 repeats; collect JSONs | Results CSV and plots |
| 11-12 | Recovery comparison (baseline vs post vs about 12 months), final figures, limitations | Figures and tables |
| 13 | Write-up and slides | Draft complete |
| 14 | Buffer: reruns, fixes, rehearsal | Done |

**Gate:** if Nautilus access is not working by day 6, run the benchmark locally with multiprocessing and document the Nautilus deployment as ready-but-not-run. Do not claim cluster results that were not obtained.

## 10. Known risks

- Winter cloud cover at Mayfield. Expect few usable scenes. Widen the baseline window (up to 3 months) and rely on SCL masks.
- NDVI is seasonal. Compare the same season where possible, and say when you can't.
- NDBI does not identify rebuilt houses. Describe results as surface change, not housing recovery.
- The 1 km buffer is a study area, not a damage footprint.
- Benchmark results depend on S3 bandwidth and cluster load at the time. Record the date and time of each run.
- Sentinel-2 tile boundaries: a path can cross more than one MGRS tile, and scenes from different tiles may mean mosaicking or a per-tile analysis. Decide per event and document it.

**2026-12-13: second event, benchmark dropped, Nautilus deployment.**
- **Formal scaling benchmark dropped** (user decision). Extraction still runs in parallel as
  an Indexed Job; per-stage times and node names are logged, no speedup study.
- **Second event: Rolling Fork, MS** (2023-03-24 EF4). DAT objectid 1734283 = SPC
  2303241857-01 (same start/end). Track crosses MGRS 15SXS / 15SYS / 16SBB; **tile 15SXS** is
  used: it covers the town and ~490 of 645 DAT points incl. all EF4 points (first ~25 km of the
  95 km track). Period 2020-01 -> now (3.2 yr pre-event). WorldCover needs two tiles
  (N30W093 + N33W093), now stitched. Leaf-on season set to DOY 110-285 (Mississippi; Iowa
  135-260). Footprints are 95% OpenStreetMap (current), not pre-event outlines: destroyed and
  unrebuilt houses may be missing.
- **Nautilus:** namespace `gp-engine-mizzou-dsa-cloud` (shared class namespace, quota 200
  pods, no GPUs). Storage `rook-cephfs-central` (RWX). Code goes to
  gitlab.nrp-nautilus.io/raefwilliams15/tornadorecovery by a fresh copy (no GitHub history);
  image built by GitLab CI (Kaniko). Stages: prep Job, extract Indexed Job (8 pods), analyze
  Job (`tornadotrace.pipeline`, `k8s/render.py`, `docs/NAUTILUS.md`). Final numbers must come
  from the Nautilus run; container runs are development runs.
