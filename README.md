# TornadoTrace: tornado damage recovery from Sentinel-2

How quickly do trees, buildings and open ground recover after a violent tornado, and how much
of that can a 10 m satellite see? TornadoTrace measures it for EF4 tornadoes using every usable
Sentinel-2 scene from about three years before the event to today.

Events: **Greenfield, IA** (2024-05-21) and **Rolling Fork, MS** (2023-03-24). Each is
described by one file in `configs/`.

## Method (short)
1. **Track:** NWS Damage Assessment Toolkit surveyed track and damage points (EF rating per structure).
2. **Zones:** core (<= 250 m from the track), mid, control (2-5 km, other tracks excluded) x
   ESA WorldCover 2021 land-cover class.
3. **Time series:** all scenes with a clear damage zone; SCL cloud masking; NDVI, NDMI, NBR, BSI.
4. **Matched-control curves:** damaged minus control, relative to the pre-event seasonal difference.
5. **Per-pixel seasonal model:** harmonic fit on pre-event data, post-event z-scores,
   recovery date per pixel (confirmed through a later leaf-on season).
6. **Buildings:** footprints joined to DAT ratings; per-lot signal and recovery time.

## Data (all public, read directly over HTTPS / S3)
Earth Search STAC (Sentinel-2 L2A C1 + original collection for 2022), NOAA SPC tornado paths,
NOAA DAT, ESA WorldCover 2021, Overture Maps buildings.

## Run
- On Nautilus (Kubernetes): see [`docs/NAUTILUS.md`](docs/NAUTILUS.md).
- Locally: `pip install -r requirements.txt && pip install -e .` then
  `python -m tornadotrace.pipeline all --config configs/rolling_fork.json --workers 4`.
  Every module is also a CLI with `--help`.

## Layout
```
configs/            one JSON per event (track id, tile, town, period, season)
src/tornadotrace/   pipeline.py (stages) + one module per step
k8s/                render.py and generated/ Job, volume manifests
docs/NAUTILUS.md    runbook for the cluster
results/<event>/    figures and tables (copied from the cluster run)
tests/              offline unit tests (synthetic data, no network)
Dockerfile, .gitlab-ci.yml   image built by NRP GitLab CI
```
