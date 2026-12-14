# How the analysis ran on Nautilus

All results in `results/` were computed on the National Research Platform's Nautilus
Kubernetes cluster, namespace `gp-engine-mizzou-dsa-cloud`, on 2026-12-13/14 (UTC). Times and
node names below are copied from the Job logs in `nautilus_logs/`; nothing is estimated.

## Setup
- **Image:** built by NRP GitLab CI (Kaniko) from the repo's `Dockerfile` (Python 3.13 slim,
  pinned packages, unit tests run during the build), pulled from
  `gitlab-registry.nrp-nautilus.io/raefwilliams15/tornadorecovery:latest`. Build time ~9 min.
- **Storage:** one 120 Gi CephFS volume (`rook-cephfs-central`, ReadWriteMany) shared by all
  pods; deleted after the results were committed.
- **Jobs per event:** `prep` (1 pod) -> `extract` (Indexed Job, 8 pods, pod K takes scenes
  K, K+8, ...) -> `analyze` (1 pod); then one `compare` Job. Requests = limits: 2 CPU / 6 Gi
  (prep, extract), 4 CPU / 16 Gi (analyze). No GPU.
- **Data:** every pod read public data directly: Sentinel-2 COGs from AWS S3 (us-west-2) via
  Earth Search STAC, NOAA SPC and DAT, ESA WorldCover, Overture Maps.

## Measured times

| Stage | Event | Node | Time |
|---|---|---|---|
| prep | Rolling Fork | pas.hous.net.internet2.edu | 3.0 min |
| extract, first attempt | Rolling Fork | 6 US nodes + yge-nrp-01.kreonet.net (KR) | see below |
| extract, rerun (pods 2, 4) | Rolling Fork | rci-nautilus01.msu.montana.edu / exp-19-12.sdsc.optiputer.net | 3.2 / 3.5 min |
| extract, rerun (other 6 pods) | Rolling Fork | Calit2, UIC, Internet2, SDSC, slateci.io | 0.1-0.2 min (scenes already done) |
| analyze | Rolling Fork | hcc-nrp-shor-c5809.unl.edu | 17.8 min |
| prep, extract | Greenfield | not recorded (Job logs deleted before saving) | - |
| analyze | Greenfield | hcc-nrp-shor-c6029.unl.edu | 59.8 min |

Rolling Fork extraction, first attempt (from `kubectl get pods`, not from logs): the 8 pods
landed on 6 machines. The six pods on US nodes had finished all 32 of their scenes by the
10-minute check. The two pods on `yge-nrp-01.kreonet.net` (South Korea) had finished only 2
and 3 scenes after about 12 minutes. The job was deleted and re-applied with that node
excluded (node affinity); scenes already on the volume are skipped, so the rerun only
repeated the ~29 remaining scenes of each of those two pods, which took 3.2 and 3.5 min on
US nodes (about 7 s per scene).

For reference, in the 4-core development container the same Rolling Fork extraction took
14.7 min with 4 processes and the analysis 9.7 min.

## What we learned
1. **Data location matters more than pod count.** Pods were scheduled across the US and
   Korea. Every scene is read from AWS us-west-2, and the Korean node took minutes per scene
   versus seconds for US nodes. With a static split of scenes (each pod a fixed share), the
   Job is only as fast as its slowest pod. Fixes: exclude distant nodes, or hand out scenes
   dynamically (a work queue) so fast pods take over a slow pod's share.
2. **Restartable stages pay off.** Because each step skips outputs that already exist, the
   straggler fix cost 3.5 minutes instead of a full rerun, and an analyze Job started too
   early could be deleted and rerun without cleaning up.
3. **Shared storage is slower than local disk.** The analysis reads and writes multi-GB
   arrays; on CephFS it ran ~1.8x longer than in the development container (Rolling Fork
   17.8 vs 9.7 min).
4. **Pull images from the project registry.** A pod using `python:3.13-slim` from Docker
   Hub hung in "Pulling image" for over 6 minutes; the same pod using the project's GitLab
   image started normally.
5. **Reproducible.** The Nautilus results match the development runs exactly (same scenes,
   same per-pixel and building counts), so the pipeline gives the same answer wherever it runs.
