"""Run the whole recovery pipeline for one event from a config file (configs/<event>.json).

Stages (the same commands run locally and in the Kubernetes Jobs, see k8s/render.py):
  prep     SPC download, DAT tracks, buffer, strata, scene search, DAT points, footprints
  extract  per-scene extraction.  --index K --count N takes scenes K, K+N, ... (Indexed Job);
           defaults come from JOB_COMPLETION_INDEX / TT_COUNT, else all scenes in one process
  analyze  recovery curves, harmonic cube/fit/maps, town maps, building table, summary
           tables; copies figures/tables into results/<event>/
  all      prep, extract (local process pool, --workers), analyze

Every stage reads and writes under the current directory: data/ (inputs) and outputs/<event>/.
Steps whose output already exists are skipped unless --force, so a stage can be re-run after
a failure.

Config keys: event, spc_om, dat_bbox, dat_objectid, tile, town_lonlat, start, end (null =
today), season [doy0, doy1], background_date, not_rec_label.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import zipfile
from datetime import date
from pathlib import Path

import requests

SPC_URL = "https://www.spc.noaa.gov/gis/svrgis/zipped/1950-2025-torn-aspath.zip"
SPC_DIR = Path("data/spc_raw")
SPC_SHP = SPC_DIR / "1950-2025-torn-aspath" / "1950-2025-torn-aspath.shp"
STAC_URL = "https://earth-search.aws.element84.com/v1"


def log(msg):
    print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {msg}", flush=True)


def call(module: str, argv: list[str]):
    """Run `python -m tornadotrace.<module> argv` in-process; raise on failure."""
    import importlib
    log(f"tornadotrace.{module} {' '.join(argv)}")
    t0 = time.time()
    rc = importlib.import_module(f"tornadotrace.{module}").main(argv)
    if rc not in (None, 0):
        raise SystemExit(f"tornadotrace.{module} failed with {rc}")
    log(f"  done in {time.time() - t0:.0f} s")


def spc_download():
    if SPC_SHP.exists():
        return
    SPC_DIR.mkdir(parents=True, exist_ok=True)
    z = SPC_DIR / Path(SPC_URL).name
    log(f"downloading {SPC_URL}")
    with requests.get(SPC_URL, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(z, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    with zipfile.ZipFile(z) as zf:
        zf.extractall(SPC_DIR)
    if not SPC_SHP.exists():  # some releases unzip without the sub-folder
        found = list(SPC_DIR.rglob("*.shp"))
        raise SystemExit(f"SPC shapefile not where expected; found {found}")


def ref_href(tile: str) -> str:
    """Red-band asset of any C1 scene on the tile: defines the 10 m analysis grid."""
    from pystac_client import Client
    it = next(Client.open(STAC_URL).search(
        collections=["sentinel-2-c1-l2a"], query={"grid:code": {"eq": f"MGRS-{tile}"}},
        max_items=1).items())
    return it.assets["red"].href


def prep(c: dict, force: bool):
    e, ev = c["event"], Path("outputs") / c["event"]
    dat = f"data/dat_raw/{e}.geojson"
    spc_download()
    if force or not Path(dat).exists():
        bbox = ",".join(map(str, c["dat_bbox"]))
        call("events", ["dat-fetch", "--event", e, f"--bbox={bbox}", "--days", "1", "--dat-file", dat])
    if force or not (ev / "event.json").exists():
        call("events", ["buffer", "--spc", str(SPC_SHP), "--event", e, "--om", c["spc_om"],
                        "--source", "dat", "--dat-file", dat, "--dat-objectid", str(c["dat_objectid"])])
    if force or not (ev / "strata" / "grid.json").exists():
        lon, lat = c["town_lonlat"]
        call("strata", ["--event", e, "--dat-file", dat, "--ref-href", ref_href(c["tile"]),
                        "--town-lon", str(lon), "--town-lat", str(lat)])
    if force or not (ev / "ts" / "scenes.csv").exists():
        end = c.get("end") or date.today().isoformat()
        call("timeseries", ["search", "--event", e, "--start", c["start"], "--end", end,
                            "--tile", c["tile"], "--threads", str(c.get("threads", 16))])
    pts = f"data/dat_raw/{e}_points.geojson"
    if force or not Path(pts).exists():
        call("fetch", ["dat-points", "--event", e, "--dest", pts])
    fp = f"data/overture/{e}_buildings.geojson"
    if force or not Path(fp).exists():
        call("fetch", ["overture", "--event", e, "--dest", fp])


def extract(c: dict, index: int | None, count: int | None, workers: int | None):
    e = c["event"]
    if workers:
        call("timeseries", ["run", "--event", e, "--workers", str(workers)])
        return
    index = int(os.environ.get("JOB_COMPLETION_INDEX", 0)) if index is None else index
    count = int(os.environ.get("TT_COUNT", 1)) if count is None else count
    call("timeseries", ["extract", "--event", e, "--index", str(index), "--count", str(count)])


def analyze(c: dict):
    e = c["event"]
    season = [str(x) for x in c["season"]]
    call("recovery", ["stats", "--event", e])
    call("recovery", ["curves", "--event", e])
    call("harmonic", ["cube", "--event", e])
    call("harmonic", ["fit", "--event", e])
    call("harmonic", ["maps", "--event", e, "--season", *season])
    call("mapviz", ["--event", e, "--indices", "ndmi", "ndvi",
                    "--background-date", c["background_date"],
                    "--dat-points", f"data/dat_raw/{e}_points.geojson",
                    "--not-rec-label", c["not_rec_label"]])
    call("buildings", ["--event", e, "--footprints", f"data/overture/{e}_buildings.geojson",
                       "--dat-points", f"data/dat_raw/{e}_points.geojson", "--season", *season])
    call("summary", ["event", "--event", e])


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tornadotrace.pipeline", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["prep", "extract", "analyze", "all"])
    p.add_argument("--config", required=True, help="configs/<event>.json")
    p.add_argument("--index", type=int, help="extract: this worker's index K")
    p.add_argument("--count", type=int, help="extract: number of workers N")
    p.add_argument("--workers", type=int, help="extract/all: local process pool size")
    p.add_argument("--force", action="store_true", help="prep: redo steps whose outputs exist")
    a = p.parse_args(argv)
    c = json.loads(Path(a.config).read_text())
    t0 = time.time()
    log(f"stage {a.stage} for {c['event']} (cwd {Path.cwd()}, node {os.environ.get('NODE_NAME', '-')}, "
        f"pod index {os.environ.get('JOB_COMPLETION_INDEX', '-')}, cpus {os.cpu_count()})")
    if a.stage in ("prep", "all"):
        prep(c, a.force)
    if a.stage == "extract":
        extract(c, a.index, a.count, a.workers)
    if a.stage == "all":
        extract(c, None, None, a.workers or os.cpu_count())
    if a.stage in ("analyze", "all"):
        analyze(c)
    log(f"stage {a.stage} finished in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    sys.exit(main())
