#!/usr/bin/env python3
"""Write the Kubernetes manifests for TornadoTrace (standard library only, runs anywhere).

  python k8s/render.py pvc                       > k8s/generated/pvc.yaml
  python k8s/render.py prep    --event rolling_fork
  python k8s/render.py extract --event rolling_fork --pods 8
  python k8s/render.py analyze --event rolling_fork
  python k8s/render.py compare                   (Greenfield vs Rolling Fork, after both analyze)
  python k8s/render.py results                   (short-lived pod for kubectl cp)
  python k8s/render.py all                       (writes every manifest into k8s/generated/)

Pipe into kubectl:  python k8s/render.py prep --event rolling_fork | kubectl apply -f -

Every object is named tornado-<user>-... and labelled app=tornadotrace, because the class
namespace is shared: select your own objects with  -l app=tornadotrace.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

DEFAULTS = dict(
    user="rpwzkd",
    image="gitlab-registry.nrp-nautilus.io/raefwilliams15/tornadorecovery:latest",
    storage_class="rook-cephfs-central",
    storage="120Gi",
    pull_secret="",
    # Nodes to keep pods off. yge-nrp-01.kreonet.net (South Korea) read Sentinel-2 from AWS
    # us-west-2 in minutes per scene vs ~7 s on US nodes in the first Nautilus run (2026-12-13).
    avoid_nodes="yge-nrp-01.kreonet.net",
)
# requests == limits (NRP policy).  Sized from the runs in the 4-core / 15 GB dev container.
RES = {
    "prep": ("2", "6Gi"),
    "extract": ("2", "6Gi"),
    "analyze": ("4", "16Gi"),
    "results": ("500m", "1Gi"),
    "compare": ("1", "2Gi"),
}
EVENTS = ["greenfield", "rolling_fork"]


def k8s_name(*parts: str) -> str:
    return "-".join(p.replace("_", "-") for p in parts).lower()


def pvc_name(o) -> str:
    return k8s_name("tornado", o.user, "data")


def pvc(o) -> str:
    return f"""apiVersion: v1
kind: PersistentVolumeClaim
metadata:
  name: {pvc_name(o)}
  labels:
    app: tornadotrace
    owner: {o.user}
spec:
  storageClassName: {o.storage_class}
  accessModes: ["ReadWriteMany"]
  resources:
    requests:
      storage: {o.storage}
"""


def _affinity(o) -> str:
    nodes = [n for n in o.avoid_nodes.split(",") if n]
    if not nodes:
        return ""
    vals = "".join(f"\n                - {n}" for n in nodes)
    return f"""      affinity:
        nodeAffinity:
          requiredDuringSchedulingIgnoredDuringExecution:
            nodeSelectorTerms:
            - matchExpressions:
              - key: kubernetes.io/hostname
                operator: NotIn
                values:{vals}
"""


def _container(o, stage: str, args: list[str], extra_env: str = "",
               command: str = '["python", "-m", "tornadotrace.pipeline"]') -> str:
    cpu, mem = RES[stage]
    threads = cpu if cpu.isdigit() else "1"
    pull = (f"      imagePullSecrets:\n      - name: {o.pull_secret}\n" if o.pull_secret else "")
    arglist = ", ".join(f'"{a}"' for a in args)
    return f"""    spec:
      restartPolicy: Never
{pull}{_affinity(o)}      containers:
      - name: {stage}
        image: {o.image}
        imagePullPolicy: Always
        workingDir: /work
        command: {command}
        args: [{arglist}]
        env:
        - name: NODE_NAME
          valueFrom:
            fieldRef:
              fieldPath: spec.nodeName
        - name: OMP_NUM_THREADS
          value: "{threads}"
        - name: OPENBLAS_NUM_THREADS
          value: "{threads}"
{extra_env}        resources:
          requests: {{cpu: "{cpu}", memory: {mem}}}
          limits: {{cpu: "{cpu}", memory: {mem}}}
        volumeMounts:
        - name: data
          mountPath: /work
      volumes:
      - name: data
        persistentVolumeClaim:
          claimName: {pvc_name(o)}
"""


def job(o, stage: str, event: str, pods: int = 1) -> str:
    name = k8s_name("tornado", o.user, event, stage)
    cfg = f"/opt/tornadotrace/configs/{event}.json"
    args = [stage, "--config", cfg]
    indexed = ""
    extra_env = ""
    if stage == "extract":
        indexed = (f"  completionMode: Indexed\n  completions: {pods}\n  parallelism: {pods}\n"
                   f"  backoffLimitPerIndex: 3\n  maxFailedIndexes: {pods}\n")
        extra_env = f"""        - name: TT_COUNT
          value: "{pods}"
"""
    backoff = "" if stage == "extract" else "  backoffLimit: 2\n"
    return f"""apiVersion: batch/v1
kind: Job
metadata:
  name: {name}
  labels:
    app: tornadotrace
    owner: {o.user}
    event: {k8s_name(event)}
    stage: {stage}
spec:
{indexed}{backoff}  ttlSecondsAfterFinished: 86400
  template:
    metadata:
      labels:
        app: tornadotrace
        owner: {o.user}
        event: {k8s_name(event)}
        stage: {stage}
{_container(o, stage, args, extra_env)}"""


def compare(o) -> str:
    """Cross-event comparison: reads results/<event>/ written by each analyze Job."""
    name = k8s_name("tornado", o.user, "compare")
    args = ["compare", "--events", *EVENTS, "--configs", "/opt/tornadotrace/configs"]
    return f"""apiVersion: batch/v1
kind: Job
metadata:
  name: {name}
  labels:
    app: tornadotrace
    owner: {o.user}
    stage: compare
spec:
  backoffLimit: 1
  ttlSecondsAfterFinished: 86400
  template:
    metadata:
      labels:
        app: tornadotrace
        owner: {o.user}
        stage: compare
{_container(o, "compare", args, command='["python", "-m", "tornadotrace.summary"]')}"""


def results(o) -> str:
    """A Job (not a bare pod) that just waits, so you can `kubectl cp` results off the volume.
    activeDeadlineSeconds stops it after 2 h even if you forget to delete it.  Uses the project
    image: python:3.13-slim from Docker Hub hung in "Pulling image" on 2026-12-14."""
    name = k8s_name("tornado", o.user, "results")
    cpu, mem = RES["results"]
    return f"""apiVersion: batch/v1
kind: Job
metadata:
  name: {name}
  labels:
    app: tornadotrace
    owner: {o.user}
    stage: results
spec:
  backoffLimit: 0
  activeDeadlineSeconds: 7200
  ttlSecondsAfterFinished: 600
  template:
    metadata:
      labels:
        app: tornadotrace
        owner: {o.user}
        stage: results
    spec:
      restartPolicy: Never
      containers:
      - name: results
        image: {o.image}
        command: ["sleep", "7000"]
        workingDir: /work
        resources:
          requests: {{cpu: "{cpu}", memory: {mem}}}
          limits: {{cpu: "{cpu}", memory: {mem}}}
        volumeMounts:
        - name: data
          mountPath: /work
      volumes:
      - name: data
        persistentVolumeClaim:
          claimName: {pvc_name(o)}
"""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=["pvc", "prep", "extract", "analyze", "compare", "results", "all"])
    p.add_argument("--event", choices=EVENTS)
    p.add_argument("--pods", type=int, default=8, help="extract: parallel pods")
    for k, v in DEFAULTS.items():
        p.add_argument(f"--{k.replace('_', '-')}", default=v)
    o = p.parse_args(argv)
    if o.what == "all":
        out = Path(__file__).parent / "generated"
        out.mkdir(exist_ok=True)
        (out / "pvc.yaml").write_text(pvc(o))
        (out / "results.yaml").write_text(results(o))
        (out / "compare.yaml").write_text(compare(o))
        for ev in EVENTS:
            for st in ("prep", "extract", "analyze"):
                (out / f"{ev}-{st}.yaml").write_text(job(o, st, ev, o.pods))
        print(f"wrote {len(list(out.glob('*.yaml')))} manifests to {out}", file=sys.stderr)
        return
    if o.what in ("prep", "extract", "analyze") and not o.event:
        p.error("--event is required")
    text = {"pvc": lambda: pvc(o), "results": lambda: results(o), "compare": lambda: compare(o)}.get(
        o.what, lambda: job(o, o.what, o.event, o.pods))()
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
