# Greenfield vs Rolling Fork

Made by `python -m tornadotrace.summary compare --events greenfield rolling_fork` from the
per-event result folders. Development runs (container); the Nautilus run replaces them.

| | Greenfield, IA | Rolling Fork, MS |
|---|---|---|
| Date / season | 2024-05-21, full leaf | 2023-03-24, before green-up |
| Months observed after | ~30 | ~44 |
| Scenes (pre / post) | 438 (234 / 204) | 256 (104 / 152) |
| Pre-event noise (NDMI SD, tree / built) | 0.009 / 0.010 | 0.023 / 0.020 |
| Built-up: first-month NDMI anomaly | -0.063 | -0.051 |
| Built-up: later | plateau -0.02 to -0.03 through 30 mo | inside normal band from ~6 mo |
| Trees: leaf-on anomaly at ~1 / ~6 / ~18 / ~30 mo | -0.082 / +0.007 (Nov) / -0.053 at 24 mo | -0.188 / -0.117 / -0.093 / -0.074; -0.012 at 42 mo |
| Core non-crop pixels damaged | 26.5% | 49.9% |
| ... of those not recovered | 33% | 59% |
| 250-500 m damaged | 1.9% | 7.9% |
| Far-from-track false alarms | 2.6% | 2.0% |
| Building lots flagged, EF1 -> EF4 | 58% -> 100% | 51% -> 42% (no gradient) |
| Reference lots flagged | 0 / 327 | 1 / 78 |

**Reading it:**
- **Trees** are the slowest part of the recovery in both places. Rolling Fork, with the longest
  record, shows the tree signal shrinking steadily and nearing normal only after ~3.5 years.
- **Built-up surfaces** lose most of their anomaly within 3-6 months in both towns (debris
  cleared); Greenfield, with lower noise, shows a small lasting offset that Rolling Fork's
  noisier record could not resolve.
- **Season matters:** the spring tornado (Rolling Fork) gave a weaker building-level signal and
  no EF gradient, while the leaf-on tornado (Greenfield) did. Two events cannot separate season
  from other differences (town layout, footprint source, scene count).

Files: `comparison_ndmi.png` (filled markers = leaf-on milestone, hollow = leaf-off),
`comparison_milestones.csv`, `comparison_town_recovery.csv`, `comparison_buildings.csv`.
