---
name: group-sequential-design
description: Plan survival trials (OS/PFS/DFS), fixed or group sequential sizing, multiplicity, alpha spending, event timing, delayed effects and boundary recalculation at actual database locks.
license: MIT
compatibility: R >= 4.1 with gsDesign >= 4.0, gsDesign2 >= 1.2, jsonlite; lrstat for simulation, Python with python-docx for Word.
---

Fixed hypotheses and preplanned looks only. Stop for outcome-driven changes to arms, populations, N or allocation. Ask one missing input at a time; confirm assumptions unless automated. Separate one- from two-sided alpha, local from family error, and targeted from achieved power. Check overlap, gates and recycling; never recycle to gate prerequisites.

Find the nearest example, copy it to the workspace and edit its `EDIT HERE` parameters; do not write new R from scratch.
Run `Rscript --vanilla copy.R "<directory containing SKILL.md>"` and read the final JSON line. Combine examples as needed. Use monthly units and cumulative events.

- `examples/fixed.R` — single-look PH events, enrollment and duration.
- `examples/sequential.R` — PH sizing or fixed-event power, spending and Z boundaries.
- `examples/multiplicity.R` — correlated comparisons (including shared controls), joint power and family error at candidate local levels; check simulation precision.
- `examples/timeline.R` — predict enrollment and event times via `scripts/gsd_ahr.R`.
- `examples/delayed.R` — evaluate delayed effects at fixed PH boundaries via `scripts/gsd_ahr.R`.
- `examples/lock.R` — non-informative locks with independent increments and event-proportional information via `scripts/gsd_recalc.R`; distinguish projections from locks.
- `examples/report.R` — boundary table, nominal p, cumulative spend and power.

At shared looks derive non-triggering events at the common time. Respect prevalence, N limits, minimum follow-up and gaps; flag interims during enrollment and recompute events when constraints bind. For complete designs independently simulate H0 error, H1 power, events and timing with lrstat; resolve discrepancies before release. Keep scripts and results together. For Word map computed JSON to `scripts/gsd_report_template.py`.
