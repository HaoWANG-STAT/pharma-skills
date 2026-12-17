---
name: group-sequential-design
description: Plan survival group sequential trials (OS/PFS/DFS), alpha spending and interim boundaries; recalculate at database lock, predict event times and evaluate delayed effects or other non-proportional hazards (NPH).
license: MIT
compatibility: R >= 4.1 with gsDesign >= 4.0, gsDesign2 >= 1.2, jsonlite; lrstat for simulation, Python with python-docx for reports.
---

Fixed hypotheses and preplanned looks only. Stop for adaptive changes to arms, populations, sample size or randomization. For new designs ask one missing input at a time: setting, populations and prevalence, endpoints, allocation, survival and HR, alpha, gates and recycling, triggers, spending, power, futility, accrual, N limits, dropout, follow-up and gaps. Confirm unless automated or already confirmed. Never recycle to a gate prerequisite.

For standalone calculations skip intake. Run the matching command from this skill directory with the user's values. R CLIs return JSON for one-sided 1:1 efficacy-only designs; use cumulative event counts and monthly units.

**Event timing or fixed PH design under NPH** (gsDesign2 expected_time and gs_power_ahr):
`Rscript scripts/gsd_ahr.R events=120,240 rates=5,20 months=3,18 median=12 hr=1,.7 cuts=3 dropout=.001 alpha=.025 spend=LDOF`

Use true HRs separated by cut times since randomization; omit cuts for constant HR. Dropout is a hazard. For timing alone omit alpha and spend; read `looks[].time` from enrollment start. For fixed Zs replace spend with `upper=2.96,1.97`. Top-level ahr and power are final AHR and trial rejection probability without futility.

**Database lock**: require unchanged spending, non-informative timing and independent increments with information proportional to events. Run per hypothesis, using observed locks to date:
`Rscript scripts/gsd_recalc.R plan=200,400 observed=215,390 alpha=.025 spend=LDOF`

Compare planned and updated Zs. `p` is H0 first crossing, `corr_den` refers to interim vs final. Projected looks are not locks. Both commands also accept `spend=LDPocock` or `spend=HSD gamma=-4`.

**Subgroup event probability** at a given month (R helper):
`Rscript -e 'source("scripts/compute_event_prob.R"); print(compute_event_prob(35,log(2)/8,.69,.001,c(5,20),c(3,18)))'`

**Complete designs**: verify power, alpha, events and timing independently with lrstat before delivery. Investigate discrepancies. Keep scripts and verification with results. For Word, map computed results to the template's gsd_results.json in the output directory:
`python scripts/gsd_report_template.py output`

## Shared analyses

Ask for information fractions only for multi-look triggers. Derive other endpoints' information at the shared calendar time and distinguish their attainable power from a sizing target. If an interim precedes enrollment completion, flag the operational risk and confirm before proceeding.

## Feasibility

Vary the last accrual period within the feasible N range. Treat minimum follow-up and analysis gaps as lower bounds. When a constraint delays a look, recompute events and show which constraint binds.

## Sensitivity

If delayed effects erode power, compare later looks at fixed event targets by varying accrual. Show study duration and AHR together; a larger sample can bring analyses forward before benefit matures.

## Revisions

For design changes compare timing, power, boundaries and N side by side. Confirm any newly free assumptions before re-optimizing.
