# ADR-004: Output and Analysis Design — CSV + HypothesisTests.jl + CairoMakie
**Date:** 2026-05-06
**Status:** Accepted

## Context
The simulation produces two kinds of output: raw data from Monte Carlo
runs (per-run summaries and per-tick time-courses) and derived results
(statistical tests, figures). These need to be stored in a reproducible,
inspectable format that supports the Wild Peaches publication workflow.

## Decision
Store raw data as CSV files. Run statistical analysis in Julia using
HypothesisTests.jl. Save all figures as PNG using CairoMakie.

## Rationale
- CSV is human-readable, version-control friendly, and importable in
  Julia, Python, or R without conversion. For a dataset of 50 replicates
  × 5000 ticks, the time-course CSV is at most ~25 MB — not large enough
  to require a binary format.
- HypothesisTests.jl provides `OneSampleTTest` and `EqualVarianceTTest`
  directly; no Python interop needed for the primary analysis.
- CairoMakie renders to PNG without a display server (headless compatible),
  which satisfies the no-interactive-dashboard constraint and allows
  future Colab use without changes.
- Separating raw data (CSV) from derived results (figures, test output)
  means the statistical analysis can be re-run on existing data without
  re-running the simulation.

## Output File Structure
```
results/
  tuned_params.json          — Phase 1 tuning result (parameter set + Q_prune)
  runs_A.csv                 — per-run summary, Condition A
  runs_B.csv                 — per-run summary, Condition B
  runs_C.csv                 — per-run summary, Condition C (null model)
  timecourse_A.csv           — per-tick x_cross, Condition A
  timecourse_B.csv           — per-tick x_cross, Condition B
figures/
  chemo_snapshot_A.png       — chemo field at termination, one replicate
  chemo_snapshot_C.png       — chemo field at termination, null model
  xcross_distribution.png    — histogram of x_cross, all three conditions
  xcross_timecourse.png      — x_cross vs tick, 10 sample replicates
  snells_law_comparison.png  — observed mean x_cross vs predicted, with CI
```

## Per-Run CSV Schema (runs_*.csv)
```
run_id, condition, seed, v1, v2, decay_rate, deposit_amount,
food_chemo, n_agents, first_contact_tick, x_cross_final,
x_cross_at_first_contact, q_prune, total_ticks
```

## Per-Tick CSV Schema (timecourse_*.csv)
```
run_id, condition, tick, x_cross
```
Written only for ticks after `first_contact_tick`. Sentinel value -9999
written when no valid crossing is measurable.

## Statistical Outputs (printed to stdout + saved as stats_report.txt)
```
Condition C null model:
  mean x_cross = X.X ± CI  (expected: 0)
  SC-1 pass: yes/no

Condition A (fast-to-slow):
  mean x_cross = X.X, predicted = X.X
  one-sample t-test: t(49) = X.X, p = X.XXX, 95% CI [X.X, X.X]
  Cohen's d = X.XX
  Hypothesis: confirmed / rejected / inconclusive

Symmetry test (A + B ≈ 0):
  mean(x_cross_A + x_cross_B) = X.X
  one-sample t-test vs 0: t(49) = X.X, p = X.XXX
```

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| HDF5 / JLD2 for raw data | Overkill for this data volume; harder to inspect manually |
| Jupyter notebook for analysis | Analysis logic should be version-controlled as `.jl` scripts, not mixed into a notebook cell |
| GLMakie for figures | Requires a display server; incompatible with headless future Colab use |
| R for statistics | Adds a second language dependency; HypothesisTests.jl covers all required tests |

## Consequences
- CairoMakie and HypothesisTests.jl must be added to Project.toml.
- The `results/` and `figures/` directories are created by the runner
  script if they do not exist; they are excluded from version control
  via `.gitignore`.
- `tuned_params.json` is committed to the repository so experiments are
  reproducible without re-running the tuning phase.
