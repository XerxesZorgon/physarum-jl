# ADR-003: Parameter Tuning Strategy — BlackBoxOptim.jl, Two-Phase
**Date:** 2026-05-06
**Status:** Accepted

## Context
The Jones (2010) model has at least five free parameters whose values
affect whether the model produces clean path pruning: decay rate,
deposit amount, food chemo level, number of agents, and diffusion
(fixed by ADR-002, but food chemo and v₂ remain free). The NetLogo
prototype demonstrated that wrong parameter values produce qualitatively
broken behaviour (ring attractor, no pruning). A systematic search is
needed before any hypothesis test is meaningful.

## Decision
Use BlackBoxOptim.jl with a two-phase objective: Phase 1 maximises
pruning quality; Phase 2 (once Phase 1 passes) minimises the Snell's
Law residual. Each evaluation runs N_eval = 10 replicates and averages
the objective.

## Rationale
- BlackBoxOptim.jl is derivative-free and handles stochastic objectives
  natively — each model run is stochastic (different random seed), so
  gradient-based methods are inappropriate without smoothing.
- The two-phase structure enforces the SC-1 gate from the SDD: the
  Snell's Law residual is only meaningful if pruning is working. Running
  Phase 2 on a model that still produces ring attractors would find
  parameters that minimise the residual for the wrong reasons.
- 10 replicates per evaluation is a practical compromise: enough to
  reduce stochastic variance in the objective, not so many that each
  evaluation is slow.
- BlackBoxOptim's `bboptimize` with `:adaptive_de_rand_1_bin_radiuslimited`
  is robust for 4–6 dimensional continuous search spaces.

## Phase 1 Objective — Pruning Quality
```
Q_prune = 1 - (patches with chemo > τ at termination) /
                (patches visited during run)
```
Maximise Q_prune. Target: mean Q_prune > 0.85 across 10 replicates.
A parameter set that produces first_contact_tick = max_ticks (never
found food) is penalised with Q_prune = 0.

## Phase 2 Objective — Snell's Law Residual
```
Q_snell = |mean(x_cross) - x_predicted| + 2 * std(x_cross)
```
Minimise Q_snell. Only run after a Phase 1 solution passes SC-1.
x_predicted is the geometric Snell's Law prediction for the current
v₁/v₂ ratio (computed analytically before the run).

## Search Space
| Parameter | Min | Max | Phase |
|---|---|---|---|
| `decay_rate` | 0.05 | 0.50 | 1 |
| `deposit_amount` | 2.0 | 15.0 | 1 |
| `food_chemo` | 100.0 | 2000.0 | 1 |
| `n_agents` | 200 | 800 | 1 |
| `v2` | 0.25 | 0.70 | 2 |
| `max_ticks`  | 5000 |      |

`v1` is fixed at 1.0. `sensor_distance` and `sensor_angle` are fixed
at Jones (2010) values (9 and 45°) and are not tuned.

## Guard Constraints
Any evaluation where any of the following hold is assigned worst-case
objective (Q_prune = 0 or Q_snell = 999):
- `first_contact_tick == max_ticks` in > 5 of 10 replicates (never found food)
- Fewer than 50 agents still active at termination
- `x_cross == -9999` (no valid boundary crossing measured) in > 5 of 10 replicates

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Optim.jl (gradient-based) | Stochastic objective; gradients not available |
| Manual grid search | 5 parameters × 5 values each = 3125 combinations; impractical |
| SALib Sobol analysis only | Sensitivity analysis, not optimisation; use after Phase 1 to understand parameter importance |
| Single-phase objective combining pruning + Snell's Law | Risks finding parameters that pass the Snell's Law test without valid pruning |

## Consequences
- BlackBoxOptim.jl must be added to Project.toml.
- The objective function must be thread-safe (replicates run in parallel).
- Phase 1 result is saved to `results/tuned_params.json` before Phase 2 begins.
- SALib (via PythonCall.jl or a Julia port) is deferred to post-Phase-2
  sensitivity analysis — not part of the initial build.
