# ADR-005: Parallelism Strategy — Threads.@threads for Replicates
**Date:** 2026-05-06
**Status:** Accepted

## Context
The Monte Carlo runner executes ≥ 50 replicates per condition, each
running up to 5000 ticks on a 201×201 field. The SDD specifies a
performance target of 50 replicates in < 30 minutes on a modern laptop.
A parallelism strategy is needed to meet this target without introducing
complexity that complicates debugging.

## Decision
Parallelise across replicates using `Threads.@threads`. Each replicate
runs a fully independent model instance. No intra-replicate parallelism.

## Rationale
- Replicates are embarrassingly parallel: each has its own RNG state,
  its own chemo matrix, and its own agent population. No shared mutable
  state between replicates (beyond appending to a pre-allocated results
  array, which is safe with per-index writes).
- `Threads.@threads` requires no spawn overhead, no serialization, and
  no inter-process communication — the simplest correct approach.
- On a 4-core laptop (8 threads), 50 replicates should finish in
  approximately 1/8 of the single-threaded time. If a single replicate
  runs in ~3 minutes, 50 replicates complete in ~19 minutes with 8 threads,
  within the 30-minute target.
- If the target is not met on local hardware, the switch to Colab
  (multi-core CPU instance) requires only changing `julia -t 8` to
  `julia -t auto` — no code changes.
- GPU parallelism (CUDA.jl / KernelAbstractions.jl) is explicitly
  deferred: the mean-filter loop and agent sensor logic are not
  straightforwardly vectorisable across agents, and the added complexity
  is not justified at this scale.

## Thread Safety Requirements
- Each replicate allocates its own `chemo`, `buf`, `visited` matrices
  and its own `Agents.StandardABM` instance. No sharing.
- Results are written to `results_array[i]` where `i` is the replicate
  index — no lock needed (one writer per index).
- The BlackBoxOptim objective function (ADR-003) also parallelises its
  N_eval = 10 replicates with `Threads.@threads` in the same pattern.
- `Random.seed!(seed)` is called per-replicate on a task-local RNG
  (`Random.TaskLocalRNG()`), not on the global RNG, to avoid race
  conditions.

## Starting Julia with Threads
```bash
julia --project=. -t auto src/run_experiment.jl
```
`-t auto` uses all available hardware threads. Document in README.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| `Distributed.jl` (multi-process) | Higher overhead; serialization of model state across processes; more complex debugging |
| Single-threaded (sequential) | Likely fails 30-minute target on a 4-core laptop |
| GPU via CUDA.jl | Unjustified complexity at 50-replicate scale; deferred |
| `@spawn` task model | Equivalent to `@threads` for this use case; no benefit over simpler `@threads` |

## Consequences
- All model types (`PhysarumParams`, `RunResult`) must be immutable or
  constructed fresh per replicate — no shared mutable globals.
- The performance target should be verified on the developer's hardware
  during Phase 1 milestone testing. If a single replicate exceeds
  4 minutes, profiling is required before the Monte Carlo runner is run.
- Colab fallback (if local is too slow) requires no code changes beyond
  the Julia launch command.
