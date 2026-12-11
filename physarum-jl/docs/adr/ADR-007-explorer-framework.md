# ADR-007: Jones Explorer — framework and scheduler
**Date:** 2026-11-28
**Status:** Accepted (John, 2026-11-28)
**Feature:** FEATURE-jones-explorer.md
**Numbering note:** project-root ADRs run 001–005; `Code/physarum-jl/docs/adr/` has its own series including ADR-006. New ADRs start at 007 to avoid a collision.

## Context
Jones (2010, §2 and Fig. 3) runs each scheduler step in two separate passes over the whole population, each in a fresh random order: a motor pass (attempt a move, deposit on success) and then a sensory pass (sense and rotate). Occupancy is one agent per grid cell. Population size changes during a run (shrinkage removal; Jones 2011 growth and shrinkage every 3 steps). ADR-001 chose Agents.jl `ContinuousSpace` for the old model, which has a single `agent_step!` per agent and no occupancy rule.

## Decision
Implement the Explorer in plain Julia: a `Vector{ExplorerAgent}` (mutable structs or a struct-of-arrays), an `owner::Matrix{Int32}` occupancy grid (0 = empty, else agent id), and an explicit `step!(model)` that runs: motor pass (shuffled) → sensory pass (shuffled) → field update (diffuse, decay, food projection) → population update (every `pop_every` steps) → observation.

## Rationale
- The two-pass, two-shuffle scheduler is the published algorithm; Agents.jl's default scheduler runs one combined step per agent, so it would need to be bypassed anyway.
- Single occupancy with real-valued positions (ADR-008) needs a custom occupancy grid; Agents.jl `GridSpaceSingle` stores integer positions only.
- Births and removals every few steps are simple vector operations with an id → index map.
- No new dependency; the model is small (≤ 45,000 agents on 300 × 300).

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Agents.jl `ContinuousSpace` (ADR-001) | No occupancy; one-pass scheduler; old model's design |
| Agents.jl `GridSpaceSingle` | Integer positions only; conflicts with ADR-008 |
| Reuse `src/Step.jl` | Overlap allowed, deposit every tick, no tie rule — the defects this feature replaces |

## Consequences
- The Explorer does not use Agents.jl. ADR-001 still governs the old model.
- Reproducibility depends on one `Xoshiro(seed)` RNG threaded through all shuffles and random choices, always consumed in the same order.
