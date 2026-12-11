# ADR-001: ABM Framework — Agents.jl
**Date:** 2026-05-06
**Status:** Accepted

## Context
The simulation requires a 2D continuous-space environment in which hundreds
of particle agents move, sense a scalar field, and deposit to that field
each tick. A framework is needed to manage agent lifecycle, spatial queries
(sensor sampling at distance), and the tick loop, without reimplementing
these primitives from scratch.

## Decision
Use Agents.jl with `ContinuousSpace` as the ABM framework.

## Rationale
- Agents.jl benchmarks faster than NetLogo, Mesa, Repast, and MASON for
  equivalent models while requiring the least code.
- `ContinuousSpace` supports real-valued agent positions and headings
  directly, matching the Jones (2010) model where agents move fractional
  patch distances per tick.
- The chemo field is stored as a model-level `Matrix{Float64}`, not as
  per-agent or per-cell agent properties — Agents.jl does not constrain
  this; the matrix lives in `model.properties` and is updated in
  `model_step!`.
- Native integration with BlackBoxOptim.jl (ADR-003) and CairoMakie
  (ADR-004) via standard Julia ecosystem.
- Active maintenance; compatible with Julia 1.11.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Pure Julia (no framework) | Agent lifecycle, spatial indexing, and tick orchestration would need reimplementing; significant boilerplate with no scientific value |
| NetLogo via PyNetLogo | Python overhead; NetLogo's diffuse primitive is wrong for this model (ADR-002); debugging across two runtimes is high friction |
| Mesa (Python) | Python performance ceiling; no Julia interop for BlackBoxOptim |

## Consequences
- Agent positions are `SVector{2, Float64}` in `[0, 201) × [0, 201)`;
  patch indices are derived by `floor(Int, pos) + 1`.
- Sensor sampling uses direct matrix indexing with clamped coordinates,
  not a spatial query — Agents.jl's `nearby_agents` is not used.
- All chemo field operations (diffusion, decay, replenishment) run in
  `model_step!` as plain Julia array operations, fully independent of
  the Agents.jl agent loop.
