# Architecture Decision Records

ADR-011 to ADR-016 govern the released FrontVein model; the others record earlier models now in archive/.

| Number | Title | Status | Date | Code |
|---|---|---|---|---|
| [ADR-001](ADR-001-abm-framework.md) | ABM Framework — Agents.jl | Accepted | 2026-05-06 | archived: agent model |
| [ADR-002](ADR-002-diffusion-operator.md) | Diffusion Operator — 3×3 Mean Filter | Accepted | 2026-05-06 | archived: agent model |
| [ADR-003](ADR-003-parameter-tuning.md) | Parameter Tuning Strategy — BlackBoxOptim.jl, Two-Phase | Accepted | 2026-05-06 | archived: agent model |
| [ADR-004](ADR-004-output-analysis.md) | Output and Analysis Design — CSV + HypothesisTests.jl + CairoMakie | Accepted | 2026-05-06 | archived: agent model |
| [ADR-005](ADR-005-parallelism.md) | Parallelism Strategy — Threads.@threads for Replicates | Accepted | 2026-05-06 | archived: agent model |
| [ADR-006](ADR-006-three-mode-initialization.md) | Three-mode Initialization Design | Accepted | 2026-05-10 | archived: agent model |
| [ADR-007](ADR-007-explorer-framework.md) | Jones Explorer — framework and scheduler | Accepted (John, 2026-11-28) | 2026-11-28 | archived: Explorer |
| [ADR-008](ADR-008-explorer-positions.md) | Jones Explorer — real-valued positions, occupancy on the rounded cell | Accepted (John, 2026-11-28) | 2026-11-28 | archived: Explorer |
| [ADR-009](ADR-009-explorer-speed.md) | Jones Explorer — how a region changes agent speed | Accepted (John, 2026-11-28) | 2026-11-28 | archived: Explorer |
| [ADR-010](ADR-010-explorer-population.md) | Jones Explorer — population rules | Accepted (John, 2026-11-28) | 2026-11-28 | archived: Explorer |
| [ADR-011](ADR-011-frontvein-vein-representation.md) | Vein representation for the FrontVein model | ACCEPTED (John, 2026-11-30) | 2026-11-30 | FrontVein (released) |
| [ADR-012](ADR-012-frontvein-front-rule.md) | The front is driven by vein supply (replaces Schenz's reaction–diffusion front) | ACCEPTED (John, 2026-12-03) | 2026-12-03 | FrontVein (released) |
| [ADR-013](ADR-013-frontvein-slow-region.md) | Slow region for the Snell test (speed boundary via local fill cost) | ACCEPTED (John, 2026-12-05) | 2026-12-05 | FrontVein (released) |
| [ADR-014](ADR-014-frontvein-light-risk.md) | "Light" region via vein decay r(x) — replicating Nakagaki 2007's minimum-risk tube | ACCEPTED (John, 2026-12-06) | 2026-12-06 | FrontVein (released) |
| [ADR-015](ADR-015-frontvein-vein-exponent.md) | Vein exponent μ — choose it from the search phase, by a pre-registered rule | ACCEPTED (John, 2026-12-07; Amendment A1 2026-12-09) | 2026-12-07 | FrontVein (released) |
| [ADR-016](ADR-016-frontvein-retraction.md) | Body retraction — a robustness check of the Nakagaki and speed-Snell results | ACCEPTED (John, 2026-12-07) | 2026-12-07 | FrontVein (released) |
