# Project Plan
**Project:** Physarum Snell's Law Pluto Notebook  **Date:** 2026-05-22

## Milestones
| # | Milestone | Gate Criterion | Depends On |
|---|---|---|---|
| M1 | Scaffold the notebook | Notebook opens, `PhysarumSim` imported | — |
| M2 | Jones & Tero Animations | MP4 videos render correctly in the notebook | M1 |
| M3 | Monte Carlo Implementations | MC cells run and plot correctly for both models | M2 |
| M4 | Final Polish & Documentation | Markdown text and UI bounds are correct, README updated | M3 |

## Dependency Lock
We rely on the existing local `PhysarumSim` package and its environment bounds (including `Agents.jl`, `CairoMakie.jl`, `PlutoUI.jl`).

## Integration Checkpoints
A full "Run All" of the notebook will be executed at the end of M2 and M3 to ensure earlier cells weren't broken by later additions.

## Definition of Done (Project)
A completely functional, standalone Pluto notebook that implements the animations and MC experiments, fully runnable by a user with no manual code editing.
