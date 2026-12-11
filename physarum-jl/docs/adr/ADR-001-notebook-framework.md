# ADR-001: Notebook and Visualization Framework
**Date:** 2026-05-22
**Status:** Accepted

## Context
We need to create a standalone, interactive notebook that demonstrates simulation models of Physarum polycephalum pathfinding. The notebook must be easily reproducible and presentable for an educational blog.

## Decision
We will use Julia with Pluto.jl for the notebook environment, Agents.jl for the agent-based simulation, and CairoMakie.jl for plotting.

## Rationale
- The user explicitly requested Julia, Pluto.jl, and Agents.jl.
- Pluto.jl enforces a reactive, hidden-state-free paradigm which guarantees reproducibility (the notebook will always run the same way for any user).
- CairoMakie is preferred over GLMakie for Pluto notebooks because it generates inline SVG/PNGs or video streams directly to the browser without requiring a local OpenGL/X11 display server.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Jupyter Notebooks | Has hidden state issues; cells can be run out of order, making it poor for guaranteed reproducible research supplements out-of-the-box. |
| GLMakie | Requires local windowing system which breaks headless notebook execution and introduces high friction for end users. |

## Consequences
We are constrained to Pluto's reactive cell structure. Any UI changes will trigger full downstream cell re-evaluations automatically.
