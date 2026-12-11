# Software Design Document
**Project:** Physarum Snell's Law Pluto Notebook  
**Version:** 0.1  
**Date:** 2026-05-22  

## 1. Architecture Overview
```mermaid
graph TD
    UI[PlutoUI Reactive Controls] --> params[PhysarumParams / TeroParams]
    params --> JonesAnim[Jones ABM Animation Builder]
    params --> TeroAnim[Tero ODE Animation Builder]
    params --> JonesMC[Jones Monte Carlo Runner]
    params --> TeroMC[Tero Monte Carlo Runner]
    
    JonesAnim --> Video1(Jones Evolution MP4)
    TeroAnim --> Video2(Tero Evolution MP4)
    JonesMC --> Plot1(Jones x_cross Density Plot)
    TeroMC --> Plot2(Tero x_cross Density Plot)
```

## 2. Module / Component Breakdown
| Component | Responsibility | Interface |
|---|---|---|
| **UI Parameters block** | Captures user inputs for zone speeds, replicate counts, etc. using `PlutoUI`. | `ui` bound variable |
| **Animation Generator (Jones)** | Initializes the included model, steps it incrementally, and uses `CairoMakie.record` to generate a video of the `chemo` field and agent positions. | `record(fig, "jones.mp4", 1:ticks) do t ... end` |
| **Animation Generator (Tero)** | Solves the Tero ODE, interpolates the continuous solution object `sol(t)` at discrete time steps, and generates a video of the network conductance heatmap. | `record(fig, "tero.mp4", t_range) do t ... end` |
| **Jones Monte Carlo** | Executes the included `monte_carlo` function over the requested replicates and plots the distribution of the final boundary-crossing coordinates. | Returns a CairoMakie Figure with density curves. |
| **Tero Monte Carlo** | Introduces parameter noise (e.g., random variation to edge length or base conductance) across $N$ replicates, solves the ODEs, and plots the distribution. | Returns a CairoMakie Figure with density curves. |

## 3. Data Model
- **`PhysarumParams`:** Provided via included source files. Configurations for the Jones ABM.
- **`TeroParams`:** Provided via included source files. Configurations for the Tero ODE model.
- **`TeroMCResult`:** Array of `x_cross` values collected by running Tero with randomized parameters.

## 4. API / Interface Specification
Because this is a Pluto notebook, the "API" is the sequence of cells defining functions.
- `animate_jones(params::PhysarumParams; frames::Int)` -> Saves "jones_anim.mp4" and returns an `HTML` video tag.
- `animate_tero(params::TeroParams; t_max::Float64, frames::Int)` -> Saves "tero_anim.mp4" and returns an `HTML` video tag.
- `tero_monte_carlo(base_params::TeroParams, n_reps::Int, noise_level::Float64)` -> Returns `Array{Float64}` of `x_cross` values.

## 5. Key Algorithms
**Tero Animation:**
The existing `solve_tero` returns an `ODESolution` object `sol`. Since DifferentialEquations.jl solutions provide continuous interpolation, we can extract the system state at any time `t` via `u = sol(t)`. We map `u` back to edge conductances and compute the 2D heatmap field for each frame of the animation.

**Tero Monte Carlo Randomization:**
To generate a distribution from the deterministic Tero model, we will perturb the initial conditions or the node coordinates (which affects edge lengths). For example, adding Gaussian noise to the edge weights before solving, or jittering the source/food locations slightly to simulate environmental variance.

## 6. Error Handling Strategy
- Pluto handles standard exceptions natively.
- If an animation frame fails, `record` will abort. We ensure `t_max` corresponds to the actual solved time domain `sol.t[end]` to avoid out-of-bounds interpolation.
- Videos are saved to `tempdir()` or a local `results/` folder to prevent clutter.

## 7. Dependency List
| Library | Version (pinned) | Purpose |
|---|---|---|
| `Local Source Files` | local | Included directly via `include("../src/...")`. |
| `PlutoUI` | latest | Notebook interactive elements. |
| `CairoMakie` | latest | 2D plotting and video rendering. |
| `Agents` | latest | ABM interactions (imported if `step!` needed directly). |
| `DifferentialEquations` | latest | (Via `PhysarumSim`) Interpolating Tero solutions. |

## 8. Open Design Questions
None. All major architectural decisions (Pluto, Makie videos, visual tests) have been resolved via ADRs 001-003.
