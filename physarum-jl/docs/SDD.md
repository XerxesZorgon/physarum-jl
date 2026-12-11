# Software Description Document
**Project:** Physarum Snell's Law Pluto Notebook
**Version:** 0.1
**Date:** 2026-05-22
**Author:** John Peach / eurAIka

## 1. Purpose
This project creates a standalone Pluto notebook that explores whether the slime mold *Physarum polycephalum* exhibits pathfinding analogous to Snell's Law of refraction. It provides both an educational narrative for blog readers and a rigorous, reproducible supplement for researchers by visualizing and analyzing two different computational models (Jones and Tero).

## 2. Users and Use Cases
| User | Use Case | Priority |
|---|---|---|
| Educational Reader / Student | Open the notebook to watch animations of Physarum pathfinding and intuitively understand Snell's Law in a biological context without writing code. | High |
| Researcher | Run the notebook as a reproducible supplement to verify Monte Carlo simulation results across different conditions and models. | High |

## 3. Key Features
1. **Low-Friction Setup:** The notebook runs self-contained out-of-the-box by importing the local `PhysarumSim` package with minimal user configuration.
2. **Jones Agent Model Evolution:** Animates a single run of the Jones (Agents.jl) model forward in time to demonstrate the physical path formation across environment boundaries.
3. **Tero ODE Model Evolution:** Animates the steady-state convergence of the Tero model's tube conductance network forward in time.
4. **Jones Monte Carlo:** Runs multiple stochastic replicates of the Jones model to show the distribution of boundary-crossing coordinates (x_cross).
5. **Tero Monte Carlo:** Uses interactive Pluto sliders to randomize parameters for the Tero ODE model to generate Monte Carlo distribution plots comparing its variability to the Jones model.

## 4. Non-Goals
- Manual time-scrubbing controls (e.g., interactive timeline sliders) for the animations.
- Development of fundamentally new path-finding mathematical models or algorithms.
- Complex data export functions outside of the Pluto notebook.

## 5. Success Criteria
- The Pluto notebook executes cleanly with no extra overhead beyond standard Julia environment instantiation.
- Animations for single runs of both Jones and Tero models successfully render and play forward.
- The notebook completes Monte Carlo analyses for both models, generating comparative density plots or histograms for crossing positions.

## 6. Constraints
- **Language/Platform:** Julia, Pluto.jl, Agents.jl, Makie (for animations and plotting).
- **Performance:** Animations and Monte Carlo runs must complete within a reasonable timeframe suitable for an interactive notebook.

## 7. Risks
| Risk | Likelihood | Impact | Mitigation |
|---|---|---|---|
| **Animation Overhead** | Medium | High | Use efficient plotting (e.g. CairoMakie `Observable` updates) instead of regenerating full frames to ensure Pluto stays responsive. |
| **Monte Carlo Latency** | High | Medium | Keep default replicate counts low but adjustable via sliders so initial notebook execution is fast. |
| **Pluto State Issues** | Low | High | Ensure all parameters and state are correctly bound to UI elements using Pluto's reactive programming model to avoid stale data. |
