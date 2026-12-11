# ADR-013: Slow region for the Snell test (speed boundary via local fill cost)
**Status:** ACCEPTED by John 2026-12-05 14:50 EST
**Context docs:** ADR-012 (supply-driven front), FEATURE-frontvein-model.md, tasks_frontvein.md (T082–T085), Obsidian: 60_Daily/science-sessions/Science Council Meeting Physarum-FrontVein-Fidelity.md

## Context
The Snell hypothesis is that the main vein linking an inoculum to a target bends where it crosses a boundary between regions of different front speed, as sin θ1 / sin θ2 = v1 / v2. FrontVein has no speed boundary yet. ADR-012 listed two candidate handles and deferred the choice:
- **slow region:** more mass per new cell, fill(x);
- **light:** faster vein decay, r(x).

These are different mechanisms. Nakagaki et al. 2007 is a light/risk experiment, so it is **not** a speed-based precedent (council, Perplexity Round 1).

The 2026-12-05 council concluded:
1. The trunk lag (thick veins end ≈ 25–35 cells in from the rim) may bias the vein angle at a speed boundary. This must be measured before any refraction claim (ChatGPT, Grok).
2. The test must use measured local front speeds, not nominal parameters (ChatGPT).
3. Pre-register a ±5° equivalence on the angle residual, with paired seeds (ChatGPT), using the corrected residual θ2_pred = arcsin((v2/v1) sin θ1).
4. The lag needs a lever. Vein decay r is the candidate, pending T085.

## Decision (proposed)
1. **Speed handle = local fill cost.** Replace the scalar `fill` with a field `fill(x)` on the grid. A cell joins the body when its accumulated supply reaches 1 / fill(x).
   - Region 1: fill₁ = 308 (current default).
   - Region 2 (slow): fill₂ = fill₁ / k, k ∈ {1.5, 2}. Each unit of supply buys fewer cells, so the front advances more slowly for the same flux.
   - Mass conservation and the surplus carry-over are unchanged.
   - Vein dynamics (μ, r, a_d, D₀) are identical in both regions, so only the speed differs.
2. **Boundary shape.** A straight boundary with a smooth step across width w = 4 cells (tanh profile), to avoid grid artefacts. Sensitivity run with w = 0 (sharp) and w = 8.
3. **Geometry** (300 × 300 arena):
   - Horizontal boundary at y = 150. Inoculum at (x₀, 50) in region 1. Target node at (x₀ + Δ, 250) in region 2.
   - Δ is chosen so that the straight line meets the boundary at about 35° incidence, which makes a bend measurable.
   - Conditions: **A** slow lower half (k > 1 in region 1); **B** slow upper half (k > 1 in region 2); **C** uniform fill (control).
4. **Arrival and settle.** Run until the front reaches the target node. Then hold the body fixed for 20 time units with the target as the only sink (the U-corridor settle phase). Measure at arrival and after settle.
5. **Measurements**, pre-registered (ChatGPT's paired design, corrected):
   - measured local front speeds v1, v2 on each side;
   - front angle and main-vein angle (least-resistance path) on each side;
   - the crossing point x_cross of the main vein on the boundary, compared with straight-line, Fermat (least-time, with measured v1, v2) and centre-of-mass predictions;
   - the residual R = θ2,obs − arcsin((v2/v1) sin θ1,obs);
   - the trunk gap on each side and the perpendicular distance from the vein to the front sector it feeds.
6. **Lag lever.** Run each condition at r = 0.15 and at r = 0.075 (if T085 confirms r moves the lag). The Snell test counts as **diagnostic** only if the residual's 95 % paired CI changes by less than 5° between the two r values.
7. **Pilot size.** 20 paired seeds per condition (A/B/C × 2 r values × 20 = 120 runs). Increase the size if the CIs straddle ±5°.

## Alternatives considered
| Option | Why not chosen now |
|---|---|
| Lower delivery efficiency in region 2 (lose a fraction of supply) | Breaks mass conservation and mixes a sink into the flow problem |
| r(x) "light" region | A risk/decay mechanism (Nakagaki 2007), not speed; keep for a separate later ADR |
| Lower conductance (higher viscosity) in region 2 | Changes vein dynamics as well as speed, which confounds the test |
| Reaction–diffusion speed field (Schenz) | Rejected by ADR-012 |

## Consequences
- **+** Speed changes with no change to vein physics, so a bend can be attributed to speed.
- **+** fill(x) is a one-line generalisation of an existing parameter. The scalar default keeps every fingerprint unchanged.
- **−** In flux mode, speed depends on fill × local flux, so v1 and v2 are not set directly by k. That is why the speeds are measured, not assumed.
- **−** Biological meaning of "more mass per area" (substrate, temperature, wetness) is a modelling assumption. There is no measured Physarum speed boundary to compare with (council, Perplexity).
- **−** Trunk lag shrinks where the front is slow (F5 direction), so the lag itself changes across the boundary. This is exactly the confound the r lever and the residual-vs-r check are meant to expose.
- **−** Arena size: a 200-cell inoculum-to-target distance leaves a margin of only about 50 cells to the walls. The wall stop rule may need relaxing for this layout.

## Implementation sketch (tasks after acceptance)
- T086: `fill` → scalar-or-field in Params/Body. The fingerprint must be unchanged with the scalar default. Tests: hand-computed cell counts in a two-region strip.
- T087: `Layouts.snell_layout(k, w, side)` plus tests.
- T088: Observe — local front speed per region, vein angles, x_cross, residual.
- T089: `scripts/snell_pilot.jl` with the pre-registered criteria as constants. **Real Snell runs need John's approval before T089 runs.**
