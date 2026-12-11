# ADR-014: "Light" region via vein decay r(x) — replicating Nakagaki 2007's minimum-risk tube
**Status:** ACCEPTED by John 2026-12-06 12:08 EST
**Decisions on open questions (John, 2026-12-06):** (1) keep ADR-013 geometry; (2) run the N2 μ = 1 arm only if T091 indicates it — T091 showed history retained (B) and a frozen tube by ~30 tu, so Claude reads this as YES: N2 runs μ ∈ {1.3, 1.0} (160 runs) unless John says otherwise; (3) retraction deferred, but a retraction ADR is a REQUIREMENT before any final Snell/Nakagaki claim.
**Context docs:** ADR-013 (slow region), tasks_frontvein.md (T089–T091), Obsidian: 60_Daily/science-sessions/Science Council Meeting Physarum-Snell-Front.md

## Context
- The speed-Snell test failed at the search front: T089 and T090 showed winner-take-all lobes in flux mode. Council 2 then argued that a growth-cost slow region cannot affect the post-food phase, because `fill` plays no part once growth stops. T091 tests what the post-food phase does with the search history.
- John (2026-12-06): the council's claims about the post-food phase have no direct experimental evidence behind them, so the project needs a post-food model checked against a real experiment.
- Nakagaki et al. 2007 (PRL 99, 068104) is the only quantitative Physarum experiment in which a final tube bends at a boundary. Claude read it on 2026-12-06 from the open HUSCAP copy, through a fetch tool's summary rather than the raw text; the 15 klx values were garbled.
  - **Setup.** A 1 × 2 cm agar rectangle, with food at the upper-left and lower-right corners. Part of the rectangle was lit with 0 / 15 / 35 / 55 / 75 / 95 klx. The lit region's size is shown only in Fig. 2(a), not in the text.
  - **α1 = relative risk.** α1 is the ratio of the rate of intensity increase in the lit part to that in the dark part. Reported values: 1.61 (35 klx), 1.50 (55), 2.07 (75), 2.14 (95).
  - **α2 = V/V0.** α2 is the tip migration velocity during light divided by the velocity before it. Reported values: 1.04, 1.40, 1.49, 1.62. **α2 > 1: the organism moves faster when lit (it escapes the light).**
  - **Result.** The averaged final path is two straight segments meeting on the boundary. The crossing moves so that the lit segment gets shorter as intensity rises. The paper reports no crossing coordinates. Agreement with the minimum-risk path is "good" at strong light and "larger but acceptable" at weak light. Fig. 3 averages about 10 experiments.
  - **Model.** Tero flow with dD/dt = |Q| − aD, so f is linear (μ = 1). Light enters only through a: a_dark = 1, a_light = 1 or 2. The initial state is a sheet, a random mesh of small tubes. There is no explicit pruning; tubes vanish only by decay.
  - **Snell.** The paper uses it only as an analogy. It stresses that Snell's law is speed-based while its own mechanism is risk-based.
- **Correction to Council 2 (Perplexity).** α2 is indeed a migration-speed ratio, but it is above 1. A least-time path would therefore *lengthen* the lit segment, which is the opposite of what Nakagaki observed. Nakagaki's result is not evidence for speed-Snell.

## Theory (Claude's derivation; to be checked by the N1 arm)
Take Tero's law with μ = 1 and an edge-wise decay a_e. A single route carrying Q0 has steady state D_e = Q0/a_e. Its resistance is then Σ L_e/D_e = Σ a_e L_e / Q0.

Now ask whether a second route can invade the first. It grows only if a₁L₁ > a₂L₂, where aL is summed along each route. So the stable final tube minimises the **risk-weighted length** Σ a_e L_e.

For two half-planes this gives Snell's law with the decay rate as refractive index:

$$ r_1 \sin\theta_1 = r_2 \sin\theta_2 $$

- r₁, r₂: vein decay rates on each side;
- θ: the angle between the tube and the boundary normal.

Intuition: a tube is expensive to keep where it decays fast, so the network shortens the segment that lies in the high-decay region.

With μ > 1, as in FrontVein (μ = 1.3), the dynamics are multistable. Several routes can then be stable at once, and the initial pattern (search history) can decide which one wins. Unverified for our network.

**Predicted crossings** in the ADR-013 geometry (inoculum (80, 50), target (220, 250), boundary y = 150). ρ = r_lit / r_dark. Computed 2026-12-06 by golden-section search and checked against the sine relation to 10⁻⁶.

| ρ | x* (L-A: lower half lit) | x* (L-B: upper half lit) |
|---|---|---|
| 1 | 150.00 | 150.00 |
| 1.5 | 129.88 | 170.13 |
| 2 | 118.18 | 181.82 |
| 2.14 (Nakagaki 95 klx α1) | 115.81 | 184.19 |
| 3 | 105.90 | 194.10 |

At ρ = 2 the risk crossing is the same as ADR-013's speed-Fermat crossing for k = 2, but in the opposite sense. In the risk model the lit (high-decay) side plays the role of the *slow* side.

## Decision (proposed)
1. **Light handle = vein decay field r(x).**
   - `r` becomes scalar-or-field, like `fill` in ADR-013. Each edge uses r at its midpoint, precomputed once.
   - The boundary is the same tanh step (w = 4) at y = 150. r_dark = 0.15 and r_lit = ρ · r_dark, with ρ ∈ {1, 1.5, 2, 3}.
   - `fill` stays uniform (308), so there is no speed boundary.
   - Sides: **L-A** lower half lit; **L-B** upper half lit; ρ = 1 is the control.
2. **Arm N1: Nakagaki-faithful validation (no growth).**
   - The body is the whole arena from t = 0 (the sheet).
   - D starts at D0 × (1 + uniform noise ±10 %), with the noise drawn from the seed.
   - μ = 1 and a_d = 0. The inoculum node is the source (Q0) and the target node is the sink.
   - Run until max |dD/dt| / max D < 1e-4 per tu, or 500 tu.
   - **Prediction:** the discrete optimum, which is the Dijkstra path on the same Delaunay network with edge weight r_e L_e. Using it removes the network's discretisation error.
   - **Pre-registered pass:** the final tube's x_cross lies within ±3 cells of the discrete optimum in ≥ 9 of 10 seeds for every ρ and side. Also report the discrete-vs-continuum offset.
   - **Secondary (record only):** the same arm with μ = 1.3, to see whether multistability alone moves the tube.
3. **Arm N2: grown network (the post-food question).**
   - FrontVein flux-mode search from the inoculum with r(x) active from t = 0, since Nakagaki's light acts throughout.
   - At arrival, settle for 200 tu (T091 protocol, target as sole sink), with r(x) still active. μ = 1.3, the accepted model.
   - Measure x_cross at arrival, 20, 100 and 200 tu, plus the trunk gap.
   - **Pre-registered, at 200 tu, per (side, ρ ≠ 1):**
     - **RISK-CONSISTENT** if the 95 % CI of mean (x_cross − x*) lies inside ±10 cells;
     - **RISK-INCONSISTENT** if the CI lies entirely outside ±10;
     - otherwise **INCONCLUSIVE**.
     - **Shift test:** the paired x_cross(ρ) − x_cross(ρ = 1) must have the predicted sign with a CI excluding 0.
   - Pilot size: 10 paired seeds × 2 sides × 4 ρ = 80 runs.
4. **No retraction in this ADR.**
   - Nakagaki's own model has none, and the final tube is read from D (least-resistance path and edges with D ≥ 0.1 max D).
   - Body shrinkage (dead-end retraction; the softening-agent mechanism of Alim 2017) needs its own ADR, because it changes what "body" means.
5. **This is not a speed-Snell test.** It checks the vein law against the one quantitative refraction-like Physarum experiment. It also shows whether a grown network's history stops it reaching the risk optimum, and so links to T091.

## Alternatives considered
| Option | Why not chosen now |
|---|---|
| Exact Nakagaki geometry (1 × 2 cm rectangle, corner foods, their lit region) | The lit-region dimensions are not in the text, only in Fig. 2(a). Keeping ADR-013's geometry reuses the observables and makes the numbers comparable with T089–T091. Can be added once someone reads Fig. 2(a). |
| Light as sensing weight (Jones-style) | No tube mechanism, so it cannot produce a final tube |
| N2 only (skip N1) | N1 checks the solver and the theory in a case with a near-analytic answer. Without it, an N2 miss could be a bug. |
| Include retraction now | It adds a second new mechanism, so a result could not be attributed to r(x) alone |

## Consequences
- **+** Tests the post-food phase against a published experiment rather than council opinion.
- **+** The scalar default r = 0.15 keeps every fingerprint unchanged.
- **+** N1 versus N2 separates "the vein law can find the risk optimum" from "a grown network does find it".
- **−** This changes the vein law per location, so it is a model-dynamics change (hence this ADR).
- **−** The calibration of ρ to lux is Nakagaki's α1 (1.5–2.14). That α1 equals a decay-rate ratio is the paper's modelling assumption, not a measurement.
- **−** N1 with μ = 1 is close to a textbook result (the Tero model finds weighted shortest paths). Passing it validates our code, not new biology.
- **−** If T091 shows strong history retention at μ = 1.3, N2 may miss the risk optimum. That would be a finding about FrontVein (μ > 1 multistability), and would raise whether μ = 1.3 is right post-food.

## Implementation sketch (after acceptance)
- **T092:** `r` → scalar-or-field in Params; per-edge r in Veins/adapt. The fingerprint must be unchanged with the scalar default. Tests: hand-computed decay on a two-region strip.
- **T093:** `light_field(ρ, side; w = 4)` in Layouts, plus Observe functions: continuum risk crossing x* (tested against the table above to 0.01 cell) and the discrete risk-optimal path (Dijkstra, weight r_e L_e).
- **T094:** N1 sheet initialisation (script-level if the existing API allows it) and the N1 pilot (10 seeds × 2 sides × 4 ρ, μ = 1; plus μ = 1.3 record-only).
- **T095:** N2 pilot.
- **Both N1 and N2 runs need John's approval before they run.**

## Open questions for John
1. Keep ADR-013's geometry (recommended), or also build the Nakagaki rectangle? The latter needs Fig. 2(a)'s lit-region outline.
2. In N2, also run μ = 1 as a second arm? It doubles the runs to 160. Recommended only if T091 shows strong history retention.
3. Agree that retraction is deferred to its own ADR?
