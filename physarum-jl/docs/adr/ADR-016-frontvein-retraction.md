# ADR-016: Body retraction — a robustness check of the Nakagaki and speed-Snell results
**Status:** ACCEPTED by John 2026-12-07 21:18 EST (with Claude's Q3 sensitivity scope)
**Answers to open questions (John, 2026-12-07 21:14):** (1) yes: speed-Snell front check at μ = 1.0 (see R-search); (2) fixed values d_r = 5, τ_r = 10, w_f = 20 accepted; (3) Claude's recommendation accepted: d_r ∈ {3, 8} on the flux-mode C2 conditions only.
**Scope decisions (John, 2026-12-07 20:46):** (1) both phases, as separate arms (post-food first, then search); (2) the purpose is a robustness check, not realism or breaking lock-in; (3) rule = distance to thick veins.
**Context docs:** ADR-014 (retraction required before any final claim), ADR-015 (outcome: no single μ), tasks_frontvein.md (T089–T098)
**Finding after T102 (Claude, 2026-12-08 15:45):** the post-food rule as written cuts the food off. At arrival under μ = 1 the thick veins exist only near the inoculum, so every vein feeding the sink is unsupported and retracts at t = τ_r (292/400 SETTLE_FAILED; all of side B, where the lit half is the food side). The rule is therefore confounded with the light treatment, and T102's 'C1 WEAKENED' is a pre-registered but invalid verdict. An amendment is needed before any re-run (see tasks_frontvein.md T102 and the options given to John on 2026-12-08).
**Citations checked 2026-12-07:** Reid et al. 2012 PNAS 109(43):17490 (doi 10.1073/pnas.1215037109); Alim et al. 2017 PNAS 114(20):5136 (doi 10.1073/pnas.1618114114); Kramar & Alim 2021 PNAS 118(10):e2007815118.

## Amendment A1 (accepted by John 2026-12-08 16:36 EST: "use all three changes")
**Why.** T102 showed the D-based rule cuts the food off (292/400 SETTLE_FAILED, confounded with the lit side) and removes about 93 % of the body in one step, about 6 min of real time at the 1 cm/h calibration below. The real organism reshapes tube diameters within about 15 min of contact with food and reorganises its whole network in about 45 min (Kramar & Alim 2021). In the maze, dead-end branches had shrunk back and a single tube remained about 4 h after food was added (Nakagaki et al. 2000).
**Changes (both arms):**
1. **Flow-based support.** A body cell is supported if it lies within d_r = 5 cells of the segment of an active edge with |q_e| ≥ retract_rel · max|q| (retract_rel = 0.1), using the flow of the current step. This replaces the D-based test. Rationale: tubes empty where streaming stops.
2. **Route guard (settle only).** Every cell within d_r of the current least-resistance path from the inoculum node to the sink node is supported. The food can therefore never be cut off.
3. **Retraction from the edge inward.** The timer runs only while a cell is unsupported AND exposed, i.e. 8-adjacent to a cell that is not body (empty habitat, retracted, non-habitat, or off-grid). A supported cell resets its timer to 0. An unsupported cell that is not exposed holds its timer at 0. The body therefore shrinks one cell layer per τ_r.
   - **τ_r is redefined as the time per layer: τ_r = 2 tu.** One layer per 2 tu is 0.5 cells/tu, the measured front speed (F8: 0.49–0.51 cells/tu). This assumes retraction proceeds at about the speed of extension; that is an assumption, not a measurement.
   - The old τ_r = 10 would peel at 0.1 cells/tu, so it would take about 1 500 tu to clear 150 cells.
   - Sensitivity arms: τ_r ∈ {1, 4} (replacing {5, 20}) and d_r ∈ {3, 8}.
4. **Longer settle: 500 tu** (about 5 h at 1 cm/h; the maze needed about 4 h). Checkpoints at 0, 20, 100, 200 and 500.
   - Primary verdicts at 500; the 200 checkpoint is kept for comparison with T095–T097.
   - A no-retraction arm with the same 500-tu settle is added, so that 'retraction' is not confounded with 'a longer settle'.
**Time calibration (approximate, ±10×).** The model front moves about 0.1 mm/tu (1 cell = 0.2 mm, an assumption). Real fronts move from a few mm/h to 4 cm/h, about 1 cm/h typically, so 1 tu ≈ 0.6 min.
**Reproducibility.** The T101 behaviour stays selectable: `retract_support = :D`, `retract_peel = false` and `retract_guard = false` reproduce T101/T102 exactly.
**Not changed.** Retracted cells never refill. Edges in retracted cells switch off. The front band w_f = 20 applies in R-search. There is no mass accounting.
**C1 rule for the T102 re-run (T102b).** C1 SURVIVES if NAKAGAKI(base) ≥ 5/6 at 500 tu; FAILS if ≤ 1/6; otherwise WEAKENED. The test is INVALID if more than 10 % of base runs end SETTLE_FAILED.

**Result of T102b (2026-12-08):** C1 SURVIVES. NAKAGAKI 6/6 in all six arms; 0/480 SETTLE_FAILED; paired base − none crossing = 0.0 everywhere; the body shrinks to 7.4 % of its arrival area. Caveat: under A1, a zero shift is close to built in (see tasks T102b). Known artifact: the edge-inward peeling uses 8-neighbour exposure, so it erodes in the Chebyshev metric and leaves rectangular remnants. Fix (e.g. Euclidean distance-to-edge peeling) before R-search.

## Context
- **What FrontVein does now.** The body never shrinks: F6 checks this every step. Veins with no flow decay away, but the cells under them stay body. The real organism retracts. In the maze experiment, branches in dead ends shrank until one tube joined the two food blocks (Nakagaki, Yamada & Tóth 2000, Nature 407:470).
- **Claims that need this check** (ADR-014, ADR-015):
  - **C1 (positive):** at μ = 1.0 the grown network crosses the light boundary at the minimum-risk point x*, in 6 of 6 cells (T095, T097).
  - **C2 (negative):** at μ = 1.3 the post-food tube does not straighten and keeps its search history (T091), and the flux front is not a Huygens wavefront (T090).
- **Correction to Claude's earlier hope** (20:40). Claude suggested retraction might let a μ = 1.3 network shed its search history. On reflection that is unlikely. Retraction only removes body and routes; it cannot revive a vein that has already decayed. Under μ > 1 feedback, the competing routes are dead by about 30 tu (T091). So the expected effect of retraction on C2 is none, or a stronger lock-in. The ADR tests whether C1 and C2 survive; it does not try to rescue anything.

## Rule (both arms)
A body cell is **supported** if it lies within **d_r = 5 cells** of the midpoint segment of an active edge with **D ≥ 0.1·max D**. That is the same relative threshold every FrontVein metric uses, and 5 cells is about 1.5–2 node spacings.

A cell that stays unsupported for **τ_r = 10 tu** retracts: it leaves the body. τ_r is about 1.5 vein time constants (1/r = 6.7 tu), so fresh sheet is not removed before veins have had time to form.

When a cell retracts:
1. Every active edge with an endpoint in a retracted cell switches off. Its D is set to 0 and it is never re-activated.
2. The cell is marked **visited**. Visited cells are never refilled, because Physarum avoids its own extracellular slime (Reid et al. 2012, PNAS 109:17490). F6 keeps its "never filled twice" half; its "never shrinks" half is dropped in the retraction arms only.
3. **No mass accounting.** Retracted area is not returned to the front supply; Q0 is unchanged. This is a stated limitation, not a claim about the organism.

The inoculum disc and the target node's cell are always supported.

## Arm R-post (after food; run first)
- Retraction acts only during the settle phase. Search code paths are untouched, so search results stay bit-identical to their T095/T097 twins; this is checked, as in T096.
- **Test of C1:** the T097 `mu10` protocol (μ = 1.0, a_d = 0.01; 2 sides × 4 ρ × seeds 1–10 = 80 runs) with retraction in the settle. **C1 SURVIVES** if NAKAGAKI ≥ 5/6, using the same RISK rule.
- **Test of C2:** the T091 protocol at μ = 1.3 (flux and uniform modes × sides A/B/C × 20 seeds = 120 runs) with retraction in the settle. **C2 SURVIVES** if the STRAIGHTENING and HISTORY verdicts are unchanged in ≥ 5 of the 6 (mode, side) conditions.
- **Record only:** the final body area; whether the body ends as one tube joining inoculum and target; x_cross at 0, 20, 100 and 200 tu.

## Arm R-search (during search; run after R-post)
- Retraction acts from t = 0. Cells within **w_f = 20 cells** of the never-visited boundary (the advancing front) are protected, so the front sheet itself is never removed.
- **Frontier** = active nodes with a neighbour that is outside the body and *never visited*. Delivery goes only to never-visited cells. Holes left by retraction are therefore not regrown.
- **Main risk:** at μ = 1.3, thick veins lag 39 cells behind the rim (T080), and 63 cells at μ = 1.0 (T098), which is more than w_f = 20. The zone between the protected band and the trunks may retract and cut the front off from its supply.
  - Pre-registered handling: if the stall detector fires, or the body splits from the inoculum, in more than 2 of 10 runs in any condition, the arm is reported **INFEASIBLE UNDER THIS RULE**. w_f and d_r are not tuned to rescue it.
- **Tests (if feasible):**
  - C1 as in R-post, with retraction in both phases;
  - C2 by the T090 front check (Huygens / winner-take-all verdicts) at μ = 1.3, plus T091;
  - fidelity F1, F4, F5 and F6 (re-defined as above) at μ = 1.3, record-only, to show what retraction does to morphology.
- **Speed-Snell at μ = 1.0 (John, Q1):** the T090 front check (flux mode, sides A/B/C × 10 seeds, k = 2) at μ = 1.0, a_d = 0.01, run with `retract = :none` and with `:all` (60 runs). The T090 verdict rules are unchanged. T090 has never been run at μ = 1.0, so the `:none` arm is new data, not a re-check.
- **Sensitivity (record only):** on the R-post C1 test, d_r ∈ {3, 8} and τ_r ∈ {5, 20}, one at a time (320 runs); on C2, d_r ∈ {3, 8} for the three flux-mode T091 conditions only (120 runs).

## Decision (proposed)
1. Implement retraction in `src/FrontVein` behind a parameter `retract::Symbol ∈ {:none, :post, :all}`, default `:none`. All fingerprints must stay identical.
2. Run R-post (C1, C2). Then run R-search, if R-post's implementation is green.
3. Final claims cite the verdicts with and without retraction side by side. A claim that does not survive is reported as conditional on a non-retracting body.

## Alternatives considered
| Option | Why not chosen |
|---|---|
| Dead-end pruning (graph) | In Tero dynamics, dead-end veins already lose their flux and decay, so pruning the graph duplicates decay. The body, which this ADR is about, would still not shrink. |
| Flux-supported cells (\|q\| threshold instead of D) | Physically closer, since tubes empty where flow stops, but not chosen by John; record as an option if R-search is infeasible |
| Flow-advected signalling molecule (Alim et al. 2017, PNAS 114:5136) / softening agent (Kramar & Alim 2021, PNAS 118:e2007815118) | Adds a transported chemical and several parameters; mechanistic realism is out of this ADR's scope. (ADR-014 credited the softening agent to Alim 2017; it is from Kramar & Alim 2021.) |
| Mass-conserving retraction (retracted area returns to the front) | Changes front speed, which confounds C2's speed test; deferred |

## Consequences
- **+** Answers ADR-014's requirement with pre-registered survive/fail tests for each published-facing claim.
- **+** `:none` default: no change to any existing result or fingerprint.
- **+** R-post is cheap and low-risk; the search code is untouched.
- **−** New src code (Body, Step, Params) with a new state array (`visited`, an unsupported-time counter) and a rule for switching edges off. It needs real unit tests.
- **−** d_r, τ_r and w_f are fixed a priori, not measured. The sensitivity runs only bound their effect on C1.
- **−** R-search may be infeasible under this rule (main risk above). That is a legitimate outcome and would itself say something about the model.
- **−** No mass accounting.

## Implementation sketch (after acceptance)
Task numbers continue from T101; T099 and T100 were reserved by ADR-015 and are not used.
- **T101:** Params `retract`, `retract_d = 5`, `retract_rel = 0.1`, `retract_tau = 10`, `retract_wf = 20`; Body `visited` mask and `retract_body!`; edge switch-off.
  - Tests on a hand-built strip: a cell 4 cells from a thick vein stays, a cell 6 cells away retracts after exactly τ_r; switched-off edges never re-activate; the frontier ignores visited cells.
  - Fingerprints identical at `:none`.
- **T102:** R-post C1 run (80 runs + 4 × 80 for the sensitivity runs). Needs run approval.
- **T103:** R-post C2 run (120 runs). Needs run approval.
- **T104:** R-search feasibility and tests. Needs run approval.

## Open questions for John
1. The speed-Snell re-check was deferred here from ADR-015. Since no single μ exists, should R-search also run the T090 front check at μ = 1.0, where flux mode behaves like uniform mode (T098)? That would test speed-Snell in the only regime where Nakagaki works. It adds about 60 runs.
2. Are d_r = 5, τ_r = 10 and w_f = 20 acceptable as fixed values, or do you want different a-priori choices before any run?
3. Is the sensitivity on R-post C1 only enough, or should C2 get it too (adds about 480 runs)?
