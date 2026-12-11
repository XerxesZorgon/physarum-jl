# ADR-015: Vein exponent μ — choose it from the search phase, by a pre-registered rule
**Status:** ACCEPTED by John 2026-12-07 17:07 EST (T097 run approved at the same time)
**Decisions on open questions (John, 2026-12-07 17:02):** (1) yes: E1 also runs μ = 1.0 with a_d = 0.01; (2) no trunk score in MORPHOLOGY (F2 and cycle rank stay record-only); (3) the speed-Snell re-check at μ* waits for the retraction ADR.
**Outcome (Claude, 2026-12-07 20:40, by the rule in Decision §3):** **NO SINGLE μ.** E1 (T097): NAKAGAKI 1.0/1.1/1.2/1.3 = 6/0/0/0. E2 (T098): MORPHOLOGY(1.0) FAILS (F1 7/8 seeds; F4 ratio 0.36, p = 1.0; F5 and F6 pass). No μ meets both. Per §3: Nakagaki claims are made at μ = 1.0 with the morphology loss stated; speed-Snell results (T089–T091) are reported as conditional on μ = 1.3. The code default stays μ = 1.3; T099/T100 are not run. Key reading: at μ = 1.0 flux mode is indistinguishable from uniform mode (D1: same max D, vein count, trunk gap; front r(θ) std 1.4 vs 3.9), so the front–vein coupling contributes nothing there. Lobing (F4) and search-history lock-in (T091, T096) look like two faces of the same μ > 1 positive feedback.
**Qualification after T105 (Claude, 2026-12-08 23:30):** the 'no single μ' outcome holds for a GROWN start only. From a sheet start (T105: N1 sheet ± retraction), μ = 1.3 forms a single tube in 80/80 runs and is RISK-CONSISTENT in 5/6 cells (scatter about ±8 cells per seed). So μ = 1.3's Nakagaki failure in T095/T097 is a search-phase (growth lock-in) effect, not a property of μ. Whether this changes μ* is John's decision; the pre-registered E1/E2 rule is unchanged.
**Amendment A1 — ACCEPTED by John 2026-12-09 07:49 EST (T106 approved at the same time); proposed by Claude 2026-12-09: judge NAKAGAKI on the experiment's own start condition.**
- **Evidence.** Nakagaki et al. 2007 (PRL 99:068104; open HUSCAP copy) placed plasmodium pieces in the 1 × 2 cm rectangle and kept them in the dark for a few hours, so the organism spread over the rectangular area *before* the food sources were presented. The experiment therefore starts from a sheet, as N1/T105 do, not from a growing front (T095/T097). The maze experiment (Nakagaki 2000) and Tero's model also start from a filled domain.
- **Change.** E1's NAKAGAKI score is taken from the sheet protocol (T105 script, with retraction A1 + :distance). The grown-start scores (T095/T097: 6/0/0/0) are kept and reported as a separate finding: growth locks in the search route at μ > 1. MORPHOLOGY (E2, the growth fidelity checks) is unchanged. So is the rule: μ* = the largest μ with NAKAGAKI ≥ 5/6 AND MORPHOLOGY pass, confirmed on fresh seeds 11–20.
- **Effect on the current data.** μ = 1.3 has sheet NAKAGAKI 5/6 (T105, seeds 1–10) and MORPHOLOGY pass (report_v2), so it is the candidate μ*. It is the current default, so no code or fingerprint change follows.
- **Mandatory confirmation (T106).** Run the T105 script unchanged on seeds 11–20: `--first-seed 11 --seeds 10`, 320 runs, about 80 min. μ* = 1.3 is CONFIRMED if NAKAGAKI(mu13_ret) ≥ 5/6 at 500 tu. If not, there is no fall-through: μ 1.1 and 1.2 have no sheet or morphology data, and μ 1.0 fails MORPHOLOGY, so 'no single μ' stands. The μ 1.0 arms give a free replication (record only).
- **Result of T106 (Claude, 2026-12-09 09:25 EST): μ* = 1.3 CONFIRMED.** Fresh seeds 11–20, T105 script unchanged: NAKAGAKI(mu13_ret) = 6/6 at 500 tu (and at 200), every CI inside ±9 cells, single tube 80/80. Final outcome under A1: **μ* = 1.3** (the existing default; no code or fingerprint change; T099/T100 not needed). Reporting rule: the write-up states that the grown start fails at μ = 1.3 (T095/T097, 0/6) and the sheet start passes (T105 5/6, T106 6/6), and that A1 was adopted after T105 and confirmed on fresh seeds.
- **Skeptic's objection.** The start condition was chosen after the results were seen. Mitigations: (i) the change follows the published protocol, not the data; (ii) the confirmation uses fresh seeds; (iii) both start conditions are reported side by side, and the write-up must say the amendment was made after T105.
**Context docs:** ADR-011 (μ = 1.3 chosen), ADR-012, ADR-014 (light as decay), tasks_frontvein.md (T080, T089–T091, T094–T096), results/nakagaki_grown/grown.md, results/nakagaki_musplit/musplit.md

## Context
μ is the exponent in the vein gain f(|q|) = |q|^μ / (1 + a_d|q|^μ). Here q is the edge flux and a_d is the saturation constant. The adaptation law is dD/dt = f(|q|) − r_e D, where D is the edge conductance and r_e is the edge decay rate. With μ = 1 (and a_d = 0), f is linear in flux. With μ > 1, f rewards edges that already carry more flux, so strong veins grow at the expense of weak ones.

**Why μ = 1.3 now.** ADR-011 chose μ = 1.3 (Schenz 2017) from spike S2a. On a prescribed growing disc, μ = 1.3 gave thick trunks branching into a fine fringe, close to John's dish photo. μ = 1.0 gave an even radial mesh with no trunks. That was before the front was coupled to the veins (ADR-012). μ = 1.0 has never been run through the fidelity checks F1–F9.

**What the light experiments showed** (mean x_cross − x* at settle 200 tu, in cells; x* is the minimum-risk crossing):

| Side, ρ | 1.3 → 1.3 (T095) | 1.3 → 1.0 (T096) | 1.0 → 1.3 (T096) | 1.0 → 1.0 (T095) |
|---|---|---|---|---|
| ρ = 1 control (both sides) | +58.1 | +15.3 | −0.6 | −2.0 |
| A, 1.5 | −35.7 | −27.7 | −3.5 | −2.0 |
| A, 2 | −33.6 | −33.6 | +0.6 | +2.6 |
| A, 3 | −3.1 | −3.1 | +0.9 | +2.1 |
| B, 1.5 | +44.7 | +30.3 | −1.4 | −0.3 |
| B, 2 | +66.6 | +28.3 | +3.0 | +1.7 |
| B, 3 | +57.0 | +42.4 | −5.7 | −3.3 |

(Arrow = search μ → settle μ. RISK-CONSISTENT cells out of 6: 0, 0, 4, 6.)

Findings:
1. **The search-phase μ decides the route.** After a μ = 1 search, the settle μ barely matters (columns 3 and 4 agree). After a μ = 1.3 search, a μ = 1 settle cannot recover in 200 tu. On side A it never moves at all. On side B it moves partway and is still drifting (conv ~4e−3).
2. **The original question is answered no.** The SESSION_LOG asked whether to use "μ = 1 after food is found". That does not work. The lever is the search μ.
3. **μ = 1.3 has a large no-light bias.** With no light (ρ = 1), the μ = 1.3 flux-mode tube crosses 58 cells right of the straight line (CI [23, 93]). μ = 1.0 crosses on it. This is the same winner-take-all lobing seen in T089–T090. So that lobing, and the speed-Snell negative built on it, may be a property of μ = 1.3 and not of flux-driven fronts in general. This is unverified, because the speed-Snell pilot has not been run at μ = 1.
4. **μ = 1 is not converged.** N1 (sheet) and N2 (grown) at μ = 1 leave 2–4 near-parallel thick strands at 200–500 tu, and N1 failed its single-tube rule. The μ = 1 success is about where the bundle crosses, not a single tube.

**A smart skeptic's case against switching to μ = 1:** Nakagaki's own model uses μ = 1 and our N2 geometry was built to match it, so success at μ = 1 is partly built in (ADR-014 already says N1 is near-textbook). μ = 1.3 was chosen for morphology against a photo. Giving that up for one benchmark would trade one fit for another.

**The case for:** μ = 1.3 has no direct measurement behind it either. It is Schenz's modelling choice, judged by eye on one spike. Nakagaki 2007 is the only quantitative tube-path experiment we have, and μ = 1.3 fails it badly, including a +58-cell bias with no light at all.

## Decision (proposed)
1. **No phase-dependent μ.** T096 shows a separate post-food μ is not needed and does not help, so the model keeps one μ for search and settle.
2. **Choose μ by a pre-registered rule, from two script-only experiments**, before any final Snell or Nakagaki claim. Until then the code default stays μ = 1.3, so all fingerprints are unchanged.
   - **E1 — Nakagaki μ sweep (N2 protocol):**
     - μ ∈ {1.0, 1.1, 1.2}, with a_d = 0.01 at every value (the accepted-model a_d);
     - sides A and B × ρ {1, 1.5, 2, 3} × seeds 1–10 = 240 runs, about 60 min;
     - μ = 1.3 is taken from T095 (same seeds and a_d; deterministic, as T096 confirmed). T095's μ = 1.0, a_d = 0 arm is reported alongside as the a_d comparison, not scored.
     - **Score:** NAKAGAKI(μ) = the number of the 6 (side, ρ ≠ 1) cells that are RISK-CONSISTENT at settle 200 tu (ADR-014 rule).
   - **E2 — fidelity at μ ∈ {1.0, 1.1, 1.2}:** `fidelity_frontvein.jl` v2 (T080 protocol, 8 seeds), with a new `--mu` flag. μ = 1.3 is the existing report_v2.
     - **Score:** MORPHOLOGY(μ) passes if F1, F4 (at r̄ = 100), F5 and F6 all PASS. These are the checks μ = 1.3 passed. F2, F3 and F9 are reported, not scored.
3. **Rule (fixed before E1 and E2 run):**
   - μ* = the **largest** μ in {1.0, 1.1, 1.2, 1.3} with NAKAGAKI ≥ 5/6 **and** MORPHOLOGY pass. The largest is taken because it keeps the most of the hierarchy that ADR-011 chose μ = 1.3 for.
   - **Confirm μ\* on fresh seeds 11–20** with the N2 protocol: NAKAGAKI ≥ 5/6 again. This guards against the seed-set luck seen in T084b. If it fails, fall through to the next smaller μ that met the rule and confirm that one.
   - **If no μ meets the rule,** there is no single μ, and that is the finding. The write-up then makes its Nakagaki claims at μ = 1.0 with the morphology loss stated. Speed-Snell results (T089–T091) are reported as conditional on μ = 1.3.
4. **After μ\* is fixed:** change the Params default (this changes the fingerprint; regenerate it in its own task). The speed-Snell re-check at μ\* (T090 protocol, a labelled follow-up and not a rescue) is deferred to the retraction ADR.
5. **Not in scope:** retraction (still required, separate ADR), a_d tuning, and per-region μ.

## Alternatives considered
| Option | Why not chosen |
|---|---|
| μ = 1 after food only (the original idea) | T096: 0/6 cells; the search history locks the tube in |
| Switch to μ = 1.0 now | Passes Nakagaki 6/6, but its front-coupled morphology is untested (S2a was a prescribed disc) and it never reaches one tube. Decide with E2 data, not before. |
| Keep μ = 1.3 and report the Nakagaki failure | Possible outcome of the rule, but choosing it now ignores a +58-cell no-light bias that may be the source of the speed-Snell negative |
| Per-region or time-ramped μ | Adds a free function with no experimental basis; harder to defend than one constant |
| Fit μ continuously (e.g. 0.05 steps) | Four values are enough to locate a crossover. Finer fitting to one benchmark is over-tuning. |

## Consequences
- **+** μ is chosen by a rule written before the data exist, against both a published experiment and the existing fidelity checks.
- **+** Script-only until μ* is chosen. src and fingerprints are unchanged.
- **+** It checks whether the speed-Snell negative depends on μ, which the write-up needs either way.
- **−** About 110 min of compute (E1 60 min; E2 roughly 3 × 16 min, longer if μ = 1 searches are slower: μ = 1 arrival is ≈ 250 tu vs ≈ 200 tu at 1.3).
- **−** Seeds 1–10 are reused for selection, so the fresh-seed confirmation is required, not optional.
- **−** Nakagaki's model and T095's μ = 1.0 arm use a_d = 0. E1 scores μ = 1.0 at a_d = 0.01 (so only μ varies) and reports a_d = 0 alongside; if they disagree, that is itself a finding about saturation.
- **−** Morphology is still judged on the checks we have, which test lobing and lag, not trunk realism against images. The ADR-011 photo comparison stays qualitative.

## Implementation sketch (after acceptance)
- **T097:** `scripts/nakagaki_musweep.jl` (copy of nakagaki_grown.jl; arms μ ∈ {1.0, 1.1, 1.2} at a_d = 0.01; pulls the μ = 1.3 arm, and the μ = 1.0 / a_d = 0 comparison, from grown.json). Needs John's run approval.
- **T098:** `--mu` flag in `fidelity_frontvein.jl` (default 1.3, so report_v2 is reproduced bit-identically at the default), then runs at 1.0, 1.1 and 1.2 writing `report_v2_mu<μ>.md`. Needs run approval.
- **T099:** the rule applied (by Claude, from the two reports), then the fresh-seed confirmation run for μ*. Needs run approval.
- **T100:** Params default → μ*, fingerprint regenerated (only if μ* ≠ 1.3).

## Open questions for John
All three answered (see status lines). Accepted 2026-12-07 17:07.
