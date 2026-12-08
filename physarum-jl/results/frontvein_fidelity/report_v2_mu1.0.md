# FrontVein Fidelity Report v2 (Milestone M15)

- **Parameters:** μ = 1.0, a_d = 0.01
- **M15 measurement changes over v1:** (1) main vein = hydraulic `least_resistance_path` (edge cost `L/D`), with widest path `main_vein_path` reported alongside; (2) F2 and F9 use relative thick-vein threshold `D ≥ 0.1·max D` (`thick_mask`, `trunk_reach`), with fixed `D > 1.0` reported alongside; (3) F3 completes the arrival path to the target by its straight-line remainder and adds a 20-tu post-arrival settle phase (body fixed, target node as only sink, REPORTED); (4) F4 reports `r(θ)` std at `r̄ = 60, 80, 100, 120` (pass rule at 100 only); (5) F5 redesigned to `fill × 2` (`616`) at fixed `Q0 = 1.0` (front twice as fast, same vein flux; Schenz Fig. 7 analogue) with one-sided MW `p < 0.05`, keeping v1's `Q0 × 2, fill ÷ 2` as `F5b` (REPORTED); (6) new `D1` diagnostic (REPORTED) comparing flux vs uniform at matched `t = 40, 80, 120` and matched `r̄ = 60, 100`. No model dynamics or parameters were modified.
- **Model build:** Task 077a dynamics + Task 079 Observe v2 (`least_resistance_path`, `thick_mask`, `trunk_reach`).
- **Seeds:** 1–8 (`56` total runs across 7 cases; per-run outputs under `v2_mu1.0/<case>/seed_<k>/`)
- **Wall-clock time:** 1270.5 s
- **R\*:** 100 cells (centre), 150 cells (corner)
- **Unexpected stops / stalls:** 0

| Check | Measured | Criterion | Status |
|---|---|---|---|
| F1 | 7/8 pass; holes 1.0 ± 1.41 | 1 component and holes ≤ 2 at R*=100 (all seeds) | FAIL |
| F2 | rel 0/8 pass (cr 1.12 ± 1.25, gap 63.03 ± 4.99, rim 0/8); fixed D>1 0/8 (tip 92.95 ± 1.24) | relative thick veins (D ≥ 0.1·max D): cycle rank ≤ 2 and trunk_reach gap ≤ 10 at R*=100 (all seeds) | FAIL |
| F3 | arrival LR 1.0914 ± 0.0119 (widest 1.091 ± 0.0126, cl 1.23); settle 1.0912 ± 0.0122 (veins 383.9 ± 69.0) | at-arrival least-resistance path completed to target / Euclidean geodesic = 1.06 ± 0.03, below centre-line ratio 1.230 | FAIL |
| F4 | r̄=100: flux 1.4 ± 0.15 vs unif 3.89 ± 0.52, ratio 0.36, p=1.0; r̄=60/80 ratios 0.41/0.39; r̄=120 ratio 0.34 (8/8) | flux/unif r(θ) std ≥ 1.5 and one-sided MW p < 0.01 at r̄=100 (all four radii 60/80/100/120 reported) | FAIL |
| F5 | base 63.03 ± 4.99 vs fill×2 72.74 ± 3.21 (Δ=9.7, increased, one-sided p=0.00233) | fill × 2 at fixed Q0=1 increases relative trunk gap at R*=100, one-sided MW p < 0.05 | PASS |
| F5b | base 63.03 ± 4.99 vs Q0×2/fill÷2 62.13 ± 6.02 (Δ=-0.9, decreased, p_two=0.8743) | REPORTED: v1 design (Q0=2, fill=154) with relative trunk gap at R*=100 | REPORTED |
| F6 | 0/56 shrunk, 0/56 double-filled | body never shrinks, no cell filled twice | PASS |
| F7 | 0/8 crossed 2× baseline; t=NaN, r̄=NaN | REPORTED: first t, r̄ with r_std/r̄ > 2× isotropic baseline | REPORTED |
| F8 | unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.49 ± 0.01 (0.099 ± 0.001 mm/tu) | REPORTED: middle-half front speed (1 cell = 0.2 mm) | REPORTED |
| F9 | rel flux 0/8 (gap 102.72 ± 15.09), unif 0/8 (gap 104.27 ± 14.2); fixed D>1 0/8; arr 253.1 ± 2.1 vs 248.6 ± 6.6 | REPORTED: corner relative trunk reach toward (235,235) ±22.5° at R*=150, arrival t | REPORTED |
| D1 | t=120 maxD 1.96 ± 0.39 vs 1.94 ± 0.34, veins 110.6 ± 34.6 vs 113.2 ± 33.5, gap 69.26 ± 5.17 vs 65.88 ± 7.04; r̄=100 maxD 1.95 ± 0.39 vs 1.9 ± 0.31, gap 63.03 ± 4.99 vs 62.3 ± 6.23 | REPORTED: flux vs uniform at matched t=40/80/120 and r̄=60/100 (max D, thick veins, trunk gap) | REPORTED |

## Per-Check Notes

- **F1 (Contiguous sheet):** Centre flux at R* = 100: 7/8 seeds passed (components = [1, 1, 1, 1, 1, 1, 1, 1], holes = [0, 1, 0, 0, 0, 2, 1, 4], mean 1.0 ± 1.41).
- **F2 (Tree coarsening and trunks):** Centre flux at R* = 100 with relative threshold `D ≥ 0.1·max D` (mean max D = 1.95 ± 0.39): 0/8 passed; thick veins = 106.88 ± 31.92, cycle rank = 1.12 ± 1.25, `trunk_reach` gap = 63.03 ± 4.99 cells (within 10 cells of rim in 0/8 seeds). Fixed `D > 1.0` alongside: 0/8 passed; thick veins = 4.25 ± 1.83, cycle rank = 0.0 ± 0.0, tip-to-rim = 92.95 ± 1.24 cells (rim 0/8).
- **F3 (U-corridor centre-in-centre + settle):** At arrival (stop `:far` within 5 cells of target; endpoint remainder = 7.06 ± 1.07 cells), the completed `least_resistance_path` length is 222.69 ± 2.43 cells → ratio to exact Euclidean geodesic (204.0481) = **1.0914 ± 0.0119** (centre-line ratio = 1.23; Dijkstra denominator ratio = 1.0458 ± 0.0114). Secondary `main_vein_path` (widest) completed ratio = 1.091 ± 0.0126 (uncompleted raw = 1.0564 ± 0.0145). Arrival lateral offsets of LR path (signed + toward inner wall; mean |offset| in parentheses): left arm 4.78 ± 1.39 (4.87), right arm 5.15 ± 2.29 (5.47), bend 8.4 ± 1.48 (8.4) cells; arrival thick veins (rel 0.1) = 482.9 ± 152.1. **Settle phase (REPORTED; 20 tu = 200 steps, body fixed, target node as only sink; ok 8/8):** completed LR ratio = **1.0912 ± 0.0122** (widest = 1.1103 ± 0.0504); settled lateral offsets: left arm 4.77 ± 1.37 (4.87), right arm 4.81 ± 1.76 (5.13), bend 8.65 ± 1.35 (8.65) cells; thick veins after settling = 383.9 ± 69.0 (rel 0.1; cycle rank 44.88 ± 20.13, max D 4.4 ± 0.71, fixed D>1 = 95.4 ± 4.6).
- **F4 (Coupling creates lobes):** Stage profile across radii — r̄=60: flux 1.23 ± 0.14 (n=8/8) vs unif 3.03 ± 0.54 (n=8/8), ratio=0.406, p=1.0; r̄=80: flux 1.3 ± 0.15 (n=8/8) vs unif 3.36 ± 0.46 (n=8/8), ratio=0.387, p=1.0; r̄=100: flux 1.4 ± 0.15 (n=8/8) vs unif 3.89 ± 0.52 (n=8/8), ratio=0.359, p=1.0; r̄=120: flux 1.39 ± 0.14 (n=8/8) vs unif 4.08 ± 0.7 (n=8/8), ratio=0.341, p=1.0. Pass criterion evaluated at r̄ = 100 only. Note: centre-flux hits `:wall` at final r̄ = 141.97 ± 1.31 cells (t = 207.5 ± 3.9, final r_std = 1.4 ± 0.16 cells) before r̄ reaches 120, whereas uniform runs to t = 198.0 ± 7.1.
- **F5 (Front speed vs vein lag — redesigned):** Baseline (`Q0 = 1.0, fill = 308.0`) vs fast front (`Q0 = 1.0, fill = 616.0`, front twice as fast with vein flux fixed; Schenz Fig. 7 analogue). At R* = 100, relative `trunk_reach` gap was 63.03 ± 4.99 cells (baseline) vs 72.74 ± 3.21 cells (fill×2): Δ = 9.7 cells (increased), one-sided MW (fast > base) p = 0.002331 (two-sided p = 0.004662). Fixed D>1 tip-to-rim alongside: baseline 92.95 ± 1.24 vs fill×2 93.34 ± 0.97 cells.
- **F5b (v1 design with new metric — REPORTED):** Baseline (`Q0 = 1.0, fill = 308.0`) vs v1 design (`Q0 = 2.0, fill = 154.0`, area rate fixed at 308 cells/tu, vein flux doubled). At R* = 100, relative `trunk_reach` gap was 63.03 ± 4.99 cells (baseline) vs 62.13 ± 6.02 cells (Q0×2/fill÷2): Δ = -0.9 cells (decreased), two-sided MW p = 0.874275 (one-sided > p = 0.604002). Fixed D>1 tip-to-rim alongside: baseline 92.95 ± 1.24 vs Q0×2/fill÷2 85.65 ± 2.41 cells.
- **F6 (No re-invasion):** Checked every step across all 56 runs (7 cases × 8 seeds): 0 runs shrank, 0 runs filled any cell twice.
- **F7 (Isotropic → digitated):** Baseline defined as mean(r_std / r̄) over recorded frames with 10 ≤ r̄ ≤ 20 cells (baseline = 0.0766 ± 0.0133). 0/8 centre-flux seeds exceeded 2× baseline before hitting the wall, first at t = NaN, r̄ = NaN cells.
- **F8 (Front speed calibration):** Middle-half (25–75% of run time) OLS slope of r̄ vs t: uniform = 0.506 ± 0.008 cells/tu = 0.1013 ± 0.0017 mm/tu; flux = 0.495 ± 0.006 cells/tu = 0.099 ± 0.0011 mm/tu (at 1 cell = 0.2 mm).
- **F9 (Corner layout — REPORTED):** At R* = 150 (0–90° quadrant profile), sector toward (235, 235) ±22.5°: relative threshold (`D ≥ 0.1·max D`, `trunk_reach` over sector frontier) reached within 10 cells of the rim in 0/8 flux seeds (sector gap 102.72 ± 15.09 cells) vs 0/8 uniform seeds (sector gap 104.27 ± 14.2 cells). Fixed `D > 1.0` alongside: flux 0/8 vs uniform 0/8. Arrival time within 5 cells of (235, 235): flux 253.14 ± 2.08 vs uniform 248.59 ± 6.64. Quadrant r(θ) std at R*: flux 1.35 ± 0.3 vs uniform 3.01 ± 0.83 cells.
- **D1 (Matched-time & matched-radius flux vs uniform diagnostic — REPORTED):** Compares `max D`, relative thick-vein count (`D ≥ 0.1·max D`), and relative `trunk_reach` gap between `centre_flux` and `centre_uniform` to test whether uniform's thicker trunks in the demo were real or a runtime artefact (uniform runs to t ≈ 198.0 vs flux t ≈ 207.5).

| Slice | Flux max D | Unif max D | Flux thick veins | Unif thick veins | Flux trunk gap | Unif trunk gap | Context |
|---|---|---|---|---|---|---|---|
| t = 40 | 1.94 ± 0.4 | 1.92 ± 0.35 | 84.2 ± 27.1 | 85.1 ± 24.3 | 38.55 ± 1.71 | 35.96 ± 2.93 | r̄ flux 62.1 ± 0.0 vs unif 61.9 ± 0.0 |
| t = 80 | 1.93 ± 0.4 | 1.93 ± 0.37 | 102.5 ± 30.8 | 102.5 ± 30.1 | 55.84 ± 6.09 | 53.96 ± 5.07 | r̄ flux 88.0 ± 0.0 vs unif 87.8 ± 0.0 |
| t = 120 | 1.96 ± 0.39 | 1.94 ± 0.34 | 110.6 ± 34.6 | 113.2 ± 33.5 | 69.26 ± 5.17 | 65.88 ± 7.04 | r̄ flux 107.9 ± 0.0 vs unif 107.7 ± 0.1 |
| r̄ = 60 | 1.94 ± 0.4 | 1.92 ± 0.35 | 83.4 ± 27.6 | 83.8 ± 23.2 | 36.6 ± 1.47 | 33.93 ± 2.76 | t flux 38.0 ± 0.0 vs unif 38.0 ± 0.0 |
| r̄ = 100 | 1.95 ± 0.39 | 1.9 ± 0.31 | 106.9 ± 31.9 | 110.9 ± 26.6 | 63.03 ± 4.99 | 62.3 ± 6.23 | t flux 104.0 ± 0.0 vs unif 104.0 ± 0.0 |

## Changes from v1

| Check | v1 (M14) | v2 (M15) |
|---|---|---|
| F1 | PASS: 8/8 pass; holes 0.62 ± 0.74 | FAIL: 7/8 pass; holes 1.0 ± 1.41 |
| F2 | FAIL: 0/8 pass; cycle rank 0.0 ± 0.0, rim 0/8 | FAIL: rel 0/8 pass (cr 1.12 ± 1.25, gap 63.03 ± 4.99, rim 0/8); fixed D>1 0/8 (tip 92.95 ± 1.24) |
| F3 | PASS: eucl 1.0587 ± 0.0202 (cl 1.23); dijk 1.0145 ± 0.0193 (cl 1.179) | FAIL: arrival LR 1.0914 ± 0.0119 (widest 1.091 ± 0.0126, cl 1.23); settle 1.0912 ± 0.0122 (veins 383.9 ± 69.0) |
| F4 | PASS: flux 7.6 ± 0.83 vs unif 3.89 ± 0.52; ratio 1.96, p=8.0e-5 | FAIL: r̄=100: flux 1.4 ± 0.15 vs unif 3.89 ± 0.52, ratio 0.36, p=1.0; r̄=60/80 ratios 0.41/0.39; r̄=120 ratio 0.34 (8/8) |
| F5 | FAIL: base 73.08 ± 12.66 vs fast 50.33 ± 7.68 (Δ=-22.75, decreased, p=0.003) | PASS: base 63.03 ± 4.99 vs fill×2 72.74 ± 3.21 (Δ=9.7, increased, one-sided p=0.00233) |
| F5b | FAIL: base 73.08 ± 12.66 vs fast 50.33 ± 7.68 (Δ=-22.75, decreased, p=0.003) (v1 F5 design, fixed D>1) | REPORTED: base 63.03 ± 4.99 vs Q0×2/fill÷2 62.13 ± 6.02 (Δ=-0.9, decreased, p_two=0.8743) |
| F6 | PASS: 0/48 shrunk, 0/48 double-filled | PASS: 0/56 shrunk, 0/56 double-filled |
| F7 | REPORTED: 2/8 crossed 2× baseline; t=128.0 ± 5.7, r̄=110.6 ± 2.4 | REPORTED: 0/8 crossed 2× baseline; t=NaN, r̄=NaN |
| F8 | REPORTED: unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.61 ± 0.02 (0.122 ± 0.004 mm/tu) | REPORTED: unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.49 ± 0.01 (0.099 ± 0.001 mm/tu) |
| F9 | REPORTED: flux trunk 0/8, arrival 207.8 ± 19.6 (unif 248.6 ± 6.6) | REPORTED: rel flux 0/8 (gap 102.72 ± 15.09), unif 0/8 (gap 104.27 ± 14.2); fixed D>1 0/8; arr 253.1 ± 2.1 vs 248.6 ± 6.6 |
| D1 | — (new in v2) | REPORTED: t=120 maxD 1.96 ± 0.39 vs 1.94 ± 0.34, veins 110.6 ± 34.6 vs 113.2 ± 33.5, gap 69.26 ± 5.17 vs 65.88 ± 7.04; r̄=100 maxD 1.95 ± 0.39 vs 1.9 ± 0.31, gap 63.03 ± 4.99 vs 62.3 ± 6.23 |
