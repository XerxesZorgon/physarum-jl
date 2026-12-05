# FrontVein Fidelity Report v2 (Milestone M15)

- **M15 measurement changes over v1:** (1) main vein = hydraulic `least_resistance_path` (edge cost `L/D`), with widest path `main_vein_path` reported alongside; (2) F2 and F9 use relative thick-vein threshold `D ≥ 0.1·max D` (`thick_mask`, `trunk_reach`), with fixed `D > 1.0` reported alongside; (3) F3 completes the arrival path to the target by its straight-line remainder and adds a 20-tu post-arrival settle phase (body fixed, target node as only sink, REPORTED); (4) F4 reports `r(θ)` std at `r̄ = 60, 80, 100, 120` (pass rule at 100 only); (5) F5 redesigned to `fill × 2` (`616`) at fixed `Q0 = 1.0` (front twice as fast, same vein flux; Schenz Fig. 7 analogue) with one-sided MW `p < 0.05`, keeping v1's `Q0 × 2, fill ÷ 2` as `F5b` (REPORTED); (6) new `D1` diagnostic (REPORTED) comparing flux vs uniform at matched `t = 40, 80, 120` and matched `r̄ = 60, 100`. No model dynamics or parameters were modified.
- **Model build:** Task 077a dynamics + Task 079 Observe v2 (`least_resistance_path`, `thick_mask`, `trunk_reach`).
- **Seeds:** 1–8 (`56` total runs across 7 cases; per-run outputs under `v2/<case>/seed_<k>/`)
- **Wall-clock time:** 1180.7 s
- **R\*:** 100 cells (centre), 150 cells (corner)
- **Unexpected stops / stalls:** 0

| Check | Measured | Criterion | Status |
|---|---|---|---|
| F1 | 8/8 pass; holes 0.62 ± 0.74 | 1 component and holes ≤ 2 at R*=100 (all seeds) | PASS |
| F2 | rel 0/8 pass (cr 0.0 ± 0.0, gap 38.89 ± 6.05, rim 0/8); fixed D>1 0/8 (tip 73.08 ± 12.66) | relative thick veins (D ≥ 0.1·max D): cycle rank ≤ 2 and trunk_reach gap ≤ 10 at R*=100 (all seeds) | FAIL |
| F3 | arrival LR 1.0907 ± 0.0119 (widest 1.0942 ± 0.0184, cl 1.23); settle 1.0929 ± 0.0181 (veins 120.9 ± 10.6) | at-arrival least-resistance path completed to target / Euclidean geodesic = 1.06 ± 0.03, below centre-line ratio 1.230 | FAIL |
| F4 | r̄=100: flux 7.6 ± 0.83 vs unif 3.89 ± 0.52, ratio 1.96, p=8.0e-5; r̄=60/80 ratios 0.44/0.83; r̄=120 flux 0/8 before wall | flux/unif r(θ) std ≥ 1.5 and one-sided MW p < 0.01 at r̄=100 (all four radii 60/80/100/120 reported) | PASS |
| F5 | base 38.89 ± 6.05 vs fill×2 73.55 ± 5.34 (Δ=34.66, increased, one-sided p=8.0e-5) | fill × 2 at fixed Q0=1 increases relative trunk gap at R*=100, one-sided MW p < 0.05 | PASS |
| F5b | base 38.89 ± 6.05 vs Q0×2/fill÷2 31.79 ± 4.41 (Δ=-7.1, decreased, p_two=0.0207) | REPORTED: v1 design (Q0=2, fill=154) with relative trunk gap at R*=100 | REPORTED |
| F6 | 0/56 shrunk, 0/56 double-filled | body never shrinks, no cell filled twice | PASS |
| F7 | 2/8 crossed 2× baseline; t=128.0 ± 5.7, r̄=110.6 ± 2.4 | REPORTED: first t, r̄ with r_std/r̄ > 2× isotropic baseline | REPORTED |
| F8 | unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.61 ± 0.02 (0.122 ± 0.004 mm/tu) | REPORTED: middle-half front speed (1 cell = 0.2 mm) | REPORTED |
| F9 | rel flux 0/8 (gap 62.11 ± 5.93), unif 0/8 (gap 49.48 ± 8.58); fixed D>1 0/8; arr 207.8 ± 19.6 vs 248.6 ± 6.6 | REPORTED: corner relative trunk reach toward (235,235) ±22.5° at R*=150, arrival t | REPORTED |
| D1 | t=120 maxD 2.16 ± 0.37 vs 1.41 ± 0.29, veins 80.6 ± 23.1 vs 130.1 ± 20.8, gap 36.44 ± 5.69 vs 19.79 ± 4.89; r̄=100 maxD 1.76 ± 0.51 vs 1.41 ± 0.26, gap 38.89 ± 6.05 vs 24.42 ± 6.42 | REPORTED: flux vs uniform at matched t=40/80/120 and r̄=60/100 (max D, thick veins, trunk gap) | REPORTED |

## Per-Check Notes

- **F1 (Contiguous sheet):** Centre flux at R* = 100: 8/8 seeds passed (components = [1, 1, 1, 1, 1, 1, 1, 1], holes = [0, 1, 1, 2, 0, 1, 0, 0], mean 0.62 ± 0.74).
- **F2 (Tree coarsening and trunks):** Centre flux at R* = 100 with relative threshold `D ≥ 0.1·max D` (mean max D = 1.76 ± 0.51): 0/8 passed; thick veins = 80.38 ± 20.85, cycle rank = 0.0 ± 0.0, `trunk_reach` gap = 38.89 ± 6.05 cells (within 10 cells of rim in 0/8 seeds). Fixed `D > 1.0` alongside: 0/8 passed; thick veins = 8.88 ± 4.82, cycle rank = 0.0 ± 0.0, tip-to-rim = 73.08 ± 12.66 cells (rim 0/8).
- **F3 (U-corridor centre-in-centre + settle):** At arrival (stop `:far` within 5 cells of target; endpoint remainder = 7.24 ± 1.1 cells), the completed `least_resistance_path` length is 222.56 ± 2.44 cells → ratio to exact Euclidean geodesic (204.0481) = **1.0907 ± 0.0119** (centre-line ratio = 1.23; Dijkstra denominator ratio = 1.0452 ± 0.0114). Secondary `main_vein_path` (widest) completed ratio = 1.0942 ± 0.0184 (uncompleted raw = 1.0587 ± 0.0202). Arrival lateral offsets of LR path (signed + toward inner wall; mean |offset| in parentheses): left arm 4.73 ± 1.4 (4.83), right arm 4.39 ± 1.77 (4.83), bend 8.75 ± 0.99 (8.75) cells; arrival thick veins (rel 0.1) = 142.9 ± 88.6. **Settle phase (REPORTED; 20 tu = 200 steps, body fixed, target node as only sink; ok 8/8):** completed LR ratio = **1.0929 ± 0.0181** (widest = 1.091 ± 0.0135); settled lateral offsets: left arm 4.73 ± 1.4 (4.83), right arm 4.4 ± 1.77 (4.84), bend 8.32 ± 1.43 (8.33) cells; thick veins after settling = 120.9 ± 10.6 (rel 0.1; cycle rank 3.0 ± 2.0, max D 5.54 ± 0.48, fixed D>1 = 64.0 ± 7.7).
- **F4 (Coupling creates lobes):** Stage profile across radii — r̄=60: flux 1.35 ± 0.19 (n=8/8) vs unif 3.03 ± 0.54 (n=8/8), ratio=0.444, p=1.0; r̄=80: flux 2.78 ± 0.62 (n=8/8) vs unif 3.36 ± 0.46 (n=8/8), ratio=0.826, p=0.967521; r̄=100: flux 7.6 ± 0.83 (n=8/8) vs unif 3.89 ± 0.52 (n=8/8), ratio=1.955, p=7.8e-5; r̄=120: flux NaN (n=0/8) vs unif 4.08 ± 0.7 (n=8/8), ratio=NaN, p=NaN. Pass criterion evaluated at r̄ = 100 only. Note: centre-flux hits `:wall` at final r̄ = 113.7 ± 3.56 cells (t = 135.9 ± 8.7, final r_std = 15.31 ± 2.2 cells) before r̄ reaches 120, whereas uniform runs to t = 198.0 ± 7.1.
- **F5 (Front speed vs vein lag — redesigned):** Baseline (`Q0 = 1.0, fill = 308.0`) vs fast front (`Q0 = 1.0, fill = 616.0`, front twice as fast with vein flux fixed; Schenz Fig. 7 analogue). At R* = 100, relative `trunk_reach` gap was 38.89 ± 6.05 cells (baseline) vs 73.55 ± 5.34 cells (fill×2): Δ = 34.66 cells (increased), one-sided MW (fast > base) p = 7.8e-5 (two-sided p = 0.000155). Fixed D>1 tip-to-rim alongside: baseline 73.08 ± 12.66 vs fill×2 94.06 ± 1.34 cells.
- **F5b (v1 design with new metric — REPORTED):** Baseline (`Q0 = 1.0, fill = 308.0`) vs v1 design (`Q0 = 2.0, fill = 154.0`, area rate fixed at 308 cells/tu, vein flux doubled). At R* = 100, relative `trunk_reach` gap was 38.89 ± 6.05 cells (baseline) vs 31.79 ± 4.41 cells (Q0×2/fill÷2): Δ = -7.1 cells (decreased), two-sided MW p = 0.020668 (one-sided > p = 0.992618). Fixed D>1 tip-to-rim alongside: baseline 73.08 ± 12.66 vs Q0×2/fill÷2 50.33 ± 7.68 cells.
- **F6 (No re-invasion):** Checked every step across all 56 runs (7 cases × 8 seeds): 0 runs shrank, 0 runs filled any cell twice.
- **F7 (Isotropic → digitated):** Baseline defined as mean(r_std / r̄) over recorded frames with 10 ≤ r̄ ≤ 20 cells (baseline = 0.0817 ± 0.0232). 2/8 centre-flux seeds exceeded 2× baseline before hitting the wall, first at t = 128.0 ± 5.66, r̄ = 110.65 ± 2.38 cells.
- **F8 (Front speed calibration):** Middle-half (25–75% of run time) OLS slope of r̄ vs t: uniform = 0.506 ± 0.008 cells/tu = 0.1013 ± 0.0017 mm/tu; flux = 0.608 ± 0.021 cells/tu = 0.1217 ± 0.0042 mm/tu (at 1 cell = 0.2 mm).
- **F9 (Corner layout — REPORTED):** At R* = 150 (0–90° quadrant profile), sector toward (235, 235) ±22.5°: relative threshold (`D ≥ 0.1·max D`, `trunk_reach` over sector frontier) reached within 10 cells of the rim in 0/8 flux seeds (sector gap 62.11 ± 5.93 cells) vs 0/8 uniform seeds (sector gap 49.48 ± 8.58 cells). Fixed `D > 1.0` alongside: flux 0/8 vs uniform 0/8. Arrival time within 5 cells of (235, 235): flux 207.76 ± 19.61 vs uniform 248.59 ± 6.64. Quadrant r(θ) std at R*: flux 11.73 ± 4.44 vs uniform 3.01 ± 0.83 cells.
- **D1 (Matched-time & matched-radius flux vs uniform diagnostic — REPORTED):** Compares `max D`, relative thick-vein count (`D ≥ 0.1·max D`), and relative `trunk_reach` gap between `centre_flux` and `centre_uniform` to test whether uniform's thicker trunks in the demo were real or a runtime artefact (uniform runs to t ≈ 198.0 vs flux t ≈ 135.9).

| Slice | Flux max D | Unif max D | Flux thick veins | Unif thick veins | Flux trunk gap | Unif trunk gap | Context |
|---|---|---|---|---|---|---|---|
| t = 40 | 1.44 ± 0.44 | 1.37 ± 0.32 | 33.0 ± 11.8 | 34.8 ± 11.7 | 41.66 ± 3.11 | 38.93 ± 2.98 | r̄ flux 62.1 ± 0.0 vs unif 61.9 ± 0.0 |
| t = 80 | 1.53 ± 0.58 | 1.43 ± 0.36 | 64.9 ± 20.2 | 84.0 ± 52.5 | 44.43 ± 6.97 | 36.14 ± 6.67 | r̄ flux 87.9 ± 0.1 vs unif 87.8 ± 0.0 |
| t = 120 | 2.16 ± 0.37 | 1.41 ± 0.29 | 80.6 ± 23.1 | 130.1 ± 20.8 | 36.44 ± 5.69 | 19.79 ± 4.89 | r̄ flux 107.2 ± 0.1 vs unif 107.7 ± 0.1 |
| r̄ = 60 | 1.44 ± 0.43 | 1.37 ± 0.31 | 32.2 ± 11.5 | 34.2 ± 11.7 | 41.22 ± 2.09 | 38.11 ± 2.27 | t flux 38.0 ± 0.0 vs unif 38.0 ± 0.0 |
| r̄ = 100 | 1.76 ± 0.51 | 1.41 ± 0.26 | 80.4 ± 20.8 | 109.1 ± 18.4 | 38.89 ± 6.05 | 24.42 ± 6.42 | t flux 104.0 ± 0.0 vs unif 104.0 ± 0.0 |

## Changes from v1

| Check | v1 (M14) | v2 (M15) |
|---|---|---|
| F1 | PASS: 8/8 pass; holes 0.62 ± 0.74 | PASS: 8/8 pass; holes 0.62 ± 0.74 |
| F2 | FAIL: 0/8 pass; cycle rank 0.0 ± 0.0, rim 0/8 | FAIL: rel 0/8 pass (cr 0.0 ± 0.0, gap 38.89 ± 6.05, rim 0/8); fixed D>1 0/8 (tip 73.08 ± 12.66) |
| F3 | PASS: eucl 1.0587 ± 0.0202 (cl 1.23); dijk 1.0145 ± 0.0193 (cl 1.179) | FAIL: arrival LR 1.0907 ± 0.0119 (widest 1.0942 ± 0.0184, cl 1.23); settle 1.0929 ± 0.0181 (veins 120.9 ± 10.6) |
| F4 | PASS: flux 7.6 ± 0.83 vs unif 3.89 ± 0.52; ratio 1.96, p=8.0e-5 | PASS: r̄=100: flux 7.6 ± 0.83 vs unif 3.89 ± 0.52, ratio 1.96, p=8.0e-5; r̄=60/80 ratios 0.44/0.83; r̄=120 flux 0/8 before wall |
| F5 | FAIL: base 73.08 ± 12.66 vs fast 50.33 ± 7.68 (Δ=-22.75, decreased, p=0.003) | PASS: base 38.89 ± 6.05 vs fill×2 73.55 ± 5.34 (Δ=34.66, increased, one-sided p=8.0e-5) |
| F5b | FAIL: base 73.08 ± 12.66 vs fast 50.33 ± 7.68 (Δ=-22.75, decreased, p=0.003) (v1 F5 design, fixed D>1) | REPORTED: base 38.89 ± 6.05 vs Q0×2/fill÷2 31.79 ± 4.41 (Δ=-7.1, decreased, p_two=0.0207) |
| F6 | PASS: 0/48 shrunk, 0/48 double-filled | PASS: 0/56 shrunk, 0/56 double-filled |
| F7 | REPORTED: 2/8 crossed 2× baseline; t=128.0 ± 5.7, r̄=110.6 ± 2.4 | REPORTED: 2/8 crossed 2× baseline; t=128.0 ± 5.7, r̄=110.6 ± 2.4 |
| F8 | REPORTED: unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.61 ± 0.02 (0.122 ± 0.004 mm/tu) | REPORTED: unif 0.51 ± 0.01 (0.101 ± 0.002 mm/tu); flux 0.61 ± 0.02 (0.122 ± 0.004 mm/tu) |
| F9 | REPORTED: flux trunk 0/8, arrival 207.8 ± 19.6 (unif 248.6 ± 6.6) | REPORTED: rel flux 0/8 (gap 62.11 ± 5.93), unif 0/8 (gap 49.48 ± 8.58); fixed D>1 0/8; arr 207.8 ± 19.6 vs 248.6 ± 6.6 |
| D1 | — (new in v2) | REPORTED: t=120 maxD 2.16 ± 0.37 vs 1.41 ± 0.29, veins 80.6 ± 23.1 vs 130.1 ± 20.8, gap 36.44 ± 5.69 vs 19.79 ± 4.89; r̄=100 maxD 1.76 ± 0.51 vs 1.41 ± 0.26, gap 38.89 ± 6.05 vs 24.42 ± 6.42 |
