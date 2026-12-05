# FrontVein Shell Diagnostic Report (Task 083)

- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, `fill = 308.0`, `Q0 = 1.0`, stop at `r̄ ≥ 100.0`)
- **Seeds:** 9–16 (`16` total runs: `flux`, `uniform`)
- **Wall-clock time:** 138.9 s
- **Shell boundaries:** `[2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0]` cells from nearest frontier node (judged on the `12` boundaries `b ≥ 5.0`)

## Declared Criteria

Per-boundary medians over the 8 seeds; ratio = `median(flux) / median(uniform)`; judged on the 12 boundaries `b ≥ 5.0`:
- **PARALLEL SUPPORTED** if, at ≥ 8 of 12 boundaries, `N_part ratio ≥ 1.5` AND `S_net ratio ∈ [0.9, 1.1]`.
- **CONCENTRATION SUPPORTED** if, at ≥ 8 of 12 boundaries, ALL hold: `N_part ratio ≤ 0.8`, `gini(flux) > gini(uniform)`, `mean_q ratio ∈ [0.8, 1.25]`, and `median_q ratio ≤ 0.7`.
- **RECIRCULATION FLAGGED** if, at ≥ 6 of 12 boundaries, `median(flux recirc) > 1.5` AND `recirc ratio > 1.3`.
- If neither PARALLEL nor CONCENTRATION is supported: **MIXED / INCONCLUSIVE**.

## Verdicts

- **Primary verdict:** **MIXED / INCONCLUSIVE**
- **PARALLEL:** **NOT SUPPORTED** (`5/12` boundaries met)
- **CONCENTRATION:** **NOT SUPPORTED** (`0/12` boundaries met)
- **RECIRCULATION:** **NOT FLAGGED** (`0/12` boundaries met)

## Conservation Check (`S_net`) and Near-Rim Pressure Gradient (`b = 2.5`)

- **Flux `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Uniform `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Pressure gradient `dp_per_L` at `b = 2.5` (medians):** flux = `0.062842`, uniform = `0.056773` (ratio = `1.1069`)

## Per-Boundary Medians, Ratios, and Mann–Whitney p-values

### Flow Distribution (`N_part`, `gini`, `mean_q`, `median_q`, `recirc`)

| b | Flux N_part | Unif N_part | N_part ratio | p (N_part F>U) | Flux gini | Unif gini | p (gini F>U) | Flux mean_q | Unif mean_q | mean_q ratio | Flux med_q | Unif med_q | med_q ratio | Flux recirc | Unif recirc | recirc ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 305.74 | 299.94 | 1.019 | 0.252681 | 0.3983 | 0.4084 | 0.882751 | 0.002159 | 0.002916 | 0.741 | 0.001799 | 0.002366 | 0.76 | 1.0143 | 1.4378 | 0.705 |
| 5 | 268.52 | 254.93 | 1.053 | 0.065190 | 0.4312 | 0.4448 | 0.779099 | 0.002219 | 0.002557 | 0.868 | 0.001756 | 0.002009 | 0.874 | 1.0163 | 1.1902 | 0.854 |
| 10 | 232.8 | 161.06 | 1.445 | 0.002331 | 0.4669 | 0.5296 | 0.989666 | 0.002375 | 0.002458 | 0.966 | 0.001801 | 0.001504 | 1.198 | 1.0054 | 1.0275 | 0.979 |
| 15 | 165.97 | 95.8 | 1.732 | 0.000544 | 0.5457 | 0.6365 | 0.999456 | 0.002558 | 0.002582 | 0.99 | 0.001583 | 0.001224 | 1.294 | 1.0022 | 1.0097 | 0.993 |
| 20 | 128.6 | 77.66 | 1.656 | 7.770e-05 | 0.6209 | 0.6981 | 0.999845 | 0.002725 | 0.002772 | 0.983 | 0.001341 | 0.000959 | 1.398 | 1.0014 | 1.0031 | 0.998 |
| 25 | 87.04 | 51.54 | 1.689 | 0.000544 | 0.6939 | 0.7685 | 0.999845 | 0.002908 | 0.002939 | 0.99 | 0.001011 | 0.000639 | 1.582 | 1.0006 | 1.0019 | 0.999 |
| 30 | 61.53 | 30.74 | 2.001 | 0.002331 | 0.7445 | 0.8227 | 0.999456 | 0.003113 | 0.003212 | 0.969 | 0.000711 | 0.000444 | 1.602 | 1.0005 | 1.0006 | 1.0 |
| 35 | 44.96 | 24.99 | 1.799 | 0.007382 | 0.7949 | 0.8524 | 0.999068 | 0.003391 | 0.003486 | 0.973 | 0.000442 | 0.000285 | 1.552 | 1.0001 | 1.0002 | 1.0 |
| 40 | 32.4 | 21.88 | 1.481 | 0.007382 | 0.8332 | 0.8728 | 0.999456 | 0.003604 | 0.003834 | 0.94 | 0.000259 | 0.000176 | 1.473 | 1.0001 | 1.0002 | 1.0 |
| 45 | 23.3 | 18.18 | 1.281 | 0.032479 | 0.856 | 0.8905 | 0.989666 | 0.004124 | 0.004247 | 0.971 | 0.000148 | 0.000137 | 1.082 | 1.0001 | 1.0001 | 1.0 |
| 50 | 17.94 | 15.28 | 1.174 | 0.164103 | 0.8836 | 0.9012 | 0.975058 | 0.004579 | 0.00489 | 0.936 | 9.2e-5 | 8.4e-5 | 1.092 | 1.0001 | 1.0001 | 1.0 |
| 55 | 14.98 | 14.01 | 1.069 | 0.399223 | 0.9003 | 0.9007 | 0.779099 | 0.005209 | 0.005495 | 0.948 | 3.5e-5 | 5.2e-5 | 0.68 | 1.0 | 1.0 | 1.0 |
| 60 | 12.49 | 12.8 | 0.976 | 0.779099 | 0.9123 | 0.9122 | 0.639549 | 0.005832 | 0.005958 | 0.979 | 1.9e-5 | 2.6e-5 | 0.734 | 1.0 | 1.0 | 1.0 |

### Shell Counts, Conservation (`S_net`, `S_abs`), and Pressure Gradient (`dp_per_L`)

| b | Flux N_cross | Unif N_cross | Flux N_carry | Unif N_carry | Flux S_net | Unif S_net | S_net ratio | Flux S_abs | Unif S_abs | Flux dp_per_L | Unif dp_per_L |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 469.5 | 486.0 | 0.0 | 7.0 | 1.0 | 1.0 | 1.0 | 1.0143 | 1.4378 | 0.062842 | 0.056773 |
| 5 | 461.5 | 463.5 | 0.5 | 6.5 | 1.0 | 1.0 | 1.0 | 1.0163 | 1.1902 | 0.125713 | 0.109329 |
| 10 | 423.5 | 420.0 | 4.0 | 9.5 | 1.0 | 1.0 | 1.0 | 1.0054 | 1.0275 | 0.351652 | 0.295748 |
| 15 | 392.0 | 392.0 | 13.5 | 16.5 | 1.0 | 1.0 | 1.0 | 1.0022 | 1.0097 | 0.51901 | 0.45288 |
| 20 | 367.5 | 363.0 | 18.0 | 20.0 | 1.0 | 1.0 | 1.0 | 1.0014 | 1.0031 | 0.565797 | 0.518887 |
| 25 | 344.0 | 341.0 | 23.0 | 22.5 | 1.0 | 1.0 | 1.0 | 1.0006 | 1.0019 | 0.561379 | 0.504995 |
| 30 | 321.5 | 311.5 | 25.5 | 22.0 | 1.0 | 1.0 | 1.0 | 1.0005 | 1.0006 | 0.533674 | 0.474486 |
| 35 | 295.0 | 287.0 | 25.5 | 21.5 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0002 | 0.499466 | 0.446306 |
| 40 | 277.5 | 261.5 | 26.0 | 24.5 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0002 | 0.464133 | 0.417902 |
| 45 | 242.5 | 235.5 | 26.5 | 21.5 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0001 | 0.426837 | 0.400104 |
| 50 | 218.5 | 204.5 | 24.5 | 20.0 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0001 | 0.41496 | 0.378194 |
| 55 | 192.0 | 182.0 | 21.5 | 19.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 0.373549 | 0.362244 |
| 60 | 171.5 | 168.0 | 18.0 | 17.5 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 0.348584 | 0.332872 |

## T084 Radial D profile

### Declared Criteria

- Per run: `L = 1 / slope` from OLS fit of `ln(D_p90)` vs `b` over `b ∈ [5.0, 10.0, 15.0, 20.0, 25.0, 30.0]` (`L = Inf` if slope ≤ 0); `b*` = smallest `b` where `D_p90 ≥ 0.1·maxD` (linearly interpolated, `60` if unreached); `R_band` = median over `b ∈ [10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0]` of `run N_part / median uniform N_part(b)`.
- Across seeds (medians): `Δb_obs = bstar_flux − bstar_unif`, `R_med = median(flux R_band)`, `Δb_pred = L_unif · 1.3 · ln(R_med)`.
- **METRIC MISMATCH** if `Δb_obs ≤ 3.0` cells (report both `Δb_obs` and `Δgap_obs`).
- **SPREADING SUFFICIENT** if `Δb_pred ≥ 0.75 · Δb_obs` AND `L_unif ≥ 15.0` cells.
- **SPREADING INSUFFICIENT** if `Δb_pred ≤ 0.5 · Δb_obs` OR `L_unif ≤ 10.0` cells.
- Otherwise **INCONCLUSIVE**.

### Per-Boundary Conductance Profile (`D_med`, `D_p90`, `D_max`, `N_thick`)

| b | Flux D_med | Unif D_med | Flux D_p90 | Unif D_p90 | Flux D_max | Unif D_max | Flux N_thick | Unif N_thick |
|---|---|---|---|---|---|---|---|---|
| 2.5 | 0.0362 | 0.03821 | 0.07318 | 0.07126 | 0.0985 | 0.0979 | 0.0 | 0.0 |
| 5 | 0.01721 | 0.01818 | 0.04621 | 0.0394 | 0.0918 | 0.0944 | 0.0 | 0.0 |
| 10 | 0.00531 | 0.00533 | 0.01644 | 0.01349 | 0.0373 | 0.036 | 0.0 | 0.0 |
| 15 | 0.00289 | 0.00247 | 0.01086 | 0.00922 | 0.0301 | 0.0784 | 0.0 | 0.0 |
| 20 | 0.00214 | 0.00159 | 0.01073 | 0.01017 | 0.0414 | 0.0947 | 0.0 | 0.0 |
| 25 | 0.00162 | 0.001 | 0.01167 | 0.01128 | 0.058 | 0.1469 | 0.0 | 0.0 |
| 30 | 0.00118 | 0.00074 | 0.01276 | 0.01185 | 0.097 | 0.2563 | 0.0 | 0.5 |
| 35 | 0.00074 | 0.0005 | 0.01505 | 0.01239 | 0.1525 | 0.28 | 0.5 | 1.5 |
| 40 | 0.0005 | 0.00032 | 0.01718 | 0.01707 | 0.1929 | 0.2933 | 0.5 | 2.0 |
| 45 | 0.00027 | 0.00026 | 0.01978 | 0.01508 | 0.2795 | 0.4125 | 1.5 | 2.0 |
| 50 | 0.00019 | 0.00017 | 0.02277 | 0.01807 | 0.4242 | 0.5351 | 2.0 | 3.0 |
| 55 | 8.0e-5 | 0.00012 | 0.02529 | 0.02239 | 0.5043 | 0.5354 | 2.5 | 4.0 |
| 60 | 4.0e-5 | 5.0e-5 | 0.02343 | 0.0273 | 0.6388 | 0.588 | 3.0 | 5.0 |

### Per-Run Summary (`L`, `b*`, `R_band`, `trunk_gap`)

| Seed | Mode | maxD | L (cells) | b* (cells) | b* unreached | R_band | trunk_gap (cells) |
|---|---|---|---|---|---|---|---|
| 9 | flux | 1.5398 | Inf | 60.0 | true | 1.821 | 38.03 |
| 9 | uniform | 1.5929 | Inf | 60.0 | true | 0.962 | 25.69 |
| 10 | flux | 3.9707 | Inf | 60.0 | true | 1.655 | 57.43 |
| 10 | uniform | 2.6127 | Inf | 60.0 | true | 0.956 | 34.84 |
| 11 | flux | 2.0473 | Inf | 60.0 | true | 1.835 | 47.01 |
| 11 | uniform | 2.267 | Inf | 60.0 | true | 1.211 | 44.92 |
| 12 | flux | 2.1559 | Inf | 60.0 | true | 1.439 | 40.98 |
| 12 | uniform | 1.5661 | Inf | 60.0 | true | 0.966 | 25.43 |
| 13 | flux | 1.3019 | Inf | 60.0 | true | 1.677 | 33.71 |
| 13 | uniform | 1.411 | Inf | 60.0 | true | 0.746 | 21.4 |
| 14 | flux | 1.5521 | Inf | 60.0 | true | 1.349 | 32.72 |
| 14 | uniform | 1.5261 | Inf | 60.0 | true | 1.119 | 32.02 |
| 15 | flux | 1.4548 | Inf | 60.0 | true | 1.462 | 32.01 |
| 15 | uniform | 1.2943 | Inf | 60.0 | true | 0.898 | 27.36 |
| 16 | flux | 1.296 | Inf | 60.0 | true | 1.726 | 40.19 |
| 16 | uniform | 1.6564 | Inf | 60.0 | true | 1.668 | 37.1 |

### Medians and Verdict

- **Decay length `L` (medians):** `L_flux = Inf` cells (`8/8` non-positive slope), `L_unif = Inf` cells (`8/8` non-positive slope)
- **Threshold crossing `b*` (medians):** `bstar_flux = 60.0` cells (`8/8` unreached), `bstar_unif = 60.0` cells (`8/8` unreached) → **`Δb_obs = 0.0` cells**
- **Cross-check `trunk_reach` (`rel = 0.1`) gap (medians):** flux = `39.11`, uniform = `29.69` → **`Δgap_obs = 9.42` cells**
- **Spreading prediction:** `R_med = 1.6664`, `Δb_pred = L_unif · 1.3 · ln(R_med) = Inf` cells (ratio `Δb_pred / Δb_obs = NaN`)
- **T084 Verdict:** **METRIC MISMATCH**

## T084b Trunk radial test

### Declared Criteria

- Per run: `bT` = smallest `b ≥ 10` where `D_max(b) ≥ 0.1·maxD` (linearly interpolated from the previous boundary; `60` if unreached); `LT = 1 / slope` from OLS fit of `ln(D_max)` vs `b` over `b ∈ [15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0]` (`Inf` if slope ≤ 0); `R_T` = median over `b ∈ [25.0, 30.0, 35.0, 40.0]` of `run N_part / median uniform N_part(b)`.
- Across seeds (medians): `ΔbT_obs = median(bT_flux) − median(bT_unif)`, `ΔbT_pred = LT_unif · 1.3 · ln(median R_T,flux) + LT_unif · ln(median maxD_flux / median maxD_unif)`.
- **SPREADING SUFFICIENT** if `0.75 ≤ ΔbT_pred / ΔbT_obs ≤ 1.33` AND `ΔbT_obs ≥ 5.0` cells.
- **SPREADING INSUFFICIENT** if `ΔbT_pred / ΔbT_obs ≤ 0.5` AND `ΔbT_obs ≥ 5.0` cells.
- **NO RADIAL GAP** if `ΔbT_obs < 5.0` cells.
- Otherwise **INCONCLUSIVE**.

### Per-Run Summary (`bT`, `LT`, `R_T`, `maxD`)

| Seed | Mode | maxD | bT (cells) | bT unreached | LT (cells) | LT non-pos | R_T | trunk_gap (cells) |
|---|---|---|---|---|---|---|---|---|
| 9 | flux | 1.5398 | 38.86 | false | 13.33 | false | 2.106 | 38.03 |
| 9 | uniform | 1.5929 | 24.21 | false | 14.24 | false | 0.934 | 25.69 |
| 10 | flux | 3.9707 | 49.33 | false | 14.27 | false | 1.763 | 57.43 |
| 10 | uniform | 2.6127 | 32.57 | false | 30.03 | false | 0.972 | 34.84 |
| 11 | flux | 2.0473 | 45.16 | false | 12.6 | false | 1.868 | 47.01 |
| 11 | uniform | 2.267 | 40.51 | false | 18.33 | false | 1.255 | 44.92 |
| 12 | flux | 2.1559 | 41.05 | false | 13.7 | false | 1.623 | 40.98 |
| 12 | uniform | 1.5661 | 26.15 | false | 15.04 | false | 0.966 | 25.43 |
| 13 | flux | 1.3019 | 33.52 | false | 11.84 | false | 1.735 | 33.71 |
| 13 | uniform | 1.411 | 18.89 | false | 15.61 | false | 0.746 | 21.4 |
| 14 | flux | 1.5521 | 32.18 | false | 13.68 | false | 1.436 | 32.72 |
| 14 | uniform | 1.5261 | 32.79 | false | 16.41 | false | 1.102 | 32.02 |
| 15 | flux | 1.4548 | 30.87 | false | 9.64 | false | 1.402 | 32.01 |
| 15 | uniform | 1.2943 | 20.61 | false | 15.34 | false | 0.853 | 27.36 |
| 16 | flux | 1.296 | 32.09 | false | 16.72 | false | 2.0 | 40.19 |
| 16 | uniform | 1.6564 | 38.62 | false | 18.43 | false | 1.778 | 37.1 |

### Medians and Verdict

- **Radial crossing `bT` (medians):** `bT_flux = 36.19` cells (`0/8` unreached), `bT_unif = 29.36` cells (`0/8` unreached) → **`ΔbT_obs = 6.83` cells**
- **Growth length `LT` (medians):** `LT_flux = 13.5` cells (`0/8` non-positive), `LT_unif = 16.01` cells (`0/8` non-positive)
- **Band ratio & `maxD` medians:** `R_T,flux = 1.749`, `maxD_flux = 1.5459`, `maxD_unif = 1.5795`
- **Predicted shift:** `ΔbT_pred = 11.64 (spreading) + -0.34 (maxD ratio) = 11.29` cells
- **Prediction / observation ratio:** `ΔbT_pred / ΔbT_obs = 1.654`
- **T084b Verdict:** **INCONCLUSIVE**

### Per-Ring `D_max` Ratio vs `R(b)^(-1.3)` (`b ≥ 10`)

| b | Flux D_max | Unif D_max | D_max ratio (F/U) | R(b) = N_part ratio | Predicted R(b)^(-1.3) |
|---|---|---|---|---|---|
| 10 | 0.0373 | 0.036 | 1.036 | 1.445 | 0.619 |
| 15 | 0.0301 | 0.0784 | 0.384 | 1.732 | 0.489 |
| 20 | 0.0414 | 0.0947 | 0.438 | 1.656 | 0.519 |
| 25 | 0.058 | 0.1469 | 0.395 | 1.689 | 0.506 |
| 30 | 0.097 | 0.2563 | 0.379 | 2.001 | 0.406 |
| 35 | 0.1525 | 0.28 | 0.544 | 1.799 | 0.466 |
| 40 | 0.1929 | 0.2933 | 0.658 | 1.481 | 0.6 |
| 45 | 0.2795 | 0.4125 | 0.678 | 1.281 | 0.724 |
| 50 | 0.4242 | 0.5351 | 0.793 | 1.174 | 0.812 |
| 55 | 0.5043 | 0.5354 | 0.942 | 1.069 | 0.917 |
| 60 | 0.6388 | 0.588 | 1.087 | 0.976 | 1.032 |
