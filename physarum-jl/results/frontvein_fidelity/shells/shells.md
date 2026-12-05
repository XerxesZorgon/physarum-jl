# FrontVein Shell Diagnostic Report (Task 083)

- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, `fill = 308.0`, `Q0 = 1.0`, stop at `r̄ ≥ 100.0`)
- **Seeds:** 1–8 (`16` total runs: `flux`, `uniform`)
- **Wall-clock time:** 134.8 s
- **Shell boundaries:** `[2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0]` cells from nearest frontier node (judged on the `12` boundaries `b ≥ 5.0`)

## Declared Criteria

Per-boundary medians over the 8 seeds; ratio = `median(flux) / median(uniform)`; judged on the 12 boundaries `b ≥ 5.0`:
- **PARALLEL SUPPORTED** if, at ≥ 8 of 12 boundaries, `N_part ratio ≥ 1.5` AND `S_net ratio ∈ [0.9, 1.1]`.
- **CONCENTRATION SUPPORTED** if, at ≥ 8 of 12 boundaries, ALL hold: `N_part ratio ≤ 0.8`, `gini(flux) > gini(uniform)`, `mean_q ratio ∈ [0.8, 1.25]`, and `median_q ratio ≤ 0.7`.
- **RECIRCULATION FLAGGED** if, at ≥ 6 of 12 boundaries, `median(flux recirc) > 1.5` AND `recirc ratio > 1.3`.
- If neither PARALLEL nor CONCENTRATION is supported: **MIXED / INCONCLUSIVE**.

## Verdicts

- **Primary verdict:** **MIXED / INCONCLUSIVE**
- **PARALLEL:** **NOT SUPPORTED** (`3/12` boundaries met)
- **CONCENTRATION:** **NOT SUPPORTED** (`0/12` boundaries met)
- **RECIRCULATION:** **NOT FLAGGED** (`0/12` boundaries met)

## Conservation Check (`S_net`) and Near-Rim Pressure Gradient (`b = 2.5`)

- **Flux `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Uniform `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Pressure gradient `dp_per_L` at `b = 2.5` (medians):** flux = `0.062775`, uniform = `0.055438` (ratio = `1.1324`)

## Per-Boundary Medians, Ratios, and Mann–Whitney p-values

### Flow Distribution (`N_part`, `gini`, `mean_q`, `median_q`, `recirc`)

| b | Flux N_part | Unif N_part | N_part ratio | p (N_part F>U) | Flux gini | Unif gini | p (gini F>U) | Flux mean_q | Unif mean_q | mean_q ratio | Flux med_q | Unif med_q | med_q ratio | Flux recirc | Unif recirc | recirc ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 303.21 | 303.63 | 0.999 | 0.600777 | 0.4066 | 0.4136 | 0.439239 | 0.00211 | 0.002964 | 0.712 | 0.001683 | 0.002438 | 0.691 | 1.0162 | 1.4724 | 0.69 |
| 5 | 271.4 | 274.49 | 0.989 | 0.808858 | 0.4303 | 0.4317 | 0.560761 | 0.00221 | 0.002526 | 0.875 | 0.001721 | 0.00201 | 0.856 | 1.0148 | 1.2173 | 0.834 |
| 10 | 228.59 | 177.42 | 1.288 | 0.000311 | 0.4835 | 0.5252 | 0.996503 | 0.002365 | 0.002437 | 0.97 | 0.001728 | 0.001544 | 1.119 | 1.0082 | 1.0327 | 0.976 |
| 15 | 174.48 | 119.24 | 1.463 | 0.000544 | 0.5471 | 0.6255 | 0.999456 | 0.002562 | 0.002513 | 1.02 | 0.001595 | 0.001254 | 1.272 | 1.0014 | 1.0127 | 0.989 |
| 20 | 132.98 | 73.71 | 1.804 | 0.000155 | 0.6111 | 0.6999 | 0.999922 | 0.002741 | 0.00281 | 0.975 | 0.001421 | 0.000935 | 1.519 | 1.0006 | 1.0038 | 0.997 |
| 25 | 87.87 | 53.23 | 1.651 | 7.770e-05 | 0.7014 | 0.77 | 1.000000 | 0.002897 | 0.002929 | 0.989 | 0.000936 | 0.000664 | 1.409 | 1.0005 | 1.0021 | 0.998 |
| 30 | 61.5 | 39.1 | 1.573 | 0.000155 | 0.7537 | 0.8105 | 0.999922 | 0.003123 | 0.003245 | 0.962 | 0.000632 | 0.000484 | 1.305 | 1.0007 | 1.001 | 1.0 |
| 35 | 40.57 | 28.67 | 1.415 | 0.000544 | 0.8014 | 0.8416 | 0.999689 | 0.003468 | 0.003426 | 1.012 | 0.000463 | 0.000294 | 1.575 | 1.0002 | 1.0004 | 1.0 |
| 40 | 30.83 | 22.72 | 1.357 | 0.032479 | 0.8303 | 0.861 | 0.985936 | 0.003782 | 0.003885 | 0.974 | 0.000253 | 0.000258 | 0.98 | 1.0003 | 1.0003 | 1.0 |
| 45 | 22.45 | 17.05 | 1.317 | 0.080264 | 0.8621 | 0.8935 | 0.989666 | 0.004092 | 0.004302 | 0.951 | 0.000141 | 9.7e-5 | 1.461 | 1.0002 | 1.0001 | 1.0 |
| 50 | 17.22 | 15.17 | 1.135 | 0.220901 | 0.8927 | 0.8964 | 0.882751 | 0.004547 | 0.004774 | 0.952 | 7.8e-5 | 7.2e-5 | 1.082 | 1.0001 | 1.0 | 1.0 |
| 55 | 13.42 | 13.64 | 0.984 | 0.713131 | 0.8966 | 0.8994 | 0.808858 | 0.005195 | 0.005541 | 0.938 | 6.0e-5 | 3.2e-5 | 1.873 | 1.0 | 1.0 | 1.0 |
| 60 | 11.92 | 11.7 | 1.019 | 0.713131 | 0.9059 | 0.9148 | 0.747319 | 0.006025 | 0.006252 | 0.964 | 1.9e-5 | 2.4e-5 | 0.794 | 1.0 | 1.0 | 1.0 |

### Shell Counts, Conservation (`S_net`, `S_abs`), and Pressure Gradient (`dp_per_L`)

| b | Flux N_cross | Unif N_cross | Flux N_carry | Unif N_carry | Flux S_net | Unif S_net | S_net ratio | Flux S_abs | Unif S_abs | Flux dp_per_L | Unif dp_per_L |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 482.0 | 492.5 | 0.5 | 9.5 | 1.0 | 1.0 | 1.0 | 1.0162 | 1.4724 | 0.062775 | 0.055438 |
| 5 | 460.0 | 472.5 | 1.0 | 4.5 | 1.0 | 1.0 | 1.0 | 1.0148 | 1.2173 | 0.128913 | 0.106629 |
| 10 | 427.5 | 425.5 | 4.0 | 10.5 | 1.0 | 1.0 | 1.0 | 1.0082 | 1.0327 | 0.345067 | 0.294217 |
| 15 | 391.0 | 407.5 | 11.0 | 17.0 | 1.0 | 1.0 | 1.0 | 1.0014 | 1.0127 | 0.513088 | 0.449142 |
| 20 | 365.0 | 357.5 | 20.5 | 21.0 | 1.0 | 1.0 | 1.0 | 1.0006 | 1.0038 | 0.569711 | 0.501803 |
| 25 | 345.5 | 342.0 | 26.0 | 23.5 | 1.0 | 1.0 | 1.0 | 1.0005 | 1.0021 | 0.560087 | 0.497173 |
| 30 | 320.5 | 308.5 | 25.0 | 23.5 | 1.0 | 1.0 | 1.0 | 1.0007 | 1.001 | 0.518403 | 0.490673 |
| 35 | 288.5 | 292.0 | 25.0 | 23.5 | 1.0 | 1.0 | 1.0 | 1.0002 | 1.0004 | 0.482218 | 0.453863 |
| 40 | 264.5 | 257.5 | 24.5 | 22.5 | 1.0 | 1.0 | 1.0 | 1.0003 | 1.0003 | 0.461332 | 0.425303 |
| 45 | 245.0 | 232.5 | 24.0 | 22.5 | 1.0 | 1.0 | 1.0 | 1.0002 | 1.0001 | 0.430469 | 0.397838 |
| 50 | 220.0 | 209.5 | 22.0 | 19.5 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0 | 0.393536 | 0.384813 |
| 55 | 192.5 | 180.5 | 22.0 | 19.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 0.382142 | 0.35765 |
| 60 | 166.0 | 160.0 | 20.0 | 18.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 0.34399 | 0.341777 |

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
| 2.5 | 0.03512 | 0.03789 | 0.07161 | 0.0728 | 0.0985 | 0.0986 | 0.0 | 0.0 |
| 5 | 0.01513 | 0.01906 | 0.04367 | 0.03967 | 0.0957 | 0.0948 | 0.0 | 0.0 |
| 10 | 0.00505 | 0.00558 | 0.01676 | 0.01314 | 0.04 | 0.0424 | 0.0 | 0.0 |
| 15 | 0.00291 | 0.00252 | 0.01158 | 0.00909 | 0.0312 | 0.0556 | 0.0 | 0.0 |
| 20 | 0.00222 | 0.00159 | 0.01069 | 0.01022 | 0.0375 | 0.1095 | 0.0 | 0.0 |
| 25 | 0.00153 | 0.00108 | 0.01168 | 0.01118 | 0.0584 | 0.1341 | 0.0 | 1.0 |
| 30 | 0.0011 | 0.00079 | 0.01394 | 0.01196 | 0.093 | 0.2215 | 0.0 | 2.0 |
| 35 | 0.00074 | 0.0005 | 0.01541 | 0.01297 | 0.1544 | 0.2663 | 0.0 | 2.5 |
| 40 | 0.00049 | 0.00046 | 0.01693 | 0.01401 | 0.2073 | 0.3127 | 1.0 | 4.0 |
| 45 | 0.00026 | 0.00018 | 0.01843 | 0.01806 | 0.3047 | 0.3986 | 2.5 | 4.0 |
| 50 | 0.00017 | 0.00015 | 0.01983 | 0.01792 | 0.4066 | 0.4742 | 3.5 | 5.0 |
| 55 | 0.00011 | 7.0e-5 | 0.02453 | 0.02208 | 0.4524 | 0.5405 | 3.5 | 6.0 |
| 60 | 5.0e-5 | 6.0e-5 | 0.02912 | 0.02482 | 0.5698 | 0.6464 | 4.5 | 6.0 |

### Per-Run Summary (`L`, `b*`, `R_band`, `trunk_gap`)

| Seed | Mode | maxD | L (cells) | b* (cells) | b* unreached | R_band | trunk_gap (cells) |
|---|---|---|---|---|---|---|---|
| 1 | flux | 1.5776 | Inf | 60.0 | true | 1.32 | 33.22 |
| 1 | uniform | 1.1882 | Inf | 60.0 | true | 0.971 | 20.89 |
| 2 | flux | 1.4006 | Inf | 60.0 | true | 1.145 | 33.91 |
| 2 | uniform | 1.4664 | Inf | 60.0 | true | 1.248 | 30.72 |
| 3 | flux | 2.2875 | Inf | 60.0 | true | 1.685 | 44.22 |
| 3 | uniform | 1.6867 | Inf | 60.0 | true | 1.206 | 34.22 |
| 4 | flux | 1.54 | Inf | 60.0 | true | 1.361 | 37.74 |
| 4 | uniform | 1.3211 | Inf | 60.0 | true | 1.013 | 26.29 |
| 5 | flux | 1.7071 | Inf | 60.0 | true | 1.583 | 38.72 |
| 5 | uniform | 1.1723 | Inf | 60.0 | true | 0.701 | 18.59 |
| 6 | flux | 2.799 | Inf | 60.0 | true | 1.584 | 49.24 |
| 6 | uniform | 1.8297 | Inf | 60.0 | true | 1.076 | 28.1 |
| 7 | flux | 1.3804 | Inf | 60.0 | true | 1.341 | 31.77 |
| 7 | uniform | 1.4898 | Inf | 60.0 | true | 0.739 | 20.88 |
| 8 | flux | 1.4056 | Inf | 60.0 | true | 1.766 | 42.3 |
| 8 | uniform | 1.1081 | Inf | 60.0 | true | 0.922 | 15.64 |

### Medians and Verdict

- **Decay length `L` (medians):** `L_flux = Inf` cells (`8/8` non-positive slope), `L_unif = Inf` cells (`8/8` non-positive slope)
- **Threshold crossing `b*` (medians):** `bstar_flux = 60.0` cells (`8/8` unreached), `bstar_unif = 60.0` cells (`8/8` unreached) → **`Δb_obs = 0.0` cells**
- **Cross-check `trunk_reach` (`rel = 0.1`) gap (medians):** flux = `38.23`, uniform = `23.59` → **`Δgap_obs = 14.64` cells**
- **Spreading prediction:** `R_med = 1.472`, `Δb_pred = L_unif · 1.3 · ln(R_med) = Inf` cells (ratio `Δb_pred / Δb_obs = NaN`)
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
| 1 | flux | 1.5776 | 33.63 | false | 11.82 | false | 1.416 | 33.22 |
| 1 | uniform | 1.1882 | 20.75 | false | 15.4 | false | 0.93 | 20.89 |
| 2 | flux | 1.4006 | 32.47 | false | 8.77 | false | 1.112 | 33.91 |
| 2 | uniform | 1.4664 | 30.75 | false | 12.14 | false | 1.194 | 30.72 |
| 3 | flux | 2.2875 | 44.52 | false | 13.77 | false | 1.685 | 44.22 |
| 3 | uniform | 1.6867 | 31.39 | false | 16.02 | false | 1.229 | 34.22 |
| 4 | flux | 1.54 | 36.42 | false | 12.45 | false | 1.361 | 37.74 |
| 4 | uniform | 1.3211 | 25.05 | false | 15.12 | false | 1.037 | 26.29 |
| 5 | flux | 1.7071 | 39.61 | false | 13.74 | false | 1.638 | 38.72 |
| 5 | uniform | 1.1723 | 17.11 | false | 14.9 | false | 0.663 | 18.59 |
| 6 | flux | 2.799 | 47.25 | false | 16.22 | false | 1.584 | 49.24 |
| 6 | uniform | 1.8297 | 28.29 | false | 16.51 | false | 1.046 | 28.1 |
| 7 | flux | 1.3804 | 30.85 | false | 11.49 | false | 1.301 | 31.77 |
| 7 | uniform | 1.4898 | 21.43 | false | 17.88 | false | 0.734 | 20.88 |
| 8 | flux | 1.4056 | 40.69 | false | 12.83 | false | 1.845 | 42.3 |
| 8 | uniform | 1.1081 | 18.63 | false | 17.4 | false | 0.932 | 15.64 |

### Medians and Verdict

- **Radial crossing `bT` (medians):** `bT_flux = 38.02` cells (`0/8` unreached), `bT_unif = 23.24` cells (`0/8` unreached) → **`ΔbT_obs = 14.78` cells**
- **Growth length `LT` (medians):** `LT_flux = 12.64` cells (`0/8` non-positive), `LT_unif = 15.71` cells (`0/8` non-positive)
- **Band ratio & `maxD` medians:** `R_T,flux = 1.5`, `maxD_flux = 1.5588`, `maxD_unif = 1.3937`
- **Predicted shift:** `ΔbT_pred = 8.28 (spreading) + 1.76 (maxD ratio) = 10.04` cells
- **Prediction / observation ratio:** `ΔbT_pred / ΔbT_obs = 0.68`
- **T084b Verdict:** **INCONCLUSIVE**

### Per-Ring `D_max` Ratio vs `R(b)^(-1.3)` (`b ≥ 10`)

| b | Flux D_max | Unif D_max | D_max ratio (F/U) | R(b) = N_part ratio | Predicted R(b)^(-1.3) |
|---|---|---|---|---|---|
| 10 | 0.04 | 0.0424 | 0.944 | 1.288 | 0.719 |
| 15 | 0.0312 | 0.0556 | 0.562 | 1.463 | 0.61 |
| 20 | 0.0375 | 0.1095 | 0.343 | 1.804 | 0.464 |
| 25 | 0.0584 | 0.1341 | 0.435 | 1.651 | 0.521 |
| 30 | 0.093 | 0.2215 | 0.42 | 1.573 | 0.555 |
| 35 | 0.1544 | 0.2663 | 0.58 | 1.415 | 0.637 |
| 40 | 0.2073 | 0.3127 | 0.663 | 1.357 | 0.672 |
| 45 | 0.3047 | 0.3986 | 0.764 | 1.317 | 0.699 |
| 50 | 0.4066 | 0.4742 | 0.857 | 1.135 | 0.848 |
| 55 | 0.4524 | 0.5405 | 0.837 | 0.984 | 1.022 |
| 60 | 0.5698 | 0.6464 | 0.881 | 1.019 | 0.976 |
