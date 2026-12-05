# FrontVein Shell Diagnostic Report (Task 083)

- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, `fill = 308.0`, `Q0 = 1.0`, `r = 0.075`, stop at `r̄ ≥ 100.0`)
- **Seeds:** 1–8 (`16` total runs: `flux`, `uniform`)
- **Wall-clock time:** 148.4 s
- **Shell boundaries:** `[2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0]` cells from nearest frontier node (judged on the `12` boundaries `b ≥ 5.0`)

## Declared Criteria

Per-boundary medians over the 8 seeds; ratio = `median(flux) / median(uniform)`; judged on the 12 boundaries `b ≥ 5.0`:
- **PARALLEL SUPPORTED** if, at ≥ 8 of 12 boundaries, `N_part ratio ≥ 1.5` AND `S_net ratio ∈ [0.9, 1.1]`.
- **CONCENTRATION SUPPORTED** if, at ≥ 8 of 12 boundaries, ALL hold: `N_part ratio ≤ 0.8`, `gini(flux) > gini(uniform)`, `mean_q ratio ∈ [0.8, 1.25]`, and `median_q ratio ≤ 0.7`.
- **RECIRCULATION FLAGGED** if, at ≥ 6 of 12 boundaries, `median(flux recirc) > 1.5` AND `recirc ratio > 1.3`.
- If neither PARALLEL nor CONCENTRATION is supported: **MIXED / INCONCLUSIVE**.

## Verdicts

- **Primary verdict:** **MIXED / INCONCLUSIVE**
- **PARALLEL:** **NOT SUPPORTED** (`0/12` boundaries met)
- **CONCENTRATION:** **NOT SUPPORTED** (`0/12` boundaries met)
- **RECIRCULATION:** **NOT FLAGGED** (`0/12` boundaries met)

## Conservation Check (`S_net`) and Near-Rim Pressure Gradient (`b = 2.5`)

- **Flux `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Uniform `S_net` range across all seeds and boundaries:** `[1.0, 1.0]` (expected `Q0 = 1.0`)
- **Pressure gradient `dp_per_L` at `b = 2.5` (medians):** flux = `0.034462`, uniform = `0.033327` (ratio = `1.0341`)

## Per-Boundary Medians, Ratios, and Mann–Whitney p-values

### Flow Distribution (`N_part`, `gini`, `mean_q`, `median_q`, `recirc`)

| b | Flux N_part | Unif N_part | N_part ratio | p (N_part F>U) | Flux gini | Unif gini | p (gini F>U) | Flux mean_q | Unif mean_q | mean_q ratio | Flux med_q | Unif med_q | med_q ratio | Flux recirc | Unif recirc | recirc ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 385.82 | 374.85 | 1.029 | 0.041492 | 0.2638 | 0.3122 | 1.000000 | 0.002146 | 0.002266 | 0.947 | 0.002123 | 0.002185 | 0.972 | 1.0122 | 1.1012 | 0.919 |
| 5 | 367.33 | 359.62 | 1.021 | 0.097436 | 0.2611 | 0.315 | 1.000000 | 0.002248 | 0.00228 | 0.986 | 0.00225 | 0.002246 | 1.002 | 1.0157 | 1.0667 | 0.952 |
| 10 | 333.41 | 318.46 | 1.047 | 0.018959 | 0.272 | 0.3168 | 0.999922 | 0.00246 | 0.002404 | 1.023 | 0.002506 | 0.002319 | 1.08 | 1.0105 | 1.0227 | 0.988 |
| 15 | 295.98 | 291.05 | 1.017 | 0.220901 | 0.3026 | 0.3394 | 0.999845 | 0.002645 | 0.002507 | 1.055 | 0.002621 | 0.002423 | 1.082 | 1.0048 | 1.0129 | 0.992 |
| 20 | 258.65 | 245.69 | 1.053 | 0.010334 | 0.3434 | 0.3759 | 0.999689 | 0.002824 | 0.002811 | 1.005 | 0.002606 | 0.00256 | 1.018 | 1.0037 | 1.006 | 0.998 |
| 25 | 227.5 | 206.43 | 1.102 | 0.000932 | 0.3819 | 0.4247 | 0.999689 | 0.002989 | 0.002936 | 1.018 | 0.002742 | 0.002608 | 1.051 | 1.0009 | 1.0049 | 0.996 |
| 30 | 190.56 | 179.79 | 1.06 | 0.005206 | 0.4207 | 0.4537 | 1.000000 | 0.003293 | 0.003249 | 1.014 | 0.002905 | 0.00267 | 1.088 | 1.0006 | 1.0032 | 0.997 |
| 35 | 166.63 | 150.22 | 1.109 | 0.005206 | 0.4769 | 0.5059 | 0.997669 | 0.00345 | 0.003431 | 1.006 | 0.002828 | 0.002594 | 1.09 | 1.0005 | 1.0014 | 0.999 |
| 40 | 139.5 | 127.3 | 1.096 | 0.024942 | 0.5062 | 0.515 | 0.902564 | 0.003856 | 0.003888 | 0.992 | 0.003036 | 0.002946 | 1.031 | 1.0005 | 1.001 | 1.0 |
| 45 | 119.02 | 103.23 | 1.153 | 0.001476 | 0.5294 | 0.5792 | 0.999456 | 0.004238 | 0.004306 | 0.984 | 0.003094 | 0.002522 | 1.227 | 1.0002 | 1.0008 | 0.999 |
| 50 | 97.97 | 86.66 | 1.131 | 7.770e-05 | 0.5727 | 0.5979 | 0.989666 | 0.004676 | 0.004777 | 0.979 | 0.002811 | 0.002769 | 1.015 | 1.0003 | 1.0008 | 1.0 |
| 55 | 80.98 | 68.22 | 1.187 | 7.770e-05 | 0.5916 | 0.6375 | 0.996503 | 0.005236 | 0.005543 | 0.945 | 0.002811 | 0.002425 | 1.159 | 1.0001 | 1.0003 | 1.0 |
| 60 | 63.49 | 57.72 | 1.1 | 0.010334 | 0.6319 | 0.648 | 0.958508 | 0.005867 | 0.006254 | 0.938 | 0.002685 | 0.002411 | 1.114 | 1.0002 | 1.0004 | 1.0 |

### Shell Counts, Conservation (`S_net`, `S_abs`), and Pressure Gradient (`dp_per_L`)

| b | Flux N_cross | Unif N_cross | Flux N_carry | Unif N_carry | Flux S_net | Unif S_net | S_net ratio | Flux S_abs | Unif S_abs | Flux dp_per_L | Unif dp_per_L |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 469.5 | 492.5 | 0.0 | 0.0 | 1.0 | 1.0 | 1.0 | 1.0122 | 1.1012 | 0.034462 | 0.033327 |
| 5 | 455.0 | 472.5 | 0.0 | 0.0 | 1.0 | 1.0 | 1.0 | 1.0157 | 1.0667 | 0.050671 | 0.048401 |
| 10 | 410.0 | 425.5 | 0.0 | 0.0 | 1.0 | 1.0 | 1.0 | 1.0105 | 1.0227 | 0.099601 | 0.099087 |
| 15 | 379.5 | 407.5 | 0.0 | 0.0 | 1.0 | 1.0 | 1.0 | 1.0048 | 1.0129 | 0.16109 | 0.158585 |
| 20 | 356.0 | 357.5 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0 | 1.0037 | 1.006 | 0.221595 | 0.21871 |
| 25 | 335.0 | 342.0 | 1.0 | 6.0 | 1.0 | 1.0 | 1.0 | 1.0009 | 1.0049 | 0.264337 | 0.257554 |
| 30 | 304.0 | 308.5 | 5.0 | 7.5 | 1.0 | 1.0 | 1.0 | 1.0006 | 1.0032 | 0.289916 | 0.283435 |
| 35 | 290.0 | 292.0 | 10.5 | 12.5 | 1.0 | 1.0 | 1.0 | 1.0005 | 1.0014 | 0.294631 | 0.285678 |
| 40 | 259.5 | 257.5 | 18.0 | 22.0 | 1.0 | 1.0 | 1.0 | 1.0005 | 1.001 | 0.291208 | 0.287228 |
| 45 | 236.0 | 232.5 | 25.0 | 30.5 | 1.0 | 1.0 | 1.0 | 1.0002 | 1.0008 | 0.290795 | 0.264681 |
| 50 | 214.0 | 209.5 | 33.0 | 30.5 | 1.0 | 1.0 | 1.0 | 1.0003 | 1.0008 | 0.273202 | 0.263115 |
| 55 | 191.0 | 180.5 | 37.0 | 39.5 | 1.0 | 1.0 | 1.0 | 1.0001 | 1.0003 | 0.263531 | 0.248343 |
| 60 | 170.5 | 160.0 | 39.0 | 37.5 | 1.0 | 1.0 | 1.0 | 1.0002 | 1.0004 | 0.242446 | 0.237691 |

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
| 2.5 | 0.06248 | 0.06093 | 0.08568 | 0.08532 | 0.0993 | 0.0993 | 0.0 | 0.0 |
| 5 | 0.04336 | 0.04262 | 0.06233 | 0.06286 | 0.0979 | 0.0973 | 0.0 | 0.0 |
| 10 | 0.02324 | 0.02225 | 0.03212 | 0.03268 | 0.0493 | 0.0571 | 0.0 | 0.0 |
| 15 | 0.01482 | 0.0141 | 0.02099 | 0.02134 | 0.0295 | 0.0344 | 0.0 | 0.0 |
| 20 | 0.01114 | 0.01052 | 0.01798 | 0.01802 | 0.0341 | 0.0357 | 0.0 | 0.0 |
| 25 | 0.00935 | 0.00869 | 0.01701 | 0.01741 | 0.0331 | 0.0393 | 0.0 | 0.0 |
| 30 | 0.00869 | 0.0082 | 0.01896 | 0.01954 | 0.0394 | 0.0463 | 0.0 | 0.0 |
| 35 | 0.00805 | 0.00762 | 0.02129 | 0.02144 | 0.0444 | 0.0569 | 0.0 | 0.0 |
| 40 | 0.00865 | 0.0083 | 0.02554 | 0.02834 | 0.0538 | 0.0643 | 0.0 | 0.0 |
| 45 | 0.00911 | 0.00766 | 0.02969 | 0.03387 | 0.0678 | 0.08 | 0.0 | 0.0 |
| 50 | 0.00812 | 0.00834 | 0.03861 | 0.03892 | 0.0846 | 0.1294 | 0.0 | 0.0 |
| 55 | 0.0092 | 0.00817 | 0.04808 | 0.05258 | 0.1083 | 0.1814 | 0.0 | 0.0 |
| 60 | 0.00886 | 0.00859 | 0.05801 | 0.06168 | 0.1764 | 0.2223 | 0.0 | 0.0 |

### Per-Run Summary (`L`, `b*`, `R_band`, `trunk_gap`)

| Seed | Mode | maxD | L (cells) | b* (cells) | b* unreached | R_band | trunk_gap (cells) |
|---|---|---|---|---|---|---|---|
| 1 | flux | 2.1725 | Inf | 60.0 | true | 1.059 | 63.53 |
| 1 | uniform | 2.3464 | Inf | 60.0 | true | 0.991 | 59.08 |
| 2 | flux | 2.8985 | Inf | 60.0 | true | 1.099 | 70.74 |
| 2 | uniform | 3.1128 | Inf | 60.0 | true | 1.082 | 70.85 |
| 3 | flux | 3.9849 | Inf | 60.0 | true | 1.059 | 75.05 |
| 3 | uniform | 3.4552 | Inf | 60.0 | true | 0.998 | 69.94 |
| 4 | flux | 2.3316 | Inf | 60.0 | true | 1.094 | 60.04 |
| 4 | uniform | 2.3447 | Inf | 60.0 | true | 0.99 | 69.91 |
| 5 | flux | 2.5116 | Inf | 60.0 | true | 1.037 | 69.86 |
| 5 | uniform | 2.5424 | Inf | 60.0 | true | 0.995 | 70.48 |
| 6 | flux | 4.5007 | Inf | 60.0 | true | 1.056 | 80.34 |
| 6 | uniform | 3.6551 | Inf | 60.0 | true | 1.013 | 73.27 |
| 7 | flux | 2.3519 | Inf | 60.0 | true | 1.085 | 67.72 |
| 7 | uniform | 2.5857 | Inf | 60.0 | true | 1.014 | 66.76 |
| 8 | flux | 2.2236 | Inf | 60.0 | true | 1.072 | 64.04 |
| 8 | uniform | 1.9732 | Inf | 60.0 | true | 0.98 | 57.62 |

### Medians and Verdict

- **Decay length `L` (medians):** `L_flux = Inf` cells (`8/8` non-positive slope), `L_unif = Inf` cells (`8/8` non-positive slope)
- **Threshold crossing `b*` (medians):** `bstar_flux = 60.0` cells (`8/8` unreached), `bstar_unif = 60.0` cells (`8/8` unreached) → **`Δb_obs = 0.0` cells**
- **Cross-check `trunk_reach` (`rel = 0.1`) gap (medians):** flux = `68.79`, uniform = `69.93` → **`Δgap_obs = -1.14` cells**
- **Spreading prediction:** `R_med = 1.0656`, `Δb_pred = L_unif · 1.3 · ln(R_med) = Inf` cells (ratio `Δb_pred / Δb_obs = NaN`)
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
| 1 | flux | 2.1725 | 60.0 | true | 42.42 | false | 1.059 | 63.53 |
| 1 | uniform | 2.3464 | 58.51 | false | 20.76 | false | 0.99 | 59.08 |
| 2 | flux | 2.8985 | 60.0 | true | 32.92 | false | 1.131 | 70.74 |
| 2 | uniform | 3.1128 | 60.0 | true | 39.17 | false | 1.09 | 70.85 |
| 3 | flux | 3.9849 | 60.0 | true | 37.53 | false | 1.11 | 75.05 |
| 3 | uniform | 3.4552 | 60.0 | true | 34.5 | false | 0.994 | 69.94 |
| 4 | flux | 2.3316 | 60.0 | true | 47.75 | false | 1.128 | 60.04 |
| 4 | uniform | 2.3447 | 60.0 | true | 31.51 | false | 1.029 | 69.91 |
| 5 | flux | 2.5116 | 60.0 | true | 40.44 | false | 1.041 | 69.86 |
| 5 | uniform | 2.5424 | 60.0 | true | 32.11 | false | 0.973 | 70.48 |
| 6 | flux | 4.5007 | 60.0 | true | 34.82 | false | 1.068 | 80.34 |
| 6 | uniform | 3.6551 | 60.0 | true | 33.34 | false | 1.033 | 73.27 |
| 7 | flux | 2.3519 | 60.0 | true | 40.23 | false | 1.121 | 67.72 |
| 7 | uniform | 2.5857 | 60.0 | true | 37.63 | false | 1.006 | 66.76 |
| 8 | flux | 2.2236 | 59.76 | false | 33.44 | false | 1.045 | 64.04 |
| 8 | uniform | 1.9732 | 53.64 | false | 35.99 | false | 0.975 | 57.62 |

### Medians and Verdict

- **Radial crossing `bT` (medians):** `bT_flux = 60.0` cells (`7/8` unreached), `bT_unif = 60.0` cells (`6/8` unreached) → **`ΔbT_obs = 0.0` cells**
- **Growth length `LT` (medians):** `LT_flux = 38.88` cells (`0/8` non-positive), `LT_unif = 33.92` cells (`0/8` non-positive)
- **Band ratio & `maxD` medians:** `R_T,flux = 1.0889`, `maxD_flux = 2.4318`, `maxD_unif = 2.564`
- **Predicted shift:** `ΔbT_pred = 3.75 (spreading) + -1.8 (maxD ratio) = 1.96` cells
- **Prediction / observation ratio:** `ΔbT_pred / ΔbT_obs = NaN`
- **T084b Verdict:** **NO RADIAL GAP**

### Per-Ring `D_max` Ratio vs `R(b)^(-1.3)` (`b ≥ 10`)

| b | Flux D_max | Unif D_max | D_max ratio (F/U) | R(b) = N_part ratio | Predicted R(b)^(-1.3) |
|---|---|---|---|---|---|
| 10 | 0.0493 | 0.0571 | 0.863 | 1.047 | 0.942 |
| 15 | 0.0295 | 0.0344 | 0.858 | 1.017 | 0.978 |
| 20 | 0.0341 | 0.0357 | 0.955 | 1.053 | 0.935 |
| 25 | 0.0331 | 0.0393 | 0.84 | 1.102 | 0.881 |
| 30 | 0.0394 | 0.0463 | 0.85 | 1.06 | 0.927 |
| 35 | 0.0444 | 0.0569 | 0.78 | 1.109 | 0.874 |
| 40 | 0.0538 | 0.0643 | 0.837 | 1.096 | 0.888 |
| 45 | 0.0678 | 0.08 | 0.847 | 1.153 | 0.831 |
| 50 | 0.0846 | 0.1294 | 0.653 | 1.131 | 0.853 |
| 55 | 0.1083 | 0.1814 | 0.597 | 1.187 | 0.8 |
| 60 | 0.1764 | 0.2223 | 0.793 | 1.1 | 0.883 |

## T085 r-sweep comparison

### Declared Criteria

- Baseline (`r = 0.15`, seeds 1–8) loaded from `results\frontvein_fidelity\shells\shells.json`.
- **Band:** largest contiguous set of boundaries `b ≥ 10` with median `N_part ratio ≥ 1.2`.
- **Gap ratios:** `gap_ratio_flux = median flux trunk_gap(r=0.075) / median flux trunk_gap(r=0.15)`; `gap_ratio_unif` defined identically.
- **PREDICTION CONFIRMED** if band upper edge ≥ `60` AND band lower edge ≥ `15` AND `gap_ratio_flux ≥ 1.5`.
- **PREDICTION REFUTED** if band upper edge ≤ `45` AND `gap_ratio_flux ≤ 1.2`.
- Otherwise **PARTIAL**.
- **LEVER YES** if `|ΔbT_obs(r=0.075) − ΔbT_obs(r=0.15)| ≥ 5.0` cells, else **LEVER NO**.

### Comparison Summary (`r = 0.15` vs `r = 0.075`)

| Metric | Baseline (`r = 0.15`) | Sweep (`r = 0.075`) | Ratio / Shift |
|---|---|---|---|
| Spreading band (`N_part ratio ≥ 1.2`, `b ≥ 10`) | 10–45 (8 rings) | none | — |
| Median flux trunk gap (`rel = 0.1`, cells) | 38.23 | 68.79 | ratio `1.799` |
| Median uniform trunk gap (`rel = 0.1`, cells) | 23.59 | 69.93 | ratio `2.965` |
| `ΔbT_obs` (cells) | 14.78 | 0.0 | shift `-14.78` |

- **T084b metrics at `r = 0.075`:** `bT_flux = 60.0`, `bT_unif = 60.0`, `LT_flux = 38.88`, `LT_unif = 33.92`, `ΔbT_obs = 0.0`, `ΔbT_pred = 1.96` (ratio `NaN`), verdict **NO RADIAL GAP**
- **Early stops before `r̄ = 100`:** flux = `0/8`, uniform = `0/8`
- **T085 PREDICTION verdict:** **PARTIAL**
- **T085 LEVER verdict:** **LEVER YES**
