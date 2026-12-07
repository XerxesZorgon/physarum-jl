# Snell Long-Settle Experiment (Task 091)

## Declared constants and pre-registered criteria

- Seeds: `1:20` (N = 20, paired across all 6 `(mode, side)` conditions; total runs = 120)
- Search conditions: `mode ∈ (:flux, :uniform)`, `side ∈ (:A, :B, :C)`, `r = 0.15`, `T_MAX = 1500.0` (no wall stop)
- Layout: `snell_layout(k = 2.0, w = 4.0, side = S, x0 = 80, Δ = 140, fill1 = 308.0, W = 300, H = 300)`
- Inoculum: `(80.0, 50.0)`, Target: `(220.0, 250.0)`, Boundary: `y = 150.0`, Straight distance: `244.1311123`
- Nominal Fermat crossings `x_F_nominal`: `:A => 118.1840984564`, `:B => 181.8159015436`, `:C => 150.0`
- Settle phase: `run_settle_phase!` (`:flux`, body fixed, target sole sink) for `200.0` tu
- Checkpoints: `(0.0, 20.0, 50.0, 100.0, 200.0)` tu; 10-tu trajectory: `0:10:200` tu
- Angles & flags: `ANGLE_WINDOW = 30.0`, `THIN_CROSSING_WINDOW = 30.0`, `THIN_CROSSING_REL = 0.1`
- Pre-registered criteria (`CI_LEVEL = 0.95`; primary at `200.0` tu, secondary at `100.0` tu; per search mode):
  - **STRAIGHTENING** (A, B, C): `SUPPORTED` if 95% t-CI of mean `x_cross` lies inside `[140.0, 160.0]`; `REFUTED` if CI does not overlap `[140.0, 160.0]`; else `INCONCLUSIVE`.
  - **HISTORY** (A, B; paired `Δ = x_cross(S) − x_cross(C)`): `RETAINED` if CI excludes 0 AND `|mean Δ| ≥ 10.0`; `NO DETECTABLE EFFECT` if CI lies inside `(−10.0, 10.0)`; else `INCONCLUSIVE`.
  - **CONVERGED** (A, B, C): `YES` if median `|x_cross(200) − x_cross(100)| ≤ 2.0` cells.

## Run counts & runtime

- Total runs: **120** | Arrived: **120** | `NO_ARRIVAL`: **0** | `SETTLE_FAILED`: **0**
- Total wall-clock runtime: **1562.1 s**

| Cond | Arrived | NO_ARRIVAL | SETTLE_FAILED | THIN(0) | THIN(20) | THIN(50) | THIN(100) | THIN(200) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| :flux, :A | 20/20 | 0 | 0 | 14 | 9 | 0 | 0 | 0 |
| :flux, :B | 20/20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| :flux, :C | 20/20 | 0 | 0 | 13 | 6 | 0 | 0 | 0 |
| :uniform, :A | 20/20 | 0 | 0 | 9 | 3 | 0 | 0 | 0 |
| :uniform, :B | 20/20 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| :uniform, :C | 20/20 | 0 | 0 | 5 | 0 | 0 | 0 | 0 |

## Per-condition checkpoint summaries — median (mean ± sd)

### `x_cross` at y = 150 (cells)

| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |
|---|---|---|---|---|---|
| :flux, :A | 231.02 (215.17 ± 68.82) | 231.02 (214.96 ± 68.82) | 230.2 (212.07 ± 67.02) | 230.2 (212.07 ± 67.02) | 230.2 (212.07 ± 67.02) |
| :flux, :B | 112.5 (108.45 ± 23.01) | 112.5 (108.45 ± 23.01) | 112.5 (108.45 ± 23.01) | 112.5 (108.45 ± 23.01) | 112.5 (108.45 ± 23.01) |
| :flux, :C | 208.59 (191.64 ± 47.69) | 208.63 (198.62 ± 48.3) | 206.39 (192.7 ± 48.87) | 206.39 (192.7 ± 48.87) | 206.39 (192.7 ± 48.87) |
| :uniform, :A | 162.54 (175.69 ± 47.01) | 162.54 (168.23 ± 29.67) | 162.54 (167.95 ± 29.29) | 162.54 (166.74 ± 27.75) | 162.54 (166.74 ± 27.75) |
| :uniform, :B | 143.66 (146.06 ± 32.37) | 135.45 (137.42 ± 29.22) | 135.45 (137.42 ± 29.22) | 135.45 (137.42 ± 29.22) | 135.45 (137.42 ± 29.22) |
| :uniform, :C | 135.45 (152.17 ± 45.41) | 144.4 (155.69 ± 43.81) | 144.4 (155.69 ± 43.81) | 144.4 (155.69 ± 43.81) | 144.4 (155.69 ± 43.81) |

### `dx_F = x_cross − x_F_nominal` (cells)

| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |
|---|---|---|---|---|---|
| :flux, :A | 112.83 (96.98 ± 68.82) | 112.83 (96.77 ± 68.82) | 112.02 (93.89 ± 67.02) | 112.02 (93.89 ± 67.02) | 112.02 (93.89 ± 67.02) |
| :flux, :B | -69.31 (-73.36 ± 23.01) | -69.31 (-73.36 ± 23.01) | -69.31 (-73.36 ± 23.01) | -69.31 (-73.36 ± 23.01) | -69.31 (-73.36 ± 23.01) |
| :flux, :C | 58.59 (41.64 ± 47.69) | 58.63 (48.62 ± 48.3) | 56.39 (42.7 ± 48.87) | 56.39 (42.7 ± 48.87) | 56.39 (42.7 ± 48.87) |
| :uniform, :A | 44.35 (57.5 ± 47.01) | 44.35 (50.05 ± 29.67) | 44.35 (49.77 ± 29.29) | 44.35 (48.56 ± 27.75) | 44.35 (48.56 ± 27.75) |
| :uniform, :B | -38.15 (-35.76 ± 32.37) | -46.36 (-44.39 ± 29.22) | -46.36 (-44.39 ± 29.22) | -46.36 (-44.39 ± 29.22) | -46.36 (-44.39 ± 29.22) |
| :uniform, :C | -14.55 (2.17 ± 45.41) | -5.6 (5.69 ± 43.81) | -5.6 (5.69 ± 43.81) | -5.6 (5.69 ± 43.81) | -5.6 (5.69 ± 43.81) |

### `|dx_F|` (cells, record only)

| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |
|---|---|---|---|---|---|
| :flux, :A | 112.83 (112.06 ± 37.68) | 112.83 (111.85 ± 37.75) | 112.02 (108.96 ± 35.67) | 112.02 (108.96 ± 35.67) | 112.02 (108.96 ± 35.67) |
| :flux, :B | 69.31 (73.36 ± 23.01) | 69.31 (73.36 ± 23.01) | 69.31 (73.36 ± 23.01) | 69.31 (73.36 ± 23.01) | 69.31 (73.36 ± 23.01) |
| :flux, :C | 58.59 (55.82 ± 28.62) | 58.63 (60.96 ± 30.14) | 56.39 (56.88 ± 30.03) | 56.39 (56.88 ± 30.03) | 56.39 (56.88 ± 30.03) |
| :uniform, :A | 44.35 (61.75 ± 40.94) | 44.35 (50.05 ± 29.67) | 44.35 (49.77 ± 29.29) | 44.35 (48.56 ± 27.75) | 44.35 (48.56 ± 27.75) |
| :uniform, :B | 38.15 (41.6 ± 23.91) | 46.36 (47.48 ± 23.57) | 46.36 (47.48 ± 23.57) | 46.36 (47.48 ± 23.57) | 46.36 (47.48 ± 23.57) |
| :uniform, :C | 41.54 (38.7 ± 22.13) | 45.66 (37.85 ± 21.11) | 45.66 (37.85 ± 21.11) | 45.66 (37.85 ± 21.11) | 45.66 (37.85 ± 21.11) |

### Path length ratio (`path_length / 244.131`)

| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |
|---|---|---|---|---|---|
| :flux, :A | 1.399 (1.451 ± 0.172) | 1.381 (1.431 ± 0.167) | 1.371 (1.415 ± 0.163) | 1.371 (1.414 ± 0.162) | 1.371 (1.414 ± 0.162) |
| :flux, :B | 1.211 (1.247 ± 0.166) | 1.156 (1.219 ± 0.173) | 1.156 (1.216 ± 0.172) | 1.156 (1.216 ± 0.172) | 1.156 (1.216 ± 0.172) |
| :flux, :C | 1.202 (1.287 ± 0.209) | 1.171 (1.255 ± 0.199) | 1.164 (1.227 ± 0.188) | 1.164 (1.227 ± 0.188) | 1.164 (1.227 ± 0.188) |
| :uniform, :A | 1.176 (1.238 ± 0.164) | 1.096 (1.128 ± 0.072) | 1.096 (1.126 ± 0.069) | 1.096 (1.118 ± 0.055) | 1.096 (1.118 ± 0.055) |
| :uniform, :B | 1.149 (1.152 ± 0.056) | 1.116 (1.117 ± 0.034) | 1.115 (1.117 ± 0.034) | 1.115 (1.117 ± 0.034) | 1.115 (1.117 ± 0.034) |
| :uniform, :C | 1.188 (1.188 ± 0.089) | 1.122 (1.136 ± 0.066) | 1.122 (1.135 ± 0.065) | 1.122 (1.133 ± 0.067) | 1.122 (1.133 ± 0.067) |

## Drift and Convergence

| Cond | drift = x_cross(200) − x_cross(0) median (mean ± sd) | drift mean [95% CI] | |x_cross(200) − x_cross(100)| median (mean ± sd) | CONVERGED (med ≤ 2) |
|---|---|---|---|---|
| :flux, :A | 0.0 (-3.09 ± 12.89) | -3.09 [-9.13, 2.94] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |
| :flux, :B | 0.0 (0.0 ± 0.0) | 0.0 [0.0, 0.0] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |
| :flux, :C | 0.0 (1.06 ± 5.91) | 1.06 [-1.71, 3.83] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |
| :uniform, :A | 0.0 (-8.95 ± 37.04) | -8.95 [-26.28, 8.39] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |
| :uniform, :B | 0.0 (-8.64 ± 26.71) | -8.64 [-21.14, 3.86] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |
| :uniform, :C | 0.0 (3.52 ± 45.25) | 3.52 [-17.65, 24.7] (n=20) | 0.0 (0.0 ± 0.0) | **YES** |

## Primary Verdicts — Settle 200 tu

### 1. STRAIGHTENING (95% t-CI of mean x_cross vs [140.0, 160.0])

| Mode | Side | mean x_cross [95% CI] (cells) | Verdict |
|---|---|---|---|
| :flux | :A | 212.07 [180.71, 243.44] (n=20) | **REFUTED** |
| :flux | :B | 108.45 [97.68, 119.22] (n=20) | **REFUTED** |
| :flux | :C | 192.7 [169.83, 215.57] (n=20) | **REFUTED** |
| :uniform | :A | 166.74 [153.75, 179.73] (n=20) | **INCONCLUSIVE** |
| :uniform | :B | 137.42 [123.75, 151.1] (n=20) | **INCONCLUSIVE** |
| :uniform | :C | 155.69 [135.19, 176.19] (n=20) | **INCONCLUSIVE** |

### 2. HISTORY (paired Δ = x_cross(S) − x_cross(:C); band ±10.0 cells)

| Mode | Side | mean Δ(S − C) [95% CI] (cells) | Verdict |
|---|---|---|---|
| :flux | :A | 19.37 [-16.53, 55.28] (n=20) | **INCONCLUSIVE** |
| :flux | :B | -84.25 [-108.55, -59.94] (n=20) | **RETAINED** |
| :uniform | :A | 11.05 [-13.15, 35.26] (n=20) | **INCONCLUSIVE** |
| :uniform | :B | -18.27 [-36.09, -0.45] (n=20) | **RETAINED** |

## Secondary Verdicts — Settle 100 tu

### 1. STRAIGHTENING (95% t-CI of mean x_cross vs [140.0, 160.0])

| Mode | Side | mean x_cross [95% CI] (cells) | Verdict |
|---|---|---|---|
| :flux | :A | 212.07 [180.71, 243.44] (n=20) | **REFUTED** |
| :flux | :B | 108.45 [97.68, 119.22] (n=20) | **REFUTED** |
| :flux | :C | 192.7 [169.83, 215.57] (n=20) | **REFUTED** |
| :uniform | :A | 166.74 [153.75, 179.73] (n=20) | **INCONCLUSIVE** |
| :uniform | :B | 137.42 [123.75, 151.1] (n=20) | **INCONCLUSIVE** |
| :uniform | :C | 155.69 [135.19, 176.19] (n=20) | **INCONCLUSIVE** |

### 2. HISTORY (paired Δ = x_cross(S) − x_cross(:C); band ±10.0 cells)

| Mode | Side | mean Δ(S − C) [95% CI] (cells) | Verdict |
|---|---|---|---|
| :flux | :A | 19.37 [-16.53, 55.28] (n=20) | **INCONCLUSIVE** |
| :flux | :B | -84.25 [-108.55, -59.94] (n=20) | **RETAINED** |
| :uniform | :A | 11.05 [-13.15, 35.26] (n=20) | **INCONCLUSIVE** |
| :uniform | :B | -18.27 [-36.09, -0.45] (n=20) | **RETAINED** |

## Diagnostic PNGs

- `xcross_vs_time.png`
- `seed1_flux_A.png`
- `seed1_flux_B.png`
- `seed1_flux_C.png`
- `seed1_uniform_A.png`
- `seed1_uniform_B.png`
- `seed1_uniform_C.png`

