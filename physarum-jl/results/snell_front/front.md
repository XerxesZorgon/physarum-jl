# Snell Front Huygens & Winner-Take-All Test (Task 090)

## Declared constants and pre-registered criteria

- Seeds: `1:10` (N = 10, paired across all 6 `(mode, side)` conditions; total runs = 60)
- Conditions: `mode ∈ (:flux, :uniform)`, `side ∈ (:A, :B, :C)`, `r = 0.15`, no settle phase
- Layout: `snell_layout(k = 2.0, w = 4.0, side = S, x0 = 80, Δ = 140, fill1 = 308.0, W = 300, H = 300)`
- Inoculum: `(80.0, 50.0)`, Target: `(220.0, 250.0)`, Boundary: `y = 150.0`
- Nominal speeds for `x_F`: `:A => (0.5, 1.0)`, `:B => (1.0, 0.5)`, `:C => (1.0, 1.0)`
- Run protocol: `T_MAX = 1500.0`, `SNAPSHOT_EVERY = 2.0`, `N_COLLAPSE_BINS = 20`
- Speed windows: `v1` on `y < 150` from `max_y ≥ 100` to `≥ 145`; `v2` on `y > 150` from `max_y ≥ 155` to `≥ 230`
- Pre-registered **HUYGENS** criteria (per mode, medians over seeds for A and B):
  - `HUYGENS-LIKE` if `median(rho) ≥ 0.95` AND `median(err_FA) ≤ 10.0` cells for both A and B.
  - `NOT HUYGENS` if `median(rho) < 0.85` OR `median(err_FA) ≥ 30.0` cells for A or B.
  - Otherwise `INTERMEDIATE`.
- Pre-registered **WINNER-TAKE-ALL** criteria (flux vs uniform on `err_FA` for A and B):
  - `WINNER-TAKE-ALL SUPPORTED` if `median(err_FA, flux) − median(err_FA, uniform) ≥ 15.0` cells AND one-sided Mann–Whitney `p (flux > uniform) < 0.05` for both A and B.
  - `WINNER-TAKE-ALL NOT SUPPORTED` if that difference is `≤ 5.0` cells for both A and B.
  - Otherwise `INCONCLUSIVE`.

## Run counts

- Total runs: **60**
- Arrived: **60**
- `NO_ARRIVAL`: **0**

## Per-condition summary — median (mean ± sd)

| Cond | Arrived | NO_ARRIVAL | rho | disp | x_FA | x_F | err_FA | x_cross | |x_cross − x_FA| | v1 | v2 | v2/v1 |
|---|---:|---:|---|---|---|---|---|---|---|---|---|---|
| :flux, :A | 10/10 | 0 | 0.9241 (0.9284 ± 0.0201) | 0.2058 (0.2195 ± 0.0388) | 233.5 (215.0 ± 47.74) | 118.18 | 115.32 (103.05 ± 29.9) | 230.2 (218.48 ± 58.15) | 17.25 (21.63 ± 14.57) | 0.469 (0.466 ± 0.019) | 0.422 (0.566 ± 0.261) | 0.907 (1.22 ± 0.565) |
| :flux, :B | 10/10 | 0 | 0.9641 (0.958 ± 0.0259) | 0.1997 (0.2248 ± 0.0807) | 126.5 (122.0 ± 16.9) | 181.82 | 55.32 (59.82 ± 16.9) | 114.98 (111.98 ± 21.01) | 7.67 (10.21 ± 7.17) | 1.031 (1.026 ± 0.023) | 0.692 (0.69 ± 0.087) | 0.669 (0.673 ± 0.084) |
| :flux, :C | 10/10 | 0 | 0.9719 (0.9672 ± 0.02) | 0.1492 (0.1725 ± 0.0585) | 173.0 (168.9 ± 39.67) | 150.0 | 26.0 (35.3 ± 24.2) | 221.62 (207.37 ± 48.26) | 16.88 (42.36 ± 44.32) | 1.031 (1.027 ± 0.023) | 1.07 (1.05 ± 0.178) | 1.049 (1.023 ± 0.171) |
| :uniform, :A | 10/10 | 0 | 0.9944 (0.9948 ± 0.0014) | 0.0748 (0.0714 ± 0.0113) | 118.0 (113.8 ± 11.1) | 118.18 | 9.0 (8.47 ± 8.05) | 172.14 (176.9 ± 51.78) | 64.41 (71.76 ± 44.73) | 0.471 (0.47 ± 0.017) | 1.033 (1.014 ± 0.076) | 2.146 (2.158 ± 0.143) |
| :uniform, :B | 10/10 | 0 | 0.9984 (0.9984 ± 0.0002) | 0.0781 (0.0816 ± 0.0071) | 158.0 (162.8 ± 18.26) | 181.82 | 23.82 (21.69 ± 14.57) | 145.95 (149.75 ± 30.95) | 21.57 (31.14 ± 24.3) | 0.954 (0.95 ± 0.034) | 0.502 (0.495 ± 0.022) | 0.521 (0.522 ± 0.032) |
| :uniform, :C | 10/10 | 0 | 0.9966 (0.9963 ± 0.0008) | 0.0786 (0.0778 ± 0.0093) | 144.0 (140.8 ± 13.76) | 150.0 | 6.0 (10.2 ± 12.95) | 129.17 (145.34 ± 43.53) | 32.32 (34.56 ± 22.76) | 0.954 (0.95 ± 0.033) | 0.999 (1.004 ± 0.067) | 1.028 (1.058 ± 0.077) |

## Verdicts

### 1. HUYGENS front collapse (sides :A and :B)

| Mode | med rho (:A) | med err_FA (:A) | med rho (:B) | med err_FA (:B) | Verdict |
|---|---:|---:|---:|---:|---|
| :flux | 0.9241 | 115.32 | 0.9641 | 55.32 | **NOT HUYGENS** |
| :uniform | 0.9944 | 9.0 | 0.9984 | 23.82 | **INTERMEDIATE** |

### 2. WINNER-TAKE-ALL (:flux vs :uniform) — **WINNER-TAKE-ALL SUPPORTED**

| Side | med err_FA (:flux) | med err_FA (:uniform) | diff (flux − unif) | Mann–Whitney U | p (flux > unif) | ≥ 15 & p < 0.05 | ≤ 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| :A | 115.32 | 9.0 | 106.32 | 100.0 | 8.731e-05 | true | false |
| :B | 55.32 | 23.82 | 31.5 | 100.0 | 9.083e-05 | true | false |

### 3. Control (:C, nominal x_F = 150.0)

| Mode | med rho | med disp | med x_FA | med err_FA (mean ± sd) | med |x_cross − x_FA| |
|---|---:|---:|---:|---|---|
| :flux | 0.9719 | 0.1492 | 173.0 | 26.0 (35.3 ± 24.2) | 16.88 |
| :uniform | 0.9966 | 0.0786 | 144.0 | 6.0 (10.2 ± 12.95) | 32.32 |

## Diagnostic PNGs

- `seed1_flux_A.png`
- `seed1_flux_B.png`
- `seed1_flux_C.png`
- `seed1_uniform_A.png`
- `seed1_uniform_B.png`
- `seed1_uniform_C.png`

