# FrontVein Trunk-Lag Diagnostic Report (D2, Task 082)

- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, `r = 0.075`, stop at `r̄ ≥ 100.0`)
- **Seeds:** 1–8 (`24` total runs: `flux`, `uniform`, `uniform_matched`)
- **Wall-clock time:** 210.8 s
- **Baseline F8 middle-half speeds (to `r̄ = 100`):** flux = `0.7007 ± 0.0003`, uniform = `0.7003 ± 0.001` cells/tu
- **Matched control:** `fill = 308.1736` (`308 × v_flux / v_unif`), measured speed = `0.7004 ± 0.0011` cells/tu (relative diff vs `v_flux`: `0.03%`)
- **Relative trunk gap (`rel = 0.1`) at `r̄ = 100`:** flux = `68.92 ± 6.6` (median `68.79`), uniform = `67.24 ± 5.78` (median `69.93`), uniform_matched = `67.18 ± 5.7` (median `69.09`) cells

| Hypothesis | Summary | Test statistic & p-value | Verdict |
|---|---|---|---|
| H1 (rim spreading) | median falloff: flux `0.1425` vs unif `0.3839` | MW `U = 0.0`, one-sided `p = 7.770e-05` | **SUPPORTED** |
| H1b (rim-hugging check / truncated) | median trunc falloff: flux `0.3521` vs unif `0.3473` (artefact=NO; ff frac flux `0.5` vs unif `0.5`) | MW `U = 30.0`, one-sided `p = 0.439239` | **NOT SUPPORTED** |
| H2 (threshold artefact) | 3/4 with Δ<5; 2/4 with flux>unif & p<0.05 | D≥0.1: Δ=5.36 (p=0.007382); D≥0.2: Δ=3.84 (p=0.322688); D≥0.3: Δ=0.59 (p=0.220901); D≥0.5: Δ=4.54 (p=0.000544) | **SUPPORTED** |
| H3a (sector speed vs gap) | median Spearman `ρ = -0.3744` | Wilcoxon `W = 0.0`, one-sided `p = 1.000000` | **NOT SUPPORTED** |
| H3b (speed-matched control) | median gap: matched `69.09` vs unif `69.93` (closure `0.7316`) | MW `U = 31.0`, one-sided `p = 0.562863` | **INCONCLUSIVE** |

## H1 — Rim spreading

- **Declared criterion:** Per sector path (16 sectors), `falloff = median(|q| at 0–10 cells from frontier) / median(|q| at 30–40 cells from frontier)`; per run, median across valid sectors at `r̄ = 100`. **SUPPORTED** if `median(flux falloff) < 0.5` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < 0.05`. **NOT SUPPORTED** if `median(flux falloff) ≥ median(uniform falloff)`. Otherwise **INCONCLUSIVE**.

| Seed | Flux falloff | Flux valid sectors | Uniform falloff | Uniform valid sectors |
|---|---|---|---|---|
| 1 | 0.1567 | 14/16 | 0.3977 | 16/16 |
| 2 | 0.0 | 15/16 | 0.5067 | 16/16 |
| 3 | 0.1182 | 16/16 | 0.2714 | 16/16 |
| 4 | 0.2215 | 15/16 | 0.5235 | 16/16 |
| 5 | 0.1283 | 15/16 | 0.3701 | 16/16 |
| 6 | 0.0665 | 14/16 | 0.352 | 16/16 |
| 7 | 0.1615 | 14/16 | 0.4043 | 16/16 |
| 8 | 0.1989 | 16/16 | 0.3066 | 16/16 |

- **Medians:** flux = `0.1425`, uniform = `0.3839`
- **Test statistic & p-value:** Mann–Whitney `U = 0.0`, one-sided (flux < uniform) `p = 7.770e-05`
- **Verdict:** **SUPPORTED**

## H1b — Rim-hugging artefact check and truncated paths

- **Declared criteria:**
  - **Artefact flag:** if the median (over flux runs) fraction of frontier–frontier edges in the 0–10 band of the original 16 sector paths is `> 0.5`, state "H1 verdict is a rim-hugging artefact".
  - **Truncated-path verdict (`falloff_trunc`):** truncate each of the 16 sector paths at the FIRST frontier node reached walking out from the inoculum; recompute `falloff_trunc` (0–10 vs 30–40 cells from the truncated end). **SUPPORTED** if `median(flux) < 0.5` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < 0.05`. **NOT SUPPORTED** if `median(flux) ≥ median(uniform)`. Otherwise **INCONCLUSIVE**.
  - **Gap check (reported only):** median of the per-run minimum `gap_s_trunc` over the 16 sectors, flux vs uniform, with one-sided Mann–Whitney `p` (flux > uniform).

### Rim-band diagnosis (original 16 sector paths, 0–10 cells)

| Seed | Flux FF frac | Flux |q|==0 frac | Uniform FF frac | Uniform |q|==0 frac |
|---|---|---|---|---|
| 1 | 0.3333 | 0.3333 | 0.5 | 0.0 |
| 2 | 0.875 | 0.875 | 1.0 | 0.0 |
| 3 | 0.5 | 0.5 | 0.5 | 0.0 |
| 4 | 0.5 | 0.5 | 0.5 | 0.0 |
| 5 | 0.5 | 0.5 | 0.8333 | 0.0 |
| 6 | 0.55 | 0.55 | 0.4167 | 0.0 |
| 7 | 0.5 | 0.5 | 0.4167 | 0.0 |
| 8 | 0.0 | 0.0 | 0.8333 | 0.0 |

- **Medians (frontier–frontier fraction):** flux = `0.5`, uniform = `0.5`
- **Medians (`|q| == 0` fraction):** flux = `0.5`, uniform = `0.0`
- **Artefact flag:** not triggered (`0.5 ≤ 0.5`).

### Truncated-path falloff and gap (cut at first frontier node)

| Seed | Flux falloff_trunc | Flux valid | Unif falloff_trunc | Unif valid | Flux med gap_trunc | Unif med gap_trunc | Flux min gap_trunc | Unif min gap_trunc |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.3589 | 16/16 | 0.4929 | 16/16 | 88.45 | 85.19 | 70.13 | 65.76 |
| 2 | 0.3522 | 16/16 | 0.4202 | 16/16 | 88.54 | 93.62 | 77.95 | 73.44 |
| 3 | 0.3907 | 16/16 | 0.3422 | 16/16 | 95.76 | 90.0 | 79.49 | 77.28 |
| 4 | 0.3859 | 16/16 | 0.346 | 16/16 | 91.4 | 88.28 | 65.99 | 76.97 |
| 5 | 0.352 | 16/16 | 0.387 | 16/16 | 86.76 | 82.55 | 78.46 | 78.62 |
| 6 | 0.2657 | 16/16 | 0.3487 | 16/16 | 98.86 | 89.55 | 89.82 | 81.75 |
| 7 | 0.3159 | 16/16 | 0.2821 | 16/16 | 86.67 | 85.9 | 78.21 | 72.18 |
| 8 | 0.3457 | 16/16 | 0.3234 | 16/16 | 87.84 | 78.37 | 69.73 | 64.7 |

- **Truncated falloff medians:** flux = `0.3521`, uniform = `0.3473`
- **Truncated falloff test:** Mann–Whitney `U = 30.0`, one-sided (flux < uniform) `p = 0.439239`
- **H1b verdict:** **NOT SUPPORTED**
- **Gap check (reported only):** median per-run minimum `gap_s_trunc`: flux = `78.08` vs uniform = `75.21` cells; Mann–Whitney `U = 39.0`, one-sided (flux > uniform) `p = 0.252681`

### Pooled flux profile from truncated end (normalised by 30–40 cell median |q|)

- **Normalisation denominators (pooled 30–40 cell median `|q|`):** flux = `0.007808`, uniform = `0.008911`

| Arc dist from trunc end (cells) | Flux n | Flux median |q| | Flux norm |q| | Uniform n | Uniform median |q| | Uniform norm |q| |
|---|---|---|---|---|---|---|
| 0–5 | 198 | 0.002459 | 0.315 | 202 | 0.003296 | 0.3699 |
| 5–10 | 177 | 0.002931 | 0.3754 | 195 | 0.003322 | 0.3728 |
| 10–15 | 183 | 0.003475 | 0.4451 | 172 | 0.004248 | 0.4768 |
| 15–20 | 172 | 0.003767 | 0.4824 | 174 | 0.00464 | 0.5208 |
| 20–25 | 191 | 0.004639 | 0.5942 | 162 | 0.005291 | 0.5938 |
| 25–30 | 180 | 0.005831 | 0.7468 | 174 | 0.007224 | 0.8107 |
| 30–35 | 178 | 0.006967 | 0.8923 | 164 | 0.008434 | 0.9464 |
| 35–40 | 182 | 0.008249 | 1.0565 | 166 | 0.009866 | 1.1072 |
| 40–45 | 170 | 0.009604 | 1.23 | 167 | 0.011581 | 1.2996 |
| 45–50 | 190 | 0.012081 | 1.5473 | 180 | 0.014406 | 1.6167 |
| 50–55 | 175 | 0.014637 | 1.8746 | 175 | 0.014796 | 1.6605 |
| 55–60 | 192 | 0.015894 | 2.0356 | 186 | 0.01905 | 2.1378 |

## H2 — Threshold artefact

- **Declared criterion:** At `r̄ = 100`, `trunk_reach` gap at absolute thresholds `D ≥ (0.1, 0.2, 0.3, 0.5)` via `rel = thr / maxD`. **SUPPORTED** if at ≥ 3 of 4 thresholds `median(flux gap) − median(uniform gap) < 5.0` cells. **NOT SUPPORTED** if at ≥ 3 of 4 thresholds `median(flux gap) > median(uniform gap)` with one-sided Mann–Whitney (flux > uniform) `p < 0.05`. Otherwise **INCONCLUSIVE**.

| Seed | Flux maxD | Unif maxD | Flux D≥0.1 | Unif D≥0.1 | Flux D≥0.2 | Unif D≥0.2 | Flux D≥0.3 | Unif D≥0.3 | Flux D≥0.5 | Unif D≥0.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 2.172 | 2.346 | 57.69 | 48.83 | 63.53 | 54.54 | 78.27 | 71.48 | 80.65 | 71.48 |
| 2 | 2.899 | 3.113 | 53.29 | 49.3 | 53.29 | 64.34 | 70.74 | 70.85 | 80.88 | 79.4 |
| 3 | 3.985 | 3.455 | 58.83 | 50.6 | 62.56 | 60.77 | 72.44 | 66.7 | 82.29 | 79.81 |
| 4 | 2.332 | 2.345 | 53.72 | 55.07 | 60.04 | 67.22 | 72.95 | 73.86 | 86.82 | 81.03 |
| 5 | 2.512 | 2.542 | 53.45 | 47.5 | 69.86 | 70.48 | 71.07 | 73.72 | 81.86 | 79.2 |
| 6 | 4.501 | 3.655 | 61.13 | 56.21 | 66.99 | 56.21 | 70.94 | 73.27 | 83.7 | 73.27 |
| 7 | 2.352 | 2.586 | 51.52 | 48.12 | 61.7 | 54.31 | 73.91 | 66.76 | 82.12 | 75.42 |
| 8 | 2.224 | 1.973 | 56.9 | 52.06 | 64.04 | 57.62 | 68.84 | 64.46 | 79.89 | 75.69 |

| Threshold | Flux median gap | Uniform median gap | Δ (flux − unif) | MW U | One-sided p (flux > unif) | thr > maxD (flux/unif) |
|---|---|---|---|---|---|---|
| D ≥ 0.1 | 55.31 | 49.95 | 5.36 | 55.0 | 0.007382 | 0/0 |
| D ≥ 0.2 | 63.04 | 59.2 | 3.84 | 37.0 | 0.322688 | 0/0 |
| D ≥ 0.3 | 71.75 | 71.17 | 0.59 | 40.0 | 0.220901 | 0/0 |
| D ≥ 0.5 | 81.99 | 77.45 | 4.54 | 61.0 | 0.000544 | 0/0 |

- **Threshold counts:** Δ < 5.0 at `3/4` thresholds; flux > unif with `p < 0.05` at `2/4` thresholds.
- **Verdict:** **SUPPORTED**

## H3a — Per-sector speed vs gap (flux mode)

- **Declared criterion:** Per sector (`16` sectors), speed `v_s = (r_s(r̄=100) − r_s(r̄=80)) / (t100 − t80)` correlated via Spearman rank correlation (with tie-averaging) against sector arc-length gap `gap_s` at `r̄ = 100`. One-sided Wilcoxon signed-rank test (`SignedRankTest`) across seeds that `ρ > 0`. **SUPPORTED** if `median(ρ) ≥ 0.3` AND `p < 0.05`. **NOT SUPPORTED** if `median(ρ) ≤ 0.0`. Otherwise **INCONCLUSIVE**.

| Seed | t80 | t100 | Mean sector speed | Median sector gap_s | Spearman ρ |
|---|---|---|---|---|---|
| 1 | 68.0 | 104.0 | 0.5341 | 95.75 | -0.0824 |
| 2 | 68.0 | 104.0 | 0.5363 | 100.66 | -0.4676 |
| 3 | 68.0 | 104.0 | 0.5371 | 102.03 | -0.0588 |
| 4 | 68.0 | 104.0 | 0.5374 | 94.39 | -0.65 |
| 5 | 68.0 | 104.0 | 0.5337 | 97.83 | -0.3441 |
| 6 | 68.0 | 104.0 | 0.5375 | 106.2 | -0.3 |
| 7 | 68.0 | 104.0 | 0.5371 | 97.21 | -0.8206 |
| 8 | 68.0 | 104.0 | 0.5365 | 90.12 | -0.4047 |

- **Median Spearman ρ:** `-0.3744`
- **Test statistic & p-value:** Wilcoxon signed-rank `W = 0.0`, one-sided (ρ > 0) `p = 1.000000`
- **Verdict:** **NOT SUPPORTED**

## H3b — Speed-matched control

- **Declared criterion:** Run `uniform_matched` with `fill = 308 × v_flux / v_unif` (using this script's own F8 speeds). At `r̄ = 100`, compare relative trunk gap (`trunk_reach`, `rel = 0.1`): `Δ = median(flux) − median(uniform)`, `closure = (median(uniform_matched) − median(uniform)) / Δ`. **SUPPORTED** if `closure ≥ 0.5` AND one-sided Mann–Whitney (`uniform_matched > uniform`) `p < 0.05`. **NOT SUPPORTED** if `closure < 0.25`. Otherwise **INCONCLUSIVE** (also **INCONCLUSIVE** if `|v_matched − v_flux| / v_flux > 0.05`).

| Seed | Flux speed | Uniform speed | Matched speed | Flux gap | Uniform gap | Matched gap |
|---|---|---|---|---|---|---|
| 1 | 0.7011 | 0.7009 | 0.7009 | 63.53 | 59.08 | 59.08 |
| 2 | 0.7007 | 0.7009 | 0.7011 | 70.74 | 70.85 | 70.85 |
| 3 | 0.7005 | 0.6989 | 0.6993 | 75.05 | 69.94 | 68.28 |
| 4 | 0.7007 | 0.7006 | 0.7007 | 60.04 | 69.91 | 69.91 |
| 5 | 0.7006 | 0.6992 | 0.6993 | 69.86 | 70.48 | 70.48 |
| 6 | 0.7001 | 0.7019 | 0.7026 | 80.34 | 73.27 | 73.27 |
| 7 | 0.7011 | 0.6998 | 0.6994 | 67.72 | 66.76 | 67.94 |
| 8 | 0.7006 | 0.6999 | 0.7001 | 64.04 | 57.62 | 57.62 |

- **Speed matching:** `v_flux = 0.7007`, `v_unif = 0.7003`, `matched_fill = 308.1736`, `v_matched = 0.7004` (relative diff `0.03%`, within 5%: `true`)
- **Medians:** flux = `68.79`, uniform = `69.93`, uniform_matched = `69.09` cells; `Δ = -1.14`, `closure = 0.7316`
- **Test statistic & p-value:** Mann–Whitney `U = 31.0`, one-sided (uniform_matched > uniform) `p = 0.562863`
- **Verdict:** **INCONCLUSIVE**
