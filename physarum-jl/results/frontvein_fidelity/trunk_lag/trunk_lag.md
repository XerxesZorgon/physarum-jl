# FrontVein Trunk-Lag Diagnostic Report (D2, Task 082)

- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, stop at `r̄ ≥ 100.0`)
- **Seeds:** 1–8 (`24` total runs: `flux`, `uniform`, `uniform_matched`)
- **Wall-clock time:** 218.9 s
- **Baseline F8 middle-half speeds (to `r̄ = 100`):** flux = `0.699 ± 0.0012`, uniform = `0.7003 ± 0.001` cells/tu
- **Matched control:** `fill = 307.445` (`308 × v_flux / v_unif`), measured speed = `0.6995 ± 0.001` cells/tu (relative diff vs `v_flux`: `0.07%`)
- **Relative trunk gap (`rel = 0.1`) at `r̄ = 100`:** flux = `38.89 ± 6.05` (median `38.23`), uniform = `24.42 ± 6.42` (median `23.59`), uniform_matched = `25.58 ± 6.94` (median `26.02`) cells

| Hypothesis | Summary | Test statistic & p-value | Verdict |
|---|---|---|---|
| H1 (rim spreading) | median falloff: flux `0.0` vs unif `0.4174` | MW `U = 0.0`, one-sided `p = 0.000341` | **SUPPORTED** |
| H1b (rim-hugging check / truncated) | median trunc falloff: flux `0.1344` vs unif `0.1349` (artefact=YES; ff frac flux `1.0` vs unif `1.0`) | MW `U = 33.0`, one-sided `p = 0.560761` | **INCONCLUSIVE** |
| H2 (threshold artefact) | 1/4 with Δ<5; 3/4 with flux>unif & p<0.05 | D≥0.1: Δ=10.47 (p=7.770e-05); D≥0.2: Δ=11.67 (p=7.770e-05); D≥0.3: Δ=6.12 (p=0.024942); D≥0.5: Δ=3.61 (p=0.252681) | **NOT SUPPORTED** |
| H3a (sector speed vs gap) | median Spearman `ρ = -0.7221` | Wilcoxon `W = 0.0`, one-sided `p = 1.000000` | **NOT SUPPORTED** |
| H3b (speed-matched control) | median gap: matched `26.02` vs unif `23.59` (closure `0.1658`) | MW `U = 35.0`, one-sided `p = 0.396299` | **NOT SUPPORTED** |

## H1 — Rim spreading

- **Declared criterion:** Per sector path (16 sectors), `falloff = median(|q| at 0–10 cells from frontier) / median(|q| at 30–40 cells from frontier)`; per run, median across valid sectors at `r̄ = 100`. **SUPPORTED** if `median(flux falloff) < 0.5` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < 0.05`. **NOT SUPPORTED** if `median(flux falloff) ≥ median(uniform falloff)`. Otherwise **INCONCLUSIVE**.

| Seed | Flux falloff | Flux valid sectors | Uniform falloff | Uniform valid sectors |
|---|---|---|---|---|
| 1 | 0.0 | 8/16 | 0.3964 | 16/16 |
| 2 | 0.0 | 11/16 | 0.4376 | 16/16 |
| 3 | 0.0216 | 8/16 | 0.2236 | 16/16 |
| 4 | 0.0 | 12/16 | 0.4214 | 16/16 |
| 5 | 0.0 | 12/16 | 0.5065 | 16/16 |
| 6 | 0.0 | 9/16 | 0.6357 | 16/16 |
| 7 | 0.0 | 7/16 | 0.2594 | 16/16 |
| 8 | 0.0826 | 9/16 | 0.4134 | 16/16 |

- **Medians:** flux = `0.0`, uniform = `0.4174`
- **Test statistic & p-value:** Mann–Whitney `U = 0.0`, one-sided (flux < uniform) `p = 0.000341`
- **Verdict:** **SUPPORTED**

## H1b — Rim-hugging artefact check and truncated paths

- **Declared criteria:**
  - **Artefact flag:** if the median (over flux runs) fraction of frontier–frontier edges in the 0–10 band of the original 16 sector paths is `> 0.5`, state "H1 verdict is a rim-hugging artefact".
  - **Truncated-path verdict (`falloff_trunc`):** truncate each of the 16 sector paths at the FIRST frontier node reached walking out from the inoculum; recompute `falloff_trunc` (0–10 vs 30–40 cells from the truncated end). **SUPPORTED** if `median(flux) < 0.5` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < 0.05`. **NOT SUPPORTED** if `median(flux) ≥ median(uniform)`. Otherwise **INCONCLUSIVE**.
  - **Gap check (reported only):** median of the per-run minimum `gap_s_trunc` over the 16 sectors, flux vs uniform, with one-sided Mann–Whitney `p` (flux > uniform).

### Rim-band diagnosis (original 16 sector paths, 0–10 cells)

| Seed | Flux FF frac | Flux |q|==0 frac | Uniform FF frac | Uniform |q|==0 frac |
|---|---|---|---|---|
| 1 | 1.0 | 1.0 | 1.0 | 0.0 |
| 2 | 1.0 | 1.0 | 1.0 | 0.0 |
| 3 | 1.0 | 1.0 | 1.0 | 0.0 |
| 4 | 1.0 | 1.0 | 1.0 | 0.0 |
| 5 | 1.0 | 1.0 | 1.0 | 0.0 |
| 6 | 1.0 | 1.0 | 1.0 | 0.0 |
| 7 | 1.0 | 1.0 | 1.0 | 0.0 |
| 8 | 1.0 | 1.0 | 1.0 | 0.0 |

- **Medians (frontier–frontier fraction):** flux = `1.0`, uniform = `1.0`
- **Medians (`|q| == 0` fraction):** flux = `1.0`, uniform = `0.0`
- **Artefact flag:** FIRED (`1.0 > 0.5`): **H1 verdict is a rim-hugging artefact**.

### Truncated-path falloff and gap (cut at first frontier node)

| Seed | Flux falloff_trunc | Flux valid | Unif falloff_trunc | Unif valid | Flux med gap_trunc | Unif med gap_trunc | Flux min gap_trunc | Unif min gap_trunc |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.1573 | 16/16 | 0.1741 | 16/16 | 46.21 | 31.33 | 37.52 | 22.76 |
| 2 | 0.0931 | 16/16 | 0.144 | 16/16 | 52.67 | 51.51 | 39.04 | 31.75 |
| 3 | 0.1399 | 16/16 | 0.1904 | 16/16 | 62.28 | 69.73 | 49.15 | 42.87 |
| 4 | 0.1617 | 16/16 | 0.1453 | 16/16 | 58.86 | 40.56 | 39.74 | 28.02 |
| 5 | 0.118 | 16/16 | 0.0734 | 16/16 | 51.2 | 28.73 | 42.51 | 20.93 |
| 6 | 0.1041 | 16/16 | 0.1226 | 16/16 | 74.94 | 41.64 | 56.33 | 30.09 |
| 7 | 0.1812 | 16/16 | 0.0828 | 16/16 | 42.63 | 36.52 | 36.42 | 24.01 |
| 8 | 0.1288 | 16/16 | 0.1259 | 16/16 | 52.37 | 37.35 | 45.55 | 16.48 |

- **Truncated falloff medians:** flux = `0.1344`, uniform = `0.1349`
- **Truncated falloff test:** Mann–Whitney `U = 33.0`, one-sided (flux < uniform) `p = 0.560761`
- **H1b verdict:** **INCONCLUSIVE**
- **Gap check (reported only):** median per-run minimum `gap_s_trunc`: flux = `41.13` vs uniform = `26.01` cells; Mann–Whitney `U = 59.0`, one-sided (flux > uniform) `p = 0.001476`

### Pooled flux profile from truncated end (normalised by 30–40 cell median |q|)

- **Normalisation denominators (pooled 30–40 cell median `|q|`):** flux = `0.032498`, uniform = `0.054985`

| Arc dist from trunc end (cells) | Flux n | Flux median |q| | Flux norm |q| | Uniform n | Uniform median |q| | Uniform norm |q| |
|---|---|---|---|---|---|---|
| 0–5 | 189 | 0.003827 | 0.1178 | 186 | 0.005436 | 0.0989 |
| 5–10 | 185 | 0.005073 | 0.1561 | 187 | 0.008327 | 0.1514 |
| 10–15 | 173 | 0.00822 | 0.253 | 171 | 0.012778 | 0.2324 |
| 15–20 | 182 | 0.009328 | 0.287 | 188 | 0.019 | 0.3456 |
| 20–25 | 186 | 0.014498 | 0.4461 | 159 | 0.021861 | 0.3976 |
| 25–30 | 187 | 0.018765 | 0.5774 | 179 | 0.035478 | 0.6452 |
| 30–35 | 192 | 0.02581 | 0.7942 | 164 | 0.049282 | 0.8963 |
| 35–40 | 180 | 0.038447 | 1.1831 | 165 | 0.066825 | 1.2153 |
| 40–45 | 161 | 0.046966 | 1.4452 | 168 | 0.074788 | 1.3602 |
| 45–50 | 173 | 0.054547 | 1.6785 | 177 | 0.084963 | 1.5452 |
| 50–55 | 182 | 0.04907 | 1.5099 | 163 | 0.097415 | 1.7717 |
| 55–60 | 186 | 0.08408 | 2.5873 | 188 | 0.104519 | 1.9009 |

## H2 — Threshold artefact

- **Declared criterion:** At `r̄ = 100`, `trunk_reach` gap at absolute thresholds `D ≥ (0.1, 0.2, 0.3, 0.5)` via `rel = thr / maxD`. **SUPPORTED** if at ≥ 3 of 4 thresholds `median(flux gap) − median(uniform gap) < 5.0` cells. **NOT SUPPORTED** if at ≥ 3 of 4 thresholds `median(flux gap) > median(uniform gap)` with one-sided Mann–Whitney (flux > uniform) `p < 0.05`. Otherwise **INCONCLUSIVE**.

| Seed | Flux maxD | Unif maxD | Flux D≥0.1 | Unif D≥0.1 | Flux D≥0.2 | Unif D≥0.2 | Flux D≥0.3 | Unif D≥0.3 | Flux D≥0.5 | Unif D≥0.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.578 | 1.188 | 30.51 | 17.07 | 36.44 | 29.97 | 45.0 | 37.71 | 53.77 | 60.48 |
| 2 | 1.401 | 1.466 | 31.08 | 25.92 | 38.26 | 30.72 | 38.26 | 40.96 | 39.79 | 70.85 |
| 3 | 2.287 | 1.687 | 33.1 | 23.43 | 44.22 | 34.22 | 46.03 | 40.06 | 63.99 | 52.51 |
| 4 | 1.54 | 1.321 | 29.27 | 24.28 | 37.74 | 32.7 | 40.89 | 42.03 | 46.72 | 49.27 |
| 5 | 1.707 | 1.172 | 28.75 | 18.59 | 43.16 | 27.27 | 45.95 | 27.27 | 67.16 | 36.05 |
| 6 | 2.799 | 1.83 | 31.24 | 19.77 | 48.07 | 28.1 | 49.24 | 54.66 | 59.5 | 56.21 |
| 7 | 1.38 | 1.49 | 27.16 | 20.88 | 37.04 | 24.13 | 43.4 | 37.6 | 56.25 | 41.82 |
| 8 | 1.406 | 1.108 | 35.01 | 15.64 | 45.01 | 27.91 | 45.01 | 34.3 | 60.31 | 56.01 |

| Threshold | Flux median gap | Uniform median gap | Δ (flux − unif) | MW U | One-sided p (flux > unif) | thr > maxD (flux/unif) |
|---|---|---|---|---|---|---|
| D ≥ 0.1 | 30.8 | 20.33 | 10.47 | 64.0 | 7.770e-05 | 0/0 |
| D ≥ 0.2 | 40.71 | 29.03 | 11.67 | 64.0 | 7.770e-05 | 0/0 |
| D ≥ 0.3 | 45.0 | 38.88 | 6.12 | 51.0 | 0.024942 | 0/0 |
| D ≥ 0.5 | 57.87 | 54.26 | 3.61 | 39.0 | 0.252681 | 0/0 |

- **Threshold counts:** Δ < 5.0 at `1/4` thresholds; flux > unif with `p < 0.05` at `3/4` thresholds.
- **Verdict:** **NOT SUPPORTED**

## H3a — Per-sector speed vs gap (flux mode)

- **Declared criterion:** Per sector (`16` sectors), speed `v_s = (r_s(r̄=100) − r_s(r̄=80)) / (t100 − t80)` correlated via Spearman rank correlation (with tie-averaging) against sector arc-length gap `gap_s` at `r̄ = 100`. One-sided Wilcoxon signed-rank test (`SignedRankTest`) across seeds that `ρ > 0`. **SUPPORTED** if `median(ρ) ≥ 0.3` AND `p < 0.05`. **NOT SUPPORTED** if `median(ρ) ≤ 0.0`. Otherwise **INCONCLUSIVE**.

| Seed | t80 | t100 | Mean sector speed | Median sector gap_s | Spearman ρ |
|---|---|---|---|---|---|
| 1 | 68.0 | 104.0 | 0.5315 | 106.56 | -0.7206 |
| 2 | 68.0 | 104.0 | 0.5303 | 75.9 | -0.8235 |
| 3 | 68.0 | 104.0 | 0.5271 | 94.95 | -0.7235 |
| 4 | 68.0 | 104.0 | 0.526 | 84.81 | -0.8588 |
| 5 | 68.0 | 104.0 | 0.5286 | 75.72 | -0.6324 |
| 6 | 68.0 | 104.0 | 0.5293 | 103.07 | -0.8206 |
| 7 | 68.0 | 104.0 | 0.5315 | 82.83 | -0.6088 |
| 8 | 68.0 | 104.0 | 0.5311 | 91.67 | -0.6618 |

- **Median Spearman ρ:** `-0.7221`
- **Test statistic & p-value:** Wilcoxon signed-rank `W = 0.0`, one-sided (ρ > 0) `p = 1.000000`
- **Verdict:** **NOT SUPPORTED**

## H3b — Speed-matched control

- **Declared criterion:** Run `uniform_matched` with `fill = 308 × v_flux / v_unif` (using this script's own F8 speeds). At `r̄ = 100`, compare relative trunk gap (`trunk_reach`, `rel = 0.1`): `Δ = median(flux) − median(uniform)`, `closure = (median(uniform_matched) − median(uniform)) / Δ`. **SUPPORTED** if `closure ≥ 0.5` AND one-sided Mann–Whitney (`uniform_matched > uniform`) `p < 0.05`. **NOT SUPPORTED** if `closure < 0.25`. Otherwise **INCONCLUSIVE** (also **INCONCLUSIVE** if `|v_matched − v_flux| / v_flux > 0.05`).

| Seed | Flux speed | Uniform speed | Matched speed | Flux gap | Uniform gap | Matched gap |
|---|---|---|---|---|---|---|
| 1 | 0.7007 | 0.7009 | 0.7006 | 33.22 | 20.89 | 24.73 |
| 2 | 0.6997 | 0.7009 | 0.7001 | 33.91 | 30.72 | 31.03 |
| 3 | 0.6984 | 0.6989 | 0.6983 | 44.22 | 34.22 | 35.39 |
| 4 | 0.6997 | 0.7006 | 0.6996 | 37.74 | 26.29 | 31.36 |
| 5 | 0.699 | 0.6992 | 0.6986 | 38.72 | 18.59 | 18.29 |
| 6 | 0.6974 | 0.7019 | 0.7009 | 49.24 | 28.1 | 27.3 |
| 7 | 0.7001 | 0.6998 | 0.6989 | 31.77 | 20.88 | 20.88 |
| 8 | 0.6973 | 0.6999 | 0.6989 | 42.3 | 15.64 | 15.64 |

- **Speed matching:** `v_flux = 0.699`, `v_unif = 0.7003`, `matched_fill = 307.445`, `v_matched = 0.6995` (relative diff `0.07%`, within 5%: `true`)
- **Medians:** flux = `38.23`, uniform = `23.59`, uniform_matched = `26.02` cells; `Δ = 14.64`, `closure = 0.1658`
- **Test statistic & p-value:** Mann–Whitney `U = 35.0`, one-sided (uniform_matched > uniform) `p = 0.396299`
- **Verdict:** **NOT SUPPORTED**
