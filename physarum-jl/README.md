# physarum-jl

## What this is

`FrontVein` is a Julia model of *Physarum polycephalum* plasmodial growth and adaptive vein-network formation, coupling a supply-driven growing body with Kirchhoff flow and Poiseuille conductance adaptation on a Delaunay network. It is the simulation code behind the Wild Peaches article *"Does Slime Mold Refract?"* ([https://wildpeaches.xyz](https://wildpeaches.xyz)). Release `v1.0-article` reproduces every number, table, and figure in the article.

## Install

Requires **Julia 1.12.1** (`juliaup add 1.12.1`):

```bash
git clone https://github.com/XerxesZorgon/physarum-jl.git
cd physarum-jl/physarum-jl
julia --project -e 'using Pkg; Pkg.instantiate()'
```

First-time installation and precompilation take about 15 minutes (910 s recorded on a fresh depot).

## Check your install

Run the unit and integration test suite (3,403 tests, about 1 minute):

```bash
julia --project -t auto test/runtests.jl
```

Run the deterministic behaviour fingerprint and verify that its output matches `results/frontvein_fingerprint.txt` exactly:

```bash
julia --project scripts/fingerprint_frontvein.jl
```

## Reproduce the article

| Article result | Script | Results folder | Runtime (12 threads) |
|---|---|---|---|
| Speed experiment: main test (sides A, B and no-boundary control; two decay rates; 20 seeds) | `scripts/snell_pilot.jl` | `results/snell_pilot/` | not recorded |
| Speed experiment: evenly fed vs vein-fed front | `scripts/snell_front.jl` | `results/snell_front/` | 602.4 s (~10 min) |
| Speed experiment: 200-time-unit settle after arrival | `scripts/snell_settle.jl` | `results/snell_settle/` | 1562.1 s (~26 min) |
| Checks against real growth (lobed front, holes, trunks, winding lane) | `scripts/fidelity_frontvein.jl` | `results/frontvein_fidelity/` | 1180.7 s (~20 min) |
| Light experiment: grown start, μ = 1.3 and μ = 1.0 | `scripts/nakagaki_grown.jl` | `results/nakagaki_grown/` | 2196.0 s (~37 min) |
| Light experiment: μ switched after food is found (1.3 → 1.0 and 1.0 → 1.3) | `scripts/nakagaki_musplit.jl` | `results/nakagaki_musplit/` | 2030.8 s (~34 min) |
| Light experiment: grown start, μ sweep (1.0, 1.1, 1.2; 1.3 taken from the grown run) | `scripts/nakagaki_musweep.jl` | `results/nakagaki_musweep/` | 3322.1 s (~55 min) |
| Light experiment: sheet start, no retraction | `scripts/nakagaki_sheet.jl` | `results/nakagaki_sheet/` | 2437.4 s (~41 min) |
| Light experiment: sheet start with retraction, seeds 1–10 | `scripts/nakagaki_sheet_retract.jl` | `results/nakagaki_sheet_retract/` | 4613.5 s (~77 min) |
| Confirmation on fresh seeds 11–20 | `scripts/nakagaki_sheet_retract.jl --first-seed 11 --out results/nakagaki_sheet_retract_s11_20` | `results/nakagaki_sheet_retract_s11_20/` | 4550.2 s (~76 min) |
| Figures 1 and 2 (arena, speed lobes) | `scripts/article_figures_2.jl` | `results/article_figures/` | 124.8 s (~2 min) |
| Figures 3–5 (grown vs sheet, summary, animation) and the risk table | `scripts/article_figures.jl` | `results/article_figures/` | 177.6 s (~3 min) |

> **Note:** Experiment scripts write to `results/<name>/` by default and overwrite the committed reports; pass `--out DIR` to write elsewhere. The figure scripts read the committed results and write to `results/article_figures/`.

## Design decisions

Architecture Decision Records for the project are indexed in [docs/adr/README.md](docs/adr/README.md).

## Archived code

Earlier prototypes and superseded simulation models are preserved in [archive/README.md](archive/README.md), and the full pre-cleanup research history is tagged at `v0.9-research-record`.

## License

MIT — see [LICENSE](LICENSE).
