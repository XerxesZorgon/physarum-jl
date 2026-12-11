# Archived Code and Prototypes

Files in `archive/` are preserved for historical reference and reproducibility of intermediate investigations, and are **not** on the article's active code path (`FrontVein` + article figure/experiment scripts).

## `archive/src/`
- `Model.jl`, `Step.jl`, `Measure.jl`, `Experiment.jl`, `Tune.jl`, `Analysis.jl`, `Visualise.jl` — original v0.1/v0.2 `Agents.jl` simulation and analysis pipeline, superseded by `FrontVein`.
- `Explorer/` — Jones (2010/2011) semi-continuous exploration model (M12–M13), superseded by the coupled front-vein model.

## `archive/test/`
- `test_model.jl`, `test_step.jl`, `test_measure.jl`, `test_experiment.jl`, `test_integration.jl`, `test_performance.jl`, `test_v02.jl` — unit and integration tests for the archived v0.1/v0.2 `Agents.jl` model.
- `explorer/` — unit and fingerprint tests for the archived `Explorer` module.

## `archive/scripts/`
- `spikes/` — early exploratory spike scripts (S1–S3) used to prototype front and vein representations before `FrontVein` was built.
- `analyse.jl`, `pilot_uniform_v02.jl`, `pilot_v02.jl`, `run_experiment.jl`, `tune.jl` — experiment, pilot, and tuning drivers for the archived v0.1/v0.2 `Agents.jl` model.
- `fingerprint_explorer.jl`, `plot_explorer.jl`, `run_explorer.jl` — runner, plotting, and fingerprint scripts for the archived `Explorer` module.
- `demo_frontvein.jl`, `demo_prune.jl` — interactive video/stills demonstration scripts not used to generate the article's figures or tables.
- `nakagaki_retract_post.jl`, `nakagaki_retract_post_a1.jl` — post-arrival retraction experiments (including the first D-based retraction rule, which cut the body off from the food); kept as part of the research record described in the article.
- `diagnose_shells.jl`, `diagnose_trunk_lag.jl` — diagnostic scripts investigating shell geometry and trunk lag; kept as part of the research record described in the article.

## `archive/netlogo/`
- `netlogo/` — NetLogo demonstration model of the v0.2 `:uniform` design, not part of the Julia article pipeline.

## `archive/root-prototypes/`
- `Physarum.nlogox`, `Slime mold search.nlogo`, `slime.nlogo` — early NetLogo exploratory prototypes from the repository root, predating the Julia `FrontVein` model.
- `oregonator_deriv.m`, `oregonator_parameters.m` — early MATLAB Oregonator ODE prototype files, unrelated to the article's `FrontVein` pipeline.
