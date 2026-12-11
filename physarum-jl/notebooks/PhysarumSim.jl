### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ aa000000-0000-0000-0000-000000000001
begin
    import Pkg
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()

    using Revise
    using CairoMakie
    using PlutoUI
    using Statistics
    using Printf
    import Agents: abmproperties, step!

    # Direct includes to bypass the module boundary
    include("../src/Model.jl")
    include("../src/Step.jl")
    include("../src/Measure.jl")
    include("../src/Experiment.jl")
    include("../src/Tune.jl")
    include("../src/Analysis.jl")
    include("../src/Visualise.jl")
    include("../src/TeroModel.jl")
end

# ╔═╡ aa000000-0000-0000-0000-000000000002
md"""
# Physarum polycephalum and Snell's Law of Refraction
*Does slime mold find the path of least time?*

This notebook compares two pathfinding models for *Physarum*:
1. **Jones (2010)** — Agents deposit and follow a chemoattractant trail.
2. **Tero (2007)** — Cytoplasmic tubes adapt by minimizing power dissipation.
"""

# ╔═╡ aa000000-0000-0000-0000-000000000003
# Load tuned parameter baseline from Monte Carlo calibration
BASE = load_params(joinpath(@__DIR__, "..", "results", "tuned_params.json"))

# ╔═╡ aa000000-0000-0000-0000-000000000004
md"""
---
## Parameters
Set the zone speeds, model parameters, and Monte Carlo replicates below.
"""

# ╔═╡ aa000000-0000-0000-0000-000000000005
@bind ui PlutoUI.combine() do Child
    md"""
    **Condition:** $(Child(:condition, PlutoUI.Select(["A - fast Zone 1, slow Zone 2", "B - slow Zone 1, fast Zone 2", "C - control (equal speeds)"])))
    
    **v1** (Zone 1 speed) $(Child(:v1, PlutoUI.Slider(0.1:0.1:2.0, default=1.0, show_value=true)))
    
    **v2** (Zone 2 speed) $(Child(:v2, PlutoUI.Slider(0.1:0.1:2.0, default=0.5, show_value=true)))
    
    **decay_rate** $(Child(:decay_rate, PlutoUI.Slider(0.01:0.01:0.40, default=0.18, show_value=true)))
    
    **max_ticks** $(Child(:max_ticks, PlutoUI.Slider(500:500:5000, default=2000, show_value=true)))
    
    **MC Replicates** $(Child(:n_reps, PlutoUI.Slider(5:5:100, default=20, show_value=true)))
    
    **Tero Noise Factor** $(Child(:tero_noise, PlutoUI.Slider(0.0:0.01:0.5, default=0.05, show_value=true)))
    """
end

# ╔═╡ aa000000-0000-0000-0000-000000000006
sim_params = begin
    # Ensure the UI bond has synchronized
    ui 
    
    let
        if !hasproperty(ui, :condition) || isnothing(ui.condition)
            nothing
        else
            cond = startswith(ui.condition, "A") ? :A :
                   startswith(ui.condition, "B") ? :B : :C

            PhysarumParams(BASE;
                condition      = cond,
                v1             = ui.v1,
                v2             = ui.v2,
                decay_rate     = ui.decay_rate,
                max_ticks      = ui.max_ticks)
        end
    end
end

# ╔═╡ aa000000-0000-0000-0000-000000000007
tero_params = begin
    ui
    let
        if !hasproperty(ui, :condition) || isnothing(ui.condition)
            nothing
        else
            cond = startswith(ui.condition, "A") ? :A :
                   startswith(ui.condition, "B") ? :B : :C
                   
            TeroParams(; condition=cond, v1=ui.v1, v2=ui.v2, n_grid=101)
        end
    end
end

# ╔═╡ aa000000-0000-0000-0000-000000000008
md"""
---
## Single run — Jones agent model
"""

# ╔═╡ aa000000-0000-0000-0000-000000000009
@bind run_jones PlutoUI.Button("Run Jones Animation")

# ╔═╡ aa000000-0000-0000-0000-000000000010
let
    # Require button click and valid params
    run_jones
    if !isnothing(sim_params)
        m = build_model(sim_params, 42)
        
        n = sim_params.world_size
        xr = range(-100, 100, length=n)
        yr = range(-100, 100, length=n)
        
        fig = Figure(size=(560, 530))
        ax = Axis(fig[1, 1]; title="Jones model evolution", xlabel="x", ylabel="y")
        
        # We need an Observable for the chemo field
        chemo_obs = Observable(copy(abmproperties(m).chemo))
        
        heatmap!(ax, xr, yr, chemo_obs; colormap=:hot, colorrange=(0, sim_params.food_chemo))
        hlines!(ax, [0.0]; color=:cyan, linewidth=2, linestyle=:dash, label="Zone boundary")
        
        sx = netlogo_x(patch_idx(sim_params.source_sim[1]))
        sy = netlogo_y(patch_idx(sim_params.source_sim[2]))
        fx = netlogo_x(patch_idx(sim_params.food_sim[1]))
        fy = netlogo_y(patch_idx(sim_params.food_sim[2]))
        scatter!(ax, [sx], [sy]; color=:dodgerblue, markersize=18, label="Source")
        scatter!(ax, [fx], [fy]; color=:limegreen, markersize=18, label="Food")
        
        out_path = joinpath(@__DIR__, "..", "results", "jones.mp4")
        
        # Create output directory if it does not exist
        isdir(dirname(out_path)) || mkpath(dirname(out_path))
        
        record(fig, out_path, 1:sim_params.max_ticks; framerate=60) do tick
            step!(m, 1)
            # Update the observable with the new field every 10 ticks to speed up rendering
            if tick % 10 == 0 || tick == sim_params.max_ticks
                chemo_obs[] = copy(abmproperties(m).chemo)
            end
        end
        
        PlutoUI.LocalResource(out_path)
    end
end

# ╔═╡ aa000000-0000-0000-0000-000000000014
md"""
---
## Monte Carlo — Jones model
"""

# ╔═╡ aa000000-0000-0000-0000-000000000015
@bind run_jones_mc PlutoUI.Button("Run Jones Monte Carlo")

# ╔═╡ aa000000-0000-0000-0000-000000000016
let
    run_jones_mc
    if !isnothing(sim_params)
        results = monte_carlo(sim_params, 10, 42)
        out_dir = joinpath(@__DIR__, "..", "results")
        save_runs(results, out_dir)
        md"Jones MC completed and saved to `$(out_dir)`!"
    end
end

# ╔═╡ aa000000-0000-0000-0000-000000000017
md"""
---
## Monte Carlo — Tero ODE model
"""

# ╔═╡ aa000000-0000-0000-0000-000000000018
@bind tero_mc_ui PlutoUI.combine() do Child
    md"""
    Tero Randomization controls:
    Gamma Variation (±): $(Child(:gamma_var, PlutoUI.Slider(0.0:0.1:2.0, default=0.2)))
    Mu Variation (±): $(Child(:mu_var, PlutoUI.Slider(0.0:0.1:1.0, default=0.2)))
    Number of runs: $(Child(:n_runs, PlutoUI.Slider(1:20, default=5)))
    """
end

# ╔═╡ aa000000-0000-0000-0000-000000000019
@bind run_tero_mc PlutoUI.Button("Run Tero Monte Carlo")

# ╔═╡ aa000000-0000-0000-0000-000000000020
let
    run_tero_mc
    tero_mc_ui
    if !isnothing(tero_params) && !ismissing(tero_mc_ui) && hasproperty(tero_mc_ui, :gamma_var)
        n = tero_mc_ui.n_runs
        results = []
        for i in 1:n
            d_gamma = (rand() * 2 - 1) * tero_mc_ui.gamma_var
            d_mu = (rand() * 2 - 1) * tero_mc_ui.mu_var
            
            p = TeroParams(
                n_grid=tero_params.n_grid,
                v1=tero_params.v1,
                v2=tero_params.v2,
                gamma=max(0.1, tero_params.gamma + d_gamma),
                mu=max(0.1, tero_params.mu + d_mu),
                t_span=tero_params.t_span,
                condition=tero_params.condition
            )
            
            sol, edges, lengths, n_nodes = solve_tero(p)
            x_cross = tero_x_cross(sol, edges, p)
            push!(results, (gamma=p.gamma, mu=p.mu, x_cross=x_cross))
        end
        DataFrame(results)
    end
end

# ╔═╡ aa000000-0000-0000-0000-000000000011
md"""
---
## Single run — Tero ODE model
"""

# ╔═╡ aa000000-0000-0000-0000-000000000012
@bind run_tero PlutoUI.Button("Run Tero Animation")

# ╔═╡ aa000000-0000-0000-0000-000000000013
let
    run_tero
    if !isnothing(tero_params)
        sol, edges, lengths, n_nodes = solve_tero(tero_params)
        
        n = tero_params.n_grid
        xr = range(-75, 75, length=n)
        yr = range(-75, 75, length=n)
        
        fig = Figure(size=(560, 530))
        ax = Axis(fig[1, 1]; title="Tero model evolution", xlabel="x", ylabel="y")
        
        function build_field(D_vec)
            field = zeros(n, n)
            for (k, (ni, nj)) in enumerate(edges)
                ii = (ni - 1) % n + 1
                ji = (ni - 1) ÷ n + 1
                ij = (nj - 1) % n + 1
                jj = (nj - 1) ÷ n + 1
                d  = max(D_vec[k], 0.0)
                field[ii, ji] += d
                field[ij, jj] += d
            end
            return field
        end
        
        tero_obs = Observable(build_field(sol(sol.t[1])))
        
        # colorrange depends on max flow, we dynamically fix it to 95th percentile of final frame to avoid flickering
        final_D = build_field(sol(sol.t[end]))
        cmax = max(1e-3, quantile(vec(final_D), 0.95))
        heatmap!(ax, xr, yr, tero_obs; colormap=:viridis, colorrange=(0, cmax))
        hlines!(ax, [0.0]; color=:red, linewidth=2, linestyle=:dash, label="Zone boundary")
        
        # Overlay source and food positions
        sx, sy, fx, fy = tero_node_xy(tero_params)
        scatter!(ax, [sx], [sy]; color=:dodgerblue, markersize=18, label="Source")
        scatter!(ax, [fx], [fy]; color=:limegreen, markersize=18, label="Food")
        
        out_path = joinpath(@__DIR__, "..", "results", "tero.mp4")
        isdir(dirname(out_path)) || mkpath(dirname(out_path))
        
        record(fig, out_path, range(sol.t[1], sol.t[end], length=120); framerate=30) do t
            tero_obs[] = build_field(sol(t))
        end
        
        PlutoUI.LocalResource(out_path)
    end
end

# ╔═╡ Cell order:
# ╟─aa000000-0000-0000-0000-000000000001
# ╟─aa000000-0000-0000-0000-000000000002
# ╟─aa000000-0000-0000-0000-000000000003
# ╟─aa000000-0000-0000-0000-000000000004
# ╟─aa000000-0000-0000-0000-000000000005
# ╟─aa000000-0000-0000-0000-000000000006
# ╟─aa000000-0000-0000-0000-000000000007
# ╟─aa000000-0000-0000-0000-000000000008
# ╟─aa000000-0000-0000-0000-000000000009
# ╟─aa000000-0000-0000-0000-000000000010
# ╟─aa000000-0000-0000-0000-000000000011
# ╟─aa000000-0000-0000-0000-000000000012
# ╟─aa000000-0000-0000-0000-000000000013
# ╟─aa000000-0000-0000-0000-000000000014
# ╟─aa000000-0000-0000-0000-000000000015
# ╟─aa000000-0000-0000-0000-000000000016
# ╟─aa000000-0000-0000-0000-000000000017
# ╟─aa000000-0000-0000-0000-000000000018
# ╟─aa000000-0000-0000-0000-000000000019
# ╟─aa000000-0000-0000-0000-000000000020
