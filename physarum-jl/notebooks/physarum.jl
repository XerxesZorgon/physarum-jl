### A Pluto.jl notebook ###
# v1.0.3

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

# ╔═╡ aa000002-0000-0000-0000-000000000002
begin
    import Pkg
    # Activate the physarum-jl project.
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()

    using Revise
    using PhysarumSim
    using CairoMakie
    using PlutoUI
    using Statistics
    using Printf
    # Corrected: Explicitly import step! to evolve the model
    import Agents: abmproperties, step!
end

# ╔═╡ aa000001-0000-0000-0000-000000000001
md"""
# Physarum polycephalum and Snell's Law of Refraction

*Does slime mold find the path of least time?*

---

**Physarum polycephalum** is a single-celled organism that can solve
shortest-path problems by growing a network of cytoplasmic tubes and
pruning away the suboptimal ones. In this simulation, the organism
starts at the lower-left corner and grows toward food at the upper-right,
crossing an environment split into two zones with different movement speeds.

Snell's Law of refraction is usually described for light and predicts
the exact horizontal position where the path of least time crosses
the zone boundary:

$\frac{\sin\theta_1}{v_1} = \frac{\sin\theta_2}{v_2}$

We test this prediction using two independent models:

- **Jones (2010)** — agents deposit and follow a chemoattractant trail2
- **Tero (2007)** — cytoplasmic tubes adapt by minimising power dissipation

Both should converge to the same Snell's Law crossing location.
"""

# ╔═╡ aa000003-0000-0000-0000-000000000003
# Load tuned parameter baseline from Monte Carlo calibration
BASE = load_params(joinpath(@__DIR__, "..", "results", "tuned_params.json"))

# ╔═╡ aa000004-0000-0000-0000-000000000004
md"""
---
## Parameters

Set the zone speeds and simulation options below.
Changes take effect when you click **Run simulation**.
"""

# ╔═╡ d7e733f1-bb0b-4301-b4cc-ccd78ab29424
@bind ui PlutoUI.combine() do Child
	md"""
	**Condition:** $(Child(:condition, PlutoUI.Select([
		"A - fast Zone 1, slow Zone 2",
		"B - slow Zone 1, fast Zone 2",
		"C - control (equal speeds)"])))

	**Init mode:** $(Child(:init_mode, PlutoUI.Select(["point_source", "forward_only", "uniform"])))

	**v1** (Zone 1 speed) $(Child(:v1, PlutoUI.Slider(0.1:0.1:2.0, default=1.0, show_value=true)))

	**v2** (Zone 2 speed) $(Child(:v2, PlutoUI.Slider(0.1:0.1:2.0, default=0.5, show_value=true)))

	**n\_agents** $(Child(:n_agents, PlutoUI.Slider(50:50:500, default=218, show_value=true)))

	**decay\_rate** $(Child(:decay_rate, PlutoUI.Slider(0.01:0.01:0.40, default=0.18, show_value=true)))

	**deposit\_amount** $(Child(:deposit_amount, PlutoUI.Slider(1.0:0.5:20.0, default=9.5, show_value=true)))

	**food\_chemo** $(Child(:food_chemo, PlutoUI.Slider(50.0:50.0:500.0, default=250.0, show_value=true)))

	**max\_ticks** $(Child(:max_ticks, PlutoUI.Slider(500:500:5000, default=2000, show_value=true)))

	**seed** $(Child(:seed, PlutoUI.Slider(1:1:200, default=42, show_value=true)))
	"""
end

# ╔═╡ aa000006-0000-0000-0000-000000000006
# Build PhysarumParams from the UI values with a safety guard
sim_params = begin
	# Ensure the UI bond has synchronized from the browser
	ui 
	
	let
		# Handle cases where the bond might be temporarily empty
		if !hasproperty(ui, :condition) || isnothing(ui.condition)
			nothing
		else
			cond = startswith(ui.condition, "A") ? :A :
			       startswith(ui.condition, "B") ? :B : :C

			PhysarumParams(BASE;
				condition      = cond,
				init_mode      = Symbol(ui.init_mode),
				n_agents       = ui.n_agents,
				v1             = ui.v1,
				v2             = ui.v2,
				decay_rate     = ui.decay_rate,
				deposit_amount = ui.deposit_amount,
				food_chemo     = Float64(ui.food_chemo),
				max_ticks      = ui.max_ticks)
		end
	end
end

# ╔═╡ aa000007-0000-0000-0000-000000000007
# Show current parameter values and Snell's Law prediction
let
	pred_A = snells_prediction(PhysarumParams(sim_params; condition=:A))
	pred_B = snells_prediction(PhysarumParams(sim_params; condition=:B))
	md"""
	**Current settings:** v1 = $(sim_params.v1) | v2 = $(sim_params.v2) |
	n\_agents = $(sim_params.n_agents) | max\_ticks = $(sim_params.max_ticks)

	**Snell's Law predictions:**
	Condition A → x\_cross = **$(@sprintf("%.2f", pred_A))** patches |
	Condition B → x\_cross = **$(@sprintf("%.2f", pred_B))** patches |
	Condition C → **0.0** patches
	"""
end

# ╔═╡ aa000008-0000-0000-0000-000000000008
md"""
---
## Single run — Jones agent model
"""

# ╔═╡ aa000009-0000-0000-0000-000000000009
@bind run_button CounterButton("Run simulation")

# ╔═╡ aa00000a-0000-0000-0000-000000000010
# Run one replicate only when sim_params is valid.
result = let run_button
    if isnothing(sim_params)
        nothing
    else
        run_replicate(sim_params, 1, ui.seed)
    end
end

# ╔═╡ aa00000b-0000-0000-0000-000000000011
# Recover the final chemo field only when sim_params and result are valid.
chemo_final = let run_button
    if isnothing(sim_params) || isnothing(result)
        nothing
    else
        m = build_model(sim_params, ui.seed)
        step!(m, sim_params.max_ticks)
        copy(abmproperties(m).chemo)
    end
end

# ╔═╡ aa00000c-0000-0000-0000-000000000012
# Plot 1: Final chemo field heatmap
let
    n    = sim_params.world_size
    xr   = range(-100, 100, length=n)
    yr   = range(-100, 100, length=n)
    pred = snells_prediction(sim_params)

    fig = Figure(size=(560, 530))
    ax  = Axis(fig[1, 1];
        title  = "Chemo field at tick $(result.total_ticks)",
        xlabel = "x",
        ylabel = "y")

    heatmap!(ax, xr, yr, chemo_final;
             colormap=:hot, colorrange=(0, sim_params.food_chemo))

    # Zone boundary
    hlines!(ax, [0.0]; color=:cyan, linewidth=2, linestyle=:dash,
            label="Zone boundary (y = 0)")

    # Source and food positions
    sx = netlogo_x(patch_idx(sim_params.source_sim[1]))
    sy = netlogo_y(patch_idx(sim_params.source_sim[2]))
    fx = netlogo_x(patch_idx(sim_params.food_sim[1]))
    fy = netlogo_y(patch_idx(sim_params.food_sim[2]))
    scatter!(ax, [sx], [sy]; color=:dodgerblue, markersize=18,
             label="Source ($( round(Int,sx) ), $( round(Int,sy) ))")
    scatter!(ax, [fx], [fy]; color=:limegreen,  markersize=18,
             label="Food ($( round(Int,fx) ), $( round(Int,fy) ))")

    # Snell prediction
    if !isnan(pred) && pred != 0.0
        vlines!(ax, [pred]; color=:yellow, linewidth=2.5, linestyle=:dash,
                label=@sprintf("Snell prediction: %.1f", pred))
    end

    # Measured x_cross
    vlines!(ax, [result.x_cross_final]; color=:white, linewidth=2,
            label=@sprintf("Measured x_cross: %.1f", result.x_cross_final))

    axislegend(ax; position=:lt, labelsize=11)
    Colorbar(fig[1, 2]; colormap=:hot,
             colorrange=(0, sim_params.food_chemo),
             label="Chemo level")
    fig
end

# ╔═╡ aa00000d-0000-0000-0000-000000000013
# Plot 2: x_cross time-course
let
    hist = result.x_cross_history
    pred = snells_prediction(sim_params)
    pred_A = snells_prediction(PhysarumParams(sim_params; condition=:A))
    pred_B = snells_prediction(PhysarumParams(sim_params; condition=:B))

    if isempty(hist)
        md"*No x\_cross history — increase max\_ticks or check that food was found.*"
    else
        ticks  = [h[1] for h in hist]
        xcross = [h[2] for h in hist]

        fig = Figure(size=(700, 360))
        ax  = Axis(fig[1, 1];
            title  = "x_cross convergence",
            xlabel = "tick",
            ylabel = "x_cross (patches)")

        lines!(ax, ticks, xcross; color=:black, linewidth=2.5,
               label="Jones model")

        hlines!(ax, [pred_A]; color=:firebrick, linestyle=:dash,
                linewidth=1.5,
                label=@sprintf("Snell A: %.1f", pred_A))
        hlines!(ax, [pred_B]; color=:steelblue, linestyle=:dash,
                linewidth=1.5,
                label=@sprintf("Snell B: %.1f", pred_B))
        hlines!(ax, [0.0]; color=:forestgreen, linestyle=:dot,
                linewidth=1.0, label="Snell C: 0.0")

        ylims!(ax, -100, 100)
        axislegend(ax; position=:rt, labelsize=11)
        fig
    end
end

# ╔═╡ aa00000e-0000-0000-0000-000000000014
# Run result summary
let
    r    = result
    pred = snells_prediction(sim_params)
    err  = (isnan(pred) || pred == 0.0 || r.x_cross_final == -9999.0) ? NaN :
           100 * abs(r.x_cross_final - pred) / abs(pred)

    md"""
    ### Result

    | Metric | Value |
    |--------|-------|
    | First food contact | tick **$(r.first_contact_tick)** |
    | x\_cross (final tube) | **$(round(r.x_cross_final, digits=1))** patches |
    | Snell's Law prediction | **$(round(pred, digits=2))** patches |
    | Error | **$(isnan(err) ? "—" : @sprintf("%.1f%%", err))** |
    | Pruning quality | **$(round(r.q_prune, digits=3))** |
    """
end

# ╔═╡ aa00000f-0000-0000-0000-000000000015
md"""
---
## Tero (2007) minimum-dissipation model

The Tero model approaches the same problem from a completely different
direction. Instead of simulating exploratory agents, it models the
cytoplasmic network directly as a set of adaptive pipes:

$$\frac{dD_{ij}}{dt} = |Q_{ij}|^\mu - \gamma D_{ij}$$

where $D_{ij}$ is the conductance of the tube between nodes $i$ and $j$,
and $Q_{ij}$ is the flow driven by pressure differences between nodes.
Tubes that carry high flow strengthen; idle tubes decay.

When tube lengths are set proportional to $1/v$ in each zone, the
minimum-dissipation network happens to follow Snell's Law — arriving
at the same crossing location as the Jones model through global
optimisation rather than local exploration.
"""

# ╔═╡ aa000010-0000-0000-0000-000000000016
@bind tero_button CounterButton("Run Tero model")

# ╔═╡ aa000011-0000-0000-0000-000000000017
# Solve the Tero ODE model for the current v1/v2 and condition.
tero = let tero_button
    cond = startswith(ui.condition, "A") ? :A :
           startswith(ui.condition, "B") ? :B : :C
    tp   = TeroParams(; condition=cond, v1=ui.v1, v2=ui.v2, n_grid=101)
    sol, edges, lengths, n_nodes = solve_tero(tp)
    xc    = tero_x_cross(sol, edges, tp)
    field = tero_conductance_field(sol, edges, tp)
    m     = maximum(field)
    (xc=xc, field=(m > 0 ? field ./ m : field), params=tp)
end

# ╔═╡ aa000012-0000-0000-0000-000000000018
# Plot 3: Tero conductance field
let
n       = tero.params.n_grid
tero_xs = range(-75.0, 75.0, length=n)
tero_ys = range(-75.0, 75.0, length=n)
    pred    = snells_prediction(sim_params)

    fig = Figure(size=(560, 530))
    ax  = Axis(fig[1, 1];
        title  = "Tero model: steady-state conductance",
        xlabel = "x",
        ylabel = "y")

    heatmap!(ax, tero_xs, tero_ys, tero.field;
             colormap=:viridis, colorrange=(0, 1))
    hlines!(ax, [0.0]; color=:cyan, linewidth=2, linestyle=:dash,
            label="Zone boundary")
    src_x, src_y, food_x, food_y = tero_node_xy(tero.params)        
    scatter!(ax, [src_x], [src_y]; color=:dodgerblue, markersize=18,
             label="Source ($( round(Int,src_x) ), $( round(Int,src_y) ))")
    scatter!(ax, [food_x], [food_y]; color=:limegreen,  markersize=18,
             label="Food ($( round(Int,food_x) ), $( round(Int,food_y) ))")
    vlines!(ax, [tero.xc]; color=:yellow, linewidth=3,
            label=@sprintf("Tero x_cross: %.1f", tero.xc))
    if !isnan(pred) && pred != 0.0
        vlines!(ax, [pred]; color=:white, linewidth=2, linestyle=:dash,
                label=@sprintf("Snell prediction: %.1f", pred))
    end

    axislegend(ax; position=:lt, labelsize=11)
    Colorbar(fig[1, 2]; colormap=:viridis, colorrange=(0, 1),
             label="Normalised conductance")
    fig
end

# ╔═╡ aa000013-0000-0000-0000-000000000019
# Tero result summary
let
    pred = snells_prediction(sim_params)
    err  = (isnan(pred) || pred == 0.0) ? NaN :
           100 * abs(tero.xc - pred) / abs(pred)
    md"""
    ### Tero result

    | Metric | Value |
    |--------|-------|
    | Tero x\_cross | **$(round(tero.xc, digits=1))** patches |
    | Snell's Law prediction | **$(round(pred, digits=2))** patches |
    | Error | **$(isnan(err) ? "—" : @sprintf("%.1f%%", err))** |
    | Jones x\_cross (same condition) | **$(round(result.x_cross_final, digits=1))** patches |
    | Agreement (Jones vs Tero) | **$(@sprintf("%.1f", abs(result.x_cross_final - tero.xc)))** patches difference |
    """
end

# ╔═╡ aa000014-0000-0000-0000-000000000020
# Plot 4: Jones vs Tero on the same axes
let
    hist   = result.x_cross_history
    pred_A = snells_prediction(PhysarumParams(sim_params; condition=:A))
    pred_B = snells_prediction(PhysarumParams(sim_params; condition=:B))

    fig = Figure(size=(700, 380))
    ax  = Axis(fig[1, 1];
        title  = "Comparison: Jones (convergence) vs Tero (steady state)",
        xlabel = "tick",
        ylabel = "x_cross (patches)")

    if !isempty(hist)
        ticks  = [h[1] for h in hist]
        xcross = [h[2] for h in hist]
        lines!(ax, ticks, xcross; color=:black, linewidth=2,
               label="Jones agent model")
    end

    hlines!(ax, [tero.xc]; color=:mediumpurple, linewidth=2.5,
            linestyle=:dashdot,
            label=@sprintf("Tero ODE: %.1f patches", tero.xc))
    hlines!(ax, [pred_A]; color=:firebrick, linestyle=:dash, linewidth=1.5,
            label=@sprintf("Snell A: %.1f", pred_A))
    hlines!(ax, [pred_B]; color=:steelblue, linestyle=:dash, linewidth=1.5,
            label=@sprintf("Snell B: %.1f", pred_B))
    hlines!(ax, [0.0]; color=:forestgreen, linestyle=:dot, linewidth=1.0,
            label="Snell C: 0.0")

    ylims!(ax, -100, 100)
    axislegend(ax; position=:rt, labelsize=11)
    fig
end

# ╔═╡ aa000015-0000-0000-0000-000000000021
md"""
---
## Monte Carlo analysis

A single run is stochastic — the x\_cross value varies across replicates
due to the random initial agent headings. Running many replicates reveals
whether x\_cross **consistently** falls near the Snell's Law prediction,
and whether the ordering Condition A > Condition C > Condition B holds.

The batch below runs all three conditions with the current v1/v2 ratio.
"""

# ╔═╡ aa000016-0000-0000-0000-000000000022
@bind n_reps PlutoUI.Slider(5:5:100, default=20, show_value=true)

# ╔═╡ aa000017-0000-0000-0000-000000000023
@bind mc_button CounterButton("Run Monte Carlo  ($(n_reps) reps × 3 conditions)")

# ╔═╡ aa000018-0000-0000-0000-000000000024
# Monte Carlo run. Re-runs only when mc_button is clicked.
mc = let mc_button
    results = monte_carlo(sim_params, n_reps, 200)
    Dict(c => Float64[r.x_cross_final for r in results[c]
                      if r.x_cross_final != -9999.0]
         for c in [:A, :B, :C])
end

# ╔═╡ aa000019-0000-0000-0000-000000000025
# Plot 5: x_cross distribution density plots
let
    pred_a = snells_prediction(PhysarumParams(sim_params; condition=:A))
    pred_b = snells_prediction(PhysarumParams(sim_params; condition=:B))

    fig = Figure(size=(700, 380))
    ax  = Axis(fig[1, 1];
        title  = "x_cross distribution: $n_reps replicates × 3 conditions",
        xlabel = "x_cross (patches)",
        ylabel = "density")

    colors = Dict(:A => (:firebrick,   0.55),
                  :B => (:steelblue,   0.55),
                  :C => (:forestgreen, 0.55))

    for cond in [:A, :B, :C]
        xs = mc[cond]
        isempty(xs) && continue
        density!(ax, xs; color=colors[cond],
                 label="Cond $cond  (n=$(length(xs)),  " *
                       @sprintf("mean=%.1f", mean(xs)) * ")")
    end

    vlines!(ax, [pred_a]; color=:firebrick,   linestyle=:dash,
            linewidth=2, label=@sprintf("Snell A: %.1f", pred_a))
    vlines!(ax, [pred_b]; color=:steelblue,   linestyle=:dash,
            linewidth=2, label=@sprintf("Snell B: %.1f", pred_b))
    vlines!(ax, [0.0];    color=:forestgreen, linestyle=:dot,
            linewidth=1.5, label="Snell C: 0.0")

    xlims!(ax, -100, 100)
    axislegend(ax; position=:rt, labelsize=11)
    fig
end

# ╔═╡ aa00001a-0000-0000-0000-000000000026
# Summary table and success criteria
let
    pred_a = snells_prediction(PhysarumParams(sim_params; condition=:A))
    pred_b = snells_prediction(PhysarumParams(sim_params; condition=:B))
    preds  = Dict(:A => pred_a, :B => pred_b, :C => 0.0)

    rows = map([:A, :B, :C]) do cond
        xs  = mc[cond]
        n   = length(xs)
        m   = n > 0 ? mean(xs) : NaN
        s   = n > 0 ? std(xs)  : NaN
        pr  = preds[cond]
        err = (n > 0 && !isnan(pr) && pr != 0.0) ?
              @sprintf("%.1f%%", 100*abs(m - pr)/abs(pr)) : "—"
        "| $cond | $(n > 0 ? @sprintf("%.1f", m) : "—") | $(n > 0 ? @sprintf("%.1f", s) : "—") | $(@sprintf("%.2f", pr)) | $err |"
    end

    ma = length(mc[:A]) > 0 ? mean(mc[:A]) : NaN
    mb = length(mc[:B]) > 0 ? mean(mc[:B]) : NaN
    mc_vals = length(mc[:C]) > 0 ? mean(mc[:C]) : NaN
    sc1 = !isnan(ma) && !isnan(mc_vals) && !isnan(mb) && ma > mc_vals > mb

    Markdown.parse("""
    ### Monte Carlo summary

    | Cond | Mean x\\_cross | SD | Snell prediction | Error |
    |------|---------------|----|-----------------:|------:|
    $(join(rows, "\n"))

    **SC-1 ordering (A > C > B):** $(sc1 ? "**PASS**" : "FAIL")
    """)
end

# ╔═╡ Cell order:
# ╟─aa000001-0000-0000-0000-000000000001
# ╟─aa000002-0000-0000-0000-000000000002
# ╟─aa000003-0000-0000-0000-000000000003
# ╟─aa000004-0000-0000-0000-000000000004
# ╟─d7e733f1-bb0b-4301-b4cc-ccd78ab29424
# ╟─aa000006-0000-0000-0000-000000000006
# ╟─aa000007-0000-0000-0000-000000000007
# ╟─aa000008-0000-0000-0000-000000000008
# ╟─aa000009-0000-0000-0000-000000000009
# ╟─aa00000a-0000-0000-0000-000000000010
# ╟─aa00000b-0000-0000-0000-000000000011
# ╟─aa00000c-0000-0000-0000-000000000012
# ╟─aa00000d-0000-0000-0000-000000000013
# ╟─aa00000e-0000-0000-0000-000000000014
# ╟─aa00000f-0000-0000-0000-000000000015
# ╠═aa000010-0000-0000-0000-000000000016
# ╟─aa000011-0000-0000-0000-000000000017
# ╟─aa000012-0000-0000-0000-000000000018
# ╟─aa000013-0000-0000-0000-000000000019
# ╟─aa000014-0000-0000-0000-000000000020
# ╟─aa000015-0000-0000-0000-000000000021
# ╠═aa000016-0000-0000-0000-000000000022
# ╠═aa000017-0000-0000-0000-000000000023
# ╟─aa000018-0000-0000-0000-000000000024
# ╟─aa000019-0000-0000-0000-000000000025
# ╟─aa00001a-0000-0000-0000-000000000026
