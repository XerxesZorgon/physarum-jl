# scripts/explore.jl
using PhysarumSim, GLMakie, Statistics

# ── Tuned defaults (from results/tuned_params.json) ──────────────────────────
BASE = load_params("results/tuned_params.json")

# ── Parameter Observables ─────────────────────────────────────────────────────
cond_obs    = Observable(:A)           # :A | :B | :C
mode_obs    = Observable(:point_source)
n_obs       = Observable(BASE.n_agents)
v1_obs      = Observable(BASE.v1)
v2_obs      = Observable(BASE.v2)
decay_obs   = Observable(BASE.decay_rate)
deposit_obs = Observable(BASE.deposit_amount)
food_obs    = Observable(BASE.food_chemo)
seed_obs    = Observable(42)

# ── Model state ───────────────────────────────────────────────────────────────
function current_params()
    PhysarumParams(BASE;
        condition      = cond_obs[],
        init_mode      = mode_obs[],
        n_agents       = n_obs[],
        v1             = v1_obs[],
        v2             = v2_obs[],
        decay_rate     = decay_obs[],
        deposit_amount = deposit_obs[],
        food_chemo     = food_obs[])
end

model_ref = Ref(build_model(current_params(), seed_obs[]))
running   = Observable(false)

# ── Display data Observables ──────────────────────────────────────────────────
n           = BASE.world_size        # 201
xs_nl       = range(-100, 100, length = n)
ys_nl       = range(-100, 100, length = n)

chemo_obs   = Observable(zeros(n, n))    # updated each tick
xcross_t_obs = Observable(Int[])
xcross_v_obs = Observable(Float64[])

function refresh_display!()
    props = abmproperties(model_ref[])
    chemo_obs[]    = props.chemo'        # transpose for heatmap rows=y
    hist = props.x_cross_history
    if !isempty(hist)
        xcross_t_obs[] = [h[1] for h in hist]
        xcross_v_obs[] = [h[2] for h in hist]
    end
end

# ── Figure and axes ──────────────────────────────────────────────────────────
fig = Figure(size = (1300, 750))

# Top row: chemo field (left) + x_cross plot (right)
ax_chemo = Axis(fig[1, 1];
    title  = "Chemo field (Jones model)",
    xlabel = "x (NetLogo patches)",
    ylabel = "y (NetLogo patches)",
    aspect = DataAspect())

ax_xc = Axis(fig[1, 2];
    title  = "x_cross over time",
    xlabel = "tick",
    ylabel = "x_cross (patches)")

# Bottom row: sliders and buttons (columns 1:2)
controls = fig[2, 1:2]

# ── Chemo field heatmap ───────────────────────────────────────────────────────
hm = heatmap!(ax_chemo, xs_nl, ys_nl, chemo_obs;
    colormap   = :hot,
    colorrange = (0, food_obs[]))
Colorbar(fig[1, 3], hm; label = "Chemo")

# Zone boundary
hlines!(ax_chemo, [0.0]; color = :cyan, linewidth = 2,
        linestyle = :dash, label = "Boundary")

# Source and food markers (fixed positions)
src_nl  = (-75.0, -75.0)
food_nl = ( 75.0,  75.0)
scatter!(ax_chemo, [src_nl[1]],  [src_nl[2]];
         color = :dodgerblue, markersize = 14, label = "Source")
scatter!(ax_chemo, [food_nl[1]], [food_nl[2]];
         color = :limegreen,  markersize = 14, label = "Food")
axislegend(ax_chemo; position = :lt, labelsize = 11)

# ── x_cross time-course ───────────────────────────────────────────────────────
pred_A = @lift snells_prediction(PhysarumParams(BASE; condition=:A,
                                                v1=$v1_obs, v2=$v2_obs))
pred_B = @lift snells_prediction(PhysarumParams(BASE; condition=:B,
                                                v1=$v1_obs, v2=$v2_obs))

lines!(ax_xc, xcross_t_obs, xcross_v_obs;
       color = :black, linewidth = 2, label = "x_cross")
hlines!(ax_xc, pred_A; color = :firebrick, linestyle = :dash,
        linewidth = 1.5, label = @lift "Snell A ($(round($pred_A, digits=1)))")
hlines!(ax_xc, pred_B; color = :steelblue, linestyle = :dash,
        linewidth = 1.5, label = @lift "Snell B ($(round($pred_B, digits=1)))")
hlines!(ax_xc, [0.0]; color = :forestgreen, linestyle = :dot,
        linewidth = 1.5, label = "Snell C (0.0)")
axislegend(ax_xc; position = :rt, labelsize = 11)
ylims!(ax_xc, -100, 100)

# ── Status text ───────────────────────────────────────────────────────────────
tick_obs   = Observable(0)
status_obs = Observable("Ready")
Label(fig[0, 1:2], @lift("Tick: $($tick_obs)   Status: $($status_obs)");
      tellwidth = false, fontsize = 14)

# ── Agent positions ────────────────────────────────────────────────────────────
agent_x_obs = Observable(Float64[])
agent_y_obs = Observable(Float64[])
returning_obs = Observable(Bool[])

function refresh_agents!()
    agents = collect(allagents(model_ref[]))
    if isempty(agents)
        agent_x_obs[] = Float64[]
        agent_y_obs[] = Float64[]
        returning_obs[] = Bool[]
        return
    end
    # Convert sim coords → NetLogo coords
    agent_x_obs[] = [netlogo_x(round(Int, a.pos[1])) for a in agents]
    agent_y_obs[] = [netlogo_y(round(Int, a.pos[2])) for a in agents]
    returning_obs[] = [a.returning for a in agents]
end

agent_colors = @lift [r ? RGBAf(1.0, 0.5, 0.0, 0.8) :  # orange = returning
                           RGBAf(1.0, 1.0, 1.0, 0.6)    # white = exploring
                      for r in $returning_obs]

scatter!(ax_chemo, agent_x_obs, agent_y_obs;
         color      = agent_colors,
         markersize = 3,
         label      = nothing)

# ── Step function ─────────────────────────────────────────────────────────────
function do_step!()
    props = abmproperties(model_ref[])
    props.last_tick >= props.params.max_ticks && return
    step!(model_ref[], 1)
    tick_obs[] = abmproperties(model_ref[]).last_tick
    refresh_display!()
    refresh_agents!()
end

# ── Sliders ───────────────────────────────────────────────────────────────────
sg = SliderGrid(controls[1, 1],
    (label = "v1 (Zone1 speed)",   range = 0.1:0.1:2.0,  startvalue = v1_obs[]),
    (label = "v2 (Zone2 speed)",   range = 0.1:0.1:2.0,  startvalue = v2_obs[]),
    (label = "n_agents",           range = 50:50:500,     startvalue = n_obs[]),
    (label = "decay_rate",         range = 0.01:0.01:0.40, startvalue = decay_obs[]),
    (label = "deposit_amount",     range = 1.0:0.5:20.0,  startvalue = deposit_obs[]),
    (label = "food_chemo",         range = 50:50:500,     startvalue = food_obs[]),
    (label = "seed",               range = 1:100,         startvalue = seed_obs[]),
)

# Wire slider → Observables
on(sg.sliders[1].value) do v; v1_obs[]  = v; end
on(sg.sliders[2].value) do v; v2_obs[]  = v; end
on(sg.sliders[3].value) do v; n_obs[]   = v; end
on(sg.sliders[4].value) do v; decay_obs[]   = v; end
on(sg.sliders[5].value) do v; deposit_obs[] = v; end
on(sg.sliders[6].value) do v; food_obs[]    = v; end
on(sg.sliders[7].value) do v; seed_obs[]    = v; end

# ── Condition and mode menus ──────────────────────────────────────────────────
cond_menu = Menu(controls[1, 2];
    options = ["A (fast->slow)", "B (slow->fast)", "C (control)"],
    default = "A (fast->slow)")
mode_menu = Menu(controls[2, 2];
    options = ["point_source", "forward_only", "uniform"],
    default = "point_source")

on(cond_menu.selection) do s
    cond_obs[] = s == "A (fast->slow)" ? :A : s == "B (slow->fast)" ? :B : :C
end
on(mode_menu.selection) do s; mode_obs[] = Symbol(s); end

# ── Buttons ───────────────────────────────────────────────────────────────────
btn_setup  = Button(controls[3, 2]; label = "Setup",  buttoncolor = :steelblue)
btn_run    = Button(controls[3, 3]; label = "Run",  buttoncolor = :forestgreen)
btn_pause  = Button(controls[3, 4]; label = "Pause", buttoncolor = :orange)
btn_reset  = Button(controls[3, 5]; label = "Reset",  buttoncolor = :firebrick)
btn_step   = Button(controls[3, 6]; label = "Step",   buttoncolor = :grey70)

on(btn_setup.clicks) do _
    model_ref[] = build_model(current_params(), seed_obs[])
    xcross_t_obs[] = Int[]; xcross_v_obs[] = Float64[]
    tick_obs[] = 0; status_obs[] = "Ready"
    refresh_display!(); refresh_agents!()
    
    status_obs[] = "Running Tero model..."
    @async begin
        tp = TeroParams(;
            condition = cond_obs[],
            v1 = v1_obs[], v2 = v2_obs[],
            n_grid = 51)
        sol, edges, _, _ = solve_tero(tp)
        field = tero_conductance_field(sol, edges, tp)
        # Normalise for display
        m = maximum(field)
        tero_field_obs[] = m > 0 ? field ./ m : field
        tero_xc_obs[]    = tero_x_cross(sol, edges, tp)
        status_obs[] = "Ready  (Tero x_cross: $(round(tero_xc_obs[], digits=1)))"
    end
end

on(btn_run.clicks)   do _; running[] = true;  status_obs[] = "Running"; end
on(btn_pause.clicks) do _; running[] = false; status_obs[] = "Paused";  end
on(btn_step.clicks)  do _; do_step!(); end

on(btn_reset.clicks) do _
    running[] = false
    model_ref[] = build_model(current_params(), seed_obs[])
    xcross_t_obs[] = Int[]; xcross_v_obs[] = Float64[]
    tick_obs[] = 0; status_obs[] = "Ready"
    refresh_display!(); refresh_agents!()
end

# ── Animation loop ─────────────────────────────────────────────────────────────
# Runs do_step! while running[] is true; pauses gracefully
@async while isopen(fig.scene)
    if running[]
        do_step!()
        props = abmproperties(model_ref[])
        if props.last_tick >= props.params.max_ticks
            running[] = false
            status_obs[] = "Done (tick $(props.last_tick))"
        end
    end
    sleep(0.02)   # ~50 fps cap; increase if model is slow
end

# ── Monte Carlo panel (second row, spanning both columns) ─────────────────────
ax_mc = Axis(fig[3, 1:2];
    title  = "Monte Carlo: x_cross distribution",
    xlabel = "x_cross (patches)",
    ylabel = "density")

mc_results_obs = Observable(Dict(:A => Float64[], :B => Float64[], :C => Float64[]))
nreps_obs      = Observable(20)

sg_mc = SliderGrid(fig[3, 3],
    (label = "n_reps", range = 5:5:100, startvalue = 20))
on(sg_mc.sliders[1].value) do v; nreps_obs[] = v; end

btn_mc = Button(fig[4, 3]; label = "Run Monte Carlo",
                buttoncolor = :mediumpurple)

on(btn_mc.clicks) do _
    status_obs[] = "Running Monte Carlo ($(nreps_obs[]) reps × 3 conditions)..."
    @async begin
        p = current_params()
        results = monte_carlo(p, nreps_obs[], 200)
        mc_results_obs[] = Dict(
            c => Float64[r.x_cross_final for r in results[c]
                         if r.x_cross_final != -9999.0]
            for c in [:A, :B, :C])
        status_obs[] = "Monte Carlo done"
    end
end

# Replot when results arrive
on(mc_results_obs) do d
    empty!(ax_mc)
    colors = Dict(:A => (:firebrick, 0.5),
                  :B => (:steelblue, 0.5),
                  :C => (:forestgreen, 0.5))
    for cond in [:A, :B, :C]
        xs = d[cond]
        isempty(xs) && continue
        density!(ax_mc, xs; color = colors[cond],
                 label = "Cond $cond (n=$(length(xs)))")
    end
    vlines!(ax_mc, [pred_A[]]; color = :firebrick, linestyle = :dash)
    vlines!(ax_mc, [pred_B[]]; color = :steelblue, linestyle = :dash)
    vlines!(ax_mc, [0.0];     color = :forestgreen, linestyle = :dot)
    axislegend(ax_mc; position = :rt, labelsize = 11)
end

# ── Tero panel ────────────────────────────────────────────────────────────────
ax_tero = Axis(fig[1, 4];        # new column 4
    title  = "Tero model (conductance)",
    xlabel = "x (NetLogo patches)",
    ylabel = "y (NetLogo patches)",
    aspect = DataAspect())

tero_field_obs = Observable(zeros(51, 51))
tero_xc_obs    = Observable(0.0)

# NetLogo coordinate ranges for 51-node grid
tero_xs = range(-75.0, 75.0, length = 51)
tero_ys = range(-75.0, 75.0, length = 51)

heatmap!(ax_tero, tero_xs, tero_ys, tero_field_obs;
         colormap = :viridis, colorrange = (0, 1))
hlines!(ax_tero, [0.0]; color = :cyan, linewidth = 2, linestyle = :dash)
scatter!(ax_tero, [-75.0], [-75.0]; color = :dodgerblue, markersize = 14)
scatter!(ax_tero, [ 75.0], [ 75.0]; color = :limegreen,  markersize = 14)

tero_xc_line = vlines!(ax_tero, [tero_xc_obs[]];
                        color = :yellow, linewidth = 3,
                        label = @lift "Tero x_cross: $(round($tero_xc_obs, digits=1))")
axislegend(ax_tero; position = :lt, labelsize = 11)

# ── Shared time-course (Jones live + Tero final) ──────────────────────────────
ax_compare = Axis(fig[2, 3:4];
    title  = "x_cross comparison: Jones (live) vs Tero (steady state)",
    xlabel = "tick (Jones) / convergence time (Tero)",
    ylabel = "x_cross (patches)")

# Jones: live x_cross history (already available)
lines!(ax_compare, xcross_t_obs, xcross_v_obs;
       color = :black, linewidth = 2, label = "Jones agent model")

# Tero: horizontal line at steady-state x_cross
tero_xc_hline = hlines!(ax_compare, tero_xc_obs;
    color = :purple, linewidth = 2.5, linestyle = :dashdot,
    label = @lift "Tero ODE ($(round($tero_xc_obs, digits=1)) patches)")

# Snell's Law predictions
hlines!(ax_compare, pred_A; color = :firebrick, linestyle = :dash,
        linewidth = 1.5, label = @lift "Snell A ($(round($pred_A, digits=1)))")
hlines!(ax_compare, pred_B; color = :steelblue, linestyle = :dash,
        linewidth = 1.5, label = @lift "Snell B ($(round($pred_B, digits=1)))")
hlines!(ax_compare, [0.0]; color = :forestgreen, linestyle = :dot,
        linewidth = 1.0, label = "Snell C")

ylims!(ax_compare, -100, 100)
axislegend(ax_compare; position = :rt, labelsize = 11)

println("Layout built. Use [Setup], [Run], [Pause], [Reset] buttons.")
wait(display(fig))
