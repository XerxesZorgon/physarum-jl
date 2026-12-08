# scripts/nakagaki_musweep.jl
#
# Task 097 (ADR-015, Milestone M17): E1 — Nakagaki μ sweep.
#
# Paired design across new μ-arms ∈ {(1.0, 0.01), (1.1, 0.01), (1.2, 0.01)},
# side ∈ {:A, :B}, and ρ ∈ {1.0, 1.5, 2.0, 3.0} in :flux mode on uniform-fill
# snell_layout(k=1, :C) with spatial vein decay r = light_field(ρ, side),
# followed by a 200-tu settle. Same μ and a_d apply to search and settle.
#
# Reference arms :mu13 (μ = 1.3, a_d = 0.01; scored) and :mu1 (μ = 1.0, a_d = 0.0;
# a_d comparison, not scored) are read from results/nakagaki_grown/grown.json
# for the matching seed set and evaluated with the same functions (not re-run).
#
# Writes musweep.md, musweep.json, xcross_vs_rho.png, nakagaki_vs_mu.png, and
# 6 four-panel seed-1 ρ=2 PNGs into the output directory
# (default results/nakagaki_musweep/).
#
# Usage:
#   julia -t auto --project scripts/nakagaki_musweep.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS       = 10
const DEFAULT_FIRST_SEED    = 1
const DEFAULT_OUT_DIR       = joinpath("results", "nakagaki_musweep")
const T095_GROWN_JSON       = joinpath("results", "nakagaki_grown", "grown.json")

const SNELL_W_GRID          = 300
const SNELL_H_GRID          = 300
const SNELL_X0              = 80
const SNELL_DELTA           = 140
const SNELL_FILL1           = 308.0
const SNELL_INOCULUM        = (80.0, 50.0)
const SNELL_TARGET          = (220.0, 250.0)
const SNELL_BOUNDARY_Y      = 150.0
const SNELL_STRAIGHT_X      = 150.0

const LIGHT_W               = 4.0
const R_DARK                = 0.15
const SIDES                 = (:A, :B)
const RHOS                  = (1.0, 1.5, 2.0, 3.0)
const TEST_RHOS             = (1.5, 2.0, 3.0)
const CONTROL_RHO           = 1.0
const CONTROL_SIDE          = :A

const ARMS = (
    (name = :mu10, label = "μ = 1.0, a_d = 0.01", μ = 1.0, a_d = 0.01, scored = true,  include_shift = true,  ref = false, note = ""),
    (name = :mu11, label = "μ = 1.1, a_d = 0.01", μ = 1.1, a_d = 0.01, scored = true,  include_shift = true,  ref = false, note = ""),
    (name = :mu12, label = "μ = 1.2, a_d = 0.01", μ = 1.2, a_d = 0.01, scored = true,  include_shift = true,  ref = false, note = ""),
)

const REF_ARMS = (
    (name = :mu13, label = "μ = 1.3, a_d = 0.01 (T095 ref)", μ = 1.3, a_d = 0.01, scored = true,  include_shift = true,  ref = true, note = "T095 reference, scored"),
    (name = :mu1,  label = "μ = 1.0, a_d = 0.0 (a_d comparison, not scored)", μ = 1.0, a_d = 0.0, scored = false, include_shift = false, ref = true, note = "a_d comparison, not scored"),
)

const SCORED_SWEEP_ORDER    = (:mu10, :mu11, :mu12, :mu13)
const SUMMARY_ROW_ORDER     = (:mu10, :mu11, :mu12, :mu13, :mu1)

const T_MAX                 = 1500.0
const SETTLE_LONG_DURATION  = 200.0
const CHECKPOINT_TIMES      = (0.0, 20.0, 100.0, 200.0)
const THICK_CROSS_REL       = THICK_REL  # 0.1
const TRUNK_GAP_REL         = THICK_REL  # 0.1

# Pre-registered criteria constants
const CI_LEVEL              = 0.95
const PRIMARY_CHECKPOINT    = 200.0
const SECONDARY_CHECKPOINTS = (0.0, 100.0)
const RISK_BAND_CELLS       = 10.0
const NAKAGAKI_MAX_SCORE    = length(SIDES) * length(TEST_RHOS)  # 6

# Plotting constants
const PNG_RHO               = 2.0
const DRAW_MIN_REL_D        = 1e-3
const FALLBACK_DREF         = 1.0
const VEIN_CMAP             = :inferno
const THIN_VEIN_LINEWIDTH   = 2.2
const THICK_VEIN_LINEWIDTH  = 3.8
const THICK_VEIN_MIN_WIDTH  = 1.4
const MAIN_VEIN_LINEWIDTH   = 2.5
const OPT_PATH_LINEWIDTH    = 2.0
const BOUNDARY_LINEWIDTH    = 1.5
const XSTAR_TICK_LINEWIDTH  = 2.6
const HAB_EMPTY_COLOR       = RGBf(0.14, 0.15, 0.19)
const BODY_COLOR            = RGBf(0.45, 0.47, 0.52)
const LIT_TINT_COLOR        = RGBAf(1.00, 0.92, 0.55, 0.16)
const MAIN_VEIN_COLOR       = RGBf(0.05, 0.92, 0.98)
const OPT_PATH_COLOR        = RGBf(0.28, 0.96, 0.38)
const BOUNDARY_COLOR        = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR      = RGBf(1.00, 0.84, 0.10)
const XSTAR_TICK_HALF_H     = 9.0
const INOC_COLOR            = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR          = RGBf(1.00, 0.84, 0.10)
const GROWN_INOC_SIZE       = 8.0
const GROWN_TARGET_SIZE     = 10.5
const GROWN_SUPERTITLE_SIZE = 15

const SIDE_COLORS           = Dict{Symbol,RGBf}(
    :A => RGBf(0.85, 0.25, 0.20),
    :B => RGBf(0.18, 0.48, 0.85),
)
const RHO_FIG_SIZE          = (1560, 480)
const RHO_GRID_N            = 100
const RHO_XLIMS             = (0.85, 3.15)
const RHO_YLIMS             = (60.0, 270.0)
const RHO_REF_COLOR         = RGBf(0.45, 0.45, 0.45)
const RHO_REF_LW            = 1.2
const RHO_CURVE_LW          = 2.0
const RHO_WHISKER_W         = 8.0
const RHO_ERR_LW            = 1.8
const RHO_LINE_LW           = 2.2
const RHO_MARKER_SIZE       = 8.0

const MU_FIG_SIZE           = (920, 560)
const MU_XLIMS              = (0.94, 1.36)
const MU_TICKS              = [1.0, 1.1, 1.2, 1.3]
const MU_TICK_LABELS        = ["1.0", "1.1", "1.2", "1.3"]
const MU_BAND_COLOR         = RGBAf(0.20, 0.72, 0.36, 0.16)
const MU_BAND_EDGE_COLOR    = RGBAf(0.20, 0.62, 0.32, 0.55)
const MU_WHISKER_W          = 7.0
const MU_ERR_LW             = 1.6
const MU_LINE_LW            = 2.1
const MU_MARKER_SIZE        = 8.0
const MU_CELL_STYLES        = (
    (side = :A, ρ = 1.5, color = RGBf(0.95, 0.50, 0.20), marker = :circle,  dodge = -0.015),
    (side = :A, ρ = 2.0, color = RGBf(0.85, 0.24, 0.18), marker = :rect,    dodge = -0.009),
    (side = :A, ρ = 3.0, color = RGBf(0.58, 0.08, 0.12), marker = :diamond, dodge = -0.003),
    (side = :B, ρ = 1.5, color = RGBf(0.32, 0.68, 0.92), marker = :circle,  dodge =  0.003),
    (side = :B, ρ = 2.0, color = RGBf(0.16, 0.45, 0.82), marker = :rect,    dodge =  0.009),
    (side = :B, ρ = 3.0, color = RGBf(0.08, 0.22, 0.54), marker = :diamond, dodge =  0.015),
)

# ── Observable helpers ───────────────────────────────────────────────────────

function measure_checkpoint(
    m::FVModel, target_node::Int, x_star::Float64, t_settle::Float64;
    conv_indicator::Float64 = NaN,
)
    net = m.net
    source = net.inoc_node
    tube = least_resistance_path(net, m.D, m.active, source, target_node)
    opt  = risk_optimal_path(net, m.r_edge, m.active, source, target_node)

    x_cross = crossing_x(path_coords(net, tube.nodes), SNELL_BOUNDARY_Y)
    x_opt   = crossing_x(path_coords(net, opt.nodes), SNELL_BOUNDARY_Y)
    n_thick = count_thick_boundary_crossings(net, m.D, m.active, SNELL_BOUNDARY_Y; rel = THICK_CROSS_REL)
    tr      = trunk_reach(net, m.D, m.active, m.body, source; rel = TRUNK_GAP_REL)

    return (
        t_sim = m.t, t_settle = t_settle, area = count(m.body), target_node = target_node,
        tube_nodes = tube.nodes, opt_nodes = opt.nodes,
        x_cross = x_cross, x_opt = x_opt, x_star = x_star,
        xcross_minus_xstar = x_cross - x_star, abs_xcross_xopt = abs(x_cross - x_opt),
        n_thick_cross = n_thick, trunk_gap = tr.gap,
        max_D = max_active_D(m.D, m.active), conv_indicator = conv_indicator,
    )
end

# ── T095 reference loader (not re-run) ───────────────────────────────────────

_json_f64(x) = x === nothing ? NaN : Float64(x)

function load_t095_reference_data(path::AbstractString, seeds::Vector{Int}, xstar_by_cond)
    by_key = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}()
    ref_names = Set{Symbol}(ra.name for ra in REF_ARMS)
    seed_set = Set{Int}(seeds)

    if isfile(path)
        raw = JSON3.read(read(path, String))
        for r in raw.runs
            seed = Int(r.seed)
            arm  = Symbol(r.arm)
            (arm in ref_names && seed in seed_set) || continue
            side = Symbol(r.side)
            ρ    = Float64(r.ρ)
            haskey(xstar_by_cond, (side, ρ)) || continue
            x_star = xstar_by_cond[(side, ρ)]
            arrived = Bool(r.arrived)
            cps = Dict{Float64,Any}()
            if haskey(r, :checkpoints) && r.checkpoints !== nothing
                for t_cp in CHECKPOINT_TIMES
                    ck = Symbol(cp_key(t_cp))
                    if haskey(r.checkpoints, ck) && r.checkpoints[ck] !== nothing
                        cp = r.checkpoints[ck]
                        xc = _json_f64(cp.x_cross)
                        nt = haskey(cp, :n_thick_cross) ? _json_f64(cp.n_thick_cross) : NaN
                        cps[t_cp] = (
                            t_settle = t_cp,
                            x_cross = xc,
                            x_star = x_star,
                            xcross_minus_xstar = xc - x_star,
                            n_thick_cross = nt,
                        )
                    end
                end
            end
            by_key[(seed, arm, side, ρ)] = (
                seed = seed, arm = arm, side = side, ρ = ρ,
                arrived = arrived, t_arrival = _json_f64(r.t_arrival),
                checkpoints = cps,
            )
        end
    end

    available = Dict{Symbol,Bool}()
    missing_seeds = Dict{Symbol,Vector{Int}}()
    for ra in REF_ARMS
        miss = Int[]
        for s in seeds
            ok_s = all(haskey(by_key, (s, ra.name, S, ρ)) for S in SIDES for ρ in RHOS)
            ok_s || push!(miss, s)
        end
        available[ra.name] = isempty(miss)
        missing_seeds[ra.name] = miss
    end
    return (by_key = by_key, available = available, missing_seeds = missing_seeds)
end

# ── Plotting helpers ─────────────────────────────────────────────────────────

function draw_grown_panel!(
    ax::Axis, layout::FVLayout, net::FVNetwork, side::Symbol, snap, d_ref::Float64, x_star::Float64,
)
    W, H = size(layout.habitat)
    draw_body_heatmap!(ax, snap.body, HAB_EMPTY_COLOR, BODY_COLOR)
    draw_lit_tint!(ax, W, H, SNELL_BOUNDARY_Y, side, LIT_TINT_COLOR)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = THIN_VEIN_LINEWIDTH, thick_lw = THICK_VEIN_LINEWIDTH,
                      thick_min_lw = THICK_VEIN_MIN_WIDTH, cmap = VEIN_CMAP)
    draw_boundary_and_tick!(ax, SNELL_BOUNDARY_Y, x_star, BOUNDARY_COLOR, XSTAR_TICK_COLOR, XSTAR_TICK_HALF_H;
                            boundary_lw = BOUNDARY_LINEWIDTH, tick_lw = XSTAR_TICK_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.tube_nodes; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.opt_nodes; color = OPT_PATH_COLOR, linewidth = OPT_PATH_LINEWIDTH, linestyle = :dash)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = GROWN_INOC_SIZE, target_size = GROWN_TARGET_SIZE)
    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_four_panel_png(
    out_path::AbstractString, seed::Int, arm, side::Symbol, ρ::Float64,
    layout::FVLayout, net::FVNetwork, snaps::Dict{Float64,Any}, cps::Dict{Float64,Any}, x_star::Float64,
)
    arr_m = get(cps, 0.0, nothing)
    t_arr_str = arr_m === nothing ? "NaN" : @sprintf("%.1f", arr_m.t_sim)
    supertitle = @sprintf("E1 μ-sweep — seed %d, %s, side :%s, ρ=%.1f (arrival t=%s, x*=%.2f)",
                          seed, arm.label, String(side), ρ, t_arr_str, x_star)
    footer = "Cyan: final tube | Green dashed: risk-optimal path | Gold tick: x* | White dashed: y=150 | Shaded: lit half"
    title_fn = (t_cp, mm) -> mm !== nothing ?
        @sprintf("%s: xc=%.1f, xopt=%.1f, thick=%d, gap=%.1f",
                 cp_label(t_cp), mm.x_cross, mm.x_opt, mm.n_thick_cross, mm.trunk_gap) :
        "$(cp_label(t_cp)): unavailable"
    draw_fn = (ax, sn, d_ref) -> draw_grown_panel!(ax, layout, net, side, sn, d_ref, x_star)

    return save_four_panel_grid_png(
        out_path, supertitle, GROWN_SUPERTITLE_SIZE, footer,
        CHECKPOINT_TIMES, snaps, cps, FALLBACK_DREF, SNELL_W_GRID, SNELL_H_GRID,
        HAB_EMPTY_COLOR, VEIN_CMAP, title_fn, draw_fn,
    )
end

function _plot_arm_rho_panel!(
    ax::Axis, arm, eval_res, rho_grid::Vector{Float64}, xstar_A::Vector{Float64},
    xstar_B::Vector{Float64}, rhos_vec::Vector{Float64}, collect_legend::Bool,
)
    handles = Any[]; labels = String[]
    h_str = hlines!(ax, [SNELL_STRAIGHT_X]; color = RHO_REF_COLOR, linestyle = :dash, linewidth = RHO_REF_LW)
    c_A = lines!(ax, rho_grid, xstar_A; color = SIDE_COLORS[:A], linestyle = :dot, linewidth = RHO_CURVE_LW)
    c_B = lines!(ax, rho_grid, xstar_B; color = SIDE_COLORS[:B], linestyle = :dot, linewidth = RHO_CURVE_LW)

    for S in SIDES
        cis = [eval_res.conditions["$(arm.name)_$(S)_rho$(ρ)"].checkpoints["t200"].x_cross_ci for ρ in rhos_vec]
        means = [ci.mean for ci in cis]; los = [ci.lo for ci in cis]; his = [ci.hi for ci in cis]
        col_s = SIDE_COLORS[S]
        if all(isfinite, los) && all(isfinite, his)
            rangebars!(ax, rhos_vec, los, his; color = col_s, whiskerwidth = RHO_WHISKER_W, linewidth = RHO_ERR_LW)
        end
        sc = scatterlines!(ax, rhos_vec, means; color = col_s, linewidth = RHO_LINE_LW, markersize = RHO_MARKER_SIZE)
        if collect_legend
            push!(handles, sc); push!(labels, "Side :$(S) mean ± 95% CI")
        end
    end
    if collect_legend
        push!(handles, c_A, c_B, h_str)
        push!(labels, "x*(ρ) :A", "x*(ρ) :B", "Straight (150)")
    end
    xlims!(ax, RHO_XLIMS...)
    ylims!(ax, RHO_YLIMS...)
    return (handles, labels)
end

function save_xcross_vs_rho_png(out_path::AbstractString, eval_res, n_seeds::Int)
    rho_grid = collect(range(first(RHOS), last(RHOS); length = RHO_GRID_N))
    xstar_A = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, r, 1.0) for r in rho_grid]
    xstar_B = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 1.0, r) for r in rho_grid]
    rhos_vec = collect(RHOS)

    n_panels = length(ARMS)
    fig = Figure(size = RHO_FIG_SIZE)
    Label(fig[0, 1:n_panels], "E1 μ-sweep: mean x_cross at settle 200 tu (95% t-CI) vs ρ and continuum x*(ρ)";
          fontsize = GROWN_SUPERTITLE_SIZE, font = :bold)

    legend_handles = Any[]; legend_labels = String[]
    for (col, arm) in enumerate(ARMS)
        ax = Axis(fig[1, col];
                  title = "$(arm.label) (N = $n_seeds)",
                  xlabel = "Light decay ratio ρ = r_lit / r_dark",
                  ylabel = col == 1 ? "x_cross at y = 150 (cells)" : "")
        h, l = _plot_arm_rho_panel!(ax, arm, eval_res, rho_grid, xstar_A, xstar_B, rhos_vec, col == 1)
        append!(legend_handles, h); append!(legend_labels, l)
    end
    Legend(fig[2, 1:n_panels], legend_handles, legend_labels; orientation = :horizontal, framevisible = false, nbanks = 1)
    save(out_path, fig)
    return out_path
end

function save_nakagaki_vs_mu_png(out_path::AbstractString, eval_res, n_seeds::Int)
    all_arm_specs = Dict{Symbol,Any}(a.name => a for a in vcat(collect(ARMS), collect(REF_ARMS)))
    avail_arms = Symbol[]
    for nm in SCORED_SWEEP_ORDER
        row = eval_res.summary_by_arm[String(nm)]
        row.available && push!(avail_arms, nm)
    end

    fig = Figure(size = MU_FIG_SIZE)
    ax = Axis(fig[1, 1];
              title = "E1 μ-sweep (a_d = 0.01): mean (x_cross − x*) at settle 200 tu (95% t-CI) vs μ (N = $n_seeds)",
              titlesize = 13,
              xlabel = "Adaptation exponent μ (a_d = 0.01)",
              ylabel = "mean (x_cross − x*) at y = 150 (cells)",
              xticks = (MU_TICKS, MU_TICK_LABELS))

    h_band = hspan!(ax, -RISK_BAND_CELLS, RISK_BAND_CELLS; color = MU_BAND_COLOR)
    hlines!(ax, [-RISK_BAND_CELLS, RISK_BAND_CELLS]; color = MU_BAND_EDGE_COLOR, linestyle = :dot, linewidth = 1.1)
    h_zero = hlines!(ax, [0.0]; color = RHO_REF_COLOR, linestyle = :dash, linewidth = RHO_REF_LW)

    handles = Any[]; labels = String[]
    for st in MU_CELL_STYLES
        xs_m = Float64[]; ys_m = Float64[]
        xs_e = Float64[]; los_e = Float64[]; his_e = Float64[]
        cell_key = "$(st.side)_rho$(st.ρ)"
        for nm in avail_arms
            μ_val = all_arm_specs[nm].μ + st.dodge
            ci = eval_res.summary_by_arm[String(nm)].cells[cell_key].ci
            if isfinite(ci.mean)
                push!(xs_m, μ_val); push!(ys_m, ci.mean)
            end
            if isfinite(ci.lo) && isfinite(ci.hi)
                push!(xs_e, μ_val); push!(los_e, ci.lo); push!(his_e, ci.hi)
            end
        end
        if !isempty(xs_e)
            rangebars!(ax, xs_e, los_e, his_e; color = st.color, whiskerwidth = MU_WHISKER_W, linewidth = MU_ERR_LW)
        end
        if !isempty(xs_m)
            sc = scatterlines!(ax, xs_m, ys_m;
                               color = st.color, marker = st.marker,
                               linewidth = MU_LINE_LW, markersize = MU_MARKER_SIZE)
            push!(handles, sc)
            push!(labels, "Side :$(st.side), ρ = $(st.ρ)")
        end
    end
    push!(handles, h_band, h_zero)
    push!(labels, "±$(Int(RISK_BAND_CELLS)) cell RISK band", "x_cross = x*")

    xlims!(ax, MU_XLIMS...)
    Legend(fig[2, 1], handles, labels; orientation = :horizontal, framevisible = false, nbanks = 2)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function _run_grown_settle!(m::FVModel, active_target::Int, x_star::Float64, capture_png::Bool)
    dt = m.params.dt
    cp_step_to_time = build_step_map(CHECKPOINT_TIMES, dt)
    n_settle_steps = round(Int, SETTLE_LONG_DURATION / dt)
    D_before_last = similar(m.D)
    conv_ind_ref = Ref(NaN)
    checkpoints = Dict{Float64,Any}()
    png_snaps   = Dict{Float64,Any}()

    m0 = measure_checkpoint(m, active_target, x_star, 0.0)
    checkpoints[0.0] = m0
    capture_png && (png_snaps[0.0] = extract_vein_snapshot(m, m0.tube_nodes, m0.opt_nodes; min_rel_d = DRAW_MIN_REL_D))

    settle_ok, steps_done = run_settle_phase!(
        m, active_target;
        duration = SETTLE_LONG_DURATION,
        on_step = (ms, s) -> begin
            s == n_settle_steps - 1 && copyto!(D_before_last, ms.D)
            if haskey(cp_step_to_time, s)
                t_cp = cp_step_to_time[s]
                ci_val = NaN
                if s == n_settle_steps
                    ci_val = max_rel_D_rate(ms.D, D_before_last, ms.active, dt; zero_val = NaN)
                    conv_ind_ref[] = ci_val
                end
                mc = measure_checkpoint(ms, active_target, x_star, t_cp; conv_indicator = ci_val)
                checkpoints[t_cp] = mc
                if capture_png
                    png_snaps[t_cp] = extract_vein_snapshot(ms, mc.tube_nodes, mc.opt_nodes; min_rel_d = DRAW_MIN_REL_D)
                end
            end
        end,
    )
    return (
        settle_ok = settle_ok, steps_done = steps_done,
        conv_indicator = conv_ind_ref[], checkpoints = checkpoints, png_snaps = png_snaps,
    )
end

function run_single_grown(
    seed::Int, arm, side::Symbol, ρ::Float64,
    layout::FVLayout, r_field::Matrix{Float64}, x_star::Float64;
    capture_png::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, mode = :flux, fill = SNELL_FILL1,
        r = r_field, μ = arm.μ, a_d = arm.a_d,
        stop = :tmax, tmax = T_MAX,
    )
    m = init_model(p, layout)
    gr = grow_to_target!(m, SNELL_TARGET; tmax = T_MAX)

    if !gr.arrived
        return (
            seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, side = side, ρ = ρ,
            arrived = false, no_arrival = true, settle_ok = false, settle_failed = false,
            settle_steps = 0, t_arrival = NaN, conv_indicator = NaN,
            elapsed_s = time() - t_wall0, checkpoints = Dict{Float64,Any}(), png_payload = nothing,
        )
    end

    t_arrival = m.t
    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    st = _run_grown_settle!(m, active_target, x_star, capture_png)
    png_payload = capture_png ? (layout = layout, net = m.net, snaps = st.png_snaps) : nothing
    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, side = side, ρ = ρ,
        arrived = true, no_arrival = false, settle_ok = st.settle_ok, settle_failed = !st.settle_ok,
        settle_steps = st.steps_done, t_arrival = t_arrival, conv_indicator = st.conv_indicator,
        elapsed_s = time() - t_wall0, checkpoints = st.checkpoints, png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function classify_risk(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    (ci.lo > -RISK_BAND_CELLS && ci.hi < RISK_BAND_CELLS) && return "RISK-CONSISTENT"
    (ci.lo > RISK_BAND_CELLS || ci.hi < -RISK_BAND_CELLS) && return "RISK-INCONSISTENT"
    return "INCONCLUSIVE"
end

function classify_shift(ci, side::Symbol)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "NO SHIFT"
    if side == :A
        ci.hi < 0.0 && return "SHIFT CONFIRMED"
        ci.lo > 0.0 && return "SHIFT WRONG SIGN"
    else
        ci.lo > 0.0 && return "SHIFT CONFIRMED"
        ci.hi < 0.0 && return "SHIFT WRONG SIGN"
    end
    return "NO SHIFT"
end

function evaluate_arm_verdicts_at(by_key, arm, seeds::Vector{Int}, t_cp::Float64, xstar_by_cond)
    risk_tests  = Dict{String,Any}()
    shift_tests = Dict{String,Any}()
    x_cross_cis = Dict{String,Any}()

    for S in SIDES, ρ in RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        xcs = Float64[]
        for s in seeds
            m = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m !== nothing && isfinite(m.x_cross) && push!(xcs, m.x_cross)
        end
        x_cross_cis[key] = (
            arm = arm.name, side = S, ρ = ρ, x_star = xstar_by_cond[(S, ρ)],
            ci = mean_t_ci(xcs; level = CI_LEVEL),
        )
    end

    for S in SIDES, ρ in TEST_RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"

        risk_diffs = Float64[]
        for s in seeds
            m = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m !== nothing && isfinite(m.xcross_minus_xstar) && push!(risk_diffs, m.xcross_minus_xstar)
        end
        ci_risk = mean_t_ci(risk_diffs; level = CI_LEVEL)
        risk_tests[key] = (arm = arm.name, side = S, ρ = ρ, ci = ci_risk, verdict = classify_risk(ci_risk))

        shift_diffs = Float64[]
        for s in seeds
            m_r = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m_1 = get(by_key[(s, arm.name, S, CONTROL_RHO)].checkpoints, t_cp, nothing)
            if m_r !== nothing && m_1 !== nothing && isfinite(m_r.x_cross) && isfinite(m_1.x_cross)
                push!(shift_diffs, m_r.x_cross - m_1.x_cross)
            end
        end
        ci_shift = mean_t_ci(shift_diffs; level = CI_LEVEL)
        shift_tests[key] = (arm = arm.name, side = S, ρ = ρ, ci = ci_shift, verdict = classify_shift(ci_shift, S))
    end

    return (t_cp = t_cp, x_cross_cis = x_cross_cis, risk_tests = risk_tests, shift_tests = shift_tests)
end

function evaluate_verdicts_at(by_key, arms, seeds::Vector{Int}, t_cp::Float64, xstar_by_cond)
    risk_tests  = Dict{String,Any}()
    shift_tests = Dict{String,Any}()
    x_cross_cis = Dict{String,Any}()
    for arm in arms
        v = evaluate_arm_verdicts_at(by_key, arm, seeds, t_cp, xstar_by_cond)
        merge!(risk_tests, v.risk_tests)
        merge!(shift_tests, v.shift_tests)
        merge!(x_cross_cis, v.x_cross_cis)
    end
    return (t_cp = t_cp, x_cross_cis = x_cross_cis, risk_tests = risk_tests, shift_tests = shift_tests)
end

function compute_nakagaki_counts(arm_name::Symbol, risk_tests)
    n_rc = count(
        risk_tests["$(arm_name)_$(S)_rho$(ρ)"].verdict == "RISK-CONSISTENT"
        for S in SIDES for ρ in TEST_RHOS
    )
    n_ri = count(
        risk_tests["$(arm_name)_$(S)_rho$(ρ)"].verdict == "RISK-INCONSISTENT"
        for S in SIDES for ρ in TEST_RHOS
    )
    n_inc = NAKAGAKI_MAX_SCORE - n_rc - n_ri
    return (
        nakagaki = n_rc,
        n_risk_consistent = n_rc,
        n_risk_inconsistent = n_ri,
        n_inconclusive = n_inc,
        n_total_cells = NAKAGAKI_MAX_SCORE,
    )
end

function build_arm_summary_row(arm, by_key, seeds::Vector{Int}, v200)
    nc = compute_nakagaki_counts(arm.name, v200.risk_tests)
    cells = Dict{String,Any}()
    for S in SIDES, ρ in TEST_RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        rt = v200.risk_tests[key]
        cells["$(S)_rho$(ρ)"] = (side = S, ρ = ρ, ci = rt.ci, verdict = rt.verdict)
    end
    ctrl_ci = v200.x_cross_cis["$(arm.name)_$(CONTROL_SIDE)_rho$(CONTROL_RHO)"].ci
    nthicks = Float64[]
    for S in SIDES, ρ in RHOS, s in seeds
        m = get(by_key[(s, arm.name, S, ρ)].checkpoints, PRIMARY_CHECKPOINT, nothing)
        m !== nothing && isfinite(m.n_thick_cross) && push!(nthicks, Float64(m.n_thick_cross))
    end
    med_nthick = isempty(nthicks) ? NaN : median(nthicks)
    return (
        arm = arm.name, label = arm.label, μ = arm.μ, a_d = arm.a_d,
        scored = arm.scored, ref = arm.ref, note = arm.note,
        available = true, status = "OK",
        nakagaki = nc.nakagaki, n_risk_inconsistent = nc.n_risk_inconsistent,
        n_inconclusive = nc.n_inconclusive, n_total_cells = nc.n_total_cells,
        cells = cells, control_x_cross_ci = ctrl_ci, median_n_thick_200 = med_nthick,
    )
end

function build_missing_ref_summary_row(arm, missing_seeds::Vector{Int})
    return (
        arm = arm.name, label = arm.label, μ = arm.μ, a_d = arm.a_d,
        scored = arm.scored, ref = arm.ref, note = arm.note,
        available = false, status = "NO_REFERENCE", missing_seeds = missing_seeds,
        nakagaki = nothing, n_risk_inconsistent = nothing,
        n_inconclusive = nothing, n_total_cells = NAKAGAKI_MAX_SCORE,
        cells = Dict{String,Any}(), control_x_cross_ci = nothing, median_n_thick_200 = NaN,
    )
end

function _summarize_grown_condition(sub::Vector, arm, S::Symbol, ρ::Float64, x_star::Float64)
    arr = [r for r in sub if r.arrived]
    cp_stats = Dict{String,Any}()
    for t_cp in CHECKPOINT_TIMES
        ms = [m for m in (get(r.checkpoints, t_cp, nothing) for r in sub) if m !== nothing]
        cp_stats[cp_key(t_cp)] = (
            t_settle = t_cp, n_avail = length(ms),
            x_cross = summary_stats([m.x_cross for m in ms]),
            x_cross_ci = mean_t_ci([m.x_cross for m in ms]; level = CI_LEVEL),
            x_opt = summary_stats([m.x_opt for m in ms]),
            xcross_minus_xstar = summary_stats([m.xcross_minus_xstar for m in ms]),
            abs_xcross_xopt = summary_stats([m.abs_xcross_xopt for m in ms]),
            n_thick_cross = summary_stats([m.n_thick_cross for m in ms]),
            trunk_gap = summary_stats([m.trunk_gap for m in ms]),
        )
    end
    return (
        arm = arm.name, side = S, ρ = ρ, x_star = x_star,
        n_total = length(sub), n_arrived = length(arr),
        n_no_arrival = count(r -> r.no_arrival, sub),
        n_settle_failed = count(r -> r.settle_failed, sub),
        t_arrival = summary_stats([r.t_arrival for r in arr]),
        conv_indicator = summary_stats([r.conv_indicator for r in arr]),
        checkpoints = cp_stats,
    )
end

function evaluate_all(runs::Vector, seeds::Vector{Int}, xstar_by_cond, ref_data)
    by_key = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}((r.seed, r.arm, r.side, r.ρ) => r for r in runs)
    conditions = Dict{String,Any}()
    for arm in ARMS, S in SIDES, ρ in RHOS
        sub = [by_key[(s, arm.name, S, ρ)] for s in seeds]
        conditions["$(arm.name)_$(S)_rho$(ρ)"] = _summarize_grown_condition(sub, arm, S, ρ, xstar_by_cond[(S, ρ)])
    end

    verdicts_200 = evaluate_verdicts_at(by_key, ARMS, seeds, PRIMARY_CHECKPOINT, xstar_by_cond)
    verdicts_0   = evaluate_verdicts_at(by_key, ARMS, seeds, SECONDARY_CHECKPOINTS[1], xstar_by_cond)
    verdicts_100 = evaluate_verdicts_at(by_key, ARMS, seeds, SECONDARY_CHECKPOINTS[2], xstar_by_cond)

    summary_by_arm = Dict{String,Any}()
    nakagaki_scores = Dict{String,Any}()
    for arm in ARMS
        row = build_arm_summary_row(arm, by_key, seeds, verdicts_200)
        summary_by_arm[String(arm.name)] = row
        nakagaki_scores[String(arm.name)] = (
            arm = arm.name, μ = arm.μ, a_d = arm.a_d, scored = arm.scored,
            status = "OK", score = row.nakagaki, max_score = NAKAGAKI_MAX_SCORE,
            n_risk_inconsistent = row.n_risk_inconsistent,
        )
    end

    reference_arms = Dict{String,Any}()
    for ra in REF_ARMS
        if ref_data.available[ra.name]
            rv200 = evaluate_arm_verdicts_at(ref_data.by_key, ra, seeds, PRIMARY_CHECKPOINT, xstar_by_cond)
            rv0   = evaluate_arm_verdicts_at(ref_data.by_key, ra, seeds, SECONDARY_CHECKPOINTS[1], xstar_by_cond)
            rv100 = evaluate_arm_verdicts_at(ref_data.by_key, ra, seeds, SECONDARY_CHECKPOINTS[2], xstar_by_cond)
            row = build_arm_summary_row(ra, ref_data.by_key, seeds, rv200)
            summary_by_arm[String(ra.name)] = row
            nakagaki_scores[String(ra.name)] = (
                arm = ra.name, μ = ra.μ, a_d = ra.a_d, scored = ra.scored, note = ra.note,
                status = "OK", score = row.nakagaki, max_score = NAKAGAKI_MAX_SCORE,
                n_risk_inconsistent = row.n_risk_inconsistent,
            )
            reference_arms[String(ra.name)] = (
                arm = ra.name, label = ra.label, μ = ra.μ, a_d = ra.a_d,
                scored = ra.scored, include_shift = ra.include_shift, note = ra.note,
                available = true, status = "OK",
                verdicts_200 = rv200, verdicts_0 = rv0, verdicts_100 = rv100,
                nakagaki = row.nakagaki, n_risk_inconsistent = row.n_risk_inconsistent,
            )
        else
            miss = ref_data.missing_seeds[ra.name]
            row = build_missing_ref_summary_row(ra, miss)
            summary_by_arm[String(ra.name)] = row
            nakagaki_scores[String(ra.name)] = (
                arm = ra.name, μ = ra.μ, a_d = ra.a_d, scored = ra.scored, note = ra.note,
                status = "NO_REFERENCE", missing_seeds = miss, score = nothing, max_score = NAKAGAKI_MAX_SCORE,
                n_risk_inconsistent = nothing,
            )
            reference_arms[String(ra.name)] = (
                arm = ra.name, label = ra.label, μ = ra.μ, a_d = ra.a_d,
                scored = ra.scored, include_shift = ra.include_shift, note = ra.note,
                available = false, status = "NO_REFERENCE", missing_seeds = miss,
                verdicts_200 = nothing, verdicts_0 = nothing, verdicts_100 = nothing,
                nakagaki = nothing, n_risk_inconsistent = nothing,
            )
        end
    end

    summary_table = [summary_by_arm[String(nm)] for nm in SUMMARY_ROW_ORDER]
    return (
        conditions      = conditions,
        verdicts_200    = verdicts_200,
        verdicts_0      = verdicts_0,
        verdicts_100    = verdicts_100,
        reference_arms  = reference_arms,
        nakagaki_scores = nakagaki_scores,
        summary_by_arm  = summary_by_arm,
        summary_table   = summary_table,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_musweep_header_md!(io::IO, seeds::Vector{Int}, runs::Vector, elapsed_total::Float64)
    n_total = length(runs)
    n_conds = length(ARMS) * length(SIDES) * length(RHOS)
    println(io, "# E1 — Nakagaki μ Sweep (ADR-015, Task 097)")
    println(io)
    println(io, "## Declared constants and pre-registered criteria")
    println(io)
    println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all $n_conds `(μ-arm, side, ρ)` new-arm conditions; total new runs = $n_total)")
    println(io, "- Layout: `snell_layout(k = 1.0, side = :C)` (uniform `fill = $(SNELL_FILL1)`, `W = $SNELL_W_GRID`, `H = $SNELL_H_GRID`, inoculum `$(SNELL_INOCULUM)`, target `$(SNELL_TARGET)`, boundary `y = $(SNELL_BOUNDARY_Y)`)")
    println(io, "- Light field: `light_field(ρ, side; w = $LIGHT_W, r_dark = $R_DARK, yb = $SNELL_BOUNDARY_Y)` for `side ∈ $(SIDES)`, `ρ ∈ $(RHOS)`")
    println(io, "- New μ-arms (`:flux` mode; same `μ` and `a_d` in search and settle, no swap):")
    for arm in ARMS
        println(io, "  - `:$(arm.name)`: `$(arm.label)`")
    end
    println(io, "- Reference arms (read from `$(T095_GROWN_JSON)` for the matching seed set, not re-run; `x*` recomputed with `risk_crossing`):")
    for ra in REF_ARMS
        println(io, "  - `:$(ra.name)`: `μ = $(ra.μ), a_d = $(ra.a_d)` ($(ra.note))")
    end
    println(io, "- Search: `fv_step!` until target node's cell joins body, or `T_MAX = $T_MAX` (`NO_ARRIVAL`)")
    println(io, "- Settle: `run_settle_phase!` for `$(SETTLE_LONG_DURATION)` tu; checkpoints at `$(CHECKPOINT_TIMES)` tu; `THICK_CROSS_REL = $THICK_CROSS_REL`, `TRUNK_GAP_REL = $TRUNK_GAP_REL`")
    println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`, `RISK_BAND_CELLS = ±$(RISK_BAND_CELLS)` cells; primary at `$(PRIMARY_CHECKPOINT)` tu, secondary at `$(SECONDARY_CHECKPOINTS)` tu, per `(arm, side, ρ ∈ $(TEST_RHOS))`):")
    println(io, "  - **RISK** on `x_cross − x*`: `RISK-CONSISTENT` if 95% CI inside `(−$(Int(RISK_BAND_CELLS)), $(Int(RISK_BAND_CELLS)))`; `RISK-INCONSISTENT` if CI entirely outside `[−$(Int(RISK_BAND_CELLS)), $(Int(RISK_BAND_CELLS))]`; else `INCONCLUSIVE`.")
    println(io, "  - **SHIFT** on paired `Δ = x_cross(ρ) − x_cross(1)` (predicted `< 0` for `:A`, `> 0` for `:B`): `SHIFT CONFIRMED` if CI excludes 0 with predicted sign; `SHIFT WRONG SIGN` if CI excludes 0 with opposite sign; else `NO SHIFT`.")
    println(io, "  - **NAKAGAKI(arm)** (pre-registered score): number of the `$(NAKAGAKI_MAX_SCORE)` `(side, ρ ∈ $(TEST_RHOS))` cells whose primary verdict at settle `$(Int(PRIMARY_CHECKPOINT))` tu is `RISK-CONSISTENT`.")
    println(io)
    println(io, "## Overall run counts & runtime")
    println(io)
    println(io, "- Total new runs: **$n_total** | Arrived: **$(count(r -> r.arrived, runs))** | `NO_ARRIVAL`: **$(count(r -> r.no_arrival, runs))** | `SETTLE_FAILED`: **$(count(r -> r.settle_failed, runs))**")
    println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
    println(io)
end

function write_summary_table_md!(io::IO, eval_res)
    println(io, "## Summary Table — Primary Settle 200 tu")
    println(io)
    println(io, "| Arm | NAKAGAKI | RISK-INCONSISTENT | :A ρ=1.5 | :A ρ=2.0 | :A ρ=3.0 | :B ρ=1.5 | :B ρ=2.0 | :B ρ=3.0 | ρ=1 control x_cross [95% CI] | med n_thick(200) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|")
    for row in eval_res.summary_table
        if !row.available
            println(io, "| `$(row.arm)` — $(row.label) | NO_REFERENCE | NO_REFERENCE | — | — | — | — | — | — | NO_REFERENCE | — |")
            continue
        end
        cell_strs = [
            fmt_f(row.cells["$(S)_rho$(ρ)"].ci.mean; digits = 2)
            for S in SIDES for ρ in TEST_RHOS
        ]
        println(io,
            "| `$(row.arm)` — $(row.label) | **$(row.nakagaki)/$(row.n_total_cells)** | $(row.n_risk_inconsistent)/$(row.n_total_cells) | " *
            "$(join(cell_strs, " | ")) | $(fmt_ci(row.control_x_cross_ci; digits = 2)) | $(fmt_f(row.median_n_thick_200; digits = 1)) |"
        )
    end
    println(io)
    println(io, "_Columns `:A/:B ρ=1.5/2.0/3.0` report mean `x_cross − x*` at settle 200 tu (cells). `ρ=1` control uses side `:A` (`:A` and `:B` share the identical uniform `r_dark` field at `ρ = 1`). `med n_thick(200)` is the median of `n_thick_cross` at settle 200 tu across all `(side, ρ, seed)` runs of that arm._")
    println(io)
end

function write_grown_arm_tables!(io::IO, arm, conditions)
    println(io, "## Per-condition summaries — :$(arm.name) ($(arm.label))")
    println(io)
    println(io, "### Arrival, convergence & crossing summary — median (mean ± sd)")
    println(io)
    println(io, "| Side | ρ | Arrived | NO_ARR | S_FAIL | x* | t_arrival | x_cross(0) | x_cross(20) | x_cross(100) | x_cross(200) | n_thick(200) | conv_ind(200) |")
    println(io, "|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|")
    for S in SIDES, ρ in RHOS
        c = conditions["$(arm.name)_$(S)_rho$(ρ)"]
        xcs = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].x_cross; digits = 1) for t in CHECKPOINT_TIMES]
        println(io,
            "| :$(S) | $(ρ) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_settle_failed) | " *
            "$(fmt_f(c.x_star; digits = 2)) | $(fmt_med_mean_sd(c.t_arrival; digits = 1)) | " *
            "$(join(xcs, " | ")) | $(fmt_med_mean_sd(c.checkpoints["t200"].n_thick_cross; digits = 1)) | " *
            "$(fmt_e(c.conv_indicator.median)) |"
        )
    end
    println(io)
    println(io, "### `|x_cross − x_opt|` and `trunk_gap` across checkpoints — median (mean ± sd)")
    println(io)
    println(io, "| Side | ρ | |xc−xopt|(0) | |xc−xopt|(20) | |xc−xopt|(100) | |xc−xopt|(200) | gap(0) | gap(20) | gap(100) | gap(200) |")
    println(io, "|---|---:|---|---|---|---|---|---|---|---|")
    for S in SIDES, ρ in RHOS
        c = conditions["$(arm.name)_$(S)_rho$(ρ)"]
        errs = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].abs_xcross_xopt; digits = 1) for t in CHECKPOINT_TIMES]
        gaps = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].trunk_gap; digits = 1) for t in CHECKPOINT_TIMES]
        println(io, "| :$(S) | $(ρ) | $(join(errs, " | ")) | $(join(gaps, " | ")) |")
    end
    println(io)
end

function _write_arm_verdicts_block!(
    io::IO, arm, v_res;
    include_shift::Bool = true,
    show_nakagaki::Bool = false,
)
    println(io, "### :$(arm.name) — $(arm.label)")
    println(io)
    if show_nakagaki
        nc = compute_nakagaki_counts(arm.name, v_res.risk_tests)
        tag = arm.scored ? "" : " ($(arm.note))"
        println(io, "- **NAKAGAKI(:$(arm.name)) = $(nc.nakagaki)/$(nc.n_total_cells)** (`RISK-INCONSISTENT`: $(nc.n_risk_inconsistent)/$(nc.n_total_cells))$(tag)")
        println(io)
    end
    if include_shift
        println(io, "| Side | ρ | x* | mean x_cross [95% CI] | RISK: mean(xc − x*) [95% CI] | RISK Verdict | SHIFT: mean Δ(ρ − 1) [95% CI] | SHIFT Verdict |")
        println(io, "|---|---:|---:|---|---|---|---|---|")
    else
        println(io, "| Side | ρ | x* | mean x_cross [95% CI] | RISK: mean(xc − x*) [95% CI] | RISK Verdict |")
        println(io, "|---|---:|---:|---|---|---|")
    end
    for S in SIDES
        c1 = v_res.x_cross_cis["$(arm.name)_$(S)_rho$(CONTROL_RHO)"]
        base_row = "| :$(S) | 1.0 | $(fmt_f(c1.x_star; digits = 2)) | $(fmt_ci(c1.ci; digits = 2)) | — (baseline) | — |"
        println(io, include_shift ? base_row * " — (baseline) | — |" : base_row)
        for ρ in TEST_RHOS
            key = "$(arm.name)_$(S)_rho$(ρ)"
            xc_entry = v_res.x_cross_cis[key]
            rt = v_res.risk_tests[key]
            row = "| :$(S) | $(ρ) | $(fmt_f(xc_entry.x_star; digits = 2)) | $(fmt_ci(xc_entry.ci; digits = 2)) | " *
                  "$(fmt_ci(rt.ci; digits = 2)) | **$(rt.verdict)** |"
            if include_shift
                st = v_res.shift_tests[key]
                row *= " $(fmt_ci(st.ci; digits = 2)) | **$(st.verdict)** |"
            end
            println(io, row)
        end
    end
    println(io)
end

function write_verdicts_section!(
    io::IO, v_res, eval_res, heading::AbstractString, ref_field::Symbol;
    show_nakagaki::Bool = false,
)
    println(io, "## $heading")
    println(io)
    for arm in ARMS
        _write_arm_verdicts_block!(io, arm, v_res; include_shift = arm.include_shift, show_nakagaki = show_nakagaki)
    end
    for ra in REF_ARMS
        ref = eval_res.reference_arms[String(ra.name)]
        if !ref.available
            println(io, "### :$(ra.name) — $(ra.label)")
            println(io)
            println(io, "**NO_REFERENCE** (missing seed(s) `$(ref.missing_seeds)` in `$(T095_GROWN_JSON)`).")
            println(io)
        else
            rv = getfield(ref, ref_field)
            _write_arm_verdicts_block!(io, ra, rv; include_shift = ra.include_shift, show_nakagaki = show_nakagaki)
        end
    end
end

function write_musweep_markdown(
    out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, rho_png::String, mu_png::String, elapsed_total::Float64,
)
    open(out_path, "w") do io
        write_musweep_header_md!(io, seeds, runs, elapsed_total)
        write_summary_table_md!(io, eval_res)
        for arm in ARMS
            write_grown_arm_tables!(io, arm, eval_res.conditions)
        end
        write_verdicts_section!(io, eval_res.verdicts_200, eval_res, "Primary Verdicts — Settle 200 tu", :verdicts_200; show_nakagaki = true)
        write_verdicts_section!(io, eval_res.verdicts_0,   eval_res, "Secondary Verdicts — Arrival (Settle 0 tu)", :verdicts_0; show_nakagaki = false)
        write_verdicts_section!(io, eval_res.verdicts_100, eval_res, "Secondary Verdicts — Settle 100 tu", :verdicts_100; show_nakagaki = false)
        write_png_list_md!(io, "Diagnostic PNGs", vcat([mu_png], png_files); lead_png = rho_png)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_musweep_payload(
    seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, rho_png::String, mu_png::String, elapsed_total::Float64,
)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "fill1" => SNELL_FILL1,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET, "boundary_y" => SNELL_BOUNDARY_Y,
            "light_w" => LIGHT_W, "r_dark" => R_DARK, "sides" => SIDES, "rhos" => RHOS,
            "test_rhos" => TEST_RHOS, "arms" => ARMS, "ref_arms" => REF_ARMS,
            "t095_grown_json" => T095_GROWN_JSON,
            "T_MAX" => T_MAX, "SETTLE_LONG_DURATION" => SETTLE_LONG_DURATION,
            "CHECKPOINT_TIMES" => CHECKPOINT_TIMES, "THICK_CROSS_REL" => THICK_CROSS_REL,
            "TRUNK_GAP_REL" => TRUNK_GAP_REL, "CI_LEVEL" => CI_LEVEL,
            "PRIMARY_CHECKPOINT" => PRIMARY_CHECKPOINT,
            "SECONDARY_CHECKPOINTS" => SECONDARY_CHECKPOINTS,
            "RISK_BAND_CELLS" => RISK_BAND_CELLS,
            "NAKAGAKI_MAX_SCORE" => NAKAGAKI_MAX_SCORE,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived" => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
            "settle_failed" => count(r -> r.settle_failed, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_res,
        "png_files" => vcat([basename(rho_png), basename(mu_png)], [basename(pf) for pf in png_files]),
        "runs" => [
            Dict{String,Any}(
                "seed" => r.seed, "arm" => r.arm, "μ" => r.μ, "a_d" => r.a_d,
                "side" => r.side, "ρ" => r.ρ,
                "arrived" => r.arrived, "no_arrival" => r.no_arrival,
                "settle_ok" => r.settle_ok, "settle_failed" => r.settle_failed,
                "settle_steps" => r.settle_steps, "t_arrival" => r.t_arrival,
                "conv_indicator" => r.conv_indicator, "elapsed_s" => r.elapsed_s,
                "checkpoints" => Dict{String,Any}(
                    cp_key(t_cp) => omit_fields(m, (:tube_nodes, :opt_nodes))
                    for (t_cp, m) in r.checkpoints
                ),
            )
            for r in runs
        ],
    )
end

function log_grown_progress(k_done::Int, total_runs::Int, item)
    res, x_star = item
    if res.arrived
        xc(t) = haskey(res.checkpoints, t) ? res.checkpoints[t].x_cross : NaN
        tk200 = haskey(res.checkpoints, PRIMARY_CHECKPOINT) ? res.checkpoints[PRIMARY_CHECKPOINT].n_thick_cross : -1
        tag = res.settle_failed ? " [SETTLE_FAILED]" : ""
        @printf(
            "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | t_arr=%5.1f xc: 0=%5.1f -> 100=%5.1f -> 200=%5.1f (x*=%5.1f) thick=%d conv=%.1e%s (%.1fs)\n",
            k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ,
            res.t_arrival, xc(0.0), xc(100.0), xc(200.0), x_star, tk200, res.conv_indicator, tag, res.elapsed_s,
        )
    else
        @printf("[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | NO_ARRIVAL (%.1fs)\n",
                k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ, res.elapsed_s)
    end
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/nakagaki_musweep.jl",
        default_n_seeds = DEFAULT_N_SEEDS, default_first_seed = DEFAULT_FIRST_SEED,
        default_out_dir = DEFAULT_OUT_DIR, threads_flag = true,
    )
    mkpath(cfg.out_dir)

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)

    layout, _ = snell_layout(
        k = 1.0, side = :C, x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )
    cond_data = precompute_light_conditions(
        SIDES, RHOS, SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, LIGHT_W, R_DARK, SNELL_W_GRID, SNELL_H_GRID,
    )
    xstar_by_cond = Dict{Tuple{Symbol,Float64},Float64}(k => v.x_star for (k, v) in cond_data)
    ref_data = load_t095_reference_data(resolve_project_path(T095_GROWN_JSON), seeds, xstar_by_cond)

    jobs = [(seed, arm_idx, S, ρ) for arm_idx in eachindex(ARMS) for S in SIDES for ρ in RHOS for seed in seeds]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, arm_idx, S, ρ = job
            arm = ARMS[arm_idx]
            cd = cond_data[(S, ρ)]
            do_png = (seed == png_seed && ρ == PNG_RHO)
            res = run_single_grown(seed, arm, S, ρ, layout, cd.r_field, cd.x_star; capture_png = do_png)
            png_rec = (do_png && res.arrived && res.png_payload !== nothing) ? (
                seed = seed, arm = arm, side = S, ρ = ρ, x_star = cd.x_star,
                png_payload = res.png_payload, checkpoints = res.checkpoints,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, (res, cd.x_star))
        end,
        log_grown_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_%s_rho%.1f.png", rec.seed, String(rec.arm.name), String(rec.side), rec.ρ)
        png_path = joinpath(cfg.out_dir, png_name)
        save_four_panel_png(
            png_path, rec.seed, rec.arm, rec.side, rec.ρ,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.snaps, rec.checkpoints, rec.x_star,
        )
        push!(png_files, png_path)
    end

    eval_res = evaluate_all(par.runs, seeds, xstar_by_cond, ref_data)
    rho_png = joinpath(cfg.out_dir, "xcross_vs_rho.png")
    mu_png  = joinpath(cfg.out_dir, "nakagaki_vs_mu.png")
    save_xcross_vs_rho_png(rho_png, eval_res, length(seeds))
    save_nakagaki_vs_mu_png(mu_png, eval_res, length(seeds))

    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "musweep.md")
    json_path = joinpath(cfg.out_dir, "musweep.json")

    write_musweep_markdown(md_path, seeds, par.runs, eval_res, png_files, rho_png, mu_png, elapsed_total)
    save_json_pretty(json_path, build_musweep_payload(seeds, par.runs, eval_res, png_files, rho_png, mu_png, elapsed_total))

    score_strs = String[]
    for nm in SUMMARY_ROW_ORDER
        sc = eval_res.nakagaki_scores[String(nm)]
        val_str = sc.status == "OK" ? "$(sc.score)/$(sc.max_score)" : sc.status
        push!(score_strs, "$(nm)=$(val_str)")
    end
    @printf(
        "\nDone in %.1fs. NAKAGAKI: %s\nOutputs: %s, %s (%d seed-1 PNGs + xcross_vs_rho.png + nakagaki_vs_mu.png)\n",
        elapsed_total, join(score_strs, " | "), md_path, json_path, length(png_files),
    )
end

main()
