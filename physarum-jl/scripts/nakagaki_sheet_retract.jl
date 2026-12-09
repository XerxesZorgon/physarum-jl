# scripts/nakagaki_sheet_retract.jl
#
# Task 105 (ADR-014 / ADR-016): Maze-like sheet start with post-food retraction.
# Starts from a full-arena sheet of small noisy tubes (identical to N1,
# scripts/nakagaki_sheet.jl), applies spatial vein decay r(x, y) = light_field(ρ, side),
# and evolves Kirchhoff flow + vein adaptation for a fixed 500 tu (no early stop)
# between inoculum (80, 50) and sink near (220, 250). In the `_ret` arms, calls
# `retract_step!(m; sink_node = sink)` after vein adaptation on every step from t = 0
# using distance-clock peeling (`retract_peel_mode = :distance`).
#
# Arms (all mode = :flux):
#   :mu1_none  — μ = 1.0, a_d = 0.0,  retract = :none (scored control)
#   :mu1_ret   — μ = 1.0, a_d = 0.0,  retract = :post (primary)
#   :mu13_none — μ = 1.3, a_d = 0.01, retract = :none (record-only)
#   :mu13_ret  — μ = 1.3, a_d = 0.01, retract = :post (record-only)
#
# Writes sheet_retract.md, sheet_retract.json, and 6 seed-1 ρ = 2.0 four-panel PNGs
# (:mu1_ret, :mu1_none, :mu13_ret × sides :A, :B; panels t = 0, 100, 200, 500)
# into the output directory (default results/nakagaki_sheet_retract/).
#
# Usage:
#   julia -t auto --project scripts/nakagaki_sheet_retract.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Random, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS        = 10
const DEFAULT_FIRST_SEED     = 1
const DEFAULT_OUT_DIR        = joinpath("results", "nakagaki_sheet_retract")

const SNELL_W_GRID           = 300
const SNELL_H_GRID           = 300
const SNELL_X0               = 80
const SNELL_DELTA            = 140
const SNELL_FILL1            = 308.0
const SNELL_INOCULUM         = (80.0, 50.0)
const SNELL_TARGET           = (220.0, 250.0)
const SNELL_BOUNDARY_Y       = 150.0

const LIGHT_W                = 4.0
const R_DARK                 = 0.15
const SIDES                  = (:A, :B)
const RHOS                   = (1.0, 1.5, 2.0, 3.0)
const TEST_RHOS              = (1.5, 2.0, 3.0)
const CONTROL_RHO            = 1.0

const INIT_NOISE_AMP         = 0.1
const INIT_NOISE_SEED_OFFSET = 100_000

const RET_SUPPORT            = :flux
const RET_GUARD              = true
const RET_PEEL               = true
const RET_PEEL_MODE          = :distance
const RET_D                  = 5.0
const RET_REL                = 0.1
const RET_TAU                = 2.0

const ARMS = (
    (name = :mu1_none,  label = "μ = 1.0, a_d = 0.0, retract = :none (scored control)", μ = 1.0, a_d = 0.0,  retract = :none, role = :control,     primary = false),
    (name = :mu1_ret,   label = "μ = 1.0, a_d = 0.0, retract = :post (primary)",        μ = 1.0, a_d = 0.0,  retract = :post, role = :primary,     primary = true),
    (name = :mu13_none, label = "μ = 1.3, a_d = 0.01, retract = :none (record-only)",   μ = 1.3, a_d = 0.01, retract = :none, role = :record_only, primary = false),
    (name = :mu13_ret,  label = "μ = 1.3, a_d = 0.01, retract = :post (record-only)",   μ = 1.3, a_d = 0.01, retract = :post, role = :record_only, primary = false),
)
const CONTROL_ARM            = :mu1_none
const PRIMARY_ARM            = :mu1_ret

const T_MAX                  = 500.0
const CHECKPOINT_TIMES       = (0.0, 20.0, 100.0, 200.0, 500.0)
const PRIMARY_CHECKPOINT     = 500.0
const SECONDARY_CHECKPOINT   = 200.0
const STEADY_REL_RATE_TOL    = 1e-4
const THICK_CROSS_REL        = THICK_REL  # 0.1

# Pre-registered criteria constants
const CI_LEVEL               = 0.95
const RISK_BAND_CELLS        = 10.0
const NAKAGAKI_MAX_SCORE     = length(SIDES) * length(TEST_RHOS)  # 6
const SHEET_RISK_PASS_MIN    = 5
const SHEET_RISK_FAIL_MAX    = 1

const MAZE_TOL_CELLS         = 3.0
const MAZE_MIN_FRAC          = 0.9   # >= 9 of 10 seeds
const MAZE_MAX_SCORE         = length(SIDES) * length(RHOS)       # 8

# Plotting constants (seed-1 ρ = 2.0 four-panel PNGs, T102b palette)
const PNG_RHO                = 2.0
const PNG_ARMS               = (:mu1_ret, :mu1_none, :mu13_ret)
const PNG_PANEL_CHECKPOINTS  = (0.0, 100.0, 200.0, 500.0)
const DRAW_MIN_REL_D         = 1e-3
const FALLBACK_DREF          = 1.0
const VEIN_CMAP              = :inferno
const THIN_VEIN_LINEWIDTH    = 2.2
const THICK_VEIN_LINEWIDTH   = 3.8
const THICK_VEIN_MIN_WIDTH   = 1.4
const MAIN_VEIN_LINEWIDTH    = 2.5
const OPT_PATH_LINEWIDTH     = 2.0
const BOUNDARY_LINEWIDTH     = 1.5
const XSTAR_TICK_LINEWIDTH   = 2.6
const HAB_EMPTY_COLOR        = RGBf(0.14, 0.15, 0.19)
const RETRACTED_COLOR        = RGBf(0.42, 0.24, 0.28)
const BODY_COLOR             = RGBf(0.45, 0.47, 0.52)
const LIT_TINT_COLOR         = RGBAf(1.00, 0.92, 0.55, 0.16)
const MAIN_VEIN_COLOR        = RGBf(0.05, 0.92, 0.98)
const OPT_PATH_COLOR         = RGBf(0.28, 0.96, 0.38)
const BOUNDARY_COLOR         = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR       = RGBf(1.00, 0.84, 0.10)
const XSTAR_TICK_HALF_H      = 9.0
const INOC_COLOR             = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR           = RGBf(1.00, 0.84, 0.10)
const SHEET_INOC_SIZE        = 8.0
const SHEET_TARGET_SIZE      = 10.5
const SHEET_SUPERTITLE_SIZE  = 13

# ── Plotting helpers ─────────────────────────────────────────────────────────

sheet_cp_label(t_cp::Float64)::String = "t = $(round(Int, t_cp))"

function extract_retract_snapshot(m::FVModel, tube_nodes::Vector{Int}, opt_nodes::Vector{Int})
    base = extract_vein_snapshot(m, tube_nodes, opt_nodes; min_rel_d = DRAW_MIN_REL_D)
    return merge(base, (retracted = copy(m.retracted),))
end

function draw_body_retracted_heatmap!(
    ax::Axis, body::BitMatrix, retracted::BitMatrix, empty_color, retracted_color, body_color,
)
    W, H = size(body)
    z = Matrix{Float32}(undef, W, H)
    @inbounds for j in 1:H, i in 1:W
        z[i, j] = body[i, j] ? 2.0f0 : (retracted[i, j] ? 1.0f0 : 0.0f0)
    end
    heatmap!(ax, collect(1.0:W), collect(1.0:H), z;
             colormap = [empty_color, retracted_color, body_color], colorrange = (0.0f0, 2.0f0))
end

function draw_sheet_retract_panel!(
    ax::Axis, layout::FVLayout, net::FVNetwork, side::Symbol, ρ::Float64, snap, d_ref::Float64, x_star::Float64,
)
    W, H = size(layout.habitat)
    draw_body_retracted_heatmap!(ax, snap.body, snap.retracted, HAB_EMPTY_COLOR, RETRACTED_COLOR, BODY_COLOR)
    ρ != 1.0 && draw_lit_tint!(ax, W, H, SNELL_BOUNDARY_Y, side, LIT_TINT_COLOR)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = THIN_VEIN_LINEWIDTH, thick_lw = THICK_VEIN_LINEWIDTH,
                      thick_min_lw = THICK_VEIN_MIN_WIDTH, cmap = VEIN_CMAP)
    draw_boundary_and_tick!(ax, SNELL_BOUNDARY_Y, x_star, BOUNDARY_COLOR, XSTAR_TICK_COLOR, XSTAR_TICK_HALF_H;
                            boundary_lw = BOUNDARY_LINEWIDTH, tick_lw = XSTAR_TICK_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.tube_nodes; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.opt_nodes; color = OPT_PATH_COLOR, linewidth = OPT_PATH_LINEWIDTH, linestyle = :dash)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = SHEET_INOC_SIZE, target_size = SHEET_TARGET_SIZE)
    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_four_panel_png(
    out_path::AbstractString, seed::Int, arm, side::Symbol, ρ::Float64,
    layout::FVLayout, net::FVNetwork, snaps::Dict{Float64,Any}, cps::Dict{Float64,Any},
    x_star::Float64, x_opt::Float64,
)
    arm_desc = arm.retract == :none ?
        @sprintf("μ=%.1f, a_d=%.2f, retract=:none", arm.μ, arm.a_d) :
        @sprintf("μ=%.1f, a_d=%.2f, :post(:%s,guard,:%s), d=%.0f, rel=%.1f, τ=%.0f",
                 arm.μ, arm.a_d, String(RET_SUPPORT), String(RET_PEEL_MODE), RET_D, RET_REL, RET_TAU)
    supertitle = @sprintf(
        "Sheet + Retraction (T105) — seed %d, :%s (%s), side :%s, ρ=%.1f (x*=%.2f, xopt=%.2f)",
        seed, String(arm.name), arm_desc, String(side), ρ, x_star, x_opt,
    )
    footer = "Cyan: final tube | Green dashed: discrete risk-optimal | Gold tick: x* | White dashed: y=150 | Tint: lit half | Rose: retracted cells"
    title_fn = (t_cp, mm) -> mm !== nothing ?
        @sprintf("%s: xc=%.1f, xopt=%.1f, thick=%d, ret=%d",
                 sheet_cp_label(t_cp), mm.x_cross, mm.x_opt, mm.n_thick_cross, mm.n_retracted) :
        "$(sheet_cp_label(t_cp)): unavailable"
    draw_fn = (ax, sn, d_ref) -> draw_sheet_retract_panel!(ax, layout, net, side, ρ, sn, d_ref, x_star)

    return save_four_panel_grid_png(
        out_path, supertitle, SHEET_SUPERTITLE_SIZE, footer,
        PNG_PANEL_CHECKPOINTS, snaps, cps, FALLBACK_DREF, SNELL_W_GRID, SNELL_H_GRID,
        HAB_EMPTY_COLOR, VEIN_CMAP, title_fn, draw_fn,
    )
end

# ── Observable & sheet helpers ───────────────────────────────────────────────

function _init_sheet_network!(m::FVModel, layout::FVLayout, p::FrontVeinParams, seed::Int)
    m.body .= layout.habitat
    activate_edges!(m.active, m.D, m.net, m.body, p)
    rng_init = Xoshiro(seed + INIT_NOISE_SEED_OFFSET)
    @inbounds for e in eachindex(m.D)
        if m.active[e]
            u = (2.0 * rand(rng_init) - 1.0) * INIT_NOISE_AMP
            m.D[e] *= (1.0 + u)
        end
    end
end

function measure_sheet_checkpoint(
    m::FVModel, source::Int, sink::Int, x_star::Float64, x_opt::Float64, opt_nodes::Vector{Int},
    t_cp::Float64; conv_indicator::Float64 = NaN,
)
    net = m.net
    tube = least_resistance_path(net, m.D, m.active, source, sink)
    x_cross = crossing_x(path_coords(net, tube.nodes), SNELL_BOUNDARY_Y)
    n_thick = count_thick_boundary_crossings(net, m.D, m.active, SNELL_BOUNDARY_Y; rel = THICK_CROSS_REL)
    abs_err_opt = abs(x_cross - x_opt)
    maze_pass = (isfinite(x_cross) && isfinite(x_opt) && n_thick == 1 && abs_err_opt <= MAZE_TOL_CELLS)

    return (
        t_sim = m.t, t_cp = t_cp,
        area = count(m.body),
        n_retracted = count(m.retracted),
        n_components = count_components_8(m.body),
        tube_nodes = tube.nodes, opt_nodes = opt_nodes,
        x_cross = x_cross, x_opt = x_opt, x_star = x_star,
        xcross_minus_xstar = x_cross - x_star,
        xcross_minus_xopt = x_cross - x_opt,
        abs_xcross_xopt = abs_err_opt,
        n_thick_cross = n_thick,
        single_tube = (n_thick == 1),
        maze_pass = maze_pass,
        max_D = max_active_D(m.D, m.active),
        conv_indicator = conv_indicator,
        is_steady = (isfinite(conv_indicator) && conv_indicator < STEADY_REL_RATE_TOL),
    )
end

function first_missed_checkpoint(steps_done::Int, dt::Float64)::String
    for t_cp in CHECKPOINT_TIMES
        t_cp == 0.0 && continue
        if steps_done < round(Int, t_cp / dt)
            return cp_key(t_cp)
        end
    end
    return "after_$(cp_key(last(CHECKPOINT_TIMES)))"
end

function _evolve_sheet_fixed!(
    m::FVModel, arm, source::Int, sink::Int, x_star::Float64, x_opt::Float64, opt_nodes::Vector{Int},
    capture_png::Bool,
)
    p = m.params
    dt = p.dt
    do_retract = (arm.retract == :post)
    settle_frontier = Int[sink]
    n_steps = round(Int, T_MAX / dt)
    cp_step_to_time = build_step_map(CHECKPOINT_TIMES, dt)

    D_prev = similar(m.D)
    checkpoints = Dict{Float64,Any}()
    png_snaps   = Dict{Float64,Any}()

    m0 = measure_sheet_checkpoint(m, source, sink, x_star, x_opt, opt_nodes, 0.0)
    checkpoints[0.0] = m0
    if capture_png && (0.0 in PNG_PANEL_CHECKPOINTS)
        png_snaps[0.0] = extract_retract_snapshot(m, m0.tube_nodes, opt_nodes)
    end

    solve_failed = false
    steps_done   = 0
    conv_ind_500 = NaN

    for s in 1:n_steps
        _, st = solve_flow!(m.q, m.p_node, m.net, m.D, m.active, settle_frontier, :flux, p.Q0)
        if st != :ok
            solve_failed = true
            break
        end
        is_cp = haskey(cp_step_to_time, s)
        is_cp && copyto!(D_prev, m.D)
        adapt!(m.D, m.q, m.active, p, m.r_edge)
        if do_retract
            retract_step!(m; sink_node = sink)
        end
        m.step += 1
        m.t = m.step * dt
        m.frontier = settle_frontier
        steps_done = s

        if is_cp
            t_cp = cp_step_to_time[s]
            ci_val = max_rel_D_rate(m.D, D_prev, m.active, dt; zero_val = NaN)
            s == n_steps && (conv_ind_500 = ci_val)
            mc = measure_sheet_checkpoint(m, source, sink, x_star, x_opt, opt_nodes, t_cp; conv_indicator = ci_val)
            checkpoints[t_cp] = mc
            if capture_png && (t_cp in PNG_PANEL_CHECKPOINTS)
                png_snaps[t_cp] = extract_retract_snapshot(m, mc.tube_nodes, opt_nodes)
            end
        end
    end

    fail_t  = solve_failed ? steps_done * dt : NaN
    fail_cp = solve_failed ? first_missed_checkpoint(steps_done, dt) : nothing
    is_steady_500 = (!solve_failed && isfinite(conv_ind_500) && conv_ind_500 < STEADY_REL_RATE_TOL)
    return (
        solve_failed = solve_failed, steps_done = steps_done,
        fail_t = fail_t, fail_checkpoint = fail_cp,
        conv_indicator_500 = conv_ind_500, is_steady_500 = is_steady_500,
        checkpoints = checkpoints, png_snaps = png_snaps,
    )
end

function run_single_sheet_retract(
    seed::Int, arm, side::Symbol, ρ::Float64,
    layout::FVLayout, r_field::Matrix{Float64}, x_star::Float64;
    capture_png::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, r = r_field, μ = arm.μ, a_d = arm.a_d,
        mode = :flux, stop = :tmax, tmax = T_MAX,
        retract = arm.retract,
        retract_d = RET_D, retract_rel = RET_REL, retract_tau = RET_TAU,
        retract_support = RET_SUPPORT, retract_guard = RET_GUARD,
        retract_peel = RET_PEEL, retract_peel_mode = RET_PEEL_MODE,
    )
    m = init_model(p, layout)
    inoc_disc = init_body(layout, p)
    _init_sheet_network!(m, layout, p, seed)

    # Protection assertion: inoculum disc only, NOT the whole sheet
    @assert m.protected == inoc_disc "m.protected must equal init_body(layout, p), not the whole sheet"
    @assert count(m.protected) < count(m.body) "m.protected must be strictly smaller than the initial sheet body"

    source = m.net.inoc_node
    sink   = nearest_network_node(m.net, SNELL_TARGET)

    # Discrete risk optimum on the full sheet (identical to N1 / scripts/nakagaki_sheet.jl)
    opt = risk_optimal_path(m.net, m.r_edge, m.active, source, sink)
    x_opt = crossing_x(path_coords(m.net, opt.nodes), SNELL_BOUNDARY_Y)

    ev = _evolve_sheet_fixed!(m, arm, source, sink, x_star, x_opt, opt.nodes, capture_png)
    png_payload = capture_png ? (layout = layout, net = m.net, snaps = ev.png_snaps) : nothing

    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, retract = arm.retract,
        side = side, ρ = ρ, x_star = x_star, x_opt = x_opt,
        solve_failed = ev.solve_failed, steps_done = ev.steps_done,
        fail_t = ev.fail_t, fail_checkpoint = ev.fail_checkpoint,
        conv_indicator_500 = ev.conv_indicator_500, is_steady_500 = ev.is_steady_500,
        elapsed_s = time() - t_wall0, checkpoints = ev.checkpoints, png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function classify_risk(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    (ci.lo > -RISK_BAND_CELLS && ci.hi < RISK_BAND_CELLS) && return "RISK-CONSISTENT"
    (ci.lo > RISK_BAND_CELLS || ci.hi < -RISK_BAND_CELLS) && return "RISK-INCONSISTENT"
    return "INCONCLUSIVE"
end

function classify_sheet_risk(nakagaki::Int)::String
    nakagaki >= SHEET_RISK_PASS_MIN && return "SHEET-RISK PASS"
    nakagaki <= SHEET_RISK_FAIL_MAX && return "SHEET-RISK FAIL"
    return "SHEET-RISK WEAKENED"
end

function evaluate_verdicts_at(by_key, seeds::Vector{Int}, t_cp::Float64, xstar_by_cond)
    req_maze = ceil(Int, MAZE_MIN_FRAC * length(seeds))
    risk_tests = Dict{String,Any}()
    maze_tests = Dict{String,Any}()
    x_cross_cis = Dict{String,Any}()
    x_opt_stats = Dict{String,Any}()

    for arm in ARMS, S in SIDES, ρ in RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        xcs = Float64[]
        xopts = Float64[]
        n_maze_pass = 0
        n_single = 0
        n_avail = 0
        for s in seeds
            r = by_key[(s, arm.name, S, ρ)]
            push!(xopts, r.x_opt)
            m = get(r.checkpoints, t_cp, nothing)
            if m !== nothing
                n_avail += 1
                isfinite(m.x_cross) && push!(xcs, m.x_cross)
                m.single_tube && (n_single += 1)
                m.maze_pass && (n_maze_pass += 1)
            end
        end
        x_cross_cis[key] = (
            arm = arm.name, side = S, ρ = ρ, x_star = xstar_by_cond[(S, ρ)],
            ci = mean_t_ci(xcs; level = CI_LEVEL),
        )
        x_opt_stats[key] = summary_stats(xopts)
        maze_pass_cell = (n_maze_pass >= req_maze)
        maze_tests[key] = (
            arm = arm.name, side = S, ρ = ρ,
            n_pass = n_maze_pass, n_total = length(seeds), n_avail = n_avail,
            n_single_tube = n_single, req_pass = req_maze,
            verdict = maze_pass_cell ? "MAZE PASS" : "MAZE FAIL",
        )
    end

    for arm in ARMS, S in SIDES, ρ in TEST_RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        diffs = Float64[]
        for s in seeds
            m = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m !== nothing && isfinite(m.xcross_minus_xstar) && push!(diffs, m.xcross_minus_xstar)
        end
        ci_risk = mean_t_ci(diffs; level = CI_LEVEL)
        risk_tests[key] = (
            arm = arm.name, side = S, ρ = ρ, ci = ci_risk,
            verdict = classify_risk(ci_risk),
        )
    end

    nakagaki_by_arm = Dict{String,Any}()
    maze_by_arm     = Dict{String,Any}()
    for arm in ARMS
        n_rc = count(risk_tests["$(arm.name)_$(S)_rho$(ρ)"].verdict == "RISK-CONSISTENT"
                     for S in SIDES for ρ in TEST_RHOS)
        n_ri = count(risk_tests["$(arm.name)_$(S)_rho$(ρ)"].verdict == "RISK-INCONSISTENT"
                     for S in SIDES for ρ in TEST_RHOS)
        n_inc = NAKAGAKI_MAX_SCORE - n_rc - n_ri
        nakagaki_by_arm[String(arm.name)] = (
            arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
            score = n_rc, max_score = NAKAGAKI_MAX_SCORE,
            n_risk_inconsistent = n_ri, n_inconclusive = n_inc,
        )
        n_mp = count(maze_tests["$(arm.name)_$(S)_rho$(ρ)"].verdict == "MAZE PASS"
                     for S in SIDES for ρ in RHOS)
        maze_by_arm[String(arm.name)] = (
            arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
            score = n_mp, max_score = MAZE_MAX_SCORE, req_pass = req_maze,
        )
    end

    return (
        t_cp = t_cp, req_maze = req_maze,
        x_cross_cis = x_cross_cis, x_opt_stats = x_opt_stats,
        risk_tests = risk_tests, maze_tests = maze_tests,
        nakagaki_by_arm = nakagaki_by_arm, maze_by_arm = maze_by_arm,
    )
end

function _summarize_condition(sub::Vector, arm, S::Symbol, ρ::Float64, x_star::Float64)
    cp_stats = Dict{String,Any}()
    for t_cp in CHECKPOINT_TIMES
        ms = [m for m in (get(r.checkpoints, t_cp, nothing) for r in sub) if m !== nothing]
        n_single = count(m -> m.single_tube, ms)
        n_maze   = count(m -> m.maze_pass, ms)
        cp_stats[cp_key(t_cp)] = (
            t_cp = t_cp, n_avail = length(ms),
            n_single_tube = n_single,
            single_tube_frac = isempty(sub) ? NaN : n_single / length(sub),
            n_maze_pass = n_maze,
            area = summary_stats(Float64[m.area for m in ms]),
            n_retracted = summary_stats(Float64[m.n_retracted for m in ms]),
            n_components = summary_stats(Float64[m.n_components for m in ms]),
            x_cross = summary_stats(Float64[m.x_cross for m in ms]),
            x_cross_ci = mean_t_ci(Float64[m.x_cross for m in ms]; level = CI_LEVEL),
            x_opt = summary_stats(Float64[m.x_opt for m in ms]),
            xcross_minus_xstar = summary_stats(Float64[m.xcross_minus_xstar for m in ms]),
            abs_xcross_xopt = summary_stats(Float64[m.abs_xcross_xopt for m in ms]),
            n_thick_cross = summary_stats(Float64[m.n_thick_cross for m in ms]),
            conv_indicator = summary_stats(Float64[m.conv_indicator for m in ms]),
        )
    end
    return (
        arm = arm.name, side = S, ρ = ρ, x_star = x_star,
        x_opt = summary_stats(Float64[r.x_opt for r in sub]),
        n_total = length(sub),
        n_solve_failed = count(r -> r.solve_failed, sub),
        n_steady_500 = count(r -> r.is_steady_500, sub),
        conv_indicator_500 = summary_stats(Float64[r.conv_indicator_500 for r in sub]),
        checkpoints = cp_stats,
    )
end

function build_arm_summary_row(arm, by_key, seeds::Vector{Int}, v500, v200)
    nk500 = v500.nakagaki_by_arm[String(arm.name)]
    nk200 = v200.nakagaki_by_arm[String(arm.name)]
    mz500 = v500.maze_by_arm[String(arm.name)]
    mz200 = v200.maze_by_arm[String(arm.name)]

    areas0 = Float64[]; areas100 = Float64[]; areas200 = Float64[]; areas500 = Float64[]
    rets500 = Float64[]; comps500 = Float64[]
    nthicks200 = Float64[]; nthicks500 = Float64[]
    convs500 = Float64[]; abs_xopt500 = Float64[]
    n_runs = 0; n_sfail = 0; n_steady_500 = 0
    n_avail_200 = 0; n_single_200 = 0
    n_avail_500 = 0; n_single_500 = 0

    for S in SIDES, ρ in RHOS, s in seeds
        r = by_key[(s, arm.name, S, ρ)]
        n_runs += 1
        r.solve_failed && (n_sfail += 1)
        r.is_steady_500 && (n_steady_500 += 1)
        isfinite(r.conv_indicator_500) && push!(convs500, Float64(r.conv_indicator_500))

        m0 = get(r.checkpoints, 0.0, nothing)
        m0 !== nothing && push!(areas0, Float64(m0.area))
        m100 = get(r.checkpoints, 100.0, nothing)
        m100 !== nothing && push!(areas100, Float64(m100.area))
        m200 = get(r.checkpoints, SECONDARY_CHECKPOINT, nothing)
        if m200 !== nothing
            n_avail_200 += 1
            m200.single_tube && (n_single_200 += 1)
            push!(areas200, Float64(m200.area))
            isfinite(m200.n_thick_cross) && push!(nthicks200, Float64(m200.n_thick_cross))
        end
        m500 = get(r.checkpoints, PRIMARY_CHECKPOINT, nothing)
        if m500 !== nothing
            n_avail_500 += 1
            m500.single_tube && (n_single_500 += 1)
            push!(areas500, Float64(m500.area))
            push!(rets500, Float64(m500.n_retracted))
            push!(comps500, Float64(m500.n_components))
            isfinite(m500.n_thick_cross) && push!(nthicks500, Float64(m500.n_thick_cross))
            isfinite(m500.abs_xcross_xopt) && push!(abs_xopt500, Float64(m500.abs_xcross_xopt))
        end
    end
    med(v) = isempty(v) ? NaN : median(v)

    return (
        arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
        μ = arm.μ, a_d = arm.a_d, retract = arm.retract,
        n_runs = n_runs, n_solve_failed = n_sfail, n_steady_500 = n_steady_500,
        nakagaki_500 = nk500.score, nakagaki_200 = nk200.score,
        nakagaki_max = NAKAGAKI_MAX_SCORE,
        maze_pass_500 = mz500.score, maze_pass_200 = mz200.score,
        maze_max = MAZE_MAX_SCORE,
        median_area_0 = med(areas0),
        median_area_100 = med(areas100),
        median_area_200 = med(areas200),
        median_area_500 = med(areas500),
        median_retracted_500 = med(rets500),
        median_components_500 = med(comps500),
        n_single_tube_200 = n_single_200, n_avail_200 = n_avail_200,
        single_tube_frac_200 = n_runs > 0 ? n_single_200 / n_runs : NaN,
        n_single_tube_500 = n_single_500, n_avail_500 = n_avail_500,
        single_tube_frac_500 = n_runs > 0 ? n_single_500 / n_runs : NaN,
        median_n_thick_200 = med(nthicks200),
        median_n_thick_500 = med(nthicks500),
        median_conv_ind_500 = med(convs500),
        median_abs_xcross_xopt_500 = med(abs_xopt500),
    )
end

function build_paired_effect_table(by_key, seeds::Vector{Int}, xstar_by_cond)
    rows = Any[]
    for S in SIDES, ρ in RHOS
        x_star = xstar_by_cond[(S, ρ)]
        none_xcs = Float64[]
        ret_xcs  = Float64[]
        diffs    = Float64[]
        for s in seeds
            m_none = get(by_key[(s, CONTROL_ARM, S, ρ)].checkpoints, PRIMARY_CHECKPOINT, nothing)
            m_ret  = get(by_key[(s, PRIMARY_ARM, S, ρ)].checkpoints, PRIMARY_CHECKPOINT, nothing)
            m_none !== nothing && isfinite(m_none.x_cross) && push!(none_xcs, m_none.x_cross)
            m_ret  !== nothing && isfinite(m_ret.x_cross)  && push!(ret_xcs,  m_ret.x_cross)
            if m_none !== nothing && m_ret !== nothing && isfinite(m_none.x_cross) && isfinite(m_ret.x_cross)
                push!(diffs, m_ret.x_cross - m_none.x_cross)
            end
        end
        push!(rows, (
            side = S, ρ = ρ, x_star = x_star,
            mu1_none_500_ci = mean_t_ci(none_xcs; level = CI_LEVEL),
            mu1_ret_500_ci  = mean_t_ci(ret_xcs;  level = CI_LEVEL),
            paired_ret_minus_none_500_ci = mean_t_ci(diffs; level = CI_LEVEL),
        ))
    end
    return rows
end

function evaluate_all(runs::Vector, seeds::Vector{Int}, xstar_by_cond)
    by_key = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}((r.seed, r.arm, r.side, r.ρ) => r for r in runs)

    solve_failures = Any[]
    for arm in ARMS, S in SIDES, ρ in RHOS, s in seeds
        r = by_key[(s, arm.name, S, ρ)]
        if r.solve_failed
            push!(solve_failures, (
                seed = s, arm = arm.name, side = S, ρ = ρ,
                steps_done = r.steps_done, fail_t = r.fail_t,
                first_missed_checkpoint = r.fail_checkpoint,
            ))
        end
    end

    conditions = Dict{String,Any}()
    for arm in ARMS, S in SIDES, ρ in RHOS
        sub = [by_key[(s, arm.name, S, ρ)] for s in seeds]
        conditions["$(arm.name)_$(S)_rho$(ρ)"] = _summarize_condition(sub, arm, S, ρ, xstar_by_cond[(S, ρ)])
    end

    verdicts_500 = evaluate_verdicts_at(by_key, seeds, PRIMARY_CHECKPOINT, xstar_by_cond)
    verdicts_200 = evaluate_verdicts_at(by_key, seeds, SECONDARY_CHECKPOINT, xstar_by_cond)

    summary_by_arm = Dict{String,Any}()
    for arm in ARMS
        summary_by_arm[String(arm.name)] = build_arm_summary_row(arm, by_key, seeds, verdicts_500, verdicts_200)
    end
    summary_table = [summary_by_arm[String(arm.name)] for arm in ARMS]

    primary_row = summary_by_arm[String(PRIMARY_ARM)]
    sheet_risk_verdict = classify_sheet_risk(primary_row.nakagaki_500)
    paired_effect = build_paired_effect_table(by_key, seeds, xstar_by_cond)

    return (
        solve_failures = solve_failures,
        conditions = conditions,
        verdicts_500 = verdicts_500,
        verdicts_200 = verdicts_200,
        summary_by_arm = summary_by_arm,
        summary_table = summary_table,
        sheet_risk_verdict = sheet_risk_verdict,
        primary_nakagaki_500 = primary_row.nakagaki_500,
        primary_maze_pass_500 = primary_row.maze_pass_500,
        paired_effect = paired_effect,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_header_md!(io::IO, seeds::Vector{Int}, runs::Vector, eval_res, elapsed_total::Float64)
    n_total = length(runs)
    n_conds = length(ARMS) * length(SIDES) * length(RHOS)
    println(io, "# Maze-Like Sheet Start with Post-Food Retraction (Task 105)")
    println(io)
    println(io, "## Declared constants and pre-registered criteria")
    println(io)
    println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all $n_conds `(arm, side, ρ)` conditions; total runs = $n_total)")
    println(io, "- Layout: `snell_layout(k = 1.0, side = :C)` (`W = $SNELL_W_GRID`, `H = $SNELL_H_GRID`, inoculum `$(SNELL_INOCULUM)`, sink nearest `$(SNELL_TARGET)`, boundary `y = $(SNELL_BOUNDARY_Y)`)")
    println(io, "- Light field: `light_field(ρ, side; w = $LIGHT_W, r_dark = $R_DARK, yb = $SNELL_BOUNDARY_Y)` for `side ∈ $(SIDES)`, `ρ ∈ $(RHOS)`")
    println(io, "- Sheet initialisation (identical to N1): full-habitat body, `activate_edges!`, multiplicative noise `1 + u` with `u ~ Uniform(−$(INIT_NOISE_AMP), $(INIT_NOISE_AMP))` from `Xoshiro(seed + $(INIT_NOISE_SEED_OFFSET))`")
    println(io, "- Protection: `m.protected` asserted equal to `init_body(layout, p)` (inoculum disc only, not the full sheet)")
    println(io, "- Arms (all `mode = :flux`):")
    for arm in ARMS
        if arm.retract == :none
            println(io, "  - `:$(arm.name)`: `μ = $(arm.μ)`, `a_d = $(arm.a_d)`, `retract = :none` — $(arm.label)")
        else
            println(io, "  - `:$(arm.name)`: `μ = $(arm.μ)`, `a_d = $(arm.a_d)`, `retract = :post`, `retract_support = :$(RET_SUPPORT)`, `retract_guard = $(RET_GUARD)`, `retract_peel = $(RET_PEEL)`, `retract_peel_mode = :$(RET_PEEL_MODE)`, `retract_d = $(RET_D)`, `retract_rel = $(RET_REL)`, `retract_tau = $(RET_TAU)` — $(arm.label)")
        end
    end
    println(io, "- Dynamics: fixed `T_MAX = $(T_MAX)` tu (`dt = 0.1`, no early stop at steady state); every step runs `solve_flow!` (`[sink]`), 5-arg `adapt!`, and (in `_ret` arms) `retract_step!(m; sink_node = sink)` from `t = 0`. Checkpoints at `$(CHECKPOINT_TIMES)` tu; `STEADY_REL_RATE_TOL = $(STEADY_REL_RATE_TOL)`, `THICK_CROSS_REL = $(THICK_CROSS_REL)`.")
    println(io, "- Discrete risk optimum `x_opt`: `risk_optimal_path` computed on the full initial sheet (identical to N1).")
    println(io, "- Pre-registered criteria:")
    println(io, "  - **Primary (`:mu1_ret` at 500 tu — SHEET-RISK)**: for each `(side, ρ ∈ $(TEST_RHOS))` (6 cells), T095 RISK rule passes (`RISK-CONSISTENT`) if the `$(round(Int, 100 * CI_LEVEL))%` CI of mean `x_cross − x*` lies inside `(−$(Int(RISK_BAND_CELLS)), $(Int(RISK_BAND_CELLS)))`. `SHEET-RISK PASS` if `NAKAGAKI ≥ $(SHEET_RISK_PASS_MIN)/$(NAKAGAKI_MAX_SCORE)`; `SHEET-RISK FAIL` if `≤ $(SHEET_RISK_FAIL_MAX)/$(NAKAGAKI_MAX_SCORE)`; else `SHEET-RISK WEAKENED`.")
    println(io, "  - **Secondary (`:mu1_ret` at 500 tu — MAZE rule)**: for each `(side, ρ ∈ $(RHOS))` (8 cells), a seed passes if `n_thick_cross == 1` AND `|x_cross − x_opt| ≤ $(MAZE_TOL_CELLS)` cells. Cell is `MAZE PASS` if `≥ $(eval_res.verdicts_500.req_maze)/$(length(seeds))` seeds pass (`≥ $(round(Int, 100 * MAZE_MIN_FRAC))%`).")
    println(io, "  - **Other arms** (`:mu1_none`, `:mu13_none`, `:mu13_ret`) and **200 tu checkpoint**: same two scores recorded for comparison.")
    println(io)
    println(io, "## Verdict & Runtime")
    println(io)
    println(io, "- **SHEET-RISK Verdict (`:mu1_ret` at 500 tu):** **$(eval_res.sheet_risk_verdict)** (`NAKAGAKI(:mu1_ret)` = **$(eval_res.primary_nakagaki_500)/$(NAKAGAKI_MAX_SCORE)**)")
    println(io, "- **MAZE PASS (`:mu1_ret` at 500 tu):** **$(eval_res.primary_maze_pass_500)/$(MAZE_MAX_SCORE)**")
    n500 = join(["`:$(a.name)` = **$(eval_res.summary_by_arm[String(a.name)].nakagaki_500)/$(NAKAGAKI_MAX_SCORE)**" for a in ARMS], " | ")
    n200 = join(["`:$(a.name)` = **$(eval_res.summary_by_arm[String(a.name)].nakagaki_200)/$(NAKAGAKI_MAX_SCORE)**" for a in ARMS], " | ")
    m500 = join(["`:$(a.name)` = **$(eval_res.summary_by_arm[String(a.name)].maze_pass_500)/$(MAZE_MAX_SCORE)**" for a in ARMS], " | ")
    m200 = join(["`:$(a.name)` = **$(eval_res.summary_by_arm[String(a.name)].maze_pass_200)/$(MAZE_MAX_SCORE)**" for a in ARMS], " | ")
    println(io, "- NAKAGAKI (500 tu): $n500")
    println(io, "- NAKAGAKI (200 tu): $n200")
    println(io, "- MAZE PASS (500 tu): $m500")
    println(io, "- MAZE PASS (200 tu): $m200")
    println(io, "- Total runs: **$n_total** | Solver failures: **$(length(eval_res.solve_failures))**")
    println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
    println(io)
end

function write_per_arm_summary_md!(io::IO, eval_res)
    println(io, "## Per-Arm Summary")
    println(io)
    println(io, "| Arm | Role | NAK(500) | NAK(200) | MAZE(500) | MAZE(200) | Solver fail | single(200) | single(500) | med thick(200) | med thick(500) | steady(500) | med conv(500) | med |xc−xopt|(500) |")
    println(io, "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for row in eval_res.summary_table
        st200 = @sprintf("%d/%d (%.1f%%)", row.n_single_tube_200, row.n_runs, 100.0 * row.single_tube_frac_200)
        st500 = @sprintf("%d/%d (%.1f%%)", row.n_single_tube_500, row.n_runs, 100.0 * row.single_tube_frac_500)
        println(io,
            "| `:$(row.arm)` | $(row.role) | **$(row.nakagaki_500)/$(row.nakagaki_max)** | $(row.nakagaki_200)/$(row.nakagaki_max) | " *
            "**$(row.maze_pass_500)/$(row.maze_max)** | $(row.maze_pass_200)/$(row.maze_max) | $(row.n_solve_failed)/$(row.n_runs) | " *
            "$(st200) | $(st500) | $(fmt_f(row.median_n_thick_200; digits = 1)) | $(fmt_f(row.median_n_thick_500; digits = 1)) | " *
            "$(row.n_steady_500)/$(row.n_runs) | $(fmt_e(row.median_conv_ind_500)) | $(fmt_f(row.median_abs_xcross_xopt_500; digits = 2)) |"
        )
    end
    println(io)
    println(io, "### Body Area, Retracted Cells & Components (Medians per Arm)")
    println(io)
    println(io, "| Arm | med area(0) | med area(100) | med area(200) | med area(500) | med retracted(500) | med comp(500) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|")
    for row in eval_res.summary_table
        println(io,
            "| `:$(row.arm)` | $(fmt_f(row.median_area_0; digits = 0)) | $(fmt_f(row.median_area_100; digits = 0)) | " *
            "$(fmt_f(row.median_area_200; digits = 0)) | $(fmt_f(row.median_area_500; digits = 0)) | " *
            "$(fmt_f(row.median_retracted_500; digits = 0)) | $(fmt_f(row.median_components_500; digits = 1)) |"
        )
    end
    println(io)

    if !isempty(eval_res.solve_failures)
        println(io, "### Solver Failures Detail")
        println(io)
        println(io, "| Arm | Seed | Side | ρ | Steps done | Fail time (tu) | First missed checkpoint |")
        println(io, "|---|---:|---|---:|---:|---:|---|")
        for sf in eval_res.solve_failures
            println(io, "| `:$(sf.arm)` | $(sf.seed) | :$(sf.side) | $(sf.ρ) | $(sf.steps_done) | $(fmt_f(sf.fail_t; digits = 1)) | `$(sf.first_missed_checkpoint)` |")
        end
        println(io)
    end
end

function write_paired_effect_md!(io::IO, eval_res)
    println(io, "## Paired Effect — `:mu1_ret − :mu1_none` `x_cross` at 500 tu (Record Only)")
    println(io)
    println(io, "| Side | ρ | x* | `:mu1_none` x_cross(500) [95% CI] | `:mu1_ret` x_cross(500) [95% CI] | Paired `:mu1_ret − :mu1_none` [95% CI] |")
    println(io, "|---|---:|---:|---|---|---|")
    for row in eval_res.paired_effect
        println(io,
            "| :$(row.side) | $(row.ρ) | $(fmt_f(row.x_star; digits = 2)) | " *
            "$(fmt_ci(row.mu1_none_500_ci; digits = 2)) | $(fmt_ci(row.mu1_ret_500_ci; digits = 2)) | " *
            "$(fmt_ci(row.paired_ret_minus_none_500_ci; digits = 2)) |"
        )
    end
    println(io)
end

function write_verdicts_section!(io::IO, v_res, heading::AbstractString)
    println(io, "## $heading")
    println(io)
    for arm in ARMS
        nk = v_res.nakagaki_by_arm[String(arm.name)]
        mz = v_res.maze_by_arm[String(arm.name)]
        println(io, "### `:$(arm.name)` — $(arm.label)")
        println(io)
        println(io, "- **NAKAGAKI = $(nk.score)/$(nk.max_score)** (`RISK-INCONSISTENT`: $(nk.n_risk_inconsistent)/$(nk.max_score)) | **MAZE PASS = $(mz.score)/$(mz.max_score)** (req ≥ $(mz.req_pass) seeds)")
        println(io)
        println(io, "| Side | ρ | x* | mean x_opt | mean x_cross [95% CI] | RISK: mean(xc − x*) [95% CI] | RISK Verdict | single-tube | MAZE pass | MAZE Verdict |")
        println(io, "|---|---:|---:|---:|---|---|---|---:|---:|---|")
        for S in SIDES, ρ in RHOS
            key = "$(arm.name)_$(S)_rho$(ρ)"
            xc_entry = v_res.x_cross_cis[key]
            xo_st    = v_res.x_opt_stats[key]
            mt       = v_res.maze_tests[key]
            if ρ == CONTROL_RHO
                risk_ci_str = "— (baseline)"
                risk_v_str  = "—"
            else
                rt = v_res.risk_tests[key]
                risk_ci_str = fmt_ci(rt.ci; digits = 2)
                risk_v_str  = "**$(rt.verdict)**"
            end
            println(io,
                "| :$(S) | $(ρ) | $(fmt_f(xc_entry.x_star; digits = 2)) | $(fmt_f(xo_st.mean; digits = 2)) | " *
                "$(fmt_ci(xc_entry.ci; digits = 2)) | $(risk_ci_str) | $(risk_v_str) | " *
                "$(mt.n_single_tube)/$(mt.n_total) | $(mt.n_pass)/$(mt.n_total) | **$(mt.verdict)** |"
            )
        end
        println(io)
    end
end

function write_arm_condition_tables!(io::IO, arm, conditions)
    println(io, "## Per-Condition Summaries — `:$(arm.name)` ($(arm.label))")
    println(io)
    println(io, "| Side | ρ | Fail | Steady | x* | x_opt | xc(0) | xc(20) | xc(100) | xc(200) | xc(500) | thick(200) | thick(500) | area(500) | ret(500) | comp(500) | |xc−xopt|(500) |")
    println(io, "|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|---|---|---|---|")
    for S in SIDES, ρ in RHOS
        c = conditions["$(arm.name)_$(S)_rho$(ρ)"]
        xcs = [fmt_f(c.checkpoints[cp_key(t)].x_cross.median; digits = 1) for t in CHECKPOINT_TIMES]
        c200 = c.checkpoints["t200"]
        c500 = c.checkpoints["t500"]
        println(io,
            "| :$(S) | $(ρ) | $(c.n_solve_failed) | $(c.n_steady_500)/$(c.n_total) | " *
            "$(fmt_f(c.x_star; digits = 2)) | $(fmt_f(c.x_opt.median; digits = 2)) | " *
            "$(join(xcs, " | ")) | $(fmt_f(c200.n_thick_cross.median; digits = 1)) | $(fmt_f(c500.n_thick_cross.median; digits = 1)) | " *
            "$(fmt_f(c500.area.median; digits = 0)) | $(fmt_f(c500.n_retracted.median; digits = 0)) | " *
            "$(fmt_f(c500.n_components.median; digits = 1)) | $(fmt_f(c500.abs_xcross_xopt.median; digits = 2)) |"
        )
    end
    println(io)
end

function write_report_markdown(
    out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, elapsed_total::Float64,
)
    open(out_path, "w") do io
        write_header_md!(io, seeds, runs, eval_res, elapsed_total)
        write_per_arm_summary_md!(io, eval_res)
        write_verdicts_section!(io, eval_res.verdicts_500, "Primary RISK & Maze Verdict Tables — t = 500 tu")
        write_verdicts_section!(io, eval_res.verdicts_200, "Secondary RISK & Maze Verdict Tables — t = 200 tu")
        write_paired_effect_md!(io, eval_res)
        for arm in ARMS
            write_arm_condition_tables!(io, arm, eval_res.conditions)
        end
        write_png_list_md!(io, "Seed-1 ρ = 2.0 Four-Panel PNGs (t = 0, 100, 200, 500)", png_files)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_payload(
    seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, elapsed_total::Float64,
)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "fill1" => SNELL_FILL1,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET, "boundary_y" => SNELL_BOUNDARY_Y,
            "light_w" => LIGHT_W, "r_dark" => R_DARK, "sides" => SIDES, "rhos" => RHOS,
            "test_rhos" => TEST_RHOS, "arms" => ARMS,
            "control_arm" => CONTROL_ARM, "primary_arm" => PRIMARY_ARM,
            "init_noise_amp" => INIT_NOISE_AMP, "init_noise_seed_offset" => INIT_NOISE_SEED_OFFSET,
            "retract_support" => RET_SUPPORT, "retract_guard" => RET_GUARD,
            "retract_peel" => RET_PEEL, "retract_peel_mode" => RET_PEEL_MODE,
            "retract_d" => RET_D, "retract_rel" => RET_REL, "retract_tau" => RET_TAU,
            "T_MAX" => T_MAX, "CHECKPOINT_TIMES" => CHECKPOINT_TIMES,
            "PRIMARY_CHECKPOINT" => PRIMARY_CHECKPOINT, "SECONDARY_CHECKPOINT" => SECONDARY_CHECKPOINT,
            "STEADY_REL_RATE_TOL" => STEADY_REL_RATE_TOL, "THICK_CROSS_REL" => THICK_CROSS_REL,
            "CI_LEVEL" => CI_LEVEL, "RISK_BAND_CELLS" => RISK_BAND_CELLS,
            "NAKAGAKI_MAX_SCORE" => NAKAGAKI_MAX_SCORE,
            "SHEET_RISK_PASS_MIN" => SHEET_RISK_PASS_MIN, "SHEET_RISK_FAIL_MAX" => SHEET_RISK_FAIL_MAX,
            "MAZE_TOL_CELLS" => MAZE_TOL_CELLS, "MAZE_MIN_FRAC" => MAZE_MIN_FRAC,
            "MAZE_MAX_SCORE" => MAZE_MAX_SCORE,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "solve_failed" => length(eval_res.solve_failures),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_res,
        "png_files" => [basename(pf) for pf in png_files],
        "runs" => [
            Dict{String,Any}(
                "seed" => r.seed, "arm" => r.arm, "μ" => r.μ, "a_d" => r.a_d, "retract" => r.retract,
                "side" => r.side, "ρ" => r.ρ, "x_star" => r.x_star, "x_opt" => r.x_opt,
                "solve_failed" => r.solve_failed, "steps_done" => r.steps_done,
                "fail_t" => r.fail_t, "fail_checkpoint" => r.fail_checkpoint,
                "conv_indicator_500" => r.conv_indicator_500, "is_steady_500" => r.is_steady_500,
                "elapsed_s" => r.elapsed_s,
                "checkpoints" => Dict{String,Any}(
                    cp_key(t_cp) => omit_fields(m, (:tube_nodes, :opt_nodes))
                    for (t_cp, m) in r.checkpoints
                ),
            )
            for r in runs
        ],
    )
end

function log_progress(k_done::Int, total_runs::Int, res)
    xc(t) = haskey(res.checkpoints, t) ? res.checkpoints[t].x_cross : NaN
    m500 = get(res.checkpoints, PRIMARY_CHECKPOINT, nothing)
    tk500 = m500 === nothing ? -1 : m500.n_thick_cross
    ret500 = m500 === nothing ? -1 : m500.n_retracted
    tag = res.solve_failed ? " [SOLVE_FAILED@$(res.fail_checkpoint)]" : ""
    @printf(
        "[%3d/%3d] seed=%2d %-9s :%s ρ=%.1f | xc: 0=%5.1f -> 200=%5.1f -> 500=%5.1f (x*=%5.1f, xopt=%5.1f) thick=%d ret=%d conv=%.1e%s (%.1fs)\n",
        k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ,
        xc(0.0), xc(200.0), xc(500.0), res.x_star, res.x_opt, tk500, ret500, res.conv_indicator_500, tag, res.elapsed_s,
    )
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/nakagaki_sheet_retract.jl",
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

    jobs = [(seed, arm_idx, S, ρ) for arm_idx in eachindex(ARMS) for S in SIDES for ρ in RHOS for seed in seeds]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, arm_idx, S, ρ = job
            arm = ARMS[arm_idx]
            cd = cond_data[(S, ρ)]
            do_png = ((arm.name in PNG_ARMS) && seed == png_seed && ρ == PNG_RHO)
            res = run_single_sheet_retract(seed, arm, S, ρ, layout, cd.r_field, cd.x_star; capture_png = do_png)
            png_rec = (do_png && res.png_payload !== nothing) ? (
                seed = seed, arm = arm, side = S, ρ = ρ, x_star = cd.x_star, x_opt = res.x_opt,
                png_payload = res.png_payload, checkpoints = res.checkpoints,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, res)
        end,
        log_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_%s_rho%.1f.png", rec.seed, String(rec.arm.name), String(rec.side), rec.ρ)
        png_path = joinpath(cfg.out_dir, png_name)
        save_four_panel_png(
            png_path, rec.seed, rec.arm, rec.side, rec.ρ,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.snaps, rec.checkpoints, rec.x_star, rec.x_opt,
        )
        push!(png_files, png_path)
    end

    eval_res = evaluate_all(par.runs, seeds, xstar_by_cond)
    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "sheet_retract.md")
    json_path = joinpath(cfg.out_dir, "sheet_retract.json")

    write_report_markdown(md_path, seeds, par.runs, eval_res, png_files, elapsed_total)
    save_json_pretty(json_path, build_payload(seeds, par.runs, eval_res, png_files, elapsed_total))

    nk500 = ["$(a.name)=$(eval_res.summary_by_arm[String(a.name)].nakagaki_500)/$(NAKAGAKI_MAX_SCORE)" for a in ARMS]
    mz500 = ["$(a.name)=$(eval_res.summary_by_arm[String(a.name)].maze_pass_500)/$(MAZE_MAX_SCORE)" for a in ARMS]
    @printf(
        "\nDone in %.1fs. SHEET-RISK Verdict: %s | NAKAGAKI(500): %s | MAZE(500): %s\nOutputs: %s, %s (%d seed-%d PNGs)\n",
        elapsed_total, eval_res.sheet_risk_verdict, join(nk500, " | "), join(mz500, " | "),
        md_path, json_path, length(png_files), png_seed,
    )
end

main()
