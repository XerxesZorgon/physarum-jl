# scripts/nakagaki_retract_post_a1.jl
#
# Task 102b (ADR-016): R-post C1 re-run under amendment A1 — does the μ = 1.0
# Nakagaki result survive post-food body retraction with flow-based support,
# least-resistance route guard, and edge-inward peeling over a 500-tu settle?
#
# Paired design across 6 arms (:none, :base, :d3, :d8, :tau1, :tau4), all with
# μ = 1.0, a_d = 0.01, side ∈ {:A, :B}, and ρ ∈ {1.0, 1.5, 2.0, 3.0} in :flux
# mode on uniform-fill snell_layout(k=1, :C) with spatial vein decay
# r = light_field(ρ, side), followed by a 500-tu settle where retraction acts
# via run_settle_phase! (retract_support = :flux, retract_guard = true,
# retract_peel = true in all retraction arms).
#
# Compares every run's arrival t_arrival and arrival x_cross against the T097
# :mu10 twin in results/nakagaki_musweep/musweep.json (SEARCH_IDENTICAL check),
# computes paired :base - :none retraction effect at 500 tu, and builds a
# comparison table for T097 :mu10 (200 tu), :none (200 and 500), and :base
# (200 and 500).
#
# Writes retract_post_a1.md, retract_post_a1.json, xcross_vs_rho.png (two panels:
# :none and :base at 500 tu), and four seed-1 ρ=2 four-panel PNGs (:none and
# :base on sides A and B; panels arrival, 100, 200, 500) into the output
# directory (default results/nakagaki_retract_post_a1/).
#
# Usage:
#   julia -t auto --project scripts/nakagaki_retract_post_a1.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS       = 10
const DEFAULT_FIRST_SEED    = 1
const DEFAULT_OUT_DIR       = joinpath("results", "nakagaki_retract_post_a1")
const T097_MUSWEEP_JSON     = joinpath("results", "nakagaki_musweep", "musweep.json")
const T097_REF_ARM          = :mu10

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

const ARM_MU                = 1.0
const ARM_A_D               = 0.01
const ARM_RETRACT_REL       = 0.1
const ARM_RETRACT_WF        = 20.0
const ARM_RETRACT_SUPPORT   = :flux
const ARM_RETRACT_GUARD     = true
const ARM_RETRACT_PEEL      = true
const UNUSED_RETRACT_D      = 5.0
const UNUSED_RETRACT_TAU    = 10.0

const ARMS = (
    (name = :none, label = "no-retraction control",    μ = ARM_MU, a_d = ARM_A_D, retract = :none, retract_d = UNUSED_RETRACT_D, retract_rel = ARM_RETRACT_REL, retract_tau = UNUSED_RETRACT_TAU, retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :control,     primary = false),
    (name = :base, label = "d=5, τ=2 (primary)",       μ = ARM_MU, a_d = ARM_A_D, retract = :post, retract_d = 5.0,              retract_rel = ARM_RETRACT_REL, retract_tau = 2.0,                retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :primary,     primary = true),
    (name = :d3,   label = "d=3, τ=2 (sensitivity)",   μ = ARM_MU, a_d = ARM_A_D, retract = :post, retract_d = 3.0,              retract_rel = ARM_RETRACT_REL, retract_tau = 2.0,                retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :sensitivity, primary = false),
    (name = :d8,   label = "d=8, τ=2 (sensitivity)",   μ = ARM_MU, a_d = ARM_A_D, retract = :post, retract_d = 8.0,              retract_rel = ARM_RETRACT_REL, retract_tau = 2.0,                retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :sensitivity, primary = false),
    (name = :tau1, label = "d=5, τ=1 (sensitivity)",   μ = ARM_MU, a_d = ARM_A_D, retract = :post, retract_d = 5.0,              retract_rel = ARM_RETRACT_REL, retract_tau = 1.0,                retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :sensitivity, primary = false),
    (name = :tau4, label = "d=5, τ=4 (sensitivity)",   μ = ARM_MU, a_d = ARM_A_D, retract = :post, retract_d = 5.0,              retract_rel = ARM_RETRACT_REL, retract_tau = 4.0,                retract_wf = ARM_RETRACT_WF, retract_support = ARM_RETRACT_SUPPORT, retract_guard = ARM_RETRACT_GUARD, retract_peel = ARM_RETRACT_PEEL, role = :sensitivity, primary = false),
)
const CONTROL_ARM           = :none
const PRIMARY_ARM           = :base

const T_MAX                 = 1500.0
const SETTLE_LONG_DURATION  = 500.0
const CHECKPOINT_TIMES      = (0.0, 20.0, 100.0, 200.0, 500.0)
const THICK_CROSS_REL       = THICK_REL  # 0.1
const TRUNK_GAP_REL         = THICK_REL  # 0.1

# Pre-registered criteria constants
const CI_LEVEL                 = 0.95
const PRIMARY_CHECKPOINT       = 500.0
const COMPARE_CHECKPOINT_200   = 200.0
const SECONDARY_CHECKPOINTS    = (0.0, 100.0, 200.0)
const RISK_BAND_CELLS          = 10.0
const NAKAGAKI_MAX_SCORE       = length(SIDES) * length(TEST_RHOS)  # 6
const SEARCH_IDENT_TOL         = 1e-9
const C1_INVALID_FAIL_FRAC     = 0.10  # > 8 of 80 :base runs (> 10%) -> INVALID
const C1_SURVIVES_MIN_SCORE    = 5
const C1_FAILS_MAX_SCORE       = 1
const PROVISIONAL_TAG          = "PROVISIONAL (SEARCH_MISMATCH)"

# Plotting constants
const PNG_RHO               = 2.0
const PNG_ARMS              = (:none, :base)
const PNG_PANEL_CHECKPOINTS = (0.0, 100.0, 200.0, 500.0)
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
const RETRACTED_COLOR       = RGBf(0.42, 0.24, 0.28)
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
const GROWN_SUPERTITLE_SIZE = 13

const SIDE_COLORS           = Dict{Symbol,RGBf}(
    :A => RGBf(0.85, 0.25, 0.20),
    :B => RGBf(0.18, 0.48, 0.85),
)
const RHO_FIG_SIZE          = (1240, 520)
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
        t_sim = m.t, t_settle = t_settle,
        area = count(m.body),
        n_retracted = count(m.retracted),
        n_components = count_components_8(m.body),
        target_node = target_node,
        tube_nodes = tube.nodes, opt_nodes = opt.nodes,
        x_cross = x_cross, x_opt = x_opt, x_star = x_star,
        xcross_minus_xstar = x_cross - x_star, abs_xcross_xopt = abs(x_cross - x_opt),
        n_thick_cross = n_thick, trunk_gap = tr.gap,
        max_D = max_active_D(m.D, m.active), conv_indicator = conv_indicator,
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

# ── T097 mu10 reference loader ───────────────────────────────────────────────

_json_f64(x) = x === nothing ? NaN : Float64(x)

function load_t097_mu10_reference(path::AbstractString, xstar_by_cond)
    by_key = Dict{Tuple{Int,Symbol,Float64},Any}()
    if isfile(path)
        raw = JSON3.read(read(path, String))
        for r in raw.runs
            Symbol(r.arm) == T097_REF_ARM || continue
            seed = Int(r.seed)
            side = Symbol(r.side)
            ρ    = Float64(r.ρ)
            haskey(xstar_by_cond, (side, ρ)) || continue
            x_star = xstar_by_cond[(side, ρ)]
            cps = Dict{Float64,Any}()
            if haskey(r, :checkpoints) && r.checkpoints !== nothing
                for t_cp in CHECKPOINT_TIMES
                    ck = Symbol(cp_key(t_cp))
                    if haskey(r.checkpoints, ck) && r.checkpoints[ck] !== nothing
                        cp = r.checkpoints[ck]
                        xc = _json_f64(cp.x_cross)
                        cps[t_cp] = (
                            t_settle = t_cp,
                            x_cross = xc,
                            x_star = x_star,
                            xcross_minus_xstar = xc - x_star,
                            n_thick_cross = haskey(cp, :n_thick_cross) ? _json_f64(cp.n_thick_cross) : NaN,
                            area = haskey(cp, :area) && cp.area !== nothing ? Int(cp.area) : 0,
                        )
                    end
                end
            end
            by_key[(seed, side, ρ)] = (
                seed = seed, side = side, ρ = ρ,
                arrived = Bool(r.arrived),
                t_arrival = _json_f64(r.t_arrival),
                checkpoints = cps,
            )
        end
    end
    return by_key
end

function check_search_identity(run, t097_by_key)
    key = (run.seed, run.side, run.ρ)
    if !haskey(t097_by_key, key)
        return (
            status = "NO_TWIN",
            t097_t_arrival = NaN, t097_x_cross0 = NaN,
            dt_arrival = NaN, dx_cross0 = NaN,
        )
    end
    ref = t097_by_key[key]
    m0 = get(run.checkpoints, 0.0, nothing)
    r0 = get(ref.checkpoints, 0.0, nothing)
    xc0 = m0 === nothing ? NaN : m0.x_cross
    ref_xc0 = r0 === nothing ? NaN : r0.x_cross

    dt_arr = run.t_arrival - ref.t_arrival
    dx_xc0 = xc0 - ref_xc0

    arr_match = (run.arrived == ref.arrived) &&
                (!run.arrived || (isfinite(dt_arr) && abs(dt_arr) <= SEARCH_IDENT_TOL))
    xc_match  = (!run.arrived) ||
                (isnan(xc0) && isnan(ref_xc0)) ||
                (isfinite(dx_xc0) && abs(dx_xc0) <= SEARCH_IDENT_TOL)

    st = (arr_match && xc_match) ? "IDENTICAL" : "MISMATCH"
    return (
        status = st,
        t097_t_arrival = ref.t_arrival, t097_x_cross0 = ref_xc0,
        dt_arrival = dt_arr, dx_cross0 = dx_xc0,
    )
end

# ── Plotting helpers ─────────────────────────────────────────────────────────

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

function draw_retract_panel!(
    ax::Axis, layout::FVLayout, net::FVNetwork, side::Symbol, snap, d_ref::Float64, x_star::Float64,
)
    W, H = size(layout.habitat)
    draw_body_retracted_heatmap!(ax, snap.body, snap.retracted, HAB_EMPTY_COLOR, RETRACTED_COLOR, BODY_COLOR)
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
    arm_desc = arm.retract == :none ?
        @sprintf("μ=%.1f, a_d=%.2f, retract=:none", arm.μ, arm.a_d) :
        @sprintf("μ=%.1f, a_d=%.2f, A1(:%s,guard,peel), d=%.0f, rel=%.1f, τ=%.0f",
                 arm.μ, arm.a_d, String(arm.retract_support), arm.retract_d, arm.retract_rel, arm.retract_tau)
    supertitle = @sprintf(
        "R-post C1 A1 — seed %d, :%s (%s), side :%s, ρ=%.1f (t_arr=%s, x*=%.2f)",
        seed, String(arm.name), arm_desc, String(side), ρ, t_arr_str, x_star,
    )
    footer = "Cyan: final tube | Green dashed: risk-optimal | Gold tick: x* | White dashed: y=150 | Tint: lit half | Rose: retracted cells"
    title_fn = (t_cp, mm) -> mm !== nothing ?
        @sprintf("%s: xc=%.1f, xopt=%.1f, thick=%d, ret=%d",
                 cp_label(t_cp), mm.x_cross, mm.x_opt, mm.n_thick_cross, mm.n_retracted) :
        "$(cp_label(t_cp)): unavailable"
    draw_fn = (ax, sn, d_ref) -> draw_retract_panel!(ax, layout, net, side, sn, d_ref, x_star)

    return save_four_panel_grid_png(
        out_path, supertitle, GROWN_SUPERTITLE_SIZE, footer,
        PNG_PANEL_CHECKPOINTS, snaps, cps, FALLBACK_DREF, SNELL_W_GRID, SNELL_H_GRID,
        HAB_EMPTY_COLOR, VEIN_CMAP, title_fn, draw_fn,
    )
end

function save_xcross_vs_rho_png(out_path::AbstractString, panel_arms, eval_res, n_seeds::Int)
    rho_grid = collect(range(first(RHOS), last(RHOS); length = RHO_GRID_N))
    xstar_A = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, r, 1.0) for r in rho_grid]
    xstar_B = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 1.0, r) for r in rho_grid]
    rhos_vec = collect(RHOS)
    pk = cp_key(PRIMARY_CHECKPOINT)

    fig = Figure(size = RHO_FIG_SIZE)
    handles = Any[]; labels = String[]

    for (idx, arm) in enumerate(panel_arms)
        panel_title = arm.retract == :none ?
            @sprintf(":%s (no-retraction control, μ=%.1f, a_d=%.2f) — settle %d tu (N=%d)",
                     String(arm.name), arm.μ, arm.a_d, round(Int, PRIMARY_CHECKPOINT), n_seeds) :
            @sprintf(":%s (A1: flux, guard, peel; d=%.0f, τ=%.0f) — settle %d tu (N=%d)",
                     String(arm.name), arm.retract_d, arm.retract_tau, round(Int, PRIMARY_CHECKPOINT), n_seeds)
        ax = Axis(
            fig[1, idx];
            title = panel_title,
            titlesize = 12,
            xlabel = "Light decay ratio ρ = r_lit / r_dark",
            ylabel = idx == 1 ? "x_cross at y = 150 (cells)" : "",
        )

        h_str = hlines!(ax, [SNELL_STRAIGHT_X]; color = RHO_REF_COLOR, linestyle = :dash, linewidth = RHO_REF_LW)
        c_A = lines!(ax, rho_grid, xstar_A; color = SIDE_COLORS[:A], linestyle = :dot, linewidth = RHO_CURVE_LW)
        c_B = lines!(ax, rho_grid, xstar_B; color = SIDE_COLORS[:B], linestyle = :dot, linewidth = RHO_CURVE_LW)

        for S in SIDES
            cis = [eval_res.conditions["$(arm.name)_$(S)_rho$(ρ)"].checkpoints[pk].x_cross_ci for ρ in rhos_vec]
            means = [ci.mean for ci in cis]; los = [ci.lo for ci in cis]; his = [ci.hi for ci in cis]
            col_s = SIDE_COLORS[S]
            valid_e = [i for i in eachindex(rhos_vec) if isfinite(los[i]) && isfinite(his[i])]
            if !isempty(valid_e)
                rangebars!(ax, rhos_vec[valid_e], los[valid_e], his[valid_e];
                           color = col_s, whiskerwidth = RHO_WHISKER_W, linewidth = RHO_ERR_LW)
            end
            sc = scatterlines!(ax, rhos_vec, means; color = col_s, linewidth = RHO_LINE_LW, markersize = RHO_MARKER_SIZE)
            if idx == 1
                push!(handles, sc); push!(labels, "Side :$(S) mean ± 95% CI")
            end
        end
        if idx == 1
            push!(handles, c_A, c_B, h_str)
            push!(labels, "x*(ρ) :A", "x*(ρ) :B", "Straight (150)")
        end

        xlims!(ax, RHO_XLIMS...)
        ylims!(ax, RHO_YLIMS...)
    end

    Legend(fig[2, 1:length(panel_arms)], handles, labels; orientation = :horizontal, framevisible = false, nbanks = 1)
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
    if capture_png && (0.0 in PNG_PANEL_CHECKPOINTS)
        png_snaps[0.0] = extract_retract_snapshot(m, m0.tube_nodes, m0.opt_nodes)
    end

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
                if capture_png && (t_cp in PNG_PANEL_CHECKPOINTS)
                    png_snaps[t_cp] = extract_retract_snapshot(ms, mc.tube_nodes, mc.opt_nodes)
                end
            end
        end,
    )
    fail_t  = settle_ok ? NaN : steps_done * dt
    fail_cp = settle_ok ? nothing : first_missed_checkpoint(steps_done, dt)
    return (
        settle_ok = settle_ok, steps_done = steps_done,
        settle_fail_t = fail_t, settle_fail_checkpoint = fail_cp,
        conv_indicator = conv_ind_ref[], checkpoints = checkpoints, png_snaps = png_snaps,
    )
end

function run_single_retract(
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
        retract = arm.retract, retract_d = arm.retract_d,
        retract_rel = arm.retract_rel, retract_tau = arm.retract_tau,
        retract_wf = arm.retract_wf,
        retract_support = arm.retract_support,
        retract_guard = arm.retract_guard,
        retract_peel = arm.retract_peel,
    )
    m = init_model(p, layout)
    gr = grow_to_target!(m, SNELL_TARGET; tmax = T_MAX)

    if !gr.arrived
        return (
            seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d,
            retract = arm.retract, retract_d = arm.retract_d,
            retract_rel = arm.retract_rel, retract_tau = arm.retract_tau,
            retract_support = arm.retract_support,
            retract_guard = arm.retract_guard,
            retract_peel = arm.retract_peel,
            side = side, ρ = ρ,
            arrived = false, no_arrival = true, settle_ok = false, settle_failed = false,
            settle_steps = 0, settle_fail_t = NaN, settle_fail_checkpoint = nothing,
            t_arrival = NaN, conv_indicator = NaN,
            elapsed_s = time() - t_wall0, checkpoints = Dict{Float64,Any}(), png_payload = nothing,
        )
    end

    t_arrival = m.t
    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    st = _run_grown_settle!(m, active_target, x_star, capture_png)
    png_payload = capture_png ? (layout = layout, net = m.net, snaps = st.png_snaps) : nothing
    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d,
        retract = arm.retract, retract_d = arm.retract_d,
        retract_rel = arm.retract_rel, retract_tau = arm.retract_tau,
        retract_support = arm.retract_support,
        retract_guard = arm.retract_guard,
        retract_peel = arm.retract_peel,
        side = side, ρ = ρ,
        arrived = true, no_arrival = false, settle_ok = st.settle_ok, settle_failed = !st.settle_ok,
        settle_steps = st.steps_done, settle_fail_t = st.settle_fail_t,
        settle_fail_checkpoint = st.settle_fail_checkpoint,
        t_arrival = t_arrival, conv_indicator = st.conv_indicator,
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

function classify_c1(base_nakagaki::Int, base_settle_failed::Int, base_n_runs::Int)::String
    if base_n_runs > 0 && base_settle_failed > floor(Int, C1_INVALID_FAIL_FRAC * base_n_runs + 1e-12)
        return "INVALID"
    end
    base_nakagaki >= C1_SURVIVES_MIN_SCORE && return "C1 SURVIVES"
    base_nakagaki <= C1_FAILS_MAX_SCORE && return "C1 FAILS"
    return "C1 WEAKENED"
end

tag_provisional(verdict::String, any_mismatch::Bool)::String =
    any_mismatch ? "$(verdict) [$(PROVISIONAL_TAG)]" : verdict

function evaluate_arm_verdicts_at(
    by_key, arm, seeds::Vector{Int}, t_cp::Float64, xstar_by_cond, any_mismatch::Bool,
)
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
        raw_r = classify_risk(ci_risk)
        risk_tests[key] = (
            arm = arm.name, side = S, ρ = ρ, ci = ci_risk,
            verdict_raw = raw_r, verdict = tag_provisional(raw_r, any_mismatch),
        )

        shift_diffs = Float64[]
        for s in seeds
            m_r = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m_1 = get(by_key[(s, arm.name, S, CONTROL_RHO)].checkpoints, t_cp, nothing)
            if m_r !== nothing && m_1 !== nothing && isfinite(m_r.x_cross) && isfinite(m_1.x_cross)
                push!(shift_diffs, m_r.x_cross - m_1.x_cross)
            end
        end
        ci_shift = mean_t_ci(shift_diffs; level = CI_LEVEL)
        raw_s = classify_shift(ci_shift, S)
        shift_tests[key] = (
            arm = arm.name, side = S, ρ = ρ, ci = ci_shift,
            verdict_raw = raw_s, verdict = tag_provisional(raw_s, any_mismatch),
        )
    end

    return (t_cp = t_cp, x_cross_cis = x_cross_cis, risk_tests = risk_tests, shift_tests = shift_tests)
end

function evaluate_verdicts_at(by_key, arms, seeds::Vector{Int}, t_cp::Float64, xstar_by_cond, any_mismatch::Bool)
    risk_tests  = Dict{String,Any}()
    shift_tests = Dict{String,Any}()
    x_cross_cis = Dict{String,Any}()
    for arm in arms
        v = evaluate_arm_verdicts_at(by_key, arm, seeds, t_cp, xstar_by_cond, any_mismatch)
        merge!(risk_tests, v.risk_tests)
        merge!(shift_tests, v.shift_tests)
        merge!(x_cross_cis, v.x_cross_cis)
    end
    return (t_cp = t_cp, x_cross_cis = x_cross_cis, risk_tests = risk_tests, shift_tests = shift_tests)
end

function compute_nakagaki_counts(arm_name::Symbol, risk_tests)
    n_rc = count(
        risk_tests["$(arm_name)_$(S)_rho$(ρ)"].verdict_raw == "RISK-CONSISTENT"
        for S in SIDES for ρ in TEST_RHOS
    )
    n_ri = count(
        risk_tests["$(arm_name)_$(S)_rho$(ρ)"].verdict_raw == "RISK-INCONSISTENT"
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

function _summarize_retract_condition(sub::Vector, arm, S::Symbol, ρ::Float64, x_star::Float64)
    arr = [r for r in sub if r.arrived]
    cp_stats = Dict{String,Any}()
    for t_cp in CHECKPOINT_TIMES
        ms = [m for m in (get(r.checkpoints, t_cp, nothing) for r in sub) if m !== nothing]
        n_single = count(m -> m.n_thick_cross == 1, ms)
        cp_stats[cp_key(t_cp)] = (
            t_settle = t_cp, n_avail = length(ms),
            n_single_tube = n_single,
            single_tube_frac = isempty(sub) ? NaN : n_single / length(sub),
            area = summary_stats(Float64[m.area for m in ms]),
            n_retracted = summary_stats(Float64[m.n_retracted for m in ms]),
            n_components = summary_stats(Float64[m.n_components for m in ms]),
            x_cross = summary_stats(Float64[m.x_cross for m in ms]),
            x_cross_ci = mean_t_ci(Float64[m.x_cross for m in ms]; level = CI_LEVEL),
            x_opt = summary_stats(Float64[m.x_opt for m in ms]),
            xcross_minus_xstar = summary_stats(Float64[m.xcross_minus_xstar for m in ms]),
            abs_xcross_xopt = summary_stats(Float64[m.abs_xcross_xopt for m in ms]),
            n_thick_cross = summary_stats(Float64[m.n_thick_cross for m in ms]),
            trunk_gap = summary_stats(Float64[m.trunk_gap for m in ms]),
        )
    end
    return (
        arm = arm.name, side = S, ρ = ρ, x_star = x_star,
        n_total = length(sub), n_arrived = length(arr),
        n_no_arrival = count(r -> r.no_arrival, sub),
        n_settle_failed = count(r -> r.settle_failed, sub),
        t_arrival = summary_stats(Float64[r.t_arrival for r in arr]),
        conv_indicator = summary_stats(Float64[r.conv_indicator for r in arr]),
        checkpoints = cp_stats,
    )
end

function build_arm_summary_row(arm, by_key, seeds::Vector{Int}, v500, v200, si_summary)
    nc500 = compute_nakagaki_counts(arm.name, v500.risk_tests)
    nc200 = compute_nakagaki_counts(arm.name, v200.risk_tests)
    cells = Dict{String,Any}()
    for S in SIDES, ρ in TEST_RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        rt = v500.risk_tests[key]
        cells["$(S)_rho$(ρ)"] = (side = S, ρ = ρ, ci = rt.ci, verdict = rt.verdict, verdict_raw = rt.verdict_raw)
    end
    ctrl_ci = v500.x_cross_cis["$(arm.name)_$(CONTROL_SIDE)_rho$(CONTROL_RHO)"].ci

    areas0 = Float64[]; areas100 = Float64[]; areas200 = Float64[]; areas500 = Float64[]
    rets500 = Float64[]; comps500 = Float64[]
    nthicks200 = Float64[]; nthicks500 = Float64[]
    convs500 = Float64[]; abs_xopt500 = Float64[]
    n_sfail = 0
    n_avail_500 = 0
    n_single_500 = 0
    for S in SIDES, ρ in RHOS, s in seeds
        r = by_key[(s, arm.name, S, ρ)]
        r.settle_failed && (n_sfail += 1)
        m0 = get(r.checkpoints, 0.0, nothing)
        m0 !== nothing && push!(areas0, Float64(m0.area))
        m100 = get(r.checkpoints, 100.0, nothing)
        m100 !== nothing && push!(areas100, Float64(m100.area))
        m200 = get(r.checkpoints, COMPARE_CHECKPOINT_200, nothing)
        if m200 !== nothing
            push!(areas200, Float64(m200.area))
            isfinite(m200.n_thick_cross) && push!(nthicks200, Float64(m200.n_thick_cross))
        end
        m500 = get(r.checkpoints, PRIMARY_CHECKPOINT, nothing)
        if m500 !== nothing
            n_avail_500 += 1
            m500.n_thick_cross == 1 && (n_single_500 += 1)
            push!(areas500, Float64(m500.area))
            push!(rets500, Float64(m500.n_retracted))
            push!(comps500, Float64(m500.n_components))
            isfinite(m500.n_thick_cross) && push!(nthicks500, Float64(m500.n_thick_cross))
            isfinite(m500.abs_xcross_xopt) && push!(abs_xopt500, Float64(m500.abs_xcross_xopt))
        end
        isfinite(r.conv_indicator) && push!(convs500, Float64(r.conv_indicator))
    end
    med(v) = isempty(v) ? NaN : median(v)

    return (
        arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
        retract = arm.retract, retract_d = arm.retract_d, retract_tau = arm.retract_tau,
        search_identical = si_summary.n_identical,
        search_twins = si_summary.n_twins,
        search_no_twin = si_summary.n_no_twin,
        search_mismatch = si_summary.n_mismatch,
        n_runs = si_summary.n_total,
        n_settle_failed = n_sfail,
        nakagaki_500 = nc500.nakagaki,
        nakagaki_200 = nc200.nakagaki,
        n_risk_inconsistent_500 = nc500.n_risk_inconsistent,
        n_inconclusive_500 = nc500.n_inconclusive,
        n_total_cells = nc500.n_total_cells,
        cells = cells, control_x_cross_ci = ctrl_ci,
        median_area_0 = med(areas0),
        median_area_100 = med(areas100),
        median_area_200 = med(areas200),
        median_area_500 = med(areas500),
        median_retracted_500 = med(rets500),
        median_components_500 = med(comps500),
        median_n_thick_200 = med(nthicks200),
        median_n_thick_500 = med(nthicks500),
        n_single_tube_500 = n_single_500,
        n_avail_500 = n_avail_500,
        single_tube_frac_500 = si_summary.n_total > 0 ? n_single_500 / si_summary.n_total : NaN,
        single_tube_frac_avail_500 = n_avail_500 > 0 ? n_single_500 / n_avail_500 : NaN,
        median_conv_ind_500 = med(convs500),
        median_abs_xcross_xopt_500 = med(abs_xopt500),
    )
end

function build_retraction_effect_table(by_key, seeds::Vector{Int}, xstar_by_cond)
    rows = Any[]
    for S in SIDES, ρ in RHOS
        x_star = xstar_by_cond[(S, ρ)]
        none_xcs = Float64[]
        base_xcs = Float64[]
        paired_diffs = Float64[]
        for s in seeds
            m_none = get(by_key[(s, CONTROL_ARM, S, ρ)].checkpoints, PRIMARY_CHECKPOINT, nothing)
            m_base = get(by_key[(s, PRIMARY_ARM, S, ρ)].checkpoints, PRIMARY_CHECKPOINT, nothing)
            m_none !== nothing && isfinite(m_none.x_cross) && push!(none_xcs, m_none.x_cross)
            m_base !== nothing && isfinite(m_base.x_cross) && push!(base_xcs, m_base.x_cross)
            if m_none !== nothing && m_base !== nothing && isfinite(m_none.x_cross) && isfinite(m_base.x_cross)
                push!(paired_diffs, m_base.x_cross - m_none.x_cross)
            end
        end
        push!(rows, (
            side = S, ρ = ρ, x_star = x_star,
            none_500_ci = mean_t_ci(none_xcs; level = CI_LEVEL),
            base_500_ci = mean_t_ci(base_xcs; level = CI_LEVEL),
            paired_base_minus_none_500_ci = mean_t_ci(paired_diffs; level = CI_LEVEL),
        ))
    end
    return rows
end

function build_comparison_table(by_key, t097_by_key, seeds::Vector{Int}, xstar_by_cond)
    rows = Any[]
    for S in SIDES, ρ in RHOS
        x_star = xstar_by_cond[(S, ρ)]

        mu10_200 = Float64[]
        for s in seeds
            ref = get(t097_by_key, (s, S, ρ), nothing)
            ref === nothing && continue
            m = get(ref.checkpoints, COMPARE_CHECKPOINT_200, nothing)
            m !== nothing && isfinite(m.xcross_minus_xstar) && push!(mu10_200, m.xcross_minus_xstar)
        end

        collect_diff = (arm_name, t_cp) -> begin
            ds = Float64[]
            for s in seeds
                m = get(by_key[(s, arm_name, S, ρ)].checkpoints, t_cp, nothing)
                m !== nothing && isfinite(m.xcross_minus_xstar) && push!(ds, m.xcross_minus_xstar)
            end
            return mean_t_ci(ds; level = CI_LEVEL)
        end

        push!(rows, (
            side = S, ρ = ρ, x_star = x_star,
            t097_mu10_200_ci = mean_t_ci(mu10_200; level = CI_LEVEL),
            none_200_ci = collect_diff(CONTROL_ARM, COMPARE_CHECKPOINT_200),
            none_500_ci = collect_diff(CONTROL_ARM, PRIMARY_CHECKPOINT),
            base_200_ci = collect_diff(PRIMARY_ARM, COMPARE_CHECKPOINT_200),
            base_500_ci = collect_diff(PRIMARY_ARM, PRIMARY_CHECKPOINT),
        ))
    end
    return rows
end

function evaluate_all(runs::Vector, seeds::Vector{Int}, xstar_by_cond, t097_by_key)
    by_key = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}((r.seed, r.arm, r.side, r.ρ) => r for r in runs)

    # Search-identity check per run and per arm
    search_id_by_run = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}()
    search_id_by_arm = Dict{String,Any}()
    mismatches = Any[]
    for arm in ARMS
        n_id = 0; n_tw = 0; n_nt = 0; n_mm = 0; n_tot = 0
        for S in SIDES, ρ in RHOS, s in seeds
            r = by_key[(s, arm.name, S, ρ)]
            si = check_search_identity(r, t097_by_key)
            search_id_by_run[(s, arm.name, S, ρ)] = si
            n_tot += 1
            if si.status == "IDENTICAL"
                n_id += 1; n_tw += 1
            elseif si.status == "MISMATCH"
                n_mm += 1; n_tw += 1
                push!(mismatches, (
                    seed = s, arm = arm.name, side = S, ρ = ρ,
                    t_arrival = r.t_arrival, t097_t_arrival = si.t097_t_arrival, dt_arrival = si.dt_arrival,
                    x_cross0 = haskey(r.checkpoints, 0.0) ? r.checkpoints[0.0].x_cross : NaN,
                    t097_x_cross0 = si.t097_x_cross0, dx_cross0 = si.dx_cross0,
                ))
            else
                n_nt += 1
            end
        end
        search_id_by_arm[String(arm.name)] = (
            arm = arm.name, n_identical = n_id, n_twins = n_tw,
            n_no_twin = n_nt, n_mismatch = n_mm, n_total = n_tot,
        )
    end
    any_mismatch = !isempty(mismatches)

    # Settle failures detail
    settle_failures = Any[]
    for arm in ARMS, S in SIDES, ρ in RHOS, s in seeds
        r = by_key[(s, arm.name, S, ρ)]
        if r.settle_failed
            push!(settle_failures, (
                seed = s, arm = arm.name, side = S, ρ = ρ,
                settle_steps = r.settle_steps, settle_fail_t = r.settle_fail_t,
                first_missed_checkpoint = r.settle_fail_checkpoint,
            ))
        end
    end

    conditions = Dict{String,Any}()
    for arm in ARMS, S in SIDES, ρ in RHOS
        sub = [by_key[(s, arm.name, S, ρ)] for s in seeds]
        conditions["$(arm.name)_$(S)_rho$(ρ)"] = _summarize_retract_condition(sub, arm, S, ρ, xstar_by_cond[(S, ρ)])
    end

    verdicts_500 = evaluate_verdicts_at(by_key, ARMS, seeds, PRIMARY_CHECKPOINT, xstar_by_cond, any_mismatch)
    verdicts_0   = evaluate_verdicts_at(by_key, ARMS, seeds, SECONDARY_CHECKPOINTS[1], xstar_by_cond, any_mismatch)
    verdicts_100 = evaluate_verdicts_at(by_key, ARMS, seeds, SECONDARY_CHECKPOINTS[2], xstar_by_cond, any_mismatch)
    verdicts_200 = evaluate_verdicts_at(by_key, ARMS, seeds, SECONDARY_CHECKPOINTS[3], xstar_by_cond, any_mismatch)

    summary_by_arm = Dict{String,Any}()
    nakagaki_scores_500 = Dict{String,Any}()
    nakagaki_scores_200 = Dict{String,Any}()
    for arm in ARMS
        row = build_arm_summary_row(arm, by_key, seeds, verdicts_500, verdicts_200, search_id_by_arm[String(arm.name)])
        summary_by_arm[String(arm.name)] = row
        nc200 = compute_nakagaki_counts(arm.name, verdicts_200.risk_tests)
        nakagaki_scores_500[String(arm.name)] = (
            arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
            score = row.nakagaki_500, max_score = NAKAGAKI_MAX_SCORE,
            n_risk_inconsistent = row.n_risk_inconsistent_500,
            n_inconclusive = row.n_inconclusive_500,
        )
        nakagaki_scores_200[String(arm.name)] = (
            arm = arm.name, label = arm.label, role = arm.role, primary = arm.primary,
            score = nc200.nakagaki, max_score = NAKAGAKI_MAX_SCORE,
            n_risk_inconsistent = nc200.n_risk_inconsistent,
            n_inconclusive = nc200.n_inconclusive,
        )
    end

    base_row = summary_by_arm[String(PRIMARY_ARM)]
    c1_raw = classify_c1(base_row.nakagaki_500, base_row.n_settle_failed, base_row.n_runs)
    c1_verdict = tag_provisional(c1_raw, any_mismatch)

    control_verdict = (
        arm = CONTROL_ARM,
        nakagaki_500 = nakagaki_scores_500[String(CONTROL_ARM)].score,
        nakagaki_200 = nakagaki_scores_200[String(CONTROL_ARM)].score,
        max_score = NAKAGAKI_MAX_SCORE,
    )

    retraction_effect = build_retraction_effect_table(by_key, seeds, xstar_by_cond)
    comparison_table  = build_comparison_table(by_key, t097_by_key, seeds, xstar_by_cond)
    summary_table     = [summary_by_arm[String(arm.name)] for arm in ARMS]

    return (
        any_search_mismatch = any_mismatch,
        search_id_by_arm = search_id_by_arm,
        search_id_by_run = search_id_by_run,
        search_mismatches = mismatches,
        settle_failures = settle_failures,
        conditions = conditions,
        verdicts_500 = verdicts_500,
        verdicts_0 = verdicts_0,
        verdicts_100 = verdicts_100,
        verdicts_200 = verdicts_200,
        nakagaki_scores_500 = nakagaki_scores_500,
        nakagaki_scores_200 = nakagaki_scores_200,
        control_verdict = control_verdict,
        c1_verdict_raw = c1_raw,
        c1_verdict = c1_verdict,
        summary_by_arm = summary_by_arm,
        summary_table = summary_table,
        retraction_effect = retraction_effect,
        comparison_table = comparison_table,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_header_md!(io::IO, seeds::Vector{Int}, runs::Vector, eval_res, elapsed_total::Float64)
    n_total = length(runs)
    n_conds = length(ARMS) * length(SIDES) * length(RHOS)
    println(io, "# R-post C1 Re-run under Amendment A1 — Nakagaki μ = 1.0 (ADR-016, Task 102b)")
    println(io)
    println(io, "## Declared constants and pre-registered criteria")
    println(io)
    println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all $n_conds `(arm, side, ρ)` conditions; total runs = $n_total)")
    println(io, "- Layout: `snell_layout(k = 1.0, side = :C)` (uniform `fill = $(SNELL_FILL1)`, `W = $SNELL_W_GRID`, `H = $SNELL_H_GRID`, inoculum `$(SNELL_INOCULUM)`, target `$(SNELL_TARGET)`, boundary `y = $(SNELL_BOUNDARY_Y)`)")
    println(io, "- Light field: `light_field(ρ, side; w = $LIGHT_W, r_dark = $R_DARK, yb = $SNELL_BOUNDARY_Y)` for `side ∈ $(SIDES)`, `ρ ∈ $(RHOS)`")
    println(io, "- Fixed vein/retraction settings: `:flux` mode, `μ = $ARM_MU`, `a_d = $ARM_A_D`; all retraction arms use `retract = :post`, `retract_rel = $ARM_RETRACT_REL`, `retract_wf = $ARM_RETRACT_WF`, `retract_support = :$ARM_RETRACT_SUPPORT`, `retract_guard = $ARM_RETRACT_GUARD`, `retract_peel = $ARM_RETRACT_PEEL`")
    println(io, "- Arms:")
    for arm in ARMS
        if arm.retract == :none
            println(io, "  - `:$(arm.name)`: `retract = :none` — $(arm.label)")
        else
            println(io, "  - `:$(arm.name)`: `retract = :post`, `retract_d = $(arm.retract_d)`, `retract_tau = $(arm.retract_tau)` — $(arm.label)")
        end
    end
    println(io, "- Search: `fv_step!` until target node's cell joins body, or `T_MAX = $T_MAX` (`NO_ARRIVAL`); retraction inactive during search (`retract ∈ {:none, :post}`)")
    println(io, "- Settle: `run_settle_phase!` for `$(SETTLE_LONG_DURATION)` tu (retraction active via `retract_step!(m; sink_node = target_node)` in `:post` arms); checkpoints at `$(CHECKPOINT_TIMES)` tu; `THICK_CROSS_REL = $THICK_CROSS_REL`, `TRUNK_GAP_REL = $TRUNK_GAP_REL`")
    println(io, "- Search-identity reference: `$(T097_MUSWEEP_JSON)` arm `:$(T097_REF_ARM)`, tolerance `SEARCH_IDENT_TOL = $(SEARCH_IDENT_TOL)` on `t_arrival` and arrival `x_cross`")
    println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`, `RISK_BAND_CELLS = ±$(RISK_BAND_CELLS)` cells; primary at `$(PRIMARY_CHECKPOINT)` tu, secondary at `$(SECONDARY_CHECKPOINTS)` tu, per `(arm, side, ρ ∈ $(TEST_RHOS))`):")
    println(io, "  - **RISK** on `x_cross − x*`: `RISK-CONSISTENT` if 95% CI inside `(−$(Int(RISK_BAND_CELLS)), $(Int(RISK_BAND_CELLS)))`; `RISK-INCONSISTENT` if CI entirely outside `[−$(Int(RISK_BAND_CELLS)), $(Int(RISK_BAND_CELLS))]`; else `INCONCLUSIVE`.")
    println(io, "  - **SHIFT** on paired `Δ = x_cross(ρ) − x_cross(1)` (predicted `< 0` for `:A`, `> 0` for `:B`): `SHIFT CONFIRMED` if CI excludes 0 with predicted sign; `SHIFT WRONG SIGN` if CI excludes 0 with opposite sign; else `NO SHIFT`.")
    println(io, "  - **NAKAGAKI(arm)**: number of the `$(NAKAGAKI_MAX_SCORE)` `(side, ρ ∈ $(TEST_RHOS))` cells that are `RISK-CONSISTENT` at settle `$(Int(PRIMARY_CHECKPOINT))` tu (also recorded at `$(Int(COMPARE_CHECKPOINT_200))` tu).")
    println(io, "  - **C1 verdict** (from `:$(PRIMARY_ARM)` at `$(Int(PRIMARY_CHECKPOINT))` tu): `INVALID` if `SETTLE_FAILED` exceeds `$(round(Int, 100 * C1_INVALID_FAIL_FRAC))%` (`> 8/80` `:base` runs); otherwise `C1 SURVIVES` if `NAKAGAKI(base) ≥ $(C1_SURVIVES_MIN_SCORE)/$(NAKAGAKI_MAX_SCORE)`, `C1 FAILS` if `≤ $(C1_FAILS_MAX_SCORE)/$(NAKAGAKI_MAX_SCORE)`, else `C1 WEAKENED`.")
    println(io, "  - **Control verdict** (record only): `NAKAGAKI(:none)` at 500 tu and at 200 tu.")
    println(io, "  - **Retraction effect** (record only): paired `:base − :none` `x_cross` at 500 tu, per `(side, ρ)`, mean [95% CI].")
    println(io, "  - **Sensitivity arms** (`:d3`, `:d8`, `:tau1`, `:tau4`): record only.")
    println(io, "  - If any run mismatches T097 `:mu10` at arrival (`> $(SEARCH_IDENT_TOL)`), every verdict is labelled `$(PROVISIONAL_TAG)`.")
    println(io)
    println(io, "## Overall run counts, C1 verdict & runtime")
    println(io)
    base_row = eval_res.summary_by_arm[String(PRIMARY_ARM)]
    cv = eval_res.control_verdict
    println(io, "- **C1 Verdict:** **$(eval_res.c1_verdict)** (`NAKAGAKI(:base)` at 500 tu = `$(base_row.nakagaki_500)/$(NAKAGAKI_MAX_SCORE)`, `SETTLE_FAILED(:base)` = `$(base_row.n_settle_failed)/$(base_row.n_runs)`)")
    println(io, "- **Control Verdict (`:none`, record only):** `NAKAGAKI(:none)` = **$(cv.nakagaki_500)/$(cv.max_score)** at 500 tu | **$(cv.nakagaki_200)/$(cv.max_score)** at 200 tu")
    s500 = join(["`:$(a.name)` = **$(eval_res.nakagaki_scores_500[String(a.name)].score)/$(NAKAGAKI_MAX_SCORE)**" for a in ARMS], " | ")
    s200 = join(["`:$(a.name)` = **$(eval_res.nakagaki_scores_200[String(a.name)].score)/$(NAKAGAKI_MAX_SCORE)**" for a in ARMS], " | ")
    println(io, "- NAKAGAKI scores (500 tu): $s500")
    println(io, "- NAKAGAKI scores (200 tu): $s200")
    println(io, "- Total runs: **$n_total** | Arrived: **$(count(r -> r.arrived, runs))** | `NO_ARRIVAL`: **$(count(r -> r.no_arrival, runs))** | `SETTLE_FAILED`: **$(count(r -> r.settle_failed, runs))**")
    println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
    println(io)
end

function write_search_identity_md!(io::IO, eval_res)
    println(io, "## Search-Identity Check vs T097 `:mu10`")
    println(io)
    println(io, "| Arm | SEARCH_IDENTICAL | Twins checked | NO_TWIN | MISMATCH |")
    println(io, "|---|---:|---:|---:|---:|")
    for arm in ARMS
        si = eval_res.search_id_by_arm[String(arm.name)]
        println(io, "| `:$(arm.name)` | $(si.n_identical)/$(si.n_total) | $(si.n_twins) | $(si.n_no_twin) | $(si.n_mismatch) |")
    end
    println(io)
    if eval_res.any_search_mismatch
        println(io, "**WARNING: $(length(eval_res.search_mismatches)) search mismatch(es) detected — all verdicts labelled `$(PROVISIONAL_TAG)`.**")
        println(io)
        println(io, "| Seed | Arm | Side | ρ | t_arr | T097 t_arr | Δt_arr | xc(0) | T097 xc(0) | Δxc(0) |")
        println(io, "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|")
        for mm in eval_res.search_mismatches
            println(io,
                "| $(mm.seed) | `:$(mm.arm)` | :$(mm.side) | $(mm.ρ) | $(fmt_f(mm.t_arrival; digits=4)) | " *
                "$(fmt_f(mm.t097_t_arrival; digits=4)) | $(fmt_e(mm.dt_arrival)) | " *
                "$(fmt_f(mm.x_cross0; digits=4)) | $(fmt_f(mm.t097_x_cross0; digits=4)) | $(fmt_e(mm.dx_cross0)) |"
            )
        end
        println(io)
    end
end

function write_settle_failures_md!(io::IO, eval_res)
    println(io, "## Settle Failures (`SETTLE_FAILED`)")
    println(io)
    println(io, "| Arm | SETTLE_FAILED | Breakdown by first missed checkpoint |")
    println(io, "|---|---:|---|")
    for arm in ARMS
        sfs = [sf for sf in eval_res.settle_failures if sf.arm == arm.name]
        if isempty(sfs)
            println(io, "| `:$(arm.name)` | 0/$(eval_res.summary_by_arm[String(arm.name)].n_runs) | none |")
        else
            counts = Dict{String,Int}()
            for sf in sfs
                cp = string(sf.first_missed_checkpoint)
                counts[cp] = get(counts, cp, 0) + 1
            end
            parts = ["`$(k)`: $(counts[k])" for k in sort(collect(keys(counts)))]
            println(io, "| `:$(arm.name)` | $(length(sfs))/$(eval_res.summary_by_arm[String(arm.name)].n_runs) | $(join(parts, ", ")) |")
        end
    end
    println(io)
    if !isempty(eval_res.settle_failures)
        println(io, "Total `SETTLE_FAILED`: **$(length(eval_res.settle_failures))**")
        println(io)
        println(io, "| Arm | Seed | Side | ρ | Steps done | Fail time (tu) | First missed checkpoint |")
        println(io, "|---|---:|---|---:|---:|---:|---|")
        for sf in eval_res.settle_failures
            println(io, "| `:$(sf.arm)` | $(sf.seed) | :$(sf.side) | $(sf.ρ) | $(sf.settle_steps) | $(fmt_f(sf.settle_fail_t; digits=1)) | `$(sf.first_missed_checkpoint)` |")
        end
        println(io)
    end
end

function write_summary_table_md!(io::IO, eval_res)
    println(io, "## Summary Table — Primary Settle 500 tu (and 200 tu NAKAGAKI / `n_thick_cross`)")
    println(io)
    println(io, "| Arm | SEARCH_ID | NAK(500) | NAK(200) | S_FAIL | :A ρ=1.5 | :A ρ=2.0 | :A ρ=3.0 | :B ρ=1.5 | :B ρ=2.0 | :B ρ=3.0 | ρ=1 control x_cross [95% CI] |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for row in eval_res.summary_table
        cell_strs = [
            fmt_f(row.cells["$(S)_rho$(ρ)"].ci.mean; digits = 2)
            for S in SIDES for ρ in TEST_RHOS
        ]
        println(io,
            "| `$(row.arm)` — $(row.label) | $(row.search_identical)/$(row.n_runs) | " *
            "**$(row.nakagaki_500)/$(row.n_total_cells)** | $(row.nakagaki_200)/$(row.n_total_cells) | $(row.n_settle_failed) | " *
            "$(join(cell_strs, " | ")) | $(fmt_ci(row.control_x_cross_ci; digits = 2)) |"
        )
    end
    println(io)
    println(io, "_Columns `:A/:B ρ=1.5/2.0/3.0` report mean `x_cross − x*` at settle 500 tu (cells)._")
    println(io)

    println(io, "### Record-Only Structural & Convergence Medians per Arm")
    println(io)
    println(io, "| Arm | med area(0) | med area(100) | med area(200) | med area(500) | med ret(500) | med comp(500) | med n_thick(200) | med n_thick(500) | single-tube(500) | med conv_ind(500) | med |xc−xopt|(500) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for row in eval_res.summary_table
        st_str = @sprintf("%d/%d (%.1f%%)", row.n_single_tube_500, row.n_runs, 100.0 * row.single_tube_frac_500)
        println(io,
            "| `:$(row.arm)` | $(fmt_f(row.median_area_0; digits = 0)) | $(fmt_f(row.median_area_100; digits = 0)) | " *
            "$(fmt_f(row.median_area_200; digits = 0)) | $(fmt_f(row.median_area_500; digits = 0)) | " *
            "$(fmt_f(row.median_retracted_500; digits = 0)) | $(fmt_f(row.median_components_500; digits = 1)) | " *
            "$(fmt_f(row.median_n_thick_200; digits = 1)) | $(fmt_f(row.median_n_thick_500; digits = 1)) | " *
            "$(st_str) | $(fmt_e(row.median_conv_ind_500)) | $(fmt_f(row.median_abs_xcross_xopt_500; digits = 2)) |"
        )
    end
    println(io)
end

function write_retraction_effect_md!(io::IO, eval_res)
    println(io, "## Retraction Effect — Paired `:base − :none` `x_cross` at Settle 500 tu (Record Only)")
    println(io)
    println(io, "| Side | ρ | x* | `:none` x_cross(500) [95% CI] | `:base` x_cross(500) [95% CI] | Paired `:base − :none` [95% CI] |")
    println(io, "|---|---:|---:|---|---|---|")
    for row in eval_res.retraction_effect
        println(io,
            "| :$(row.side) | $(row.ρ) | $(fmt_f(row.x_star; digits = 2)) | " *
            "$(fmt_ci(row.none_500_ci; digits = 2)) | $(fmt_ci(row.base_500_ci; digits = 2)) | " *
            "$(fmt_ci(row.paired_base_minus_none_500_ci; digits = 2)) |"
        )
    end
    println(io)
end

function write_comparison_table_md!(io::IO, eval_res)
    println(io, "## Comparison Table — Mean `x_cross − x*` [95% CI] (Record Only)")
    println(io)
    println(io, "| Side | ρ | x* | T097 `:mu10` (200 tu) | `:none` (200 tu) | `:none` (500 tu) | `:base` (200 tu) | `:base` (500 tu) |")
    println(io, "|---|---:|---:|---|---|---|---|---|")
    for row in eval_res.comparison_table
        println(io,
            "| :$(row.side) | $(row.ρ) | $(fmt_f(row.x_star; digits = 2)) | " *
            "$(fmt_ci(row.t097_mu10_200_ci; digits = 2)) | $(fmt_ci(row.none_200_ci; digits = 2)) | " *
            "$(fmt_ci(row.none_500_ci; digits = 2)) | $(fmt_ci(row.base_200_ci; digits = 2)) | " *
            "$(fmt_ci(row.base_500_ci; digits = 2)) |"
        )
    end
    println(io)
end

function write_arm_condition_tables!(io::IO, arm, conditions)
    println(io, "## Per-condition summaries — :$(arm.name) ($(arm.label))")
    println(io)
    println(io, "### Arrival, crossing, thickness & convergence — median (mean ± sd)")
    println(io)
    println(io, "| Side | ρ | Arrived | NO_ARR | S_FAIL | x* | t_arrival | x_cross(0) | x_cross(20) | x_cross(100) | x_cross(200) | x_cross(500) | n_thick(200) | n_thick(500) | single(500) | conv_ind(500) |")
    println(io, "|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|---|---:|---|")
    for S in SIDES, ρ in RHOS
        c = conditions["$(arm.name)_$(S)_rho$(ρ)"]
        xcs = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].x_cross; digits = 1) for t in CHECKPOINT_TIMES]
        c200 = c.checkpoints["t200"]
        c500 = c.checkpoints["t500"]
        println(io,
            "| :$(S) | $(ρ) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_settle_failed) | " *
            "$(fmt_f(c.x_star; digits = 2)) | $(fmt_med_mean_sd(c.t_arrival; digits = 1)) | " *
            "$(join(xcs, " | ")) | $(fmt_med_mean_sd(c200.n_thick_cross; digits = 1)) | " *
            "$(fmt_med_mean_sd(c500.n_thick_cross; digits = 1)) | $(c500.n_single_tube)/$(c.n_total) | " *
            "$(fmt_e(c.conv_indicator.median)) |"
        )
    end
    println(io)
    println(io, "### Body area, retraction, components, `|x_cross − x_opt|` & `trunk_gap` — median (mean ± sd)")
    println(io)
    println(io, "| Side | ρ | area(0) | area(100) | area(200) | area(500) | retracted(500) | comp(500) | |xc−xopt|(500) | gap(500) |")
    println(io, "|---|---:|---|---|---|---|---|---|---|---|")
    for S in SIDES, ρ in RHOS
        c = conditions["$(arm.name)_$(S)_rho$(ρ)"]
        c0   = c.checkpoints["t0"]
        c100 = c.checkpoints["t100"]
        c200 = c.checkpoints["t200"]
        c500 = c.checkpoints["t500"]
        println(io,
            "| :$(S) | $(ρ) | $(fmt_med_mean_sd(c0.area; digits = 0)) | $(fmt_med_mean_sd(c100.area; digits = 0)) | " *
            "$(fmt_med_mean_sd(c200.area; digits = 0)) | $(fmt_med_mean_sd(c500.area; digits = 0)) | " *
            "$(fmt_med_mean_sd(c500.n_retracted; digits = 0)) | $(fmt_med_mean_sd(c500.n_components; digits = 1)) | " *
            "$(fmt_med_mean_sd(c500.abs_xcross_xopt; digits = 1)) | $(fmt_med_mean_sd(c500.trunk_gap; digits = 1)) |"
        )
    end
    println(io)
end

function _write_arm_verdicts_block!(io::IO, arm, v_res; show_nakagaki::Bool = false)
    println(io, "### :$(arm.name) — $(arm.label)")
    println(io)
    if show_nakagaki
        nc = compute_nakagaki_counts(arm.name, v_res.risk_tests)
        tag = arm.role == :primary ? " (primary)" :
              arm.role == :control ? " (control, record-only)" : " (sensitivity, record-only)"
        println(io, "- **NAKAGAKI(:$(arm.name)) = $(nc.nakagaki)/$(nc.n_total_cells)** (`RISK-INCONSISTENT`: $(nc.n_risk_inconsistent)/$(nc.n_total_cells))$(tag)")
        println(io)
    end
    println(io, "| Side | ρ | x* | mean x_cross [95% CI] | RISK: mean(xc − x*) [95% CI] | RISK Verdict | SHIFT: mean Δ(ρ − 1) [95% CI] | SHIFT Verdict |")
    println(io, "|---|---:|---:|---|---|---|---|---|")
    for S in SIDES
        c1 = v_res.x_cross_cis["$(arm.name)_$(S)_rho$(CONTROL_RHO)"]
        println(io, "| :$(S) | 1.0 | $(fmt_f(c1.x_star; digits = 2)) | $(fmt_ci(c1.ci; digits = 2)) | — (baseline) | — | — (baseline) | — |")
        for ρ in TEST_RHOS
            key = "$(arm.name)_$(S)_rho$(ρ)"
            xc_entry = v_res.x_cross_cis[key]
            rt = v_res.risk_tests[key]
            st = v_res.shift_tests[key]
            println(io,
                "| :$(S) | $(ρ) | $(fmt_f(xc_entry.x_star; digits = 2)) | $(fmt_ci(xc_entry.ci; digits = 2)) | " *
                "$(fmt_ci(rt.ci; digits = 2)) | **$(rt.verdict)** | $(fmt_ci(st.ci; digits = 2)) | **$(st.verdict)** |"
            )
        end
    end
    println(io)
end

function write_verdicts_section!(io::IO, v_res, heading::AbstractString; show_nakagaki::Bool = false)
    println(io, "## $heading")
    println(io)
    for arm in ARMS
        _write_arm_verdicts_block!(io, arm, v_res; show_nakagaki = show_nakagaki)
    end
end

function write_report_markdown(
    out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, rho_png::String, elapsed_total::Float64,
)
    open(out_path, "w") do io
        write_header_md!(io, seeds, runs, eval_res, elapsed_total)
        write_search_identity_md!(io, eval_res)
        write_settle_failures_md!(io, eval_res)
        write_summary_table_md!(io, eval_res)
        write_retraction_effect_md!(io, eval_res)
        write_comparison_table_md!(io, eval_res)
        for arm in ARMS
            write_arm_condition_tables!(io, arm, eval_res.conditions)
        end
        write_verdicts_section!(io, eval_res.verdicts_500, "Primary Verdicts — Settle 500 tu"; show_nakagaki = true)
        write_verdicts_section!(io, eval_res.verdicts_0,   "Secondary Verdicts — Arrival (Settle 0 tu)"; show_nakagaki = false)
        write_verdicts_section!(io, eval_res.verdicts_100, "Secondary Verdicts — Settle 100 tu"; show_nakagaki = false)
        write_verdicts_section!(io, eval_res.verdicts_200, "Secondary Verdicts — Settle 200 tu"; show_nakagaki = true)
        write_png_list_md!(io, "Diagnostic PNGs", png_files; lead_png = rho_png)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_payload(
    seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, rho_png::String, elapsed_total::Float64,
)
    eval_clean = omit_fields(eval_res, (:search_id_by_run,))
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "fill1" => SNELL_FILL1,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET, "boundary_y" => SNELL_BOUNDARY_Y,
            "light_w" => LIGHT_W, "r_dark" => R_DARK, "sides" => SIDES, "rhos" => RHOS,
            "test_rhos" => TEST_RHOS, "arms" => ARMS, "control_arm" => CONTROL_ARM, "primary_arm" => PRIMARY_ARM,
            "t097_musweep_json" => T097_MUSWEEP_JSON, "t097_ref_arm" => T097_REF_ARM,
            "T_MAX" => T_MAX, "SETTLE_LONG_DURATION" => SETTLE_LONG_DURATION,
            "CHECKPOINT_TIMES" => CHECKPOINT_TIMES, "THICK_CROSS_REL" => THICK_CROSS_REL,
            "TRUNK_GAP_REL" => TRUNK_GAP_REL, "CI_LEVEL" => CI_LEVEL,
            "PRIMARY_CHECKPOINT" => PRIMARY_CHECKPOINT,
            "COMPARE_CHECKPOINT_200" => COMPARE_CHECKPOINT_200,
            "SECONDARY_CHECKPOINTS" => SECONDARY_CHECKPOINTS,
            "RISK_BAND_CELLS" => RISK_BAND_CELLS,
            "NAKAGAKI_MAX_SCORE" => NAKAGAKI_MAX_SCORE,
            "SEARCH_IDENT_TOL" => SEARCH_IDENT_TOL,
            "C1_INVALID_FAIL_FRAC" => C1_INVALID_FAIL_FRAC,
            "C1_SURVIVES_MIN_SCORE" => C1_SURVIVES_MIN_SCORE,
            "C1_FAILS_MAX_SCORE" => C1_FAILS_MAX_SCORE,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived" => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
            "settle_failed" => count(r -> r.settle_failed, runs),
            "any_search_mismatch" => eval_res.any_search_mismatch,
            "search_identical_by_arm" => eval_res.search_id_by_arm,
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_clean,
        "png_files" => vcat([basename(rho_png)], [basename(pf) for pf in png_files]),
        "runs" => [
            Dict{String,Any}(
                "seed" => r.seed, "arm" => r.arm, "μ" => r.μ, "a_d" => r.a_d,
                "retract" => r.retract, "retract_d" => r.retract_d,
                "retract_rel" => r.retract_rel, "retract_tau" => r.retract_tau,
                "retract_support" => r.retract_support,
                "retract_guard" => r.retract_guard,
                "retract_peel" => r.retract_peel,
                "side" => r.side, "ρ" => r.ρ,
                "arrived" => r.arrived, "no_arrival" => r.no_arrival,
                "settle_ok" => r.settle_ok, "settle_failed" => r.settle_failed,
                "settle_steps" => r.settle_steps, "settle_fail_t" => r.settle_fail_t,
                "settle_fail_checkpoint" => r.settle_fail_checkpoint,
                "t_arrival" => r.t_arrival, "conv_indicator" => r.conv_indicator,
                "elapsed_s" => r.elapsed_s,
                "search_identity" => eval_res.search_id_by_run[(r.seed, r.arm, r.side, r.ρ)],
                "checkpoints" => Dict{String,Any}(
                    cp_key(t_cp) => omit_fields(m, (:tube_nodes, :opt_nodes))
                    for (t_cp, m) in r.checkpoints
                ),
            )
            for r in runs
        ],
    )
end

function log_retract_progress(k_done::Int, total_runs::Int, item)
    res, x_star = item
    if res.arrived
        xc(t) = haskey(res.checkpoints, t) ? res.checkpoints[t].x_cross : NaN
        m500 = get(res.checkpoints, PRIMARY_CHECKPOINT, nothing)
        tk500 = m500 === nothing ? -1 : m500.n_thick_cross
        ret500 = m500 === nothing ? -1 : m500.n_retracted
        tag = res.settle_failed ? " [SETTLE_FAILED@$(res.settle_fail_checkpoint)]" : ""
        @printf(
            "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | t_arr=%5.1f xc: 0=%5.1f -> 200=%5.1f -> 500=%5.1f (x*=%5.1f) thick=%d ret=%d conv=%.1e%s (%.1fs)\n",
            k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ,
            res.t_arrival, xc(0.0), xc(200.0), xc(500.0), x_star, tk500, ret500, res.conv_indicator, tag, res.elapsed_s,
        )
    else
        @printf("[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | NO_ARRIVAL (%.1fs)\n",
                k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ, res.elapsed_s)
    end
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/nakagaki_retract_post_a1.jl",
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
    t097_by_key = load_t097_mu10_reference(resolve_project_path(T097_MUSWEEP_JSON), xstar_by_cond)

    jobs = [(seed, arm_idx, S, ρ) for arm_idx in eachindex(ARMS) for S in SIDES for ρ in RHOS for seed in seeds]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, arm_idx, S, ρ = job
            arm = ARMS[arm_idx]
            cd = cond_data[(S, ρ)]
            do_png = ((arm.name in PNG_ARMS) && seed == png_seed && ρ == PNG_RHO)
            res = run_single_retract(seed, arm, S, ρ, layout, cd.r_field, cd.x_star; capture_png = do_png)
            png_rec = (do_png && res.arrived && res.png_payload !== nothing) ? (
                seed = seed, arm = arm, side = S, ρ = ρ, x_star = cd.x_star,
                png_payload = res.png_payload, checkpoints = res.checkpoints,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, (res, cd.x_star))
        end,
        log_retract_progress,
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

    eval_res = evaluate_all(par.runs, seeds, xstar_by_cond, t097_by_key)
    panel_arms = [first(a for a in ARMS if a.name == nm) for nm in PNG_ARMS]
    rho_png = joinpath(cfg.out_dir, "xcross_vs_rho.png")
    save_xcross_vs_rho_png(rho_png, panel_arms, eval_res, length(seeds))

    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "retract_post_a1.md")
    json_path = joinpath(cfg.out_dir, "retract_post_a1.json")

    write_report_markdown(md_path, seeds, par.runs, eval_res, png_files, rho_png, elapsed_total)
    save_json_pretty(json_path, build_payload(seeds, par.runs, eval_res, png_files, rho_png, elapsed_total))

    s500_strs = ["$(a.name)=$(eval_res.nakagaki_scores_500[String(a.name)].score)/$(NAKAGAKI_MAX_SCORE)" for a in ARMS]
    s200_strs = ["$(a.name)=$(eval_res.nakagaki_scores_200[String(a.name)].score)/$(NAKAGAKI_MAX_SCORE)" for a in ARMS]
    @printf(
        "\nDone in %.1fs. C1 Verdict: %s | NAKAGAKI(500): %s | NAKAGAKI(200): %s\nOutputs: %s, %s (%d seed-%d PNGs + xcross_vs_rho.png)\n",
        elapsed_total, eval_res.c1_verdict, join(s500_strs, " | "), join(s200_strs, " | "),
        md_path, json_path, length(png_files), png_seed,
    )
end

main()
