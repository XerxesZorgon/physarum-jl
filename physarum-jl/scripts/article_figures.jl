# scripts/article_figures.jl
#
# Task 107: Publication-ready article figures and animation for the Nakagaki 2007
# light-avoidance simulations in FrontVein:
#   1. fig_grown_vs_sheet.{png,svg} — grown start (T095 mu13, settle 200 tu) vs
#      sheet + retraction start (T105 mu13_ret, 500 tu), side B, ρ = 2.0, seed 1.
#   2. fig_summary.{png,svg} + fig_summary_data.csv — x_cross − x* vs ρ ∈ {1.5, 2, 3}
#      (mean ± 95% t-CI) across grown and sheet protocols from stored JSONs only.
#   3. anim_sheet_to_tube.{mp4,gif} + anim_sheet_to_tube_poster.png — sheet-to-tube
#      evolution for mu13_ret, side B, ρ = 2.0, seed 11, t = 0..200 tu (step 2 tu).
#   4. README.md — manifest of all generated outputs.
#
# Usage:
#   julia -t auto --project scripts/article_figures.jl

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Random, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Paths & shared model constants (verbatim from nakagaki_grown.jl & nakagaki_sheet_retract.jl)

const OUT_DIR               = resolve_project_path(joinpath("results", "article_figures"))
const GROWN_JSON_PATH       = resolve_project_path(joinpath("results", "nakagaki_grown", "grown.json"))
const SHEET_S1_10_JSON_PATH = resolve_project_path(joinpath("results", "nakagaki_sheet_retract", "sheet_retract.json"))
const SHEET_S11_20_JSON_PATH = resolve_project_path(joinpath("results", "nakagaki_sheet_retract_s11_20", "sheet_retract.json"))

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
const TEST_RHOS              = (1.5, 2.0, 3.0)
const SIDES                  = (:A, :B)

# Task 095 grown constants
const GROWN_T_MAX            = 1500.0
const SETTLE_LONG_DURATION   = 200.0
const GROWN_CHECKPOINTS      = (0.0, 20.0, 100.0, 200.0)
const THICK_CROSS_REL        = THICK_REL  # 0.1
const TRUNK_GAP_REL          = THICK_REL  # 0.1

# Task 105 sheet + retraction constants
const INIT_NOISE_AMP         = 0.1
const INIT_NOISE_SEED_OFFSET = 100_000
const RET_SUPPORT            = :flux
const RET_GUARD              = true
const RET_PEEL               = true
const RET_PEEL_MODE          = :distance
const RET_D                  = 5.0
const RET_REL                = 0.1
const RET_TAU                = 2.0
const SHEET_T_MAX            = 500.0
const SHEET_CHECKPOINTS      = (0.0, 20.0, 100.0, 200.0, 500.0)
const STEADY_REL_RATE_TOL    = 1e-4
const MAZE_TOL_CELLS         = 3.0

# Animation constants
const ANIM_T_MAX             = 200.0
const ANIM_FRAME_DT          = 2.0
const ANIM_MP4_FPS           = 20
const ANIM_GIF_FPS           = 10
const ANIM_HOLD_SECONDS      = 2

# Reproduction tolerance
const REPRO_TOL              = 1e-6

# ── Publication style constants (colour-blind-safe Okabe-Ito + inferno) ──────

const DRAW_MIN_REL_D         = 1e-3
const FALLBACK_DREF          = 1.0
const VEIN_CMAP              = :inferno
const THIN_VEIN_LINEWIDTH    = 2.0
const THICK_VEIN_LINEWIDTH   = 3.8
const THICK_VEIN_MIN_WIDTH   = 1.4
const TUBE_HALO_LINEWIDTH    = 7.0
const TUBE_HALO_COLOR        = RGBAf(0.337, 0.706, 0.914, 0.92)  # Okabe-Ito sky blue
const XCROSS_COLOR           = RGBf(0.337, 0.706, 0.914)          # Okabe-Ito sky blue
const BOUNDARY_LINEWIDTH     = 1.6
const BOUNDARY_COLOR         = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR       = RGBf(0.98, 0.82, 0.12)             # Gold
const XSTAR_TICK_HALF_H      = 10.0
const XSTAR_TICK_LINEWIDTH   = 3.0
const HAB_EMPTY_COLOR        = RGBf(0.13, 0.15, 0.19)
const RETRACTED_COLOR        = RGBf(0.32, 0.23, 0.31)             # Muted plum (CVD-safe luminance step)
const BODY_COLOR             = RGBf(0.47, 0.50, 0.55)
const LIT_TINT_COLOR         = RGBAf(1.00, 0.91, 0.48, 0.18)
const INOC_COLOR             = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR           = RGBf(0.98, 0.82, 0.12)
const INOC_MARKER_SIZE       = 10.0
const TARGET_MARKER_SIZE     = 14.0
const XCROSS_MARKER_SIZE     = 10.0
const ARENA_TICKS            = [50, 100, 150, 200, 250]

# Okabe-Ito palette for fig_summary
const COL_GROWN_MU1          = RGBf(0.835, 0.369, 0.000)          # Vermilion
const COL_GROWN_MU13         = RGBf(0.800, 0.475, 0.655)          # Reddish purple
const COL_SHEET_MU1          = RGBf(0.000, 0.447, 0.698)          # Blue
const COL_SHEET_MU13         = RGBf(0.000, 0.620, 0.451)          # Bluish green
const RISK_BAND_COLOR        = RGBAf(0.55, 0.55, 0.55, 0.22)
const ZERO_LINE_COLOR        = RGBf(0.25, 0.25, 0.25)

# ── Verbatim simulation helpers from nakagaki_grown.jl ───────────────────────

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

function _run_grown_settle!(m::FVModel, active_target::Int, x_star::Float64, capture_png::Bool)
    dt = m.params.dt
    cp_step_to_time = build_step_map(GROWN_CHECKPOINTS, dt)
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
        stop = :tmax, tmax = GROWN_T_MAX,
    )
    m = init_model(p, layout)
    gr = grow_to_target!(m, SNELL_TARGET; tmax = GROWN_T_MAX)

    if !gr.arrived
        error("Grown run did not arrive (seed=$seed, arm=$(arm.name), side=$side, ρ=$ρ)")
    end

    t_arrival = m.t
    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    st = _run_grown_settle!(m, active_target, x_star, capture_png)
    png_payload = capture_png ? (layout = layout, net = m.net, snaps = st.png_snaps) : nothing
    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, side = side, ρ = ρ,
        arrived = true, settle_ok = st.settle_ok, settle_steps = st.steps_done,
        t_arrival = t_arrival, conv_indicator = st.conv_indicator,
        elapsed_s = time() - t_wall0, checkpoints = st.checkpoints, png_payload = png_payload,
    )
end

# ── Verbatim simulation helpers from nakagaki_sheet_retract.jl ───────────────

function extract_retract_snapshot(m::FVModel, tube_nodes::Vector{Int}, opt_nodes::Vector{Int})
    base = extract_vein_snapshot(m, tube_nodes, opt_nodes; min_rel_d = DRAW_MIN_REL_D)
    return merge(base, (retracted = copy(m.retracted),))
end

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

function run_single_sheet_retract(
    seed::Int, arm, side::Symbol, ρ::Float64,
    layout::FVLayout, r_field::Matrix{Float64}, x_star::Float64;
    t_max::Float64 = SHEET_T_MAX,
    snapshot_times::AbstractVector{Float64} = Float64[500.0],
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, r = r_field, μ = arm.μ, a_d = arm.a_d,
        mode = :flux, stop = :tmax, tmax = SHEET_T_MAX,
        retract = arm.retract,
        retract_d = RET_D, retract_rel = RET_REL, retract_tau = RET_TAU,
        retract_support = RET_SUPPORT, retract_guard = RET_GUARD,
        retract_peel = RET_PEEL, retract_peel_mode = RET_PEEL_MODE,
    )
    m = init_model(p, layout)
    inoc_disc = init_body(layout, p)
    _init_sheet_network!(m, layout, p, seed)

    @assert m.protected == inoc_disc "m.protected must equal init_body(layout, p), not the whole sheet"
    @assert count(m.protected) < count(m.body) "m.protected must be strictly smaller than the initial sheet body"

    source = m.net.inoc_node
    sink   = nearest_network_node(m.net, SNELL_TARGET)
    opt    = risk_optimal_path(m.net, m.r_edge, m.active, source, sink)
    x_opt  = crossing_x(path_coords(m.net, opt.nodes), SNELL_BOUNDARY_Y)

    dt = p.dt
    do_retract = (arm.retract == :post)
    settle_frontier = Int[sink]
    n_steps = round(Int, t_max / dt)
    snap_step_to_time = build_step_map(snapshot_times, dt)

    snaps = Dict{Float64,Any}()
    cps   = Dict{Float64,Any}()

    if 0.0 in snapshot_times
        m0 = measure_sheet_checkpoint(m, source, sink, x_star, x_opt, opt.nodes, 0.0)
        cps[0.0] = m0
        snaps[0.0] = extract_retract_snapshot(m, m0.tube_nodes, opt.nodes)
    end

    for s in 1:n_steps
        _, st = solve_flow!(m.q, m.p_node, m.net, m.D, m.active, settle_frontier, :flux, p.Q0)
        st == :ok || error("Sheet flow solve failed at step $s (t = $(s * dt))")
        adapt!(m.D, m.q, m.active, p, m.r_edge)
        if do_retract
            retract_step!(m; sink_node = sink)
        end
        m.step += 1
        m.t = m.step * dt
        m.frontier = settle_frontier

        if haskey(snap_step_to_time, s)
            t_cp = snap_step_to_time[s]
            mc = measure_sheet_checkpoint(m, source, sink, x_star, x_opt, opt.nodes, t_cp)
            cps[t_cp] = mc
            snaps[t_cp] = extract_retract_snapshot(m, mc.tube_nodes, opt.nodes)
        end
    end

    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, side = side, ρ = ρ,
        x_star = x_star, x_opt = x_opt, net = m.net, layout = layout,
        checkpoints = cps, snaps = snaps, elapsed_s = time() - t_wall0,
    )
end

# ── JSON lookup helpers ──────────────────────────────────────────────────────

function load_json(path::AbstractString)
    return JSON3.read(read(path, String))
end

function find_stored_xcross(json_obj, seed::Int, arm::AbstractString, side::AbstractString, ρ::Float64, cp_str::AbstractString)::Float64
    for r in json_obj["runs"]
        if Int(r["seed"]) == seed &&
           String(r["arm"]) == arm &&
           String(r["side"]) == side &&
           abs(Float64(r["ρ"]) - ρ) < 1e-9
            return Float64(r["checkpoints"][cp_str]["x_cross"])
        end
    end
    error("Run not found in JSON: seed=$seed, arm=$arm, side=$side, ρ=$ρ, cp=$cp_str")
end

function collect_xcross_minus_xstar(json_obj, arm::AbstractString, side::AbstractString, ρ::Float64, cp_str::AbstractString)
    vals = Float64[]
    x_star_val = NaN
    for r in json_obj["runs"]
        if String(r["arm"]) == arm &&
           String(r["side"]) == side &&
           abs(Float64(r["ρ"]) - ρ) < 1e-9
            cp = r["checkpoints"][cp_str]
            v = cp["xcross_minus_xstar"]
            if v !== nothing && isfinite(Float64(v))
                push!(vals, Float64(v))
            end
            xs = cp["x_star"]
            if xs !== nothing && isfinite(Float64(xs))
                x_star_val = Float64(xs)
            end
        end
    end
    return (vals = vals, x_star = x_star_val)
end

# ── Shared arena panel drawing (Figure 1 & Animation) ────────────────────────

function draw_body_retracted_heatmap!(
    ax::Axis, body::BitMatrix, retracted::Union{BitMatrix,Nothing},
)
    W, H = size(body)
    xr = (0.5, Float64(W) + 0.5)
    yr = (0.5, Float64(H) + 0.5)
    if retracted === nothing
        z = Float32[body[i, j] ? 1.0f0 : 0.0f0 for i in 1:W, j in 1:H]
        image!(ax, xr, yr, z;
               colormap = [HAB_EMPTY_COLOR, BODY_COLOR],
               colorrange = (0.0f0, 1.0f0), interpolate = false)
    else
        z = Matrix{Float32}(undef, W, H)
        @inbounds for j in 1:H, i in 1:W
            z[i, j] = body[i, j] ? 2.0f0 : (retracted[i, j] ? 1.0f0 : 0.0f0)
        end
        image!(ax, xr, yr, z;
               colormap = [HAB_EMPTY_COLOR, RETRACTED_COLOR, BODY_COLOR],
               colorrange = (0.0f0, 2.0f0), interpolate = false)
    end
end

function draw_arena_panel!(
    ax::Axis, layout::FVLayout, net::FVNetwork, side::Symbol, ρ::Float64,
    snap, d_ref::Float64, x_star::Float64, x_cross::Float64;
    show_retracted::Bool = false,
)
    W, H = size(layout.habitat)
    retracted_mat = show_retracted ? snap.retracted : nothing
    draw_body_retracted_heatmap!(ax, snap.body, retracted_mat)
    ρ != 1.0 && draw_lit_tint!(ax, W, H, SNELL_BOUNDARY_Y, side, LIT_TINT_COLOR)

    # Highlight inoculum -> food tube as a crisp halo underneath the D^(1/4) veins
    # so both the tube path and the D^(1/4) colour/width remain clearly visible.
    draw_polyline_nodes!(ax, net, snap.tube_nodes;
                         color = TUBE_HALO_COLOR, linewidth = TUBE_HALO_LINEWIDTH)

    # Veins with width and colour proportional to D^(1/4)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = THIN_VEIN_LINEWIDTH,
                      thick_lw = THICK_VEIN_LINEWIDTH,
                      thick_min_lw = THICK_VEIN_MIN_WIDTH,
                      cmap = VEIN_CMAP)

    # Boundary y = 150 (dashed) and x* (gold tick with dark outline for contrast)
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = BOUNDARY_LINEWIDTH)
    if isfinite(x_star)
        lines!(ax, Float32[x_star, x_star],
               Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
               color = :black, linewidth = XSTAR_TICK_LINEWIDTH + 2.2)
        lines!(ax, Float32[x_star, x_star],
               Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
               color = XSTAR_TICK_COLOR, linewidth = XSTAR_TICK_LINEWIDTH)
    end

    # Mark x_cross on boundary y = 150
    if isfinite(x_cross)
        scatter!(ax, [Float32(x_cross)], [Float32(SNELL_BOUNDARY_Y)];
                 marker = :diamond, color = XCROSS_COLOR, strokecolor = :black,
                 strokewidth = 1.4, markersize = XCROSS_MARKER_SIZE)
    end

    # Inoculum (circle) and food (star)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = INOC_MARKER_SIZE, target_size = TARGET_MARKER_SIZE)

    # Subtle lit / dark half labels in corners clear of inoculum & food
    lit_y  = side == :B ? 286.0f0 : 14.0f0
    dark_y = side == :B ? 14.0f0  : 286.0f0
    lit_va  = side == :B ? :top    : :bottom
    dark_va = side == :B ? :bottom : :top
    text!(ax, 10.0f0, lit_y;  text = @sprintf("Lit (ρ = %.0f)", ρ),
          color = RGBAf(1.0, 0.96, 0.78, 0.92), fontsize = 12, font = :bold, align = (:left, lit_va))
    text!(ax, 10.0f0, dark_y; text = "Dark",
          color = RGBAf(0.88, 0.90, 0.94, 0.88), fontsize = 12, font = :bold, align = (:left, dark_va))

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function build_arena_legend_elements()
    handles = Any[
        MarkerElement(marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 10),
        MarkerElement(marker = :star5,  color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 13),
        LineElement(color = RGBf(0.35, 0.35, 0.35), linestyle = :dash, linewidth = 1.8),
        LineElement(color = XSTAR_TICK_COLOR, linewidth = 3.2),
        MarkerElement(marker = :diamond, color = XCROSS_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 10),
        LineElement(color = TUBE_HALO_COLOR, linewidth = 5.0),
        PolyElement(color = RGBf(0.56, 0.55, 0.45), strokecolor = :gray40, strokewidth = 0.8),
        PolyElement(color = BODY_COLOR, strokecolor = :gray40, strokewidth = 0.8),
        PolyElement(color = RETRACTED_COLOR, strokecolor = :gray40, strokewidth = 0.8),
    ]
    labels = String[
        "Inoculum",
        "Food",
        "Boundary y = 150",
        "x* (min-risk)",
        "x_cross (tube)",
        "Main tube",
        "Lit half (tinted)",
        "Active body",
        "Retracted cells",
    ]
    return (handles, labels)
end

# ── Deliverable 1: fig_grown_vs_sheet ────────────────────────────────────────

function generate_fig_grown_vs_sheet(layout::FVLayout, grown_json, sheet_s1_10_json)
    println("── [1/3] Running fig_grown_vs_sheet simulations (μ=1.3, a_d=0.01, side B, ρ=2.0, seed 1) ──")
    side = :B
    ρ = 2.0
    seed = 1

    rf = light_field(ρ, side; w = LIGHT_W, r_dark = R_DARK, W = SNELL_W_GRID, H = SNELL_H_GRID, yb = SNELL_BOUNDARY_Y)
    x_star = risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 1.0, ρ)

    arm_grown = (name = :mu13, μ = 1.3, a_d = 0.01)
    res_grown = run_single_grown(seed, arm_grown, side, ρ, layout, rf, x_star; capture_png = true)
    xc_grown_rerun  = res_grown.checkpoints[200.0].x_cross
    xc_grown_stored = find_stored_xcross(grown_json, seed, "mu13", "B", ρ, "t200")
    diff_grown      = abs(xc_grown_rerun - xc_grown_stored)
    @printf("  Reproduction check (grown mu13 B ρ=2 seed 1, settle 200): stored = %.10f, rerun = %.10f, |diff| = %.3e\n",
            xc_grown_stored, xc_grown_rerun, diff_grown)
    @assert diff_grown <= REPRO_TOL "Grown reproduction check failed: |diff| = $diff_grown > $REPRO_TOL"

    arm_sheet = (name = :mu13_ret, μ = 1.3, a_d = 0.01, retract = :post)
    res_sheet = run_single_sheet_retract(seed, arm_sheet, side, ρ, layout, rf, x_star;
                                         t_max = SHEET_T_MAX, snapshot_times = Float64[500.0])
    xc_sheet_rerun  = res_sheet.checkpoints[500.0].x_cross
    xc_sheet_stored = find_stored_xcross(sheet_s1_10_json, seed, "mu13_ret", "B", ρ, "t500")
    diff_sheet      = abs(xc_sheet_rerun - xc_sheet_stored)
    @printf("  Reproduction check (sheet mu13_ret B ρ=2 seed 1, 500 tu): stored = %.10f, rerun = %.10f, |diff| = %.3e\n",
            xc_sheet_stored, xc_sheet_rerun, diff_sheet)
    @assert diff_sheet <= REPRO_TOL "Sheet reproduction check failed: |diff| = $diff_sheet > $REPRO_TOL"

    snap_grown = res_grown.png_payload.snaps[200.0]
    snap_sheet = res_sheet.snaps[500.0]
    d_ref = max(FALLBACK_DREF, snap_grown.d_max, snap_sheet.d_max)

    fig = Figure(size = (1140, 580), backgroundcolor = :white, fontsize = 13)

    ax1 = Axis(fig[1, 1];
               title = @sprintf("Grown from a point\nx_cross = %.1f,  x* = %.1f", xc_grown_rerun, x_star),
               titlesize = 14,
               xlabel = "x (cells)", ylabel = "y (cells)",
               xlabelsize = 13, ylabelsize = 13,
               xticklabelsize = 12, yticklabelsize = 12,
               xticks = ARENA_TICKS, yticks = ARENA_TICKS,
               aspect = DataAspect(),
               backgroundcolor = HAB_EMPTY_COLOR)
    draw_arena_panel!(ax1, layout, res_grown.png_payload.net, side, ρ,
                      snap_grown, d_ref, x_star, xc_grown_rerun; show_retracted = false)

    ax2 = Axis(fig[1, 2];
               title = @sprintf("Spread as a sheet first\nx_cross = %.1f,  x* = %.1f", xc_sheet_rerun, x_star),
               titlesize = 14,
               xlabel = "x (cells)", ylabel = "",
               xlabelsize = 13, ylabelsize = 13,
               xticklabelsize = 12, yticklabelsize = 12,
               yticklabelsvisible = false,
               xticks = ARENA_TICKS, yticks = ARENA_TICKS,
               aspect = DataAspect(),
               backgroundcolor = HAB_EMPTY_COLOR)
    draw_arena_panel!(ax2, layout, res_sheet.net, side, ρ,
                      snap_sheet, d_ref, x_star, xc_sheet_rerun; show_retracted = true)

    Colorbar(fig[1, 3];
             colormap = VEIN_CMAP,
             limits = (0.0, d_ref^VEIN_RAD_EXPONENT),
             label = "Vein scale D^(1/4)",
             labelsize = 13, ticklabelsize = 12, width = 18)

    leg_h, leg_l = build_arena_legend_elements()
    Legend(fig[2, 1:3], leg_h, leg_l;
           orientation = :horizontal, nbanks = 2, framevisible = false,
           labelsize = 12, colgap = 18, rowgap = 4, patchsize = (18, 12))

    colgap!(fig.layout, 14)
    rowgap!(fig.layout, 10)

    png_path = joinpath(OUT_DIR, "fig_grown_vs_sheet.png")
    svg_path = joinpath(OUT_DIR, "fig_grown_vs_sheet.svg")
    save(png_path, fig; px_per_unit = 3)
    save(svg_path, fig)
    println("  Saved $(basename(png_path)) and $(basename(svg_path))")

    return (
        grown = (stored = xc_grown_stored, rerun = xc_grown_rerun, diff = diff_grown),
        sheet = (stored = xc_sheet_stored, rerun = xc_sheet_rerun, diff = diff_sheet),
        x_star = x_star,
    )
end

# ── Deliverable 2: fig_summary & fig_summary_data.csv ────────────────────────

function generate_fig_summary(grown_json, sheet_s1_10_json, sheet_s11_20_json)
    println("── [2/3] Building fig_summary from stored JSONs only ──")

    series_specs = [
        (id = "grown_mu1",        label = "Grown, μ = 1.0 (seeds 1–10)",
         json = grown_json,        arm = "mu1",      cp = "t200", cp_tu = 200, seeds = "1-10",
         color = COL_GROWN_MU1,    marker = :circle,    msize = 10.0, hollow = false, dodge = -0.08),
        (id = "grown_mu13",       label = "Grown, μ = 1.3 (seeds 1–10)",
         json = grown_json,        arm = "mu13",     cp = "t200", cp_tu = 200, seeds = "1-10",
         color = COL_GROWN_MU13,   marker = :rect,      msize = 10.0, hollow = false, dodge = -0.04),
        (id = "sheet_mu1",        label = "Sheet, μ = 1.0 (seeds 1–10)",
         json = sheet_s1_10_json,  arm = "mu1_ret",  cp = "t500", cp_tu = 500, seeds = "1-10",
         color = COL_SHEET_MU1,    marker = :utriangle, msize = 11.0, hollow = false, dodge =  0.00),
        (id = "sheet_mu13",       label = "Sheet, μ = 1.3 (seeds 1–10)",
         json = sheet_s1_10_json,  arm = "mu13_ret", cp = "t500", cp_tu = 500, seeds = "1-10",
         color = COL_SHEET_MU13,   marker = :diamond,   msize = 10.5, hollow = false, dodge =  0.04),
        (id = "sheet_mu13_s11_20", label = "Sheet, μ = 1.3 (seeds 11–20)",
         json = sheet_s11_20_json, arm = "mu13_ret", cp = "t500", cp_tu = 500, seeds = "11-20",
         color = COL_SHEET_MU13,   marker = :diamond,   msize = 10.5, hollow = true,  dodge =  0.08),
    ]

    rows = NamedTuple[]
    for sp in series_specs, S in SIDES, ρ in TEST_RHOS
        d = collect_xcross_minus_xstar(sp.json, sp.arm, String(S), ρ, sp.cp)
        ci = mean_t_ci(d.vals; level = COMMON_CI_LEVEL)
        hw = 0.5 * (ci.hi - ci.lo)
        push!(rows, (
            protocol = sp.id, label = sp.label, seeds = sp.seeds, arm = sp.arm,
            checkpoint_tu = sp.cp_tu, side = String(S), rho = ρ, x_star = d.x_star,
            mean = ci.mean, ci_lo = ci.lo, ci_hi = ci.hi, ci_half_width = hw, sd = ci.sd, n = ci.n,
        ))
    end

    # Write CSV
    csv_path = joinpath(OUT_DIR, "fig_summary_data.csv")
    open(csv_path, "w") do io
        println(io, "protocol,seeds,arm,checkpoint_tu,side,rho,x_star,mean,ci_lo,ci_hi,ci_half_width,sd,n")
        for r in rows
            @printf(io, "%s,%s,%s,%d,%s,%.1f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d\n",
                    r.protocol, r.seeds, r.arm, r.checkpoint_tu, r.side, r.rho, r.x_star,
                    r.mean, r.ci_lo, r.ci_hi, r.ci_half_width, r.sd, r.n)
        end
    end
    println("  Saved $(basename(csv_path)) ($(length(rows)) rows)")

    # Plot figure
    fig = Figure(size = (1060, 500), backgroundcolor = :white, fontsize = 13)
    axes = Axis[]

    side_titles = Dict(:A => "Side A (lit half y < 150)", :B => "Side B (lit half y > 150)")
    for (col, S) in enumerate(SIDES)
        ax = Axis(fig[1, col];
                  title = side_titles[S],
                  titlesize = 14,
                  xlabel = "Light decay ratio ρ",
                  ylabel = col == 1 ? "x_cross − x* (cells)" : "",
                  xlabelsize = 13, ylabelsize = 13,
                  xticklabelsize = 12, yticklabelsize = 12,
                  xticks = ([1.5, 2.0, 3.0], ["1.5", "2", "3"]),
                  backgroundcolor = :white,
                  xgridvisible = false,
                  ygridcolor = RGBAf(0.85, 0.85, 0.85, 0.8))
        push!(axes, ax)

        # ±10-cell tolerance band and zero reference line
        hspan!(ax, -10.0, 10.0; color = RISK_BAND_COLOR)
        hlines!(ax, [0.0]; color = ZERO_LINE_COLOR, linestyle = :dash, linewidth = 1.4)

        for sp in series_specs
            sub = [r for r in rows if r.protocol == sp.id && r.side == String(S)]
            xs  = Float64[r.rho + sp.dodge for r in sub]
            ys  = Float64[r.mean for r in sub]
            los = Float64[r.ci_lo for r in sub]
            his = Float64[r.ci_hi for r in sub]

            rangebars!(ax, xs, los, his;
                       color = sp.color,
                       whiskerwidth = 7.5,
                       linewidth = sp.hollow ? 1.5 : 1.9,
                       linestyle = sp.hollow ? :dash : :solid)
            if sp.hollow
                scatter!(ax, xs, ys;
                         marker = sp.marker, markersize = sp.msize,
                         color = :white, strokecolor = sp.color, strokewidth = 2.0)
            else
                scatter!(ax, xs, ys;
                         marker = sp.marker, markersize = sp.msize,
                         color = sp.color, strokecolor = :white, strokewidth = 0.8)
            end
        end

        xlims!(ax, 1.28, 3.22)
    end
    linkyaxes!(axes[1], axes[2])
    axes[2].yticklabelsvisible = false

    # Legend outside the data (bottom)
    leg_handles = Any[]
    leg_labels  = String[]
    for sp in series_specs
        if sp.hollow
            push!(leg_handles, MarkerElement(marker = sp.marker, markersize = sp.msize,
                                             color = :white, strokecolor = sp.color, strokewidth = 2.0))
        else
            push!(leg_handles, MarkerElement(marker = sp.marker, markersize = sp.msize,
                                             color = sp.color, strokecolor = :white, strokewidth = 0.8))
        end
        push!(leg_labels, sp.label)
    end
    push!(leg_handles, PolyElement(color = RISK_BAND_COLOR, strokecolor = :gray60, strokewidth = 0.8))
    push!(leg_labels, "±10-cell tolerance band")
    push!(leg_handles, LineElement(color = ZERO_LINE_COLOR, linestyle = :dash, linewidth = 1.5))
    push!(leg_labels, "x_cross = x*")

    Legend(fig[2, 1:2], leg_handles, leg_labels;
           orientation = :horizontal, nbanks = 2, framevisible = false,
           labelsize = 12, colgap = 20, rowgap = 6)

    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 12)

    png_path = joinpath(OUT_DIR, "fig_summary.png")
    svg_path = joinpath(OUT_DIR, "fig_summary.svg")
    save(png_path, fig; px_per_unit = 3)
    save(svg_path, fig)
    println("  Saved $(basename(png_path)) and $(basename(svg_path))")

    return rows
end

# ── Deliverable 3: anim_sheet_to_tube.{mp4,gif} + poster PNG ─────────────────

function generate_anim_sheet_to_tube(layout::FVLayout, sheet_s11_20_json)
    println("── [3/3] Running anim_sheet_to_tube simulation (mu13_ret, side B, ρ=2.0, seed 11, t=0..200 tu) ──")
    side = :B
    ρ = 2.0
    seed = 11

    rf = light_field(ρ, side; w = LIGHT_W, r_dark = R_DARK, W = SNELL_W_GRID, H = SNELL_H_GRID, yb = SNELL_BOUNDARY_Y)
    x_star = risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 1.0, ρ)
    arm_sheet = (name = :mu13_ret, μ = 1.3, a_d = 0.01, retract = :post)

    frame_times = collect(0.0:ANIM_FRAME_DT:ANIM_T_MAX)  # 101 frames: t = 0, 2, ..., 200
    res = run_single_sheet_retract(seed, arm_sheet, side, ρ, layout, rf, x_star;
                                   t_max = ANIM_T_MAX, snapshot_times = frame_times)

    xc_rerun  = res.checkpoints[ANIM_T_MAX].x_cross
    xc_stored = find_stored_xcross(sheet_s11_20_json, seed, "mu13_ret", "B", ρ, "t200")
    diff_anim = abs(xc_rerun - xc_stored)
    @printf("  Reproduction check (sheet mu13_ret B ρ=2 seed 11, 200 tu): stored = %.10f, rerun = %.10f, |diff| = %.3e\n",
            xc_stored, xc_rerun, diff_anim)
    @assert diff_anim <= REPRO_TOL "Animation reproduction check failed: |diff| = $diff_anim > $REPRO_TOL"

    d_ref = FALLBACK_DREF
    for t_val in frame_times
        d_ref = max(d_ref, res.snaps[t_val].d_max)
    end

    # Build figure with width 740 px (<= 800 px at 1x for GIF; even dims for H.264 MP4)
    fig = Figure(size = (740, 660), backgroundcolor = :white, fontsize = 13)
    ax = Axis(fig[1, 1];
              title = "",
              titlesize = 14,
              xlabel = "x (cells)", ylabel = "y (cells)",
              xlabelsize = 13, ylabelsize = 13,
              xticklabelsize = 12, yticklabelsize = 12,
              xticks = ARENA_TICKS, yticks = ARENA_TICKS,
              aspect = DataAspect(),
              backgroundcolor = HAB_EMPTY_COLOR)
    Colorbar(fig[1, 2];
             colormap = VEIN_CMAP,
             limits = (0.0, d_ref^VEIN_RAD_EXPONENT),
             label = "Vein scale D^(1/4)",
             labelsize = 13, ticklabelsize = 12, width = 16)
    leg_h, leg_l = build_arena_legend_elements()
    Legend(fig[2, 1:2], leg_h, leg_l;
           orientation = :horizontal, nbanks = 3, framevisible = false,
           labelsize = 12, colgap = 14, rowgap = 4, patchsize = (16, 11))
    colgap!(fig.layout, 12)
    rowgap!(fig.layout, 8)

    function render_frame!(idx::Int)
        t_val = frame_times[idx]
        t_int = round(Int, t_val)
        sn = res.snaps[t_val]
        xc = res.checkpoints[t_val].x_cross
        empty!(ax)
        draw_arena_panel!(ax, layout, res.net, side, ρ, sn, d_ref, x_star, xc; show_retracted = true)
        ax.title = @sprintf("Spread as a sheet first — t = %d tu\nx_cross = %.1f,  x* = %.1f", t_int, xc, x_star)
    end

    n_unique = length(frame_times)  # 101

    # Save poster PNG (final frame at 3x resolution)
    render_frame!(n_unique)
    poster_path = joinpath(OUT_DIR, "anim_sheet_to_tube_poster.png")
    save(poster_path, fig; px_per_unit = 3)
    println("  Saved $(basename(poster_path))")

    # Record MP4 (20 fps, every frame + 2 s hold = 40 held frames)
    mp4_indices = vcat(collect(1:n_unique), fill(n_unique, ANIM_HOLD_SECONDS * ANIM_MP4_FPS))
    mp4_path = joinpath(OUT_DIR, "anim_sheet_to_tube.mp4")
    prev_idx = Ref(0)
    record(fig, mp4_path, mp4_indices; framerate = ANIM_MP4_FPS, px_per_unit = 2) do idx
        if idx != prev_idx[]
            render_frame!(idx)
            prev_idx[] = idx
        end
    end
    println("  Saved $(basename(mp4_path)) ($(filesize(mp4_path)) bytes)")

    # Record GIF (10 fps, every other frame + 2 s hold = 20 held frames, width = 740 px <= 800 px)
    gif_base = collect(1:2:n_unique)  # 1, 3, ..., 101 (t = 0, 4, ..., 200)
    @assert last(gif_base) == n_unique
    gif_indices = vcat(gif_base, fill(n_unique, ANIM_HOLD_SECONDS * ANIM_GIF_FPS))
    gif_path = joinpath(OUT_DIR, "anim_sheet_to_tube.gif")
    prev_idx[] = 0
    record(fig, gif_path, gif_indices; framerate = ANIM_GIF_FPS, px_per_unit = 1) do idx
        if idx != prev_idx[]
            render_frame!(idx)
            prev_idx[] = idx
        end
    end
    println("  Saved $(basename(gif_path)) ($(filesize(gif_path)) bytes)")

    return (
        repro = (stored = xc_stored, rerun = xc_rerun, diff = diff_anim),
        mp4_bytes = filesize(mp4_path),
        gif_bytes = filesize(gif_path),
        x_star = x_star,
    )
end

# ── Deliverable 4: README.md ─────────────────────────────────────────────────

function write_article_readme()
    readme_path = joinpath(OUT_DIR, "README.md")
    open(readme_path, "w") do io
        println(io, "# Article Figures Manifest")
        println(io)
        println(io, "- `fig_grown_vs_sheet.png`: Grown start (`mu13`, settle 200 tu) vs sheet + retraction (`mu13_ret`, 500 tu); seed 1; side B; ρ = 2.0; μ = 1.3 (a_d = 0.01); checkpoints 200 tu (grown) / 500 tu (sheet); sources `results/nakagaki_grown/grown.json`, `results/nakagaki_sheet_retract/sheet_retract.json` (300 dpi PNG, `px_per_unit = 3`).")
        println(io, "- `fig_grown_vs_sheet.svg`: Grown start (`mu13`, settle 200 tu) vs sheet + retraction (`mu13_ret`, 500 tu); seed 1; side B; ρ = 2.0; μ = 1.3 (a_d = 0.01); checkpoints 200 tu (grown) / 500 tu (sheet); sources `results/nakagaki_grown/grown.json`, `results/nakagaki_sheet_retract/sheet_retract.json` (vector SVG).")
        println(io, "- `fig_summary.png`: Summary `x_cross − x*` vs ρ ∈ {1.5, 2.0, 3.0} for grown (`mu1`, `mu13`, settle 200 tu, seeds 1–10) and sheet + retraction (`mu1_ret`, `mu13_ret`, 500 tu, seeds 1–10; plus `mu13_ret` seeds 11–20 hollow); sides A & B; μ ∈ {1.0, 1.3}; sources `results/nakagaki_grown/grown.json`, `results/nakagaki_sheet_retract/sheet_retract.json`, `results/nakagaki_sheet_retract_s11_20/sheet_retract.json` (300 dpi PNG, `px_per_unit = 3`).")
        println(io, "- `fig_summary.svg`: Summary `x_cross − x*` vs ρ ∈ {1.5, 2.0, 3.0} for grown (`mu1`, `mu13`, settle 200 tu, seeds 1–10) and sheet + retraction (`mu1_ret`, `mu13_ret`, 500 tu, seeds 1–10; plus `mu13_ret` seeds 11–20 hollow); sides A & B; μ ∈ {1.0, 1.3}; sources `results/nakagaki_grown/grown.json`, `results/nakagaki_sheet_retract/sheet_retract.json`, `results/nakagaki_sheet_retract_s11_20/sheet_retract.json` (vector SVG).")
        println(io, "- `fig_summary_data.csv`: Tabulated mean, 95% t-CI, SD, and n for all protocols plotted in `fig_summary`; seeds 1–10 and 11–20; sides A & B; ρ ∈ {1.5, 2.0, 3.0}; μ ∈ {1.0, 1.3}; checkpoints 200 tu (grown) / 500 tu (sheet); sources `results/nakagaki_grown/grown.json`, `results/nakagaki_sheet_retract/sheet_retract.json`, `results/nakagaki_sheet_retract_s11_20/sheet_retract.json`.")
        println(io, "- `anim_sheet_to_tube.mp4`: Sheet + retraction animation (`mu13_ret`); seed 11; side B; ρ = 2.0; μ = 1.3 (a_d = 0.01); checkpoints t = 0..200 tu (every 2 tu, 20 fps, 2 s end hold); source `results/nakagaki_sheet_retract_s11_20/sheet_retract.json`.")
        println(io, "- `anim_sheet_to_tube.gif`: Sheet + retraction animation (`mu13_ret`); seed 11; side B; ρ = 2.0; μ = 1.3 (a_d = 0.01); checkpoints t = 0..200 tu (every 4 tu, 10 fps, 2 s end hold, 740 px width); source `results/nakagaki_sheet_retract_s11_20/sheet_retract.json`.")
        println(io, "- `anim_sheet_to_tube_poster.png`: Final-frame poster of sheet + retraction (`mu13_ret`); seed 11; side B; ρ = 2.0; μ = 1.3 (a_d = 0.01); checkpoint t = 200 tu; source `results/nakagaki_sheet_retract_s11_20/sheet_retract.json` (300 dpi PNG, `px_per_unit = 3`).")
    end
    println("  Saved README.md")
end

# ── Main ─────────────────────────────────────────────────────────────────────

function main()
    t0 = time()
    mkpath(OUT_DIR)

    grown_json       = load_json(GROWN_JSON_PATH)
    sheet_s1_10_json = load_json(SHEET_S1_10_JSON_PATH)
    sheet_s11_20_json = load_json(SHEET_S11_20_JSON_PATH)

    layout, _ = snell_layout(
        k = 1.0, side = :C, x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )

    f1 = generate_fig_grown_vs_sheet(layout, grown_json, sheet_s1_10_json)
    summary_rows = generate_fig_summary(grown_json, sheet_s1_10_json, sheet_s11_20_json)
    f3 = generate_anim_sheet_to_tube(layout, sheet_s11_20_json)
    write_article_readme()

    elapsed = time() - t0
    println("\n══ Summary Report ══")
    @printf("Runtime: %.2f s\n", elapsed)
    @printf("Repro 1 (grown mu13 B ρ=2 seed 1, settle 200): stored=%.8f  rerun=%.8f  |diff|=%.3e\n",
            f1.grown.stored, f1.grown.rerun, f1.grown.diff)
    @printf("Repro 2 (sheet mu13_ret B ρ=2 seed 1, 500 tu): stored=%.8f  rerun=%.8f  |diff|=%.3e\n",
            f1.sheet.stored, f1.sheet.rerun, f1.sheet.diff)
    @printf("Repro 3 (sheet mu13_ret B ρ=2 seed 11, 200 tu): stored=%.8f  rerun=%.8f  |diff|=%.3e\n",
            f3.repro.stored, f3.repro.rerun, f3.repro.diff)
    @printf("Animation sizes: MP4 = %d bytes (%.2f MB), GIF = %d bytes (%.2f MB)\n",
            f3.mp4_bytes, f3.mp4_bytes / 1_048_576, f3.gif_bytes, f3.gif_bytes / 1_048_576)

    println("\nfig_summary table (protocol | side | ρ | mean | 95% CI | n):")
    for r in summary_rows
        @printf("  %-18s | :%s | %.1f | %+7.2f | [%+7.2f, %+7.2f] (±%.2f) | %d\n",
                r.protocol, r.side, r.rho, r.mean, r.ci_lo, r.ci_hi, r.ci_half_width, r.n)
    end
end

main()
