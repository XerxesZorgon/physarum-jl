# scripts/snell_pilot.jl
#
# Snell refraction pilot (ADR-013 §§5-7, Milestone M16, Task 089):
# Paired design across S ∈ {:A, :B, :C} and vein decay r ∈ {0.15, 0.075} in
# :flux mode on snell_layout(k = 2.0, w = 4.0, side = S).
#
# Writes pilot.md, pilot.json, and seed-1 diagnostic PNGs (one per (S, R))
# into the output directory (default results/snell_pilot/).
#
# Usage:
#   julia --project scripts/snell_pilot.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS       = 20
const DEFAULT_FIRST_SEED    = 1
const DEFAULT_OUT_DIR       = joinpath("results", "snell_pilot")

const SNELL_K               = 2.0
const SNELL_W               = 4.0
const SNELL_FILL1           = 308.0
const SNELL_W_GRID          = 300
const SNELL_H_GRID          = 300
const SNELL_X0              = 80
const SNELL_DELTA           = 140
const SNELL_INOCULUM        = (80.0, 50.0)
const SNELL_TARGET          = (220.0, 250.0)
const SNELL_BOUNDARY_Y      = 150.0
const SNELL_STRAIGHT_X      = 150.0
const SNELL_SIDES           = (:A, :B, :C)
const SNELL_DECAYS          = (0.15, 0.075)
const SNELL_MODE            = :flux

const T_MAX                 = 1500.0
const SNAPSHOT_EVERY        = 2.0
const SETTLE_TIME           = SETTLE_DURATION  # 20.0

const SPEED_Y1_LO           = 100
const SPEED_Y1_HI           = 145
const SPEED_Y2_LO           = 155
const SPEED_Y2_HI           = 230

const ANGLE_WINDOW          = 30.0
const THIN_CROSSING_WINDOW  = 30.0
const THIN_CROSSING_REL     = THICK_REL        # 0.1
const TRUNK_GAP_REL         = THICK_REL        # 0.1

const CI_LEVEL              = 0.95
const GATE_BAND_DEG         = 5.0
const SNELL_BAND_DEG        = 5.0

# Plotting constants (seed-1 PNGs)
const DRAW_MIN_REL_D        = 1e-3
const FALLBACK_DREF         = 1.0
const VEIN_CMAP             = :inferno
const THIN_VEIN_LINEWIDTH   = 2.2
const THICK_VEIN_LINEWIDTH  = 3.8
const THICK_VEIN_MIN_WIDTH  = 1.4
const MAIN_VEIN_LINEWIDTH   = 2.4
const HAB_EMPTY_COLOR       = RGBf(0.15, 0.16, 0.20)
const BODY_COLOR            = RGBf(0.46, 0.48, 0.53)
const MAIN_VEIN_COLOR       = RGBf(0.05, 0.92, 0.98)
const BOUNDARY_COLOR        = RGBf(0.95, 0.95, 0.95)
const INOC_COLOR            = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR          = RGBf(1.00, 0.84, 0.10)

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia --project scripts/snell_pilot.jl [--seeds N] [--first-seed K] [--out DIR]")
    println("  --seeds N       Number of paired seeds (default: $DEFAULT_N_SEEDS)")
    println("  --first-seed K  First RNG seed (default: $DEFAULT_FIRST_SEED)")
    println("  --out DIR       Output directory (default: $DEFAULT_OUT_DIR)")
end

function parse_args(args::Vector{String})
    n_seeds    = DEFAULT_N_SEEDS
    first_seed = DEFAULT_FIRST_SEED
    out_dir    = DEFAULT_OUT_DIR
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seeds"
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", print_usage), "--seeds", print_usage)
            i += 2
        elseif arg == "--first-seed"
            first_seed = parse_pos_int(require_flag_val(args, i, "--first-seed", print_usage), "--first-seed", print_usage)
            i += 2
        elseif arg == "--out"
            out_dir = require_flag_val(args, i, "--out", print_usage)
            i += 2
        elseif arg == "-h" || arg == "--help"
            print_usage()
            exit(0)
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end
    return (
        n_seeds    = n_seeds,
        first_seed = first_seed,
        out_dir    = resolve_project_path(out_dir),
    )
end

# ── Formatting, JSON & statistical helpers ───────────────────────────────────

finite_vals(xs::AbstractVector{<:Real})::Vector{Float64} =
    Float64[Float64(x) for x in xs if isfinite(Float64(x))]

function summary_stats(xs::AbstractVector{<:Real})
    v = finite_vals(xs)
    n = length(v)
    n == 0 && return (n = 0, median = NaN, mean = NaN, sd = NaN)
    return (
        n      = n,
        median = median(v),
        mean   = mean(v),
        sd     = n > 1 ? std(v) : 0.0,
    )
end

function mean_t_ci(xs::AbstractVector{<:Real}; level::Float64 = CI_LEVEL)
    v = finite_vals(xs)
    n = length(v)
    if n == 0
        return (n = 0, mean = NaN, sd = NaN, lo = NaN, hi = NaN)
    elseif n == 1
        return (n = 1, mean = v[1], sd = NaN, lo = NaN, hi = NaN)
    end
    m = mean(v)
    s = std(v)
    if s == 0.0
        return (n = n, mean = m, sd = 0.0, lo = m, hi = m)
    end
    tst = OneSampleTTest(v)
    lo, hi = confint(tst; level = level)
    return (n = n, mean = m, sd = s, lo = Float64(lo), hi = Float64(hi))
end

fmt_f(x::Real; digits::Int = 3) = isfinite(Float64(x)) ? string(round(Float64(x); digits = digits)) : "NaN"

function fmt_med_mean_sd(st; digits::Int = 3)::String
    st.n == 0 && return "NaN"
    return "$(fmt_f(st.median; digits = digits)) ($(fmt_f(st.mean; digits = digits)) ± $(fmt_f(st.sd; digits = digits)))"
end

function fmt_ci(ci; digits::Int = 3)::String
    if ci.n == 0
        return "n=0"
    elseif !isfinite(ci.lo) || !isfinite(ci.hi)
        return "$(fmt_f(ci.mean; digits = digits)) [CI n=$(ci.n)]"
    end
    return "$(fmt_f(ci.mean; digits = digits)) [$(fmt_f(ci.lo; digits = digits)), $(fmt_f(ci.hi; digits = digits))] (n=$(ci.n))"
end

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(t::Tuple) = [_json_clean(x) for x in t]
_json_clean(nt::NamedTuple) = Dict{String,Any}(string(k) => _json_clean(v) for (k, v) in pairs(nt))
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(s::Symbol) = String(s)
_json_clean(x) = x

# ── Network, snapshot & measurement helpers ──────────────────────────────────

function nearest_network_node(net::FVNetwork, pt::Tuple{Float64,Float64})::Int
    tx, ty = pt
    best_u = 1
    best_d2 = (net.xs[1] - tx)^2 + (net.ys[1] - ty)^2
    @inbounds for u in 2:length(net.xs)
        d2 = (net.xs[u] - tx)^2 + (net.ys[u] - ty)^2
        if d2 < best_d2
            best_d2 = d2
            best_u = u
        end
    end
    return best_u
end

function find_edge(net::FVNetwork, u::Int, v::Int)::Int
    @inbounds for (nbr, e) in net.adj[u]
        nbr == v && return e
    end
    return 0
end

function body_max_y(body::BitMatrix)::Int
    W, H = size(body)
    @inbounds for j in H:-1:1
        for i in 1:W
            body[i, j] && return j
        end
    end
    return 0
end

function check_thin_crossing(
    net::FVNetwork,
    D::AbstractVector{Float64},
    active::AbstractVector{Bool},
    path_nodes::Vector{Int},
)::Bool
    length(path_nodes) < 2 && return false
    maxD = max_active_D(D, active)
    maxD <= 0.0 && return true
    thr = THIN_CROSSING_REL * maxD
    @inbounds for k in 1:(length(path_nodes) - 1)
        u, v = path_nodes[k], path_nodes[k + 1]
        y_mid = 0.5 * (net.ys[u] + net.ys[v])
        if abs(y_mid - SNELL_BOUNDARY_Y) <= THIN_CROSSING_WINDOW
            e = find_edge(net, u, v)
            (e == 0 || !active[e] || D[e] < thr) && return true
        end
    end
    return false
end

function measure_state(
    m::FVModel,
    target_node::Int,
    v1::Float64,
    v2::Float64,
)
    net = m.net
    lr = least_resistance_path(net, m.D, m.active, net.inoc_node, target_node)
    path_xy = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in lr.nodes]

    x_cross = crossing_x(path_xy, SNELL_BOUNDARY_Y)
    θ1, θ2 = side_angles(path_xy, SNELL_BOUNDARY_Y; window = ANGLE_WINDOW)
    valid_v = isfinite(v1) && v1 > 0.0 && isfinite(v2) && v2 > 0.0
    R = (isfinite(θ1) && isfinite(θ2) && valid_v) ? snell_residual(θ1, θ2, v1, v2) : NaN
    x_F = valid_v ? fermat_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, v1, v2) : NaN
    dx_F = x_cross - x_F
    dx_straight = x_cross - SNELL_STRAIGHT_X
    thin_crossing = check_thin_crossing(net, m.D, m.active, lr.nodes)
    tr = trunk_reach(net, m.D, m.active, m.body, net.inoc_node; rel = TRUNK_GAP_REL)

    return (
        t              = m.t,
        area           = count(m.body),
        target_node    = target_node,
        path_nodes     = lr.nodes,
        path_length    = lr.length,
        path_res       = lr.resistance,
        max_D          = max_active_D(m.D, m.active),
        v1             = v1,
        v2             = v2,
        v_ratio        = valid_v ? (v2 / v1) : NaN,
        θ1             = θ1,
        θ2             = θ2,
        abs_dθ         = abs(θ1 - θ2),
        R              = R,
        x_cross        = x_cross,
        x_F            = x_F,
        x_cross_minus_xF       = dx_F,
        x_cross_minus_straight = dx_straight,
        thin_crossing  = thin_crossing,
        trunk_gap      = tr.gap,
    )
end

# ── Plotting for seed 1 ──────────────────────────────────────────────────────

function build_vein_segments(
    net::FVNetwork,
    edges_idx::Vector{Int},
    Ds::Vector{Float32},
    d_ref::Float64,
    max_lw::Float64;
    min_lw::Float64 = 0.4,
)
    n = length(edges_idx)
    segs   = Vector{Point2f}(undef, 2n)
    widths = Vector{Float32}(undef, 2n)
    colors = Vector{Float32}(undef, 2n)
    inv_ref_q = Float32(1.0 / (d_ref^0.25))
    max_lw_f  = Float32(max_lw)
    min_lw_f  = Float32(min_lw)
    @inbounds for k in 1:n
        e = edges_idx[k]
        u, v = net.edges[e]
        segs[2k - 1] = Point2f(net.xs[u], net.ys[u])
        segs[2k]     = Point2f(net.xs[v], net.ys[v])
        rel = clamp((Ds[k]^0.25f0) * inv_ref_q, 0.0f0, 1.0f0)
        w = max(min_lw_f, max_lw_f * rel)
        widths[2k - 1] = w
        widths[2k]     = w
        colors[2k - 1] = rel
        colors[2k]     = rel
    end
    return (segs, widths, colors)
end

function extract_vein_snapshot(m::FVModel, path_nodes::Vector{Int})
    d_max = max_active_D(m.D, m.active)
    min_d = DRAW_MIN_REL_D * d_max
    thick_thr = THICK_REL * d_max
    thin_e  = Int[];     thin_d  = Float32[]
    thick_e = Int[];     thick_d = Float32[]
    if d_max > 0.0
        @inbounds for e in eachindex(m.active)
            if m.active[e] && m.D[e] >= min_d
                if m.D[e] >= thick_thr
                    push!(thick_e, e); push!(thick_d, Float32(m.D[e]))
                else
                    push!(thin_e, e);  push!(thin_d, Float32(m.D[e]))
                end
            end
        end
    end
    return (
        body       = copy(m.body),
        thin_e     = thin_e,
        thin_d     = thin_d,
        thick_e    = thick_e,
        thick_d    = thick_d,
        d_max      = d_max,
        path_nodes = copy(path_nodes),
    )
end

function draw_snell_panel!(
    ax::Axis,
    layout::FVLayout,
    net::FVNetwork,
    snap,
    d_ref::Float64,
    x_F::Float64,
)
    W, H = size(layout.habitat)
    xs = collect(1.0:W)
    ys = collect(1.0:H)
    z = Float32[snap.body[i, j] ? 1.0f0 : 0.0f0 for i in 1:W, j in 1:H]
    heatmap!(ax, xs, ys, z; colormap = [HAB_EMPTY_COLOR, BODY_COLOR], colorrange = (0.0f0, 1.0f0))

    thin_segs, thin_w, thin_c = build_vein_segments(net, snap.thin_e, snap.thin_d, d_ref, THIN_VEIN_LINEWIDTH)
    if !isempty(thin_segs)
        linesegments!(ax, thin_segs; linewidth = thin_w, color = thin_c,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end
    thick_segs, thick_w, thick_c = build_vein_segments(
        net, snap.thick_e, snap.thick_d, d_ref, THICK_VEIN_LINEWIDTH; min_lw = THICK_VEIN_MIN_WIDTH,
    )
    if !isempty(thick_segs)
        linesegments!(ax, thick_segs; linewidth = thick_w, color = thick_c,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end

    # Speed boundary y = 150
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = 1.6)

    # Fermat reference polyline (if finite)
    if isfinite(x_F)
        lines!(ax,
               Float32[SNELL_INOCULUM[1], x_F, SNELL_TARGET[1]],
               Float32[SNELL_INOCULUM[2], SNELL_BOUNDARY_Y, SNELL_TARGET[2]];
               color = RGBAf(1.0, 0.85, 0.2, 0.75), linestyle = :dot, linewidth = 1.6)
    end

    # Main vein (least_resistance_path)
    if length(snap.path_nodes) >= 2
        mxs = Float32[net.xs[u] for u in snap.path_nodes]
        mys = Float32[net.ys[u] for u in snap.path_nodes]
        lines!(ax, mxs, mys; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    end

    scatter!(ax, [Float32(SNELL_INOCULUM[1])], [Float32(SNELL_INOCULUM[2])];
             marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 8.5)
    scatter!(ax, [Float32(SNELL_TARGET[1])], [Float32(SNELL_TARGET[2])];
             marker = :star5, color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 11.0)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_condition_png(
    out_path::AbstractString,
    seed::Int,
    side::Symbol,
    r_val::Float64,
    layout::FVLayout,
    net::FVNetwork,
    arr_snap,
    arr_meas,
    set_snap,
    set_meas,
)
    d_ref = max(arr_snap.d_max, set_snap === nothing ? 0.0 : set_snap.d_max, FALLBACK_DREF)
    n_cols = set_snap === nothing ? 1 : 2
    fig = Figure(size = (n_cols == 2 ? 1020 : 560, 520))

    supertitle = @sprintf(
        "Snell pilot — seed %d, side :%s, r = %.3f (v1=%.2f, v2=%.2f, v2/v1=%.2f)",
        seed, String(side), r_val, arr_meas.v1, arr_meas.v2, arr_meas.v_ratio,
    )
    Label(fig[0, 1:n_cols], supertitle; fontsize = 15, font = :bold)

    ax1 = Axis(fig[1, 1];
               title = @sprintf("Arrival (t=%.1f): θ1=%.1f°, θ2=%.1f°, R=%.1f°, xc=%.1f (xF=%.1f)",
                                arr_meas.t, arr_meas.θ1, arr_meas.θ2, arr_meas.R,
                                arr_meas.x_cross, arr_meas.x_F),
               aspect = DataAspect(), xlabel = "x (cells)", ylabel = "y (cells)",
               backgroundcolor = HAB_EMPTY_COLOR)
    draw_snell_panel!(ax1, layout, net, arr_snap, d_ref, arr_meas.x_F)

    if set_snap !== nothing && set_meas !== nothing
        ax2 = Axis(fig[1, 2];
                   title = @sprintf("After settle (t=%.1f): θ1=%.1f°, θ2=%.1f°, R=%.1f°, xc=%.1f",
                                    set_meas.t, set_meas.θ1, set_meas.θ2, set_meas.R, set_meas.x_cross),
                   aspect = DataAspect(), xlabel = "x (cells)", ylabel = "",
                   backgroundcolor = HAB_EMPTY_COLOR)
        draw_snell_panel!(ax2, layout, net, set_snap, d_ref, set_meas.x_F)
    end

    Colorbar(fig[1, n_cols + 1]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[2, 1:n_cols],
          "Cyan: least-resistance main vein | White dashed: boundary y=150 | Gold dotted: Fermat ray | Circle: inoculum | Star: target";
          fontsize = 11, color = :gray30)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_snell(
    seed::Int,
    side::Symbol,
    r_val::Float64,
    region1::BitMatrix,
    region2::BitMatrix;
    capture_png::Bool = false,
)
    t_wall0 = time()
    layout, fill_field = snell_layout(
        k = SNELL_K, w = SNELL_W, side = side,
        x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, mode = SNELL_MODE,
        fill = fill_field, r = r_val,
        stop = :tmax, tmax = T_MAX,
    )
    m = init_model(p, layout)

    geom_target_node = nearest_network_node(m.net, SNELL_TARGET)
    tgt_ci = m.net.cell_i[geom_target_node]
    tgt_cj = m.net.cell_j[geom_target_node]

    snap_y100 = nothing
    snap_y145 = nothing
    snap_y155 = nothing
    snap_y230 = nothing
    last_snap_t = 0.0

    arrived = false
    while true
        status = fv_step!(m)

        if m.t - last_snap_t >= SNAPSHOT_EVERY - TIME_MATCH_EPS
            last_snap_t = m.t
            my = body_max_y(m.body)
            if snap_y100 === nothing && my >= SPEED_Y1_LO
                snap_y100 = (t = m.t, body = copy(m.body))
            end
            if snap_y145 === nothing && my >= SPEED_Y1_HI
                snap_y145 = (t = m.t, body = copy(m.body))
            end
            if snap_y155 === nothing && my >= SPEED_Y2_LO
                snap_y155 = (t = m.t, body = copy(m.body))
            end
            if snap_y230 === nothing && my >= SPEED_Y2_HI
                snap_y230 = (t = m.t, body = copy(m.body))
            end
        end

        if m.body[tgt_ci, tgt_cj]
            arrived = true
            break
        end

        if status == :no_frontier || m.t >= T_MAX - FrontVein.TIME_EPS_FRAC * p.dt
            arrived = false
            break
        end
    end

    # Ensure y230 is captured if arrival occurred between 2-tu snapshots
    if arrived && snap_y230 === nothing && body_max_y(m.body) >= SPEED_Y2_HI
        snap_y230 = (t = m.t, body = copy(m.body))
    end

    v1 = (snap_y100 !== nothing && snap_y145 !== nothing && snap_y145.t > snap_y100.t) ?
        region_front_speed(snap_y100.body, snap_y145.body, layout.habitat, region1, snap_y145.t - snap_y100.t) :
        NaN
    v2 = (snap_y155 !== nothing && snap_y230 !== nothing && snap_y230.t > snap_y155.t) ?
        region_front_speed(snap_y155.body, snap_y230.body, layout.habitat, region2, snap_y230.t - snap_y155.t) :
        NaN

    if !arrived
        return (
            seed         = seed,
            side         = side,
            r            = r_val,
            arrived      = false,
            no_arrival   = true,
            settle_ok    = false,
            elapsed_s    = time() - t_wall0,
            arrival      = nothing,
            settle       = nothing,
            png_payload  = nothing,
        )
    end

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    arr_meas = measure_state(m, active_target, v1, v2)
    arr_snap = capture_png ? extract_vein_snapshot(m, arr_meas.path_nodes) : nothing

    settle_ok, _ = run_settle_phase!(m, active_target; duration = SETTLE_TIME)
    set_meas = measure_state(m, active_target, v1, v2)
    set_snap = capture_png ? extract_vein_snapshot(m, set_meas.path_nodes) : nothing

    png_payload = capture_png ? (
        layout   = layout,
        net      = m.net,
        arr_snap = arr_snap,
        set_snap = set_snap,
    ) : nothing

    return (
        seed        = seed,
        side        = side,
        r           = r_val,
        arrived     = true,
        no_arrival  = false,
        settle_ok   = settle_ok,
        elapsed_s   = time() - t_wall0,
        arrival     = arr_meas,
        settle      = set_meas,
        png_payload = png_payload,
    )
end

# ── Pre-registered statistical evaluation ────────────────────────────────────

function classify_snell_ci(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    if ci.lo > -SNELL_BAND_DEG && ci.hi < SNELL_BAND_DEG
        return "SNELL-CONSISTENT"
    elseif ci.lo > SNELL_BAND_DEG || ci.hi < -SNELL_BAND_DEG
        return "SNELL-INCONSISTENT"
    else
        return "INCONCLUSIVE"
    end
end

function evaluate_phase(runs::Vector, seeds::Vector{Int}, phase::Symbol)
    # Index runs by (seed, side, r)
    by_key = Dict{Tuple{Int,Symbol,Float64},Any}()
    for run in runs
        by_key[(run.seed, run.side, run.r)] = run
    end

    get_meas(run) = run.arrived ? getfield(run, phase) : nothing

    # Per-condition summaries
    cond_summaries = Dict{String,Any}()
    for S in SNELL_SIDES, R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        sub = [by_key[(s, S, R)] for s in seeds]
        arr = [get_meas(x) for x in sub if get_meas(x) !== nothing]
        n_total = length(sub)
        n_arr   = length(arr)
        n_noarr = n_total - n_arr
        n_thin  = count(m -> m.thin_crossing, arr)

        cond_summaries[key] = (
            side         = S,
            r            = R,
            n_total      = n_total,
            n_arrived    = n_arr,
            n_no_arrival = n_noarr,
            n_thin_crossing = n_thin,
            v1           = summary_stats([m.v1 for m in arr]),
            v2           = summary_stats([m.v2 for m in arr]),
            v_ratio      = summary_stats([m.v_ratio for m in arr]),
            θ1           = summary_stats([m.θ1 for m in arr]),
            θ2           = summary_stats([m.θ2 for m in arr]),
            R            = summary_stats([m.R for m in arr]),
            x_cross      = summary_stats([m.x_cross for m in arr]),
            x_F          = summary_stats([m.x_F for m in arr]),
            x_cross_minus_xF       = summary_stats([m.x_cross_minus_xF for m in arr]),
            x_cross_minus_straight = summary_stats([m.x_cross_minus_straight for m in arr]),
            trunk_gap    = summary_stats([m.trunk_gap for m in arr]),
        )
    end

    # 1. LAG GATE: paired per-seed ΔR = R(r=0.075) - R(r=0.15) for S = :A and :B
    gate_sides = Dict{String,Any}()
    pass_flags = Bool[]
    fail_flags = Bool[]
    for S in (:A, :B)
        diffs = Float64[]
        for s in seeds
            m_hi = get_meas(by_key[(s, S, 0.15)])
            m_lo = get_meas(by_key[(s, S, 0.075)])
            if m_hi !== nothing && m_lo !== nothing && isfinite(m_hi.R) && isfinite(m_lo.R)
                push!(diffs, m_lo.R - m_hi.R)
            end
        end
        ci = mean_t_ci(diffs)
        side_pass = isfinite(ci.lo) && isfinite(ci.hi) &&
                    (ci.lo > -GATE_BAND_DEG && ci.hi < GATE_BAND_DEG)
        side_fail = isfinite(ci.lo) && isfinite(ci.hi) &&
                    (ci.lo > 0.0 || ci.hi < 0.0) && (abs(ci.mean) >= GATE_BAND_DEG)
        push!(pass_flags, side_pass)
        push!(fail_flags, side_fail)
        gate_sides[String(S)] = (
            diffs     = diffs,
            ci        = ci,
            side_pass = side_pass,
            side_fail = side_fail,
        )
    end
    gate_verdict = if all(pass_flags)
        "GATE PASS"
    elseif any(fail_flags)
        "GATE FAIL"
    else
        "GATE INCONCLUSIVE"
    end

    # 2. SNELL TEST (primary R and secondary control-corrected R - R(:C))
    snell_primary   = Dict{String,Any}()
    snell_corrected = Dict{String,Any}()
    for S in (:A, :B), R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        raw_R = Float64[]
        corr_R = Float64[]
        for s in seeds
            m_s = get_meas(by_key[(s, S, R)])
            if m_s !== nothing && isfinite(m_s.R)
                push!(raw_R, m_s.R)
                m_c = get_meas(by_key[(s, :C, R)])
                if m_c !== nothing && isfinite(m_c.R)
                    push!(corr_R, m_s.R - m_c.R)
                end
            end
        end
        ci_raw  = mean_t_ci(raw_R)
        ci_corr = mean_t_ci(corr_R)
        snell_primary[key] = (
            side    = S,
            r       = R,
            ci      = ci_raw,
            verdict = classify_snell_ci(ci_raw),
        )
        snell_corrected[key] = (
            side    = S,
            r       = R,
            ci      = ci_corr,
            verdict = classify_snell_ci(ci_corr),
        )
    end

    # 3. CONTROL CHECK for S = :C (per r and pooled across both r)
    control = Dict{String,Any}()
    all_abs_dθ = Float64[]
    all_dx_str = Float64[]
    all_R_c    = Float64[]
    for R in SNELL_DECAYS
        abs_dθ = Float64[]
        dx_str = Float64[]
        Rs_c   = Float64[]
        for s in seeds
            m_c = get_meas(by_key[(s, :C, R)])
            m_c === nothing && continue
            isfinite(m_c.abs_dθ) && push!(abs_dθ, m_c.abs_dθ)
            isfinite(m_c.x_cross_minus_straight) && push!(dx_str, m_c.x_cross_minus_straight)
            isfinite(m_c.R) && push!(Rs_c, m_c.R)
        end
        append!(all_abs_dθ, abs_dθ)
        append!(all_dx_str, dx_str)
        append!(all_R_c, Rs_c)
        control["r$(R)"] = (
            r                      = R,
            abs_dθ_ci              = mean_t_ci(abs_dθ),
            x_cross_minus_150_ci   = mean_t_ci(dx_str),
            R_ci                   = mean_t_ci(Rs_c),
        )
    end
    control["pooled"] = (
        abs_dθ_ci            = mean_t_ci(all_abs_dθ),
        x_cross_minus_150_ci = mean_t_ci(all_dx_str),
        R_ci                 = mean_t_ci(all_R_c),
    )

    return (
        phase           = phase,
        conditions      = cond_summaries,
        lag_gate        = (sides = gate_sides, verdict = gate_verdict),
        snell_primary   = snell_primary,
        snell_corrected = snell_corrected,
        snell_interpreted = (gate_verdict == "GATE PASS"),
        control         = control,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_phase_markdown!(io::IO, eval_res, heading::AbstractString)
    println(io, "## $heading")
    println(io)

    println(io, "### Per-condition summary — median (mean ± sd)")
    println(io)
    println(io, "| Cond | Arrived | NO_ARRIVAL | THIN_CROSSING | v1 | v2 | v2/v1 | θ1 (°) | θ2 (°) | R (°) | x_cross | x_F | x_cross − x_F | x_cross − 150 | trunk gap |")
    println(io, "|---|---:|---:|---:|---|---|---|---|---|---|---|---|---|---|---|")
    for S in SNELL_SIDES, R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        c = eval_res.conditions[key]
        println(io,
            "| :$(S), r=$(R) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_thin_crossing) | " *
            "$(fmt_med_mean_sd(c.v1; digits = 3)) | $(fmt_med_mean_sd(c.v2; digits = 3)) | " *
            "$(fmt_med_mean_sd(c.v_ratio; digits = 3)) | $(fmt_med_mean_sd(c.θ1; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.θ2; digits = 2)) | $(fmt_med_mean_sd(c.R; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.x_cross; digits = 2)) | $(fmt_med_mean_sd(c.x_F; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.x_cross_minus_xF; digits = 2)) | $(fmt_med_mean_sd(c.x_cross_minus_straight; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.trunk_gap; digits = 2)) |"
        )
    end
    println(io)

    # 1. LAG GATE
    lg = eval_res.lag_gate
    println(io, "### 1. LAG GATE — **$(lg.verdict)**")
    println(io)
    println(io, "Paired per-seed ΔR = R(r = 0.075) − R(r = 0.15); two-sided 95% t-interval compared against (−$(GATE_BAND_DEG)°, +$(GATE_BAND_DEG)°).")
    println(io)
    println(io, "| Side | n pairs | mean ΔR [95% CI] (°) | inside (−5°, +5°) | excludes 0 & |mean| ≥ 5° |")
    println(io, "|---|---:|---|---:|---:|")
    for S in ("A", "B")
        sd = lg.sides[S]
        println(io, "| :$S | $(sd.ci.n) | $(fmt_ci(sd.ci; digits = 3)) | $(sd.side_pass) | $(sd.side_fail) |")
    end
    println(io)

    # 2. SNELL TEST
    interp_note = eval_res.snell_interpreted ?
        "LAG GATE PASSED — Snell test is interpreted." :
        "LAG GATE DID NOT PASS ($(lg.verdict)) — Snell test reported for record only, not interpreted as decisive."
    println(io, "### 2. SNELL TEST")
    println(io)
    println(io, interp_note)
    println(io)
    println(io, "| Condition | Primary mean R [95% CI] (°) | Primary verdict | Control-corrected mean (R − R_C) [95% CI] (°) | Secondary verdict |")
    println(io, "|---|---|---|---|---|")
    for S in (:A, :B), R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        sp = eval_res.snell_primary[key]
        sc = eval_res.snell_corrected[key]
        println(io,
            "| :$(S), r=$(R) | $(fmt_ci(sp.ci; digits = 3)) | **$(sp.verdict)** | " *
            "$(fmt_ci(sc.ci; digits = 3)) | $(sc.verdict) |"
        )
    end
    println(io)

    # 3. CONTROL CHECK
    println(io, "### 3. CONTROL CHECK (S = :C)")
    println(io)
    println(io, "| Subset | mean |θ1 − θ2| [95% CI] (°) | mean (x_cross − 150) [95% CI] (cells) | mean R [95% CI] (°) |")
    println(io, "|---|---|---|---|")
    for (label, k) in (("r = 0.15", "r0.15"), ("r = 0.075", "r0.075"), ("pooled", "pooled"))
        cc = eval_res.control[k]
        println(io,
            "| $label | $(fmt_ci(cc.abs_dθ_ci; digits = 3)) | " *
            "$(fmt_ci(cc.x_cross_minus_150_ci; digits = 3)) | $(fmt_ci(cc.R_ci; digits = 3)) |"
        )
    end
    println(io)
end

function write_pilot_markdown(
    out_path::AbstractString,
    seeds::Vector{Int},
    runs::Vector,
    arr_eval,
    set_eval,
    png_files::Vector{String},
)
    n_total = length(runs)
    n_arr   = count(r -> r.arrived, runs)
    n_noarr = count(r -> r.no_arrival, runs)
    n_thin_arr = count(r -> r.arrived && r.arrival.thin_crossing, runs)
    n_thin_set = count(r -> r.arrived && r.settle.thin_crossing, runs)

    open(out_path, "w") do io
        println(io, "# Snell Refraction Pilot (ADR-013 §§5–7)")
        println(io)
        println(io, "## Declared constants and pre-registered criteria")
        println(io)
        println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 6 `(side, r)` conditions; total runs = $n_total)")
        println(io, "- Layout: `snell_layout(k = $SNELL_K, w = $SNELL_W, side = S, x0 = $SNELL_X0, Δ = $SNELL_DELTA, fill1 = $SNELL_FILL1, W = $SNELL_W_GRID, H = $SNELL_H_GRID)`")
        println(io, "- Inoculum: `$(SNELL_INOCULUM)`, Target: `$(SNELL_TARGET)`, Boundary: `y = $(SNELL_BOUNDARY_Y)`, Straight crossing: `x = $(SNELL_STRAIGHT_X)`")
        println(io, "- Conditions: `side ∈ $(SNELL_SIDES)`, `r ∈ $(SNELL_DECAYS)`, `mode = :$(SNELL_MODE)`")
        println(io, "- Run protocol: `T_MAX = $T_MAX`, `SNAPSHOT_EVERY = $SNAPSHOT_EVERY`, `SETTLE_TIME = $SETTLE_TIME`")
        println(io, "- Speed windows: `v1` on `y < 150` from `max_y ≥ $SPEED_Y1_LO` to `≥ $SPEED_Y1_HI`; `v2` on `y > 150` from `max_y ≥ $SPEED_Y2_LO` to `≥ $SPEED_Y2_HI`")
        println(io, "- Angles & flags: `ANGLE_WINDOW = $ANGLE_WINDOW`, `THIN_CROSSING_WINDOW = $THIN_CROSSING_WINDOW`, `THIN_CROSSING_REL = $THIN_CROSSING_REL`, `TRUNK_GAP_REL = $TRUNK_GAP_REL`")
        println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`, `GATE_BAND_DEG = $(GATE_BAND_DEG)°`, `SNELL_BAND_DEG = $(SNELL_BAND_DEG)°`):")
        println(io, "  - **LAG GATE**: `GATE PASS` if 95% t-CI of paired `ΔR = R(0.075) − R(0.15)` lies inside `(−5°, +5°)` for both `:A` and `:B`; `GATE FAIL` if for `:A` or `:B` CI excludes 0 and `|mean ΔR| ≥ 5°`; else `GATE INCONCLUSIVE`.")
        println(io, "  - **SNELL TEST**: `SNELL-CONSISTENT` if 95% t-CI of mean `R` lies inside `(−5°, +5°)`; `SNELL-INCONSISTENT` if entirely outside `[−5°, +5°]`; else `INCONCLUSIVE`. Interpreted only if `GATE PASS`.")
        println(io, "  - **CONTROL CHECK**: for `:C`, mean `|θ1 − θ2|` and mean `x_cross − 150` with 95% CIs.")
        println(io)

        println(io, "## Overall run counts")
        println(io)
        println(io, "- Total runs: **$n_total**")
        println(io, "- Arrived: **$n_arr**")
        println(io, "- `NO_ARRIVAL`: **$n_noarr**")
        println(io, "- `THIN_CROSSING` at arrival: **$n_thin_arr** / $n_arr (not excluded)")
        println(io, "- `THIN_CROSSING` after settle: **$n_thin_set** / $n_arr (not excluded)")
        println(io)

        write_phase_markdown!(io, arr_eval, "Primary results — At arrival")
        write_phase_markdown!(io, set_eval, "Secondary results — After settle (+$(SETTLE_TIME) tu)")

        if !isempty(png_files)
            println(io, "## Diagnostic PNGs")
            println(io)
            for pf in png_files
                println(io, "- `$(basename(pf))`")
            end
            println(io)
        end
    end
    return out_path
end

# ── Main ─────────────────────────────────────────────────────────────────────

function main()
    cfg = parse_args(ARGS)
    mkpath(cfg.out_dir)

    if Threads.nthreads() > 1
        BLAS.set_num_threads(1)
    end

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)

    region1 = BitMatrix([j < Int(SNELL_BOUNDARY_Y) for _ in 1:SNELL_W_GRID, j in 1:SNELL_H_GRID])
    region2 = BitMatrix([j > Int(SNELL_BOUNDARY_Y) for _ in 1:SNELL_W_GRID, j in 1:SNELL_H_GRID])

    jobs = Tuple{Int,Symbol,Float64}[]
    for seed in seeds, S in SNELL_SIDES, R in SNELL_DECAYS
        push!(jobs, (seed, S, R))
    end
    total_runs = length(jobs)
    runs = Vector{Any}(undef, total_runs)
    png_records = Vector{Any}(undef, total_runs)
    fill!(png_records, nothing)

    io_lock = ReentrantLock()
    done_count = Threads.Atomic{Int}(0)
    t_all0 = time()

    Threads.@threads :dynamic for idx in 1:total_runs
        seed, S, R = jobs[idx]
        do_png = (seed == png_seed)
        res = run_single_snell(seed, S, R, region1, region2; capture_png = do_png)

        if do_png && res.arrived && res.png_payload !== nothing
            png_records[idx] = (
                seed        = seed,
                side        = S,
                r           = R,
                png_payload = res.png_payload,
                arrival     = res.arrival,
                settle      = res.settle,
            )
        end

        runs[idx] = (
            seed       = res.seed,
            side       = res.side,
            r          = res.r,
            arrived    = res.arrived,
            no_arrival = res.no_arrival,
            settle_ok  = res.settle_ok,
            elapsed_s  = res.elapsed_s,
            arrival    = res.arrival,
            settle     = res.settle,
        )

        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            if res.arrived
                @printf(
                    "[%3d/%3d] seed=%2d side=:%s r=%.3f | t=%.1f v1=%.2f v2=%.2f θ1=%.1f° θ2=%.1f° R=%.1f° xc=%.1f xF=%.1f thin=%s (%.1fs)\n",
                    k_done, total_runs, seed, String(S), R,
                    res.arrival.t, res.arrival.v1, res.arrival.v2,
                    res.arrival.θ1, res.arrival.θ2, res.arrival.R,
                    res.arrival.x_cross, res.arrival.x_F,
                    res.arrival.thin_crossing ? "Y" : "N",
                    res.elapsed_s,
                )
            else
                @printf(
                    "[%3d/%3d] seed=%2d side=:%s r=%.3f | NO_ARRIVAL (%.1fs)\n",
                    k_done, total_runs, seed, String(S), R, res.elapsed_s,
                )
            end
            flush(stdout)
        end
    end

    png_files = String[]
    for rec in png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_r%g.png", rec.seed, String(rec.side), rec.r)
        png_path = joinpath(cfg.out_dir, png_name)
        save_condition_png(
            png_path, rec.seed, rec.side, rec.r,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.arr_snap, rec.arrival,
            rec.png_payload.set_snap, rec.settle,
        )
        push!(png_files, png_path)
    end

    arr_eval = evaluate_phase(runs, seeds, :arrival)
    set_eval = evaluate_phase(runs, seeds, :settle)

    md_path   = joinpath(cfg.out_dir, "pilot.md")
    json_path = joinpath(cfg.out_dir, "pilot.json")

    write_pilot_markdown(md_path, seeds, runs, arr_eval, set_eval, png_files)

    # Strip path_nodes from per-run JSON records to keep pilot.json clean and compact
    clean_meas(m) = m === nothing ? nothing : (
        t                      = m.t,
        area                   = m.area,
        target_node            = m.target_node,
        path_length            = m.path_length,
        path_res               = m.path_res,
        max_D                  = m.max_D,
        v1                     = m.v1,
        v2                     = m.v2,
        v_ratio                = m.v_ratio,
        θ1                     = m.θ1,
        θ2                     = m.θ2,
        abs_dθ                 = m.abs_dθ,
        R                      = m.R,
        x_cross                = m.x_cross,
        x_F                    = m.x_F,
        x_cross_minus_xF       = m.x_cross_minus_xF,
        x_cross_minus_straight = m.x_cross_minus_straight,
        thin_crossing          = m.thin_crossing,
        trunk_gap              = m.trunk_gap,
    )

    payload = Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds"                => seeds,
            "k"                    => SNELL_K,
            "w"                    => SNELL_W,
            "fill1"                => SNELL_FILL1,
            "W"                    => SNELL_W_GRID,
            "H"                    => SNELL_H_GRID,
            "x0"                   => SNELL_X0,
            "delta"                => SNELL_DELTA,
            "inoculum"             => SNELL_INOCULUM,
            "target"               => SNELL_TARGET,
            "boundary_y"           => SNELL_BOUNDARY_Y,
            "straight_x"           => SNELL_STRAIGHT_X,
            "sides"                => SNELL_SIDES,
            "decays"               => SNELL_DECAYS,
            "mode"                 => SNELL_MODE,
            "T_MAX"                => T_MAX,
            "SNAPSHOT_EVERY"       => SNAPSHOT_EVERY,
            "SETTLE_TIME"          => SETTLE_TIME,
            "SPEED_Y1_LO"          => SPEED_Y1_LO,
            "SPEED_Y1_HI"          => SPEED_Y1_HI,
            "SPEED_Y2_LO"          => SPEED_Y2_LO,
            "SPEED_Y2_HI"          => SPEED_Y2_HI,
            "ANGLE_WINDOW"         => ANGLE_WINDOW,
            "THIN_CROSSING_WINDOW" => THIN_CROSSING_WINDOW,
            "THIN_CROSSING_REL"    => THIN_CROSSING_REL,
            "TRUNK_GAP_REL"        => TRUNK_GAP_REL,
            "CI_LEVEL"             => CI_LEVEL,
            "GATE_BAND_DEG"        => GATE_BAND_DEG,
            "SNELL_BAND_DEG"       => SNELL_BAND_DEG,
        ),
        "counts" => Dict{String,Any}(
            "total_runs"              => length(runs),
            "arrived"                 => count(r -> r.arrived, runs),
            "no_arrival"              => count(r -> r.no_arrival, runs),
            "thin_crossing_arrival"   => count(r -> r.arrived && r.arrival.thin_crossing, runs),
            "thin_crossing_settle"    => count(r -> r.arrived && r.settle.thin_crossing, runs),
        ),
        "elapsed_total_s" => time() - t_all0,
        "arrival_eval"    => arr_eval,
        "settle_eval"     => set_eval,
        "png_files"       => [basename(pf) for pf in png_files],
        "runs" => [
            Dict{String,Any}(
                "seed"       => r.seed,
                "side"       => r.side,
                "r"          => r.r,
                "arrived"    => r.arrived,
                "no_arrival" => r.no_arrival,
                "settle_ok"  => r.settle_ok,
                "elapsed_s"  => r.elapsed_s,
                "arrival"    => clean_meas(r.arrival),
                "settle"     => clean_meas(r.settle),
            )
            for r in runs
        ],
    )

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end

    @printf(
        "\nDone in %.1fs. Arrival LAG GATE: %s | Settle LAG GATE: %s\nOutputs: %s, %s (%d PNGs)\n",
        time() - t_all0, arr_eval.lag_gate.verdict, set_eval.lag_gate.verdict,
        md_path, json_path, length(png_files),
    )
end

main()
