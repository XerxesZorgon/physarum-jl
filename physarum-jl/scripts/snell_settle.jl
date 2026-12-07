# scripts/snell_settle.jl
#
# Task 091 (ADR-013, Milestone M16): Long settle (200 tu) — does post-food
# vein remodelling straighten the path to x ≈ 150 or retain the search history?
#
# Paired design across search mode ∈ {:flux, :uniform} and side ∈ {:A, :B, :C}
# on snell_layout(k = 2.0, w = 4.0, side = S) with r = 0.15, followed by a
# 200-tu :flux settle phase (body fixed, target node sole sink).
#
# Writes settle.md, settle.json, 6 four-panel seed-1 PNGs, and xcross_vs_time.png
# into the output directory (default results/snell_settle/).
#
# Usage:
#   julia -t auto --project scripts/snell_settle.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS         = 20
const DEFAULT_FIRST_SEED      = 1
const DEFAULT_OUT_DIR         = joinpath("results", "snell_settle")

const SNELL_K                 = 2.0
const SNELL_W                 = 4.0
const SNELL_FILL1             = 308.0
const SNELL_R                 = FrontVeinParams().r  # 0.15
const SNELL_W_GRID            = 300
const SNELL_H_GRID            = 300
const SNELL_X0                = 80
const SNELL_DELTA             = 140
const SNELL_INOCULUM          = (80.0, 50.0)
const SNELL_TARGET            = (220.0, 250.0)
const SNELL_BOUNDARY_Y        = 150.0
const SNELL_STRAIGHT_X        = 150.0
const STRAIGHT_DIST           = hypot(SNELL_TARGET[1] - SNELL_INOCULUM[1],
                                      SNELL_TARGET[2] - SNELL_INOCULUM[2])  # 244.1311123...

const SNELL_MODES             = (:flux, :uniform)
const SNELL_SIDES             = (:A, :B, :C)
const X_F_NOMINAL             = Dict{Symbol,Float64}(
    :A => 118.1840984564,
    :B => 181.8159015436,
    :C => 150.0,
)

const T_MAX                   = 1500.0
const SNAPSHOT_EVERY          = 2.0
const SPEED_Y1_LO             = 100
const SPEED_Y1_HI             = 145
const SPEED_Y2_LO             = 155
const SPEED_Y2_HI             = 230

const ANGLE_WINDOW            = 30.0
const THIN_CROSSING_WINDOW    = 30.0
const THIN_CROSSING_REL       = THICK_REL  # 0.1
const TRUNK_GAP_REL           = THICK_REL  # 0.1

const SETTLE_LONG_DURATION    = 200.0
const CHECKPOINT_TIMES        = (0.0, 20.0, 50.0, 100.0, 200.0)
const TRAJ_EVERY              = 10.0
const TRAJ_TIMES              = Tuple(0.0:TRAJ_EVERY:SETTLE_LONG_DURATION)
const PNG_CHECKPOINT_TIMES    = (0.0, 20.0, 100.0, 200.0)

# Pre-registered criteria constants
const CI_LEVEL                = 0.95
const PRIMARY_CHECKPOINT      = 200.0
const SECONDARY_CHECKPOINT    = 100.0
const STRAIGHT_LO             = 140.0
const STRAIGHT_HI             = 160.0
const HISTORY_BAND_CELLS      = 10.0
const CONVERGED_MAX_MED_DIFF  = 2.0

# Plotting constants (seed-1 PNGs matching snell_pilot.jl + trajectory plot)
const DRAW_MIN_REL_D          = 1e-3
const FALLBACK_DREF           = 1.0
const VEIN_CMAP               = :inferno
const THIN_VEIN_LINEWIDTH     = 2.2
const THICK_VEIN_LINEWIDTH    = 3.8
const THICK_VEIN_MIN_WIDTH    = 1.4
const MAIN_VEIN_LINEWIDTH     = 2.4
const HAB_EMPTY_COLOR         = RGBf(0.15, 0.16, 0.20)
const BODY_COLOR              = RGBf(0.46, 0.48, 0.53)
const MAIN_VEIN_COLOR         = RGBf(0.05, 0.92, 0.98)
const BOUNDARY_COLOR          = RGBf(0.95, 0.95, 0.95)
const FERMAT_RAY_COLOR        = RGBAf(1.0, 0.85, 0.2, 0.80)
const INOC_COLOR              = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR            = RGBf(1.00, 0.84, 0.10)

const SIDE_COLORS             = Dict{Symbol,RGBf}(
    :A => RGBf(0.85, 0.25, 0.20),
    :B => RGBf(0.18, 0.48, 0.85),
    :C => RGBf(0.30, 0.30, 0.32),
)

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia -t auto --project scripts/snell_settle.jl [--seeds N] [--first-seed K] [--out DIR]")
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

# ── Statistical, JSON & formatting helpers ───────────────────────────────────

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

function fmt_med_mean_sd(st; digits::Int = 2)::String
    st.n == 0 && return "NaN"
    return "$(fmt_f(st.median; digits = digits)) ($(fmt_f(st.mean; digits = digits)) ± $(fmt_f(st.sd; digits = digits)))"
end

function fmt_ci(ci; digits::Int = 2)::String
    if ci.n == 0
        return "n=0"
    elseif !isfinite(ci.lo) || !isfinite(ci.hi)
        return "$(fmt_f(ci.mean; digits = digits)) [CI n=$(ci.n)]"
    end
    return "$(fmt_f(ci.mean; digits = digits)) [$(fmt_f(ci.lo; digits = digits)), $(fmt_f(ci.hi; digits = digits))] (n=$(ci.n))"
end

cp_key(t_cp::Float64)::String = t_cp == 0.0 ? "t0" : "t$(round(Int, t_cp))"
cp_label(t_cp::Float64)::String = t_cp == 0.0 ? "arrival (0)" : "settle $(round(Int, t_cp))"

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(t::Tuple) = [_json_clean(x) for x in t]
_json_clean(nt::NamedTuple) = Dict{String,Any}(string(k) => _json_clean(v) for (k, v) in pairs(nt))
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(s::Symbol) = String(s)
_json_clean(x) = x

# ── Network, snapshot & measurement helpers (copied from snell_pilot.jl) ─────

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
    x_F_nom::Float64,
    t_settle::Float64,
)
    net = m.net
    lr = least_resistance_path(net, m.D, m.active, net.inoc_node, target_node)
    path_xy = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in lr.nodes]

    x_cross = crossing_x(path_xy, SNELL_BOUNDARY_Y)
    θ1, θ2 = side_angles(path_xy, SNELL_BOUNDARY_Y; window = ANGLE_WINDOW)
    dx_F = x_cross - x_F_nom
    abs_dx_F = abs(dx_F)
    path_ratio = lr.length / STRAIGHT_DIST
    thin_crossing = check_thin_crossing(net, m.D, m.active, lr.nodes)
    valid_v = isfinite(v1) && v1 > 0.0 && isfinite(v2) && v2 > 0.0

    return (
        t_sim         = m.t,
        t_settle      = t_settle,
        area          = count(m.body),
        target_node   = target_node,
        path_nodes    = lr.nodes,
        path_length   = lr.length,
        path_ratio    = path_ratio,
        path_res      = lr.resistance,
        max_D         = max_active_D(m.D, m.active),
        v1            = v1,
        v2            = v2,
        v_ratio       = valid_v ? (v2 / v1) : NaN,
        θ1            = θ1,
        θ2            = θ2,
        x_cross       = x_cross,
        x_F_nominal   = x_F_nom,
        dx_F          = dx_F,
        abs_dx_F      = abs_dx_F,
        thin_crossing = thin_crossing,
    )
end

function quick_xcross(m::FVModel, target_node::Int)::Float64
    net = m.net
    lr = least_resistance_path(net, m.D, m.active, net.inoc_node, target_node)
    length(lr.nodes) < 2 && return NaN
    path_xy = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in lr.nodes]
    return crossing_x(path_xy, SNELL_BOUNDARY_Y)
end

# ── Plotting helpers ─────────────────────────────────────────────────────────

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

function draw_settle_panel!(
    ax::Axis,
    layout::FVLayout,
    net::FVNetwork,
    snap,
    d_ref::Float64,
    x_F_nom::Float64,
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

    # Nominal Fermat ray
    lines!(ax,
           Float32[SNELL_INOCULUM[1], x_F_nom, SNELL_TARGET[1]],
           Float32[SNELL_INOCULUM[2], SNELL_BOUNDARY_Y, SNELL_TARGET[2]];
           color = FERMAT_RAY_COLOR, linestyle = :dot, linewidth = 1.8)

    # Main vein (least-resistance path)
    if length(snap.path_nodes) >= 2
        mxs = Float32[net.xs[u] for u in snap.path_nodes]
        mys = Float32[net.ys[u] for u in snap.path_nodes]
        lines!(ax, mxs, mys; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    end

    scatter!(ax, [Float32(SNELL_INOCULUM[1])], [Float32(SNELL_INOCULUM[2])];
             marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 8.0)
    scatter!(ax, [Float32(SNELL_TARGET[1])], [Float32(SNELL_TARGET[2])];
             marker = :star5, color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 10.5)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_four_panel_png(
    out_path::AbstractString,
    seed::Int,
    mode::Symbol,
    side::Symbol,
    layout::FVLayout,
    net::FVNetwork,
    snaps::Dict{Float64,Any},
    cps::Dict{Float64,Any},
    x_F_nom::Float64,
)
    d_ref = FALLBACK_DREF
    for t_cp in PNG_CHECKPOINT_TIMES
        sn = get(snaps, t_cp, nothing)
        sn !== nothing && (d_ref = max(d_ref, sn.d_max))
    end

    fig = Figure(size = (1040, 960))
    arr_m = get(cps, 0.0, nothing)
    t_arr_str = arr_m === nothing ? "NaN" : @sprintf("%.1f", arr_m.t_sim)
    supertitle = @sprintf(
        "Long settle — seed %d, search :%s, side :%s (arrival t=%s, nominal xF=%.2f)",
        seed, String(mode), String(side), t_arr_str, x_F_nom,
    )
    Label(fig[0, 1:2], supertitle; fontsize = 16, font = :bold)

    positions = ((1, 1), (1, 2), (2, 1), (2, 2))
    for (idx, t_cp) in enumerate(PNG_CHECKPOINT_TIMES)
        r_idx, c_idx = positions[idx]
        sn = get(snaps, t_cp, nothing)
        mm = get(cps, t_cp, nothing)
        ttl = if mm !== nothing
            @sprintf("%s: xc=%.1f, ratio=%.3f, θ=(%.1f°, %.1f°)%s",
                     cp_label(t_cp), mm.x_cross, mm.path_ratio, mm.θ1, mm.θ2,
                     mm.thin_crossing ? " [thin]" : "")
        else
            "$(cp_label(t_cp)): unavailable"
        end
        ax = Axis(fig[r_idx, c_idx];
                  title = ttl,
                  titlesize = 12,
                  aspect = DataAspect(),
                  xlabel = r_idx == 2 ? "x (cells)" : "",
                  ylabel = c_idx == 1 ? "y (cells)" : "",
                  backgroundcolor = HAB_EMPTY_COLOR)
        if sn !== nothing
            draw_settle_panel!(ax, layout, net, sn, d_ref, x_F_nom)
        else
            xlims!(ax, 0.5, Float64(SNELL_W_GRID) + 0.5)
            ylims!(ax, 0.5, Float64(SNELL_H_GRID) + 0.5)
        end
    end

    Colorbar(fig[1:2, 3]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[3, 1:2],
          "Cyan: least-resistance main vein | White dashed: y=150 | Gold dotted: nominal Fermat ray | Circle: inoculum | Star: target";
          fontsize = 11, color = :gray30)
    save(out_path, fig)
    return out_path
end

function save_trajectory_png(
    out_path::AbstractString,
    runs::Vector,
    seeds::Vector{Int},
)
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}()
    for r in runs
        by_key[(r.seed, r.mode, r.side)] = r
    end

    ts = collect(TRAJ_TIMES)
    fig = Figure(size = (1120, 480))
    Label(fig[0, 1:2], "Main-vein boundary crossing x_cross during 200-tu settle (mean ± 95% t-CI)";
          fontsize = 15, font = :bold)

    legend_handles = Any[]
    legend_labels  = String[]

    for (col, M) in enumerate(SNELL_MODES)
        ax = Axis(fig[1, col];
                  title = "Search mode :$(M) (N = $(length(seeds)))",
                  xlabel = "Settle time (tu)",
                  ylabel = col == 1 ? "x_cross at y = 150 (cells)" : "")

        # Horizontal reference lines: 150, 118.18, 181.82
        h_str = hlines!(ax, [SNELL_STRAIGHT_X]; color = RGBf(0.45, 0.45, 0.45), linestyle = :dash, linewidth = 1.4)
        h_fa  = hlines!(ax, [X_F_NOMINAL[:A]];  color = SIDE_COLORS[:A], linestyle = :dot, linewidth = 1.4)
        h_fb  = hlines!(ax, [X_F_NOMINAL[:B]];  color = SIDE_COLORS[:B], linestyle = :dot, linewidth = 1.4)

        for S in SNELL_SIDES
            means = Float64[]
            los   = Float64[]
            his   = Float64[]
            for ti in eachindex(ts)
                vals = Float64[]
                for s in seeds
                    r = by_key[(s, M, S)]
                    if r.arrived && r.traj_xcross !== nothing
                        v = r.traj_xcross[ti]
                        isfinite(v) && push!(vals, v)
                    end
                end
                ci = mean_t_ci(vals)
                push!(means, ci.mean)
                push!(los, ci.lo)
                push!(his, ci.hi)
            end

            col_s = SIDE_COLORS[S]
            if all(isfinite, los) && all(isfinite, his)
                band!(ax, ts, los, his; color = RGBAf(col_s.r, col_s.g, col_s.b, 0.18))
            end
            ln = lines!(ax, ts, means; color = col_s, linewidth = 2.4)
            if col == 1
                push!(legend_handles, ln)
                push!(legend_labels, "Side :$(S)")
            end
        end

        if col == 1
            push!(legend_handles, h_str, h_fa, h_fb)
            push!(legend_labels, "Straight (150.0)", "Fermat :A (118.18)", "Fermat :B (181.82)")
        end

        xlims!(ax, 0.0, SETTLE_LONG_DURATION)
        ylims!(ax, 60.0, 270.0)
    end

    Legend(fig[2, 1:2], legend_handles, legend_labels;
           orientation = :horizontal, framevisible = false, nbanks = 1)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_settle(
    seed::Int,
    mode::Symbol,
    side::Symbol,
    layout::FVLayout,
    fill_field::Matrix{Float64},
    x_F_nom::Float64,
    region1::BitMatrix,
    region2::BitMatrix;
    capture_png::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, mode = mode,
        fill = fill_field, r = SNELL_R,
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

    if !arrived
        return (
            seed          = seed,
            mode          = mode,
            side          = side,
            arrived       = false,
            no_arrival    = true,
            settle_ok     = false,
            settle_failed = false,
            settle_steps  = 0,
            elapsed_s     = time() - t_wall0,
            checkpoints   = Dict{Float64,Any}(),
            traj_xcross   = nothing,
            png_payload   = nothing,
        )
    end

    if snap_y230 === nothing && body_max_y(m.body) >= SPEED_Y2_HI
        snap_y230 = (t = m.t, body = copy(m.body))
    end

    v1 = (snap_y100 !== nothing && snap_y145 !== nothing && snap_y145.t > snap_y100.t) ?
        region_front_speed(snap_y100.body, snap_y145.body, layout.habitat, region1, snap_y145.t - snap_y100.t) :
        NaN
    v2 = (snap_y155 !== nothing && snap_y230 !== nothing && snap_y230.t > snap_y155.t) ?
        region_front_speed(snap_y155.body, snap_y230.body, layout.habitat, region2, snap_y230.t - snap_y155.t) :
        NaN

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)

    # Map settle step counts to checkpoint times and 10-tu trajectory indices
    cp_step_to_time = Dict{Int,Float64}()
    for t_cp in CHECKPOINT_TIMES
        t_cp > 0.0 && (cp_step_to_time[round(Int, t_cp / p.dt)] = t_cp)
    end
    traj_step_to_idx = Dict{Int,Int}()
    for (ti, t_tr) in enumerate(TRAJ_TIMES)
        t_tr > 0.0 && (traj_step_to_idx[round(Int, t_tr / p.dt)] = ti)
    end

    checkpoints = Dict{Float64,Any}()
    png_snaps   = Dict{Float64,Any}()
    traj_xcross = fill(NaN, length(TRAJ_TIMES))

    # Arrival checkpoint (t_settle = 0.0)
    m0 = measure_state(m, active_target, v1, v2, x_F_nom, 0.0)
    checkpoints[0.0] = m0
    traj_xcross[1] = m0.x_cross
    if capture_png
        png_snaps[0.0] = extract_vein_snapshot(m, m0.path_nodes)
    end

    settle_ok, steps_done = run_settle_phase!(
        m, active_target;
        duration = SETTLE_LONG_DURATION,
        on_step = (ms, s) -> begin
            if haskey(cp_step_to_time, s)
                t_cp = cp_step_to_time[s]
                mc = measure_state(ms, active_target, v1, v2, x_F_nom, t_cp)
                checkpoints[t_cp] = mc
                if haskey(traj_step_to_idx, s)
                    traj_xcross[traj_step_to_idx[s]] = mc.x_cross
                end
                if capture_png && (t_cp in PNG_CHECKPOINT_TIMES)
                    png_snaps[t_cp] = extract_vein_snapshot(ms, mc.path_nodes)
                end
            elseif haskey(traj_step_to_idx, s)
                traj_xcross[traj_step_to_idx[s]] = quick_xcross(ms, active_target)
            end
        end,
    )

    png_payload = capture_png ? (
        layout = layout,
        net    = m.net,
        snaps  = png_snaps,
    ) : nothing

    return (
        seed          = seed,
        mode          = mode,
        side          = side,
        arrived       = true,
        no_arrival    = false,
        settle_ok     = settle_ok,
        settle_failed = !settle_ok,
        settle_steps  = steps_done,
        elapsed_s     = time() - t_wall0,
        checkpoints   = checkpoints,
        traj_xcross   = traj_xcross,
        png_payload   = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function classify_straightening(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    if ci.lo >= STRAIGHT_LO && ci.hi <= STRAIGHT_HI
        return "SUPPORTED"
    elseif ci.hi < STRAIGHT_LO || ci.lo > STRAIGHT_HI
        return "REFUTED"
    else
        return "INCONCLUSIVE"
    end
end

function classify_history(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    if (ci.lo > 0.0 || ci.hi < 0.0) && abs(ci.mean) >= HISTORY_BAND_CELLS
        return "RETAINED"
    elseif ci.lo > -HISTORY_BAND_CELLS && ci.hi < HISTORY_BAND_CELLS
        return "NO DETECTABLE EFFECT"
    else
        return "INCONCLUSIVE"
    end
end

function evaluate_verdicts_at(by_key, seeds::Vector{Int}, t_cp::Float64)
    straightening = Dict{String,Any}()
    history       = Dict{String,Any}()

    for M in SNELL_MODES
        for S in SNELL_SIDES
            xs = Float64[]
            for s in seeds
                r = by_key[(s, M, S)]
                m = get(r.checkpoints, t_cp, nothing)
                if m !== nothing && isfinite(m.x_cross)
                    push!(xs, m.x_cross)
                end
            end
            ci = mean_t_ci(xs)
            straightening["$(M)_$(S)"] = (
                mode    = M,
                side    = S,
                ci      = ci,
                verdict = classify_straightening(ci),
            )
        end

        for S in (:A, :B)
            diffs = Float64[]
            for s in seeds
                ms = get(by_key[(s, M, S)].checkpoints, t_cp, nothing)
                mc = get(by_key[(s, M, :C)].checkpoints, t_cp, nothing)
                if ms !== nothing && mc !== nothing && isfinite(ms.x_cross) && isfinite(mc.x_cross)
                    push!(diffs, ms.x_cross - mc.x_cross)
                end
            end
            ci = mean_t_ci(diffs)
            history["$(M)_$(S)"] = (
                mode    = M,
                side    = S,
                ci      = ci,
                verdict = classify_history(ci),
            )
        end
    end

    return (
        t_cp          = t_cp,
        straightening = straightening,
        history       = history,
    )
end

function evaluate_all(runs::Vector, seeds::Vector{Int})
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}()
    for r in runs
        by_key[(r.seed, r.mode, r.side)] = r
    end

    # Per-condition checkpoint summaries, drift, and convergence
    conditions = Dict{String,Any}()
    converged  = Dict{String,Any}()
    drift      = Dict{String,Any}()

    for M in SNELL_MODES, S in SNELL_SIDES
        key = "$(M)_$(S)"
        sub = [by_key[(s, M, S)] for s in seeds]
        n_total = length(sub)
        n_arr   = count(r -> r.arrived, sub)
        n_noarr = count(r -> r.no_arrival, sub)
        n_fail  = count(r -> r.settle_failed, sub)

        cp_stats = Dict{String,Any}()
        for t_cp in CHECKPOINT_TIMES
            ms = [get(r.checkpoints, t_cp, nothing) for r in sub]
            ms = [m for m in ms if m !== nothing]
            cp_stats[cp_key(t_cp)] = (
                t_settle      = t_cp,
                n_avail       = length(ms),
                n_thin        = count(m -> m.thin_crossing, ms),
                x_cross       = summary_stats([m.x_cross for m in ms]),
                x_cross_ci    = mean_t_ci([m.x_cross for m in ms]),
                dx_F          = summary_stats([m.dx_F for m in ms]),
                abs_dx_F      = summary_stats([m.abs_dx_F for m in ms]),
                path_ratio    = summary_stats([m.path_ratio for m in ms]),
                θ1            = summary_stats([m.θ1 for m in ms]),
                θ2            = summary_stats([m.θ2 for m in ms]),
            )
        end

        # Drift = x_cross(200) - x_cross(0)
        drifts = Float64[]
        # Convergence = |x_cross(200) - x_cross(100)|
        conv_diffs = Float64[]
        for r in sub
            m0   = get(r.checkpoints, 0.0, nothing)
            m100 = get(r.checkpoints, 100.0, nothing)
            m200 = get(r.checkpoints, 200.0, nothing)
            if m0 !== nothing && m200 !== nothing && isfinite(m0.x_cross) && isfinite(m200.x_cross)
                push!(drifts, m200.x_cross - m0.x_cross)
            end
            if m100 !== nothing && m200 !== nothing && isfinite(m100.x_cross) && isfinite(m200.x_cross)
                push!(conv_diffs, abs(m200.x_cross - m100.x_cross))
            end
        end
        drift_st = summary_stats(drifts)
        drift_ci = mean_t_ci(drifts)
        conv_st  = summary_stats(conv_diffs)
        is_conv  = isfinite(conv_st.median) && conv_st.median <= CONVERGED_MAX_MED_DIFF

        drift[key] = (mode = M, side = S, stats = drift_st, ci = drift_ci)
        converged[key] = (
            mode           = M,
            side           = S,
            abs_diff_stats = conv_st,
            converged      = is_conv,
            verdict        = is_conv ? "YES" : "NO",
        )
        conditions[key] = (
            mode            = M,
            side            = S,
            n_total         = n_total,
            n_arrived       = n_arr,
            n_no_arrival    = n_noarr,
            n_settle_failed = n_fail,
            checkpoints     = cp_stats,
        )
    end

    verdicts_200 = evaluate_verdicts_at(by_key, seeds, PRIMARY_CHECKPOINT)
    verdicts_100 = evaluate_verdicts_at(by_key, seeds, SECONDARY_CHECKPOINT)

    return (
        conditions   = conditions,
        drift        = drift,
        converged    = converged,
        verdicts_200 = verdicts_200,
        verdicts_100 = verdicts_100,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_verdicts_section!(io::IO, v_res, heading::AbstractString)
    println(io, "## $heading")
    println(io)

    println(io, "### 1. STRAIGHTENING (95% t-CI of mean x_cross vs [$(STRAIGHT_LO), $(STRAIGHT_HI)])")
    println(io)
    println(io, "| Mode | Side | mean x_cross [95% CI] (cells) | Verdict |")
    println(io, "|---|---|---|---|")
    for M in SNELL_MODES, S in SNELL_SIDES
        r = v_res.straightening["$(M)_$(S)"]
        println(io, "| :$(M) | :$(S) | $(fmt_ci(r.ci; digits = 2)) | **$(r.verdict)** |")
    end
    println(io)

    println(io, "### 2. HISTORY (paired Δ = x_cross(S) − x_cross(:C); band ±$(HISTORY_BAND_CELLS) cells)")
    println(io)
    println(io, "| Mode | Side | mean Δ(S − C) [95% CI] (cells) | Verdict |")
    println(io, "|---|---|---|---|")
    for M in SNELL_MODES, S in (:A, :B)
        r = v_res.history["$(M)_$(S)"]
        println(io, "| :$(M) | :$(S) | $(fmt_ci(r.ci; digits = 2)) | **$(r.verdict)** |")
    end
    println(io)
end

function write_settle_markdown(
    out_path::AbstractString,
    seeds::Vector{Int},
    runs::Vector,
    eval_res,
    png_files::Vector{String},
    traj_png::String,
    elapsed_total::Float64,
)
    n_total = length(runs)
    n_arr   = count(r -> r.arrived, runs)
    n_noarr = count(r -> r.no_arrival, runs)
    n_fail  = count(r -> r.settle_failed, runs)

    open(out_path, "w") do io
        println(io, "# Snell Long-Settle Experiment (Task 091)")
        println(io)
        println(io, "## Declared constants and pre-registered criteria")
        println(io)
        println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 6 `(mode, side)` conditions; total runs = $n_total)")
        println(io, "- Search conditions: `mode ∈ $(SNELL_MODES)`, `side ∈ $(SNELL_SIDES)`, `r = $SNELL_R`, `T_MAX = $T_MAX` (no wall stop)")
        println(io, "- Layout: `snell_layout(k = $SNELL_K, w = $SNELL_W, side = S, x0 = $SNELL_X0, Δ = $SNELL_DELTA, fill1 = $SNELL_FILL1, W = $SNELL_W_GRID, H = $SNELL_H_GRID)`")
        println(io, "- Inoculum: `$(SNELL_INOCULUM)`, Target: `$(SNELL_TARGET)`, Boundary: `y = $(SNELL_BOUNDARY_Y)`, Straight distance: `$(round(STRAIGHT_DIST; digits = 7))`")
        println(io, "- Nominal Fermat crossings `x_F_nominal`: `:A => $(X_F_NOMINAL[:A])`, `:B => $(X_F_NOMINAL[:B])`, `:C => $(X_F_NOMINAL[:C])`")
        println(io, "- Settle phase: `run_settle_phase!` (`:flux`, body fixed, target sole sink) for `$(SETTLE_LONG_DURATION)` tu")
        println(io, "- Checkpoints: `$(CHECKPOINT_TIMES)` tu; 10-tu trajectory: `0:10:200` tu")
        println(io, "- Angles & flags: `ANGLE_WINDOW = $ANGLE_WINDOW`, `THIN_CROSSING_WINDOW = $THIN_CROSSING_WINDOW`, `THIN_CROSSING_REL = $THIN_CROSSING_REL`")
        println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`; primary at `$(PRIMARY_CHECKPOINT)` tu, secondary at `$(SECONDARY_CHECKPOINT)` tu; per search mode):")
        println(io, "  - **STRAIGHTENING** (A, B, C): `SUPPORTED` if 95% t-CI of mean `x_cross` lies inside `[$STRAIGHT_LO, $STRAIGHT_HI]`; `REFUTED` if CI does not overlap `[$STRAIGHT_LO, $STRAIGHT_HI]`; else `INCONCLUSIVE`.")
        println(io, "  - **HISTORY** (A, B; paired `Δ = x_cross(S) − x_cross(C)`): `RETAINED` if CI excludes 0 AND `|mean Δ| ≥ $(HISTORY_BAND_CELLS)`; `NO DETECTABLE EFFECT` if CI lies inside `(−$(HISTORY_BAND_CELLS), $(HISTORY_BAND_CELLS))`; else `INCONCLUSIVE`.")
        println(io, "  - **CONVERGED** (A, B, C): `YES` if median `|x_cross(200) − x_cross(100)| ≤ $(CONVERGED_MAX_MED_DIFF)` cells.")
        println(io)

        println(io, "## Run counts & runtime")
        println(io)
        println(io, "- Total runs: **$n_total** | Arrived: **$n_arr** | `NO_ARRIVAL`: **$n_noarr** | `SETTLE_FAILED`: **$n_fail**")
        println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
        println(io)
        println(io, "| Cond | Arrived | NO_ARRIVAL | SETTLE_FAILED | THIN(0) | THIN(20) | THIN(50) | THIN(100) | THIN(200) |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            thins = [c.checkpoints[cp_key(t)].n_thin for t in CHECKPOINT_TIMES]
            println(io, "| :$(M), :$(S) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_settle_failed) | $(join(thins, " | ")) |")
        end
        println(io)

        println(io, "## Per-condition checkpoint summaries — median (mean ± sd)")
        println(io)
        println(io, "### `x_cross` at y = 150 (cells)")
        println(io)
        println(io, "| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |")
        println(io, "|---|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            cols = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].x_cross; digits = 2) for t in CHECKPOINT_TIMES]
            println(io, "| :$(M), :$(S) | $(join(cols, " | ")) |")
        end
        println(io)

        println(io, "### `dx_F = x_cross − x_F_nominal` (cells)")
        println(io)
        println(io, "| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |")
        println(io, "|---|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            cols = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].dx_F; digits = 2) for t in CHECKPOINT_TIMES]
            println(io, "| :$(M), :$(S) | $(join(cols, " | ")) |")
        end
        println(io)

        println(io, "### `|dx_F|` (cells, record only)")
        println(io)
        println(io, "| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |")
        println(io, "|---|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            cols = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].abs_dx_F; digits = 2) for t in CHECKPOINT_TIMES]
            println(io, "| :$(M), :$(S) | $(join(cols, " | ")) |")
        end
        println(io)

        println(io, "### Path length ratio (`path_length / 244.131`)")
        println(io)
        println(io, "| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |")
        println(io, "|---|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            cols = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].path_ratio; digits = 3) for t in CHECKPOINT_TIMES]
            println(io, "| :$(M), :$(S) | $(join(cols, " | ")) |")
        end
        println(io)

        println(io, "## Drift and Convergence")
        println(io)
        println(io, "| Cond | drift = x_cross(200) − x_cross(0) median (mean ± sd) | drift mean [95% CI] | |x_cross(200) − x_cross(100)| median (mean ± sd) | CONVERGED (med ≤ 2) |")
        println(io, "|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            key = "$(M)_$(S)"
            dr = eval_res.drift[key]
            cv = eval_res.converged[key]
            println(io,
                "| :$(M), :$(S) | $(fmt_med_mean_sd(dr.stats; digits = 2)) | " *
                "$(fmt_ci(dr.ci; digits = 2)) | $(fmt_med_mean_sd(cv.abs_diff_stats; digits = 2)) | **$(cv.verdict)** |"
            )
        end
        println(io)

        write_verdicts_section!(io, eval_res.verdicts_200, "Primary Verdicts — Settle 200 tu")
        write_verdicts_section!(io, eval_res.verdicts_100, "Secondary Verdicts — Settle 100 tu")

        println(io, "## Diagnostic PNGs")
        println(io)
        println(io, "- `$(basename(traj_png))`")
        for pf in png_files
            println(io, "- `$(basename(pf))`")
        end
        println(io)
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

    side_data = Dict{Symbol,Any}()
    for S in SNELL_SIDES
        layout, fill_field = snell_layout(
            k = SNELL_K, w = SNELL_W, side = S,
            x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
            W = SNELL_W_GRID, H = SNELL_H_GRID,
        )
        side_data[S] = (layout = layout, fill_field = fill_field, x_F_nom = X_F_NOMINAL[S])
    end

    jobs = Tuple{Int,Symbol,Symbol}[]
    for seed in seeds, M in SNELL_MODES, S in SNELL_SIDES
        push!(jobs, (seed, M, S))
    end
    total_runs = length(jobs)
    runs = Vector{Any}(undef, total_runs)
    png_records = Vector{Any}(undef, total_runs)
    fill!(png_records, nothing)

    io_lock = ReentrantLock()
    done_count = Threads.Atomic{Int}(0)
    t_all0 = time()

    Threads.@threads :dynamic for idx in 1:total_runs
        seed, M, S = jobs[idx]
        sd = side_data[S]
        do_png = (seed == png_seed)
        res = run_single_settle(
            seed, M, S, sd.layout, sd.fill_field, sd.x_F_nom,
            region1, region2; capture_png = do_png,
        )

        if do_png && res.arrived && res.png_payload !== nothing
            png_records[idx] = (
                seed        = seed,
                mode        = M,
                side        = S,
                x_F_nom     = sd.x_F_nom,
                png_payload = res.png_payload,
                checkpoints = res.checkpoints,
            )
        end

        runs[idx] = (
            seed          = res.seed,
            mode          = res.mode,
            side          = res.side,
            arrived       = res.arrived,
            no_arrival    = res.no_arrival,
            settle_ok     = res.settle_ok,
            settle_failed = res.settle_failed,
            settle_steps  = res.settle_steps,
            elapsed_s     = res.elapsed_s,
            checkpoints   = res.checkpoints,
            traj_xcross   = res.traj_xcross,
        )

        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            if res.arrived
                xc0   = haskey(res.checkpoints, 0.0)   ? res.checkpoints[0.0].x_cross   : NaN
                xc20  = haskey(res.checkpoints, 20.0)  ? res.checkpoints[20.0].x_cross  : NaN
                xc100 = haskey(res.checkpoints, 100.0) ? res.checkpoints[100.0].x_cross : NaN
                xc200 = haskey(res.checkpoints, 200.0) ? res.checkpoints[200.0].x_cross : NaN
                tag = res.settle_failed ? " [SETTLE_FAILED]" : ""
                @printf(
                    "[%3d/%3d] seed=%2d mode=:%-7s side=:%s | xc: 0=%.1f -> 20=%.1f -> 100=%.1f -> 200=%.1f%s (%.1fs)\n",
                    k_done, total_runs, seed, String(M), String(S),
                    xc0, xc20, xc100, xc200, tag, res.elapsed_s,
                )
            else
                @printf(
                    "[%3d/%3d] seed=%2d mode=:%-7s side=:%s | NO_ARRIVAL (%.1fs)\n",
                    k_done, total_runs, seed, String(M), String(S), res.elapsed_s,
                )
            end
            flush(stdout)
        end
    end

    png_files = String[]
    for rec in png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_%s.png", rec.seed, String(rec.mode), String(rec.side))
        png_path = joinpath(cfg.out_dir, png_name)
        save_four_panel_png(
            png_path, rec.seed, rec.mode, rec.side,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.snaps, rec.checkpoints, rec.x_F_nom,
        )
        push!(png_files, png_path)
    end

    traj_png = joinpath(cfg.out_dir, "xcross_vs_time.png")
    save_trajectory_png(traj_png, runs, seeds)

    eval_res = evaluate_all(runs, seeds)
    elapsed_total = time() - t_all0

    md_path   = joinpath(cfg.out_dir, "settle.md")
    json_path = joinpath(cfg.out_dir, "settle.json")
    write_settle_markdown(md_path, seeds, runs, eval_res, png_files, traj_png, elapsed_total)

    # Strip path_nodes before writing JSON
    clean_cp(m) = (
        t_sim         = m.t_sim,
        t_settle      = m.t_settle,
        area          = m.area,
        target_node   = m.target_node,
        path_length   = m.path_length,
        path_ratio    = m.path_ratio,
        path_res      = m.path_res,
        max_D         = m.max_D,
        v1            = m.v1,
        v2            = m.v2,
        v_ratio       = m.v_ratio,
        θ1            = m.θ1,
        θ2            = m.θ2,
        x_cross       = m.x_cross,
        x_F_nominal   = m.x_F_nominal,
        dx_F          = m.dx_F,
        abs_dx_F      = m.abs_dx_F,
        thin_crossing = m.thin_crossing,
    )

    payload = Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds"                  => seeds,
            "modes"                  => SNELL_MODES,
            "sides"                  => SNELL_SIDES,
            "k"                      => SNELL_K,
            "w"                      => SNELL_W,
            "fill1"                  => SNELL_FILL1,
            "r"                      => SNELL_R,
            "W"                      => SNELL_W_GRID,
            "H"                      => SNELL_H_GRID,
            "x0"                     => SNELL_X0,
            "delta"                  => SNELL_DELTA,
            "inoculum"               => SNELL_INOCULUM,
            "target"                 => SNELL_TARGET,
            "boundary_y"             => SNELL_BOUNDARY_Y,
            "straight_x"             => SNELL_STRAIGHT_X,
            "straight_dist"          => STRAIGHT_DIST,
            "x_F_nominal"            => X_F_NOMINAL,
            "T_MAX"                  => T_MAX,
            "SNAPSHOT_EVERY"         => SNAPSHOT_EVERY,
            "SPEED_Y1_LO"            => SPEED_Y1_LO,
            "SPEED_Y1_HI"            => SPEED_Y1_HI,
            "SPEED_Y2_LO"            => SPEED_Y2_LO,
            "SPEED_Y2_HI"            => SPEED_Y2_HI,
            "ANGLE_WINDOW"           => ANGLE_WINDOW,
            "THIN_CROSSING_WINDOW"   => THIN_CROSSING_WINDOW,
            "THIN_CROSSING_REL"      => THIN_CROSSING_REL,
            "SETTLE_LONG_DURATION"   => SETTLE_LONG_DURATION,
            "CHECKPOINT_TIMES"       => CHECKPOINT_TIMES,
            "TRAJ_TIMES"             => TRAJ_TIMES,
            "CI_LEVEL"               => CI_LEVEL,
            "PRIMARY_CHECKPOINT"     => PRIMARY_CHECKPOINT,
            "SECONDARY_CHECKPOINT"   => SECONDARY_CHECKPOINT,
            "STRAIGHT_LO"            => STRAIGHT_LO,
            "STRAIGHT_HI"            => STRAIGHT_HI,
            "HISTORY_BAND_CELLS"     => HISTORY_BAND_CELLS,
            "CONVERGED_MAX_MED_DIFF" => CONVERGED_MAX_MED_DIFF,
        ),
        "counts" => Dict{String,Any}(
            "total_runs"    => length(runs),
            "arrived"       => count(r -> r.arrived, runs),
            "no_arrival"    => count(r -> r.no_arrival, runs),
            "settle_failed" => count(r -> r.settle_failed, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation"      => eval_res,
        "png_files"       => vcat([basename(traj_png)], [basename(pf) for pf in png_files]),
        "runs" => [
            Dict{String,Any}(
                "seed"          => r.seed,
                "mode"          => r.mode,
                "side"          => r.side,
                "arrived"       => r.arrived,
                "no_arrival"    => r.no_arrival,
                "settle_ok"     => r.settle_ok,
                "settle_failed" => r.settle_failed,
                "settle_steps"  => r.settle_steps,
                "elapsed_s"     => r.elapsed_s,
                "traj_times"    => TRAJ_TIMES,
                "traj_xcross"   => r.traj_xcross,
                "checkpoints"   => Dict{String,Any}(
                    cp_key(t_cp) => clean_cp(m)
                    for (t_cp, m) in r.checkpoints
                ),
            )
            for r in runs
        ],
    )

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end

    @printf(
        "\nDone in %.1fs. Outputs: %s, %s (%d seed-1 PNGs + xcross_vs_time.png)\n",
        elapsed_total, md_path, json_path, length(png_files),
    )
end

main()
