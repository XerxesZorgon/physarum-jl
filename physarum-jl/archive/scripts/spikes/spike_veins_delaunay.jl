# scripts/spikes/spike_veins_delaunay.jl
#
# Spike S2a: Vein adaptation layer (N2) on a random Delaunay network inside a prescribed growing disc.
# Usage:
#   julia --project scripts/spikes/spike_veins_delaunay.jl [--case NAME] [--mu FLOAT]
#       [--nodes N] [--seed N] [--tgrow FLOAT] [--ad FLOAT] [--r FLOAT]
#       [--dt-v FLOAT] [--D0 FLOAT] [--Q0 FLOAT] [--frame-every FLOAT] [--out DIR]

include(joinpath(@__DIR__, "..", "cli_common.jl"))
using CairoMakie, CSV, DelaunayTriangulation, LinearAlgebra, Random, SparseArrays, Statistics

const ARENA_W              = 300.0
const ARENA_H              = 300.0
const CENTRE_X             = 150.0
const CENTRE_Y             = 150.0
const CENTRE_NODE_ID       = 1
const R_START              = 5.0
const R_END                = 140.0
const EDGE_BAND_WIDTH      = 6.0

const DEFAULT_CASE         = "default"
const DEFAULT_OUT_DIR      = joinpath("figures", "spikes", "S2a")
const DEFAULT_NODES        = 10000
const DEFAULT_SEED         = 1
const DEFAULT_TGROW        = 200.0
const DEFAULT_MU           = 1.3
const DEFAULT_AD           = 0.01
const DEFAULT_R            = 0.15
const DEFAULT_DT_V         = 0.1
const DEFAULT_D0           = 0.1
const DEFAULT_Q0           = 1.0
const DEFAULT_FRAME_EVERY  = 2.0

const D_SOLVE_REL_EPS      = 1e-12
const SOLVER_WARN_RES      = 1e-6
const VEIN_THRESH_FRAC     = 0.10
const DRAW_MIN_REL_D       = 1e-3
const CROSS_FRACS          = (0.3, 0.6, 0.9)
const N_ORIENT_BINS        = 18
const ORIENT_BIN_DEG       = 10.0

const VIDEO_FPS              = 20
const VIDEO_FIG_SIZE         = (660, 620)
const KEYFRAME_ROWS          = 2
const KEYFRAME_COLS          = 3
const KEYFRAME_PANEL_W       = 320
const KEYFRAME_PANEL_H       = 320
const KEYFRAME_COLORBAR_PAD  = 90
const KEYFRAME_TITLE_PAD     = 70
const KEYFRAME_SUPERTITLE_SZ = 18
const KEYFRAME_FRACS         = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
const ORIENT_FIG_SIZE        = (760, 440)
const CIRCLE_POINTS          = 129
const MAX_VEIN_LINEWIDTH     = 4.0
const OUTLINE_LINEWIDTH      = 1.5
const VEIN_CMAP              = :inferno
const BG_COLOR               = RGBf(0.05, 0.05, 0.08)
const FALLBACK_DREF          = 1.0

struct DelaunayMesh
    xs::Vector{Float64}
    ys::Vector{Float64}
    node_r::Vector{Float64}
    eu::Vector{Int}
    ev::Vector{Int}
    eL::Vector{Float64}
    e_ract::Vector{Float64}
    e_orient_bin::Vector{Int}
    adj::Vector{Vector{Tuple{Int,Int}}}
end

struct FrameRecord
    t::Float64
    radius::Float64
    D_max::Float64
    draw_edges::Vector{Int}
    draw_D::Vector{Float32}
    n_veins::Int
    cycle_rank::Int
    cross_03::Int
    cross_06::Int
    cross_09::Int
    orient_hist::Vector{Int}
end

function fmt_fixed(x::Real, digits::Int)::String
    isfinite(x) || return string(x)
    scale = 10^digits
    scaled = round(Int, Float64(x) * scale)
    sign_str = scaled < 0 ? "-" : ""
    whole, frac = divrem(abs(scaled), scale)
    digits == 0 && return "$(sign_str)$(whole)"
    return "$(sign_str)$(whole).$(lpad(frac, digits, '0'))"
end

function print_usage()
    println("Usage: julia --project scripts/spikes/spike_veins_delaunay.jl [options]")
    println("  --case NAME          Case subdirectory name (default: $DEFAULT_CASE)")
    println("  --mu FLOAT           Reinforcement exponent mu > 0 (default: $DEFAULT_MU)")
    println("  --nodes N            Number of random nodes plus centre (default: $DEFAULT_NODES)")
    println("  --seed N             RNG seed (default: $DEFAULT_SEED)")
    println("  --tgrow FLOAT        Growth duration in model-time units (default: $DEFAULT_TGROW)")
    println("  --ad FLOAT           Saturation parameter a_d >= 0 (default: $DEFAULT_AD)")
    println("  --r FLOAT            Vein decay rate r >= 0 (default: $DEFAULT_R)")
    println("  --dt-v FLOAT         Explicit vein step dt_v > 0 (default: $DEFAULT_DT_V)")
    println("  --D0 FLOAT           Initial conductivity at activation > 0 (default: $DEFAULT_D0)")
    println("  --Q0 FLOAT           Total centre inflow > 0 (default: $DEFAULT_Q0)")
    println("  --frame-every FLOAT  Frame recording interval > 0 (default: $DEFAULT_FRAME_EVERY)")
    println("  --out DIR            Output root directory (default: $DEFAULT_OUT_DIR)")
end

function parse_float(raw::AbstractString, flag::AbstractString; allow_zero::Bool = false)::Float64
    val = tryparse(Float64, raw)
    bad = val === nothing || !isfinite(val) || (allow_zero ? val < 0.0 : val <= 0.0)
    bad && cli_error("$flag must be a $(allow_zero ? "non-negative" : "positive") finite number; got $raw.", print_usage)
    return val
end

function parse_args(args::Vector{String})
    case_name   = DEFAULT_CASE
    out_arg     = DEFAULT_OUT_DIR
    nodes       = DEFAULT_NODES
    seed        = DEFAULT_SEED
    tgrow       = DEFAULT_TGROW
    mu          = DEFAULT_MU
    ad          = DEFAULT_AD
    r           = DEFAULT_R
    dt_v        = DEFAULT_DT_V
    D0          = DEFAULT_D0
    Q0          = DEFAULT_Q0
    frame_every = DEFAULT_FRAME_EVERY

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--case"
            case_name = require_flag_val(args, i, "--case", print_usage)
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        elseif arg == "--nodes"
            nodes = parse_pos_int(require_flag_val(args, i, "--nodes", print_usage), "--nodes", print_usage)
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
            i += 2
        elseif arg == "--tgrow"
            tgrow = parse_float(require_flag_val(args, i, "--tgrow", print_usage), "--tgrow")
            i += 2
        elseif arg == "--mu"
            mu = parse_float(require_flag_val(args, i, "--mu", print_usage), "--mu")
            i += 2
        elseif arg == "--ad"
            ad = parse_float(require_flag_val(args, i, "--ad", print_usage), "--ad"; allow_zero = true)
            i += 2
        elseif arg == "--r"
            r = parse_float(require_flag_val(args, i, "--r", print_usage), "--r"; allow_zero = true)
            i += 2
        elseif arg == "--dt-v"
            dt_v = parse_float(require_flag_val(args, i, "--dt-v", print_usage), "--dt-v")
            i += 2
        elseif arg == "--D0"
            D0 = parse_float(require_flag_val(args, i, "--D0", print_usage), "--D0")
            i += 2
        elseif arg == "--Q0"
            Q0 = parse_float(require_flag_val(args, i, "--Q0", print_usage), "--Q0")
            i += 2
        elseif arg == "--frame-every"
            frame_every = parse_float(require_flag_val(args, i, "--frame-every", print_usage), "--frame-every")
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    return (
        case_name   = case_name,
        out_root    = resolve_project_path(out_arg),
        nodes       = nodes,
        seed        = seed,
        tgrow       = tgrow,
        mu          = mu,
        ad          = ad,
        r           = r,
        dt_v        = dt_v,
        D0          = D0,
        Q0          = Q0,
        frame_every = frame_every,
    )
end

function build_delaunay_mesh(n_random::Int, seed::Int)::DelaunayMesh
    rng = Xoshiro(seed)
    n_total = n_random + 1
    pts = Vector{Tuple{Float64,Float64}}(undef, n_total)
    xs = Vector{Float64}(undef, n_total)
    ys = Vector{Float64}(undef, n_total)
    node_r = Vector{Float64}(undef, n_total)

    pts[CENTRE_NODE_ID]    = (CENTRE_X, CENTRE_Y)
    xs[CENTRE_NODE_ID]     = CENTRE_X
    ys[CENTRE_NODE_ID]     = CENTRE_Y
    node_r[CENTRE_NODE_ID] = 0.0

    @inbounds for k in 2:n_total
        x = ARENA_W * rand(rng)
        y = ARENA_H * rand(rng)
        pts[k]    = (x, y)
        xs[k]     = x
        ys[k]     = y
        node_r[k] = hypot(x - CENTRE_X, y - CENTRE_Y)
    end

    tri = triangulate(pts; rng = rng)
    edge_pairs = Tuple{Int,Int}[]
    for (a, b) in each_solid_edge(tri)
        u, v = a < b ? (a, b) : (b, a)
        push!(edge_pairs, (u, v))
    end
    sort!(edge_pairs)
    unique!(edge_pairs)

    n_edges = length(edge_pairs)
    eu           = Vector{Int}(undef, n_edges)
    ev           = Vector{Int}(undef, n_edges)
    eL           = Vector{Float64}(undef, n_edges)
    e_ract       = Vector{Float64}(undef, n_edges)
    e_orient_bin = Vector{Int}(undef, n_edges)
    adj          = [Tuple{Int,Int}[] for _ in 1:n_total]

    @inbounds for e in 1:n_edges
        u, v = edge_pairs[e]
        eu[e] = u
        ev[e] = v
        dx = xs[v] - xs[u]
        dy = ys[v] - ys[u]
        eL[e] = hypot(dx, dy)
        e_ract[e] = max(node_r[u], node_r[v])
        θ_deg = mod(rad2deg(atan(dy, dx)), 180.0)
        e_orient_bin[e] = clamp(floor(Int, θ_deg / ORIENT_BIN_DEG) + 1, 1, N_ORIENT_BINS)
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end

    return DelaunayMesh(xs, ys, node_r, eu, ev, eL, e_ract, e_orient_bin, adj)
end

mutable struct SolverWorkspace
    visited::BitVector
    node_to_row::Vector{Int}
    queue::Vector{Int}
    sinks::Vector{Int}
    comp_edges::Vector{Int}
    I_coo::Vector{Int}
    J_coo::Vector{Int}
    V_coo::Vector{Float64}
    p_full::Vector{Float64}
    q::Vector{Float64}
end

function SolverWorkspace(n_nodes::Int, n_edges::Int)
    return SolverWorkspace(
        falses(n_nodes),
        zeros(Int, n_nodes),
        sizehint!(Int[], n_nodes),
        sizehint!(Int[], 1024),
        sizehint!(Int[], n_edges),
        sizehint!(Int[], 4 * n_edges),
        sizehint!(Int[], 4 * n_edges),
        sizehint!(Float64[], 4 * n_edges),
        zeros(Float64, n_nodes),
        zeros(Float64, n_edges),
    )
end

function solve_kirchhoff!(
    ws::SolverWorkspace,
    mesh::DelaunayMesh,
    active::BitVector,
    D::Vector{Float64},
    R::Float64,
    Q0::Float64,
    D0::Float64,
)::Tuple{Bool,Float64,String}
    fill!(ws.q, 0.0)
    fill!(ws.visited, false)
    fill!(ws.node_to_row, 0)
    empty!(ws.queue)
    empty!(ws.sinks)
    empty!(ws.comp_edges)

    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e] && D[e] > d_max
            d_max = D[e]
        end
    end
    d_eps = D_SOLVE_REL_EPS * max(d_max, D0)

    # BFS from grounded centre node over edges with conductivity > d_eps
    ws.visited[CENTRE_NODE_ID] = true
    push!(ws.queue, CENTRE_NODE_ID)
    head = 1
    n_unknowns = 0
    band_lo = max(0.0, R - EDGE_BAND_WIDTH)

    @inbounds while head <= length(ws.queue)
        u = ws.queue[head]
        head += 1
        for (v, e) in mesh.adj[u]
            if active[e] && D[e] > d_eps
                if u < v
                    push!(ws.comp_edges, e)
                end
                if !ws.visited[v]
                    ws.visited[v] = true
                    n_unknowns += 1
                    ws.node_to_row[v] = n_unknowns
                    push!(ws.queue, v)
                    rv = mesh.node_r[v]
                    if band_lo <= rv <= R
                        push!(ws.sinks, v)
                    end
                end
            end
        end
    end

    if n_unknowns == 0 || isempty(ws.sinks)
        return (false, NaN, "no connected sinks in edge band at R=$(fmt_fixed(R, 2))")
    end

    empty!(ws.I_coo)
    empty!(ws.J_coo)
    empty!(ws.V_coo)

    @inbounds for e in ws.comp_edges
        u = mesh.eu[e]
        v = mesh.ev[e]
        c = D[e] / mesh.eL[e]
        ru = ws.node_to_row[u]
        rv = ws.node_to_row[v]
        if ru > 0 && rv > 0
            push!(ws.I_coo, ru); push!(ws.J_coo, ru); push!(ws.V_coo, c)
            push!(ws.I_coo, rv); push!(ws.J_coo, rv); push!(ws.V_coo, c)
            push!(ws.I_coo, ru); push!(ws.J_coo, rv); push!(ws.V_coo, -c)
            push!(ws.I_coo, rv); push!(ws.J_coo, ru); push!(ws.V_coo, -c)
        elseif ru > 0
            push!(ws.I_coo, ru); push!(ws.J_coo, ru); push!(ws.V_coo, c)
        elseif rv > 0
            push!(ws.I_coo, rv); push!(ws.J_coo, rv); push!(ws.V_coo, c)
        end
    end

    A = sparse(ws.I_coo, ws.J_coo, ws.V_coo, n_unknowns, n_unknowns)
    rhs = zeros(Float64, n_unknowns)
    q_sink = -Q0 / length(ws.sinks)
    @inbounds for s in ws.sinks
        rhs[ws.node_to_row[s]] = q_sink
    end

    p_red = A \ rhs
    res = norm(A * p_red - rhs) / max(norm(rhs), 1e-30)

    ws.p_full[CENTRE_NODE_ID] = 0.0
    @inbounds for idx in 2:length(ws.queue)
        u = ws.queue[idx]
        ws.p_full[u] = p_red[ws.node_to_row[u]]
    end

    @inbounds for e in ws.comp_edges
        u = mesh.eu[e]
        v = mesh.ev[e]
        ws.q[e] = (D[e] / mesh.eL[e]) * (ws.p_full[u] - ws.p_full[v])
    end

    warn_msg = (!isfinite(res) || res > SOLVER_WARN_RES) ? "high residual $(res) at R=$(fmt_fixed(R, 2))" : ""
    return (true, res, warn_msg)
end

function uf_find(parent::Dict{Int,Int}, x::Int)::Int
    r = x
    while parent[r] != r
        r = parent[r]
    end
    while parent[x] != r
        nxt = parent[x]
        parent[x] = r
        x = nxt
    end
    return r
end

function measure_frame(
    t::Float64,
    R::Float64,
    mesh::DelaunayMesh,
    active::BitVector,
    D::Vector{Float64},
)::FrameRecord
    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e] && D[e] > d_max
            d_max = D[e]
        end
    end

    vein_thresh = VEIN_THRESH_FRAC * d_max
    draw_thresh = DRAW_MIN_REL_D * d_max

    draw_edges  = Int[]
    draw_D      = Float32[]
    orient_hist = zeros(Int, N_ORIENT_BINS)
    parent      = Dict{Int,Int}()

    n_veins  = 0
    cross_03 = 0
    cross_06 = 0
    cross_09 = 0
    rc_03 = CROSS_FRACS[1] * R
    rc_06 = CROSS_FRACS[2] * R
    rc_09 = CROSS_FRACS[3] * R

    @inbounds for e in eachindex(D)
        active[e] || continue
        de = D[e]
        if d_max > 0.0 && de >= draw_thresh
            push!(draw_edges, e)
            push!(draw_D, Float32(de))
        end
        if d_max > 0.0 && de > vein_thresh
            n_veins += 1
            u = mesh.eu[e]
            v = mesh.ev[e]
            haskey(parent, u) || (parent[u] = u)
            haskey(parent, v) || (parent[v] = v)
            ru = uf_find(parent, u)
            rv = uf_find(parent, v)
            ru != rv && (parent[ru] = rv)

            rad_u = mesh.node_r[u]
            rad_v = mesh.node_r[v]
            ((rad_u < rc_03) != (rad_v < rc_03)) && (cross_03 += 1)
            ((rad_u < rc_06) != (rad_v < rc_06)) && (cross_06 += 1)
            ((rad_u < rc_09) != (rad_v < rc_09)) && (cross_09 += 1)
            orient_hist[mesh.e_orient_bin[e]] += 1
        end
    end

    n_verts = length(parent)
    n_comp = 0
    for k in keys(parent)
        uf_find(parent, k) == k && (n_comp += 1)
    end
    cycle_rank = n_veins - n_verts + n_comp

    # Sort draw edges by D ascending so thicker veins draw on top
    if length(draw_edges) > 1
        ord = sortperm(draw_D)
        draw_edges = draw_edges[ord]
        draw_D     = draw_D[ord]
    end

    return FrameRecord(
        t, R, d_max, draw_edges, draw_D,
        n_veins, cycle_rank, cross_03, cross_06, cross_09, orient_hist,
    )
end

function run_simulation(mesh::DelaunayMesh, cfg)
    n_nodes = length(mesh.xs)
    n_edges = length(mesh.eu)
    active = falses(n_edges)
    D = zeros(Float64, n_edges)
    ws = SolverWorkspace(n_nodes, n_edges)

    # Activate initial disc edges at t = 0
    @inbounds for e in 1:n_edges
        if mesh.e_ract[e] <= R_START
            active[e] = true
            D[e] = cfg.D0
        end
    end

    n_steps     = round(Int, cfg.tgrow / cfg.dt_v)
    frame_steps = max(1, round(Int, cfg.frame_every / cfg.dt_v))
    frames      = FrameRecord[]
    warnings    = String[]
    max_res     = 0.0

    push!(frames, measure_frame(0.0, R_START, mesh, active, D))

    for step in 1:n_steps
        t = step * cfg.dt_v
        R = R_START + (R_END - R_START) * min(1.0, t / cfg.tgrow)

        @inbounds for e in 1:n_edges
            if !active[e] && mesh.e_ract[e] <= R
                active[e] = true
                D[e] = cfg.D0
            end
        end

        ok, res, wmsg = solve_kirchhoff!(ws, mesh, active, D, R, cfg.Q0, cfg.D0)
        if isfinite(res) && res > max_res
            max_res = res
        end
        if !isempty(wmsg)
            push!(warnings, "step $step (t=$(fmt_fixed(t, 2))): $wmsg")
        end

        mu   = cfg.mu
        ad   = cfg.ad
        r    = cfg.r
        dt_v = cfg.dt_v
        @inbounds for e in 1:n_edges
            active[e] || continue
            qm = abs(ws.q[e])^mu
            fq = qm / (1.0 + ad * qm)
            D[e] = max(0.0, D[e] + dt_v * (fq - r * D[e]))
        end

        if (step % frame_steps == 0) || (step == n_steps)
            push!(frames, measure_frame(t, R, mesh, active, D))
        end
    end

    return (frames = frames, max_res = max_res, warnings = warnings)
end

function build_segments(mesh::DelaunayMesh, fr::FrameRecord, d_ref::Float64)
    n = length(fr.draw_edges)
    segs   = Vector{Point2f}(undef, 2 * n)
    widths = Vector{Float32}(undef, 2 * n)
    colors = Vector{Float32}(undef, 2 * n)
    inv_ref_q = Float32(1.0 / (d_ref^0.25))

    @inbounds for k in 1:n
        e = fr.draw_edges[k]
        u = mesh.eu[e]
        v = mesh.ev[e]
        segs[2k - 1] = Point2f(mesh.xs[u], mesh.ys[u])
        segs[2k]     = Point2f(mesh.xs[v], mesh.ys[v])
        dq = fr.draw_D[k]^0.25f0
        rel = clamp(dq * inv_ref_q, 0.0f0, 1.0f0)
        w = Float32(MAX_VEIN_LINEWIDTH) * rel
        widths[2k - 1] = w
        widths[2k]     = w
        colors[2k - 1] = rel
        colors[2k]     = rel
    end
    return (segs, widths, colors)
end

function draw_vein_panel!(ax::Axis, mesh::DelaunayMesh, fr::FrameRecord, d_ref::Float64, θs)
    segs, widths, colors = build_segments(mesh, fr, d_ref)
    if !isempty(segs)
        linesegments!(ax, segs; linewidth = widths, color = colors,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end
    lines!(ax, CENTRE_X .+ fr.radius .* cos.(θs), CENTRE_Y .+ fr.radius .* sin.(θs);
           color = (:cyan, 0.8), linestyle = :dash, linewidth = OUTLINE_LINEWIDTH)
    xlims!(ax, 0.0, ARENA_W)
    ylims!(ax, 0.0, ARENA_H)
end

function write_demo_mp4(
    mesh::DelaunayMesh,
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    d_ref::Float64,
    out_path::AbstractString,
)
    θs = range(0.0, 2π; length = CIRCLE_POINTS)
    fig = Figure(size = VIDEO_FIG_SIZE)
    ax = Axis(fig[1, 1];
              title = "",
              aspect = DataAspect(),
              xlabel = "x (cells)", ylabel = "y (cells)",
              backgroundcolor = BG_COLOR)
    Colorbar(fig[1, 2]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")

    record(fig, out_path, eachindex(frames); framerate = VIDEO_FPS) do idx
        fr = frames[idx]
        empty!(ax)
        ax.title = "$(case_name) — t = $(fmt_fixed(fr.t, 1)) — R = $(fmt_fixed(fr.radius, 1)) — veins = $(fr.n_veins)"
        draw_vein_panel!(ax, mesh, fr, d_ref, θs)
    end
    return out_path
end

function write_keyframes_png(
    mesh::DelaunayMesh,
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    d_ref::Float64,
    out_path::AbstractString,
)
    θs = range(0.0, 2π; length = CIRCLE_POINTS)
    t_final = frames[end].t
    selected = FrameRecord[
        argmin(fr -> abs(fr.t - frac * t_final), frames)
        for frac in KEYFRAME_FRACS
    ]

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    Label(fig[0, 1:KEYFRAME_COLS], "$(case_name) — keyframes (width ∝ D^(1/4))";
          fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    for (k, fr) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x (cells)" : ""
        ylabel = col == 1 ? "y (cells)" : ""

        ax = Axis(fig[row, col];
                  title = "t = $(fmt_fixed(fr.t, 1)) — R = $(fmt_fixed(fr.radius, 1)) — veins = $(fr.n_veins)",
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel,
                  backgroundcolor = BG_COLOR)
        draw_vein_panel!(ax, mesh, fr, d_ref, θs)
    end

    Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1];
             colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    save(out_path, fig)
    return out_path
end

function orient_max_min_ratio(hist::Vector{Int})::Float64
    lo = minimum(hist)
    hi = maximum(hist)
    return lo > 0 ? hi / lo : (hi == 0 ? NaN : Inf)
end

function write_orientation_png(
    final_fr::FrameRecord,
    case_name::AbstractString,
    out_path::AbstractString,
)
    hist = final_fr.orient_hist
    centers = Float64[(b - 0.5) * ORIENT_BIN_DEG for b in 1:N_ORIENT_BINS]
    ratio = orient_max_min_ratio(hist)
    mean_c = mean(hist)

    fig = Figure(size = ORIENT_FIG_SIZE)
    ax = Axis(fig[1, 1];
              title = "$(case_name) — thick-vein orientation (t=$(fmt_fixed(final_fr.t, 1)), max/min=$(fmt_fixed(ratio, 3)))",
              xlabel = "orientation angle (deg, 10° bins)",
              ylabel = "thick-vein count",
              xticks = 0:30:180)
    barplot!(ax, centers, hist; width = ORIENT_BIN_DEG * 0.85, color = Makie.wong_colors()[1])
    hlines!(ax, [mean_c]; color = :black, linestyle = :dash, linewidth = 1.5, label = "uniform mean ($(fmt_fixed(mean_c, 1)))")
    xlims!(ax, 0.0, 180.0)
    axislegend(ax; position = :rt)
    save(out_path, fig)
    return out_path
end

function write_metrics_csv(frames::Vector{FrameRecord}, out_path::AbstractString)
    pairs = Pair{Symbol,AbstractVector}[
        :t          => Float64[fr.t for fr in frames],
        :radius     => Float64[fr.radius for fr in frames],
        :n_veins    => Int[fr.n_veins for fr in frames],
        :cycle_rank => Int[fr.cycle_rank for fr in frames],
        :cross_03   => Int[fr.cross_03 for fr in frames],
        :cross_06   => Int[fr.cross_06 for fr in frames],
        :cross_09   => Int[fr.cross_09 for fr in frames],
    ]
    for b in 1:N_ORIENT_BINS
        lo = round(Int, (b - 1) * ORIENT_BIN_DEG)
        hi = round(Int, b * ORIENT_BIN_DEG)
        col_sym = Symbol("orient_$(lpad(lo, 3, '0'))_$(lpad(hi, 3, '0'))")
        push!(pairs, col_sym => Int[fr.orient_hist[b] for fr in frames])
    end
    CSV.write(out_path, (; pairs...))
    return out_path
end

function main()
    wall_t0 = time()
    cfg = parse_args(ARGS)
    out_dir = joinpath(cfg.out_root, cfg.case_name)
    mkpath(out_dir)

    mesh = build_delaunay_mesh(cfg.nodes, cfg.seed)
    sim  = run_simulation(mesh, cfg)
    frames = sim.frames
    d_ref = maximum(fr -> fr.D_max, frames)
    d_ref = d_ref > 0.0 ? d_ref : FALLBACK_DREF

    write_demo_mp4(mesh, frames, cfg.case_name, d_ref, joinpath(out_dir, "demo.mp4"))
    write_keyframes_png(mesh, frames, cfg.case_name, d_ref, joinpath(out_dir, "keyframes.png"))
    write_orientation_png(frames[end], cfg.case_name, joinpath(out_dir, "orientation.png"))
    write_metrics_csv(frames, joinpath(out_dir, "metrics.csv"))

    for w in sim.warnings
        println(stderr, "Solver warning: $w")
    end

    final = frames[end]
    ratio = orient_max_min_ratio(final.orient_hist)
    wall_s = time() - wall_t0
    println("$(cfg.case_name) | mu=$(cfg.mu) | veins=$(final.n_veins) | cycle_rank=$(final.cycle_rank) | cross=($(final.cross_03),$(final.cross_06),$(final.cross_09)) | orient_max_min=$(fmt_fixed(ratio, 3)) | max_res=$(sim.max_res) | warnings=$(length(sim.warnings)) | wall_s=$(fmt_fixed(wall_s, 2))")
end

main()
