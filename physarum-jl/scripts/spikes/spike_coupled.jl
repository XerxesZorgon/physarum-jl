# scripts/spikes/spike_coupled.jl
#
# Spike S3: Front growth driven by vein flux delivery, coupled to the S2a Delaunay vein network.
# Usage:
#   julia --project scripts/spikes/spike_coupled.jl [--case NAME] [--mode flux|uniform]
#       [--inoc centre|corner] [--stop wall|far|tmax] [--smooth FLOAT] [--fill FLOAT]
#       [--nodes N] [--seed N] [--mu FLOAT] [--ad FLOAT] [--r FLOAT] [--dt FLOAT]
#       [--D0 FLOAT] [--Q0 FLOAT] [--tmax FLOAT] [--frame-every FLOAT] [--out DIR]
#       [--debug] [--sweep]

include(joinpath(@__DIR__, "..", "cli_common.jl"))
using CairoMakie, CSV, DelaunayTriangulation, JSON3, LinearAlgebra, Random, SparseArrays, Statistics

const GRID_W                 = 300
const GRID_H                 = 300
const ARENA_W                = 300.0
const ARENA_H                = 300.0
const INOC_CENTRE            = (150, 150)
const INOC_CORNER            = (65, 65)
const FAR_POINT              = (235, 235)
const CENTRE_NODE_ID         = 1
const R_START                = 5.0
const WALL_MARGIN_CELLS      = 5
const FAR_MARGIN_CELLS       = 5
const R_STAR_CENTRE          = 100.0
const R_STAR_CORNER          = 150.0

const ALLOWED_MODES          = (:flux, :uniform)
const ALLOWED_INOC           = (:centre, :corner)
const ALLOWED_STOPS          = (:wall, :far, :tmax)

const DEFAULT_CASE           = "default"
const DEFAULT_OUT_DIR        = joinpath("figures", "spikes", "S3")
const DEFAULT_SWEEP_OUT_DIR  = joinpath("figures", "spikes", "S3b")
const DEFAULT_MODE           = :flux
const DEFAULT_INOC           = :centre
const DEFAULT_STOP           = :wall
const DEFAULT_SMOOTH         = 0.0
const DEFAULT_FILL           = 308.0
const DEFAULT_NODES          = 10000
const DEFAULT_SEED           = 1
const DEFAULT_MU             = 1.3
const DEFAULT_AD             = 0.01
const DEFAULT_R              = 0.15
const DEFAULT_DT             = 0.1
const DEFAULT_D0             = 0.1
const DEFAULT_Q0             = 1.0
const DEFAULT_TMAX           = 300.0
const DEFAULT_FRAME_EVERY    = 2.0

const D_SOLVE_REL_EPS        = 1e-12
const SOLVER_WARN_RES        = 1e-6
const MASS_BALANCE_TOL       = 1e-9
const DEBUG_INTERVAL_T       = 10.0
const STALL_WINDOW_T         = 20.0
const SMOOTH_AXIAL_W         = 1.0
const SMOOTH_DIAG_W          = 0.5
const SMOOTH_MAX_WDEG        = 4.0 * SMOOTH_AXIAL_W + 4.0 * SMOOTH_DIAG_W
const SMOOTH_CFL_SAFETY      = 0.5

const FIXED_VEIN_D_THRESH    = 1.0
const DRAW_MIN_REL_D         = 1e-3
const N_ANGLE_BINS_CENTRE    = 360
const N_ANGLE_BINS_CORNER    = 90
const N_FOURIER_CENTRE       = 12
const N_FOURIER_CORNER       = 6
const RAY_STEP_CELLS         = 0.5
const LOBE_MA_HALF_WINDOW    = 7     # 2*7 + 1 = 15 degrees
const LOBE_MIN_PROMINENCE    = 5.0
const FLUX_CONC_FRAC         = 0.5
const CROSS_FRACS            = (0.3, 0.6, 0.9)
const N_ORIENT_BINS          = 18
const ORIENT_BIN_DEG         = 10.0

const VIDEO_FPS              = 20
const VIDEO_FIG_SIZE         = (660, 620)
const RSTAR_FIG_SIZE         = (420, 440)
const SWEEP_SEEDS            = 1:8
const KEYFRAME_ROWS          = 2
const KEYFRAME_COLS          = 3
const KEYFRAME_PANEL_W       = 320
const KEYFRAME_PANEL_H       = 320
const KEYFRAME_COLORBAR_PAD  = 90
const KEYFRAME_TITLE_PAD     = 70
const KEYFRAME_SUPERTITLE_SZ = 18
const KEYFRAME_FRACS         = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
const MAX_VEIN_LINEWIDTH     = 4.0
const VEIN_CMAP              = :inferno
const BG_COLOR               = RGBf(0.05, 0.05, 0.08)
const BODY_COLOR             = RGBf(0.32, 0.34, 0.38)
const FALLBACK_DREF          = 1.0

struct DelaunayMesh
    xs::Vector{Float64}
    ys::Vector{Float64}
    cell_i::Vector{Int}
    cell_j::Vector{Int}
    node_r::Vector{Float64}
    eu::Vector{Int}
    ev::Vector{Int}
    eL::Vector{Float64}
    e_orient_bin::Vector{Int}
    adj::Vector{Vector{Tuple{Int,Int}}}
end

struct FrameRecord
    t::Float64
    occ::BitMatrix
    D_max::Float64
    draw_edges::Vector{Int}
    draw_D::Vector{Float32}
    area::Int
    n_components::Int
    n_holes::Int
    r_mean::Float64
    r_std::Float64
    fourier::Vector{Float64}
    lobe_count::Int
    flux_conc::Float64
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
    println("Usage: julia --project scripts/spikes/spike_coupled.jl [options]")
    println("  --case NAME          Case subdirectory name (default: $DEFAULT_CASE)")
    println("  --mode flux|uniform  Flux delivery mode (default: flux)")
    println("  --inoc centre|corner Inoculum placement (default: centre)")
    println("  --stop wall|far|tmax Stop condition (default: wall)")
    println("  --smooth FLOAT       Boundary counter diffusion sigma >= 0 (default: $DEFAULT_SMOOTH)")
    println("  --fill FLOAT         Cells filled per unit inflow > 0 (default: $DEFAULT_FILL)")
    println("  --nodes N            Number of random nodes plus inoculum (default: $DEFAULT_NODES)")
    println("  --seed N             RNG seed (default: $DEFAULT_SEED)")
    println("  --mu FLOAT           Reinforcement exponent mu > 0 (default: $DEFAULT_MU)")
    println("  --ad FLOAT           Saturation parameter a_d >= 0 (default: $DEFAULT_AD)")
    println("  --r FLOAT            Vein decay rate r >= 0 (default: $DEFAULT_R)")
    println("  --dt FLOAT           Time step dt > 0 (default: $DEFAULT_DT)")
    println("  --D0 FLOAT           Initial edge conductivity at activation > 0 (default: $DEFAULT_D0)")
    println("  --Q0 FLOAT           Total inflow at inoculum node > 0 (default: $DEFAULT_Q0)")
    println("  --tmax FLOAT         Maximum model time > 0 (default: $DEFAULT_TMAX)")
    println("  --frame-every FLOAT  Frame recording interval > 0 (default: $DEFAULT_FRAME_EVERY)")
    println("  --out DIR            Output root directory (default: $DEFAULT_OUT_DIR; $DEFAULT_SWEEP_OUT_DIR with --sweep)")
    println("  --debug              Print diagnostics every 10 time units")
    println("  --sweep              Run all 32 S3b seed-sweep cases in-process")
end

function parse_float(raw::AbstractString, flag::AbstractString; allow_zero::Bool = false)::Float64
    val = tryparse(Float64, raw)
    bad = val === nothing || !isfinite(val) || (allow_zero ? val < 0.0 : val <= 0.0)
    bad && cli_error("$flag must be a $(allow_zero ? "non-negative" : "positive") finite number; got $raw.", print_usage)
    return val
end

function parse_args(args::Vector{String})
    case_name   = DEFAULT_CASE
    out_arg     = nothing
    mode        = DEFAULT_MODE
    inoc        = DEFAULT_INOC
    stop_mode   = DEFAULT_STOP
    smooth      = DEFAULT_SMOOTH
    fill_rate   = DEFAULT_FILL
    nodes       = DEFAULT_NODES
    seed        = DEFAULT_SEED
    mu          = DEFAULT_MU
    ad          = DEFAULT_AD
    r           = DEFAULT_R
    dt          = DEFAULT_DT
    D0          = DEFAULT_D0
    Q0          = DEFAULT_Q0
    tmax        = DEFAULT_TMAX
    frame_every = DEFAULT_FRAME_EVERY
    debug       = false
    sweep       = false

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--case"
            case_name = require_flag_val(args, i, "--case", print_usage)
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        elseif arg == "--mode"
            raw = require_flag_val(args, i, "--mode", print_usage)
            sym = Symbol(raw)
            sym in ALLOWED_MODES || cli_error("--mode must be flux or uniform; got '$raw'.", print_usage)
            mode = sym
            i += 2
        elseif arg == "--inoc"
            raw = require_flag_val(args, i, "--inoc", print_usage)
            sym = Symbol(raw)
            sym in ALLOWED_INOC || cli_error("--inoc must be centre or corner; got '$raw'.", print_usage)
            inoc = sym
            i += 2
        elseif arg == "--stop"
            raw = require_flag_val(args, i, "--stop", print_usage)
            sym = Symbol(raw)
            sym in ALLOWED_STOPS || cli_error("--stop must be wall, far, or tmax; got '$raw'.", print_usage)
            stop_mode = sym
            i += 2
        elseif arg == "--smooth"
            smooth = parse_float(require_flag_val(args, i, "--smooth", print_usage), "--smooth"; allow_zero = true)
            i += 2
        elseif arg == "--fill"
            fill_rate = parse_float(require_flag_val(args, i, "--fill", print_usage), "--fill")
            i += 2
        elseif arg == "--nodes"
            nodes = parse_pos_int(require_flag_val(args, i, "--nodes", print_usage), "--nodes", print_usage)
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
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
        elseif arg == "--dt"
            dt = parse_float(require_flag_val(args, i, "--dt", print_usage), "--dt")
            i += 2
        elseif arg == "--D0"
            D0 = parse_float(require_flag_val(args, i, "--D0", print_usage), "--D0")
            i += 2
        elseif arg == "--Q0"
            Q0 = parse_float(require_flag_val(args, i, "--Q0", print_usage), "--Q0")
            i += 2
        elseif arg == "--tmax"
            tmax = parse_float(require_flag_val(args, i, "--tmax", print_usage), "--tmax")
            i += 2
        elseif arg == "--frame-every"
            frame_every = parse_float(require_flag_val(args, i, "--frame-every", print_usage), "--frame-every")
            i += 2
        elseif arg == "--debug"
            debug = true
            i += 1
        elseif arg == "--sweep"
            sweep = true
            i += 1
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    resolved_out = out_arg === nothing ? (sweep ? DEFAULT_SWEEP_OUT_DIR : DEFAULT_OUT_DIR) : out_arg

    return (
        case_name   = case_name,
        out_root    = resolve_project_path(resolved_out),
        mode        = mode,
        inoc        = inoc,
        inoc_xy     = inoc == :centre ? INOC_CENTRE : INOC_CORNER,
        stop        = stop_mode,
        smooth      = smooth,
        fill_rate   = fill_rate,
        nodes       = nodes,
        seed        = seed,
        mu          = mu,
        ad          = ad,
        r           = r,
        dt          = dt,
        D0          = D0,
        Q0          = Q0,
        tmax        = tmax,
        frame_every = frame_every,
        debug       = debug,
        sweep       = sweep,
    )
end

function check_smooth_stability(cfg)::Int
    if cfg.smooth <= 0.0
        println("Smoothing stability check: smooth=0.0 (disabled)")
        return 0
    end
    dt_max_single = 1.0 / (SMOOTH_MAX_WDEG * cfg.smooth)
    n_sub = max(1, ceil(Int, cfg.dt * cfg.smooth * SMOOTH_MAX_WDEG / SMOOTH_CFL_SAFETY))
    dt_sub = cfg.dt / n_sub
    @assert dt_sub <= dt_max_single "Smoothing stability check failed: dt_sub=$dt_sub > dt_max=$dt_max_single"
    println("Smoothing stability check PASSED: sigma=$(cfg.smooth), dt=$(cfg.dt), max_wdeg=$(SMOOTH_MAX_WDEG), dt_max=$(fmt_fixed(dt_max_single, 4)), n_sub=$(n_sub), dt_sub=$(fmt_fixed(dt_sub, 4)) <= $(fmt_fixed(dt_max_single, 4))")
    return n_sub
end

function build_delaunay_mesh(n_random::Int, inoc_xy::Tuple{Int,Int}, seed::Int)::DelaunayMesh
    rng = Xoshiro(seed)
    n_total = n_random + 1
    cx, cy = Float64(inoc_xy[1]), Float64(inoc_xy[2])

    pts    = Vector{Tuple{Float64,Float64}}(undef, n_total)
    xs     = Vector{Float64}(undef, n_total)
    ys     = Vector{Float64}(undef, n_total)
    cell_i = Vector{Int}(undef, n_total)
    cell_j = Vector{Int}(undef, n_total)
    node_r = Vector{Float64}(undef, n_total)

    pts[CENTRE_NODE_ID]    = (cx, cy)
    xs[CENTRE_NODE_ID]     = cx
    ys[CENTRE_NODE_ID]     = cy
    cell_i[CENTRE_NODE_ID] = inoc_xy[1]
    cell_j[CENTRE_NODE_ID] = inoc_xy[2]
    node_r[CENTRE_NODE_ID] = 0.0

    @inbounds for k in 2:n_total
        x = ARENA_W * rand(rng)
        y = ARENA_H * rand(rng)
        pts[k]    = (x, y)
        xs[k]     = x
        ys[k]     = y
        cell_i[k] = clamp(round(Int, x), 1, GRID_W)
        cell_j[k] = clamp(round(Int, y), 1, GRID_H)
        node_r[k] = hypot(x - cx, y - cy)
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
    e_orient_bin = Vector{Int}(undef, n_edges)
    adj          = [Tuple{Int,Int}[] for _ in 1:n_total]

    @inbounds for e in 1:n_edges
        u, v = edge_pairs[e]
        eu[e] = u
        ev[e] = v
        dx = xs[v] - xs[u]
        dy = ys[v] - ys[u]
        eL[e] = hypot(dx, dy)
        θ_deg = mod(rad2deg(atan(dy, dx)), 180.0)
        e_orient_bin[e] = clamp(floor(Int, θ_deg / ORIENT_BIN_DEG) + 1, 1, N_ORIENT_BINS)
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end

    return DelaunayMesh(xs, ys, cell_i, cell_j, node_r, eu, ev, eL, e_orient_bin, adj)
end

function init_body_mask(inoc_xy::Tuple{Int,Int})::BitMatrix
    occ = falses(GRID_W, GRID_H)
    cx, cy = inoc_xy
    r2 = R_START * R_START
    r_int = ceil(Int, R_START)
    @inbounds for j in max(1, cy - r_int):min(GRID_H, cy + r_int)
        dy = j - cy
        for i in max(1, cx - r_int):min(GRID_W, cx + r_int)
            dx = i - cx
            if dx * dx + dy * dy <= r2
                occ[i, j] = true
            end
        end
    end
    return occ
end

function near_wall(occ::BitMatrix)::Bool
    m = WALL_MARGIN_CELLS
    @inbounds for j in 1:m, i in 1:GRID_W
        occ[i, j] && return true
    end
    @inbounds for j in (GRID_H - m + 1):GRID_H, i in 1:GRID_W
        occ[i, j] && return true
    end
    @inbounds for j in (m + 1):(GRID_H - m)
        for i in 1:m
            occ[i, j] && return true
        end
        for i in (GRID_W - m + 1):GRID_W
            occ[i, j] && return true
        end
    end
    return false
end

function near_far_point(occ::BitMatrix)::Bool
    fx, fy = FAR_POINT
    m = FAR_MARGIN_CELLS
    r2 = m * m
    @inbounds for j in max(1, fy - m):min(GRID_H, fy + m)
        dy = j - fy
        for i in max(1, fx - m):min(GRID_W, fx + m)
            dx = i - fx
            if dx * dx + dy * dy <= r2 && occ[i, j]
                return true
            end
        end
    end
    return false
end

function update_empty_boundary!(
    is_empty_bnd::BitMatrix,
    empty_bnd::Vector{Tuple{Int,Int}},
    occ::BitMatrix,
)
    fill!(is_empty_bnd, false)
    empty!(empty_bnd)

    # Empty cells 8-adjacent to the body
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        occ[i, j] && continue
        adj_body = false
        for dj in -1:1, di in -1:1
            (di == 0 && dj == 0) && continue
            ni, nj = i + di, j + dj
            if 1 <= ni <= GRID_W && 1 <= nj <= GRID_H && occ[ni, nj]
                adj_body = true
                break
            end
        end
        if adj_body
            is_empty_bnd[i, j] = true
            push!(empty_bnd, (i, j))
        end
    end
end

function update_frontier!(
    is_frontier::BitVector,
    mesh::DelaunayMesh,
    occ::BitMatrix,
)
    fill!(is_frontier, false)
    @inbounds for u in eachindex(mesh.xs)
        occ[mesh.cell_i[u], mesh.cell_j[u]] || continue
        for (v, _) in mesh.adj[u]
            if !occ[mesh.cell_i[v], mesh.cell_j[v]]
                is_frontier[u] = true
                break
            end
        end
    end
end

mutable struct SolverWorkspace
    visited::BitVector
    is_edge_node::BitVector
    node_to_row::Vector{Int}
    queue::Vector{Int}
    edge_nodes::Vector{Int}
    edge_flux::Vector{Float64}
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
        falses(n_nodes),
        zeros(Int, n_nodes),
        sizehint!(Int[], n_nodes),
        sizehint!(Int[], 1024),
        sizehint!(Float64[], 1024),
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
    is_frontier::BitVector,
    mode::Symbol,
    Q0::Float64,
    D0::Float64,
)::Tuple{Bool,Float64,String}
    fill!(ws.q, 0.0)
    fill!(ws.p_full, 0.0)
    fill!(ws.visited, false)
    fill!(ws.is_edge_node, false)
    fill!(ws.node_to_row, 0)
    empty!(ws.queue)
    empty!(ws.edge_nodes)
    empty!(ws.edge_flux)
    empty!(ws.comp_edges)

    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e] && D[e] > d_max
            d_max = D[e]
        end
    end
    d_eps = D_SOLVE_REL_EPS * max(d_max, D0)

    # BFS from inoculum node over active edges with conductivity > d_eps
    ws.visited[CENTRE_NODE_ID] = true
    push!(ws.queue, CENTRE_NODE_ID)
    head = 1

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
                    push!(ws.queue, v)
                    if is_frontier[v]
                        ws.is_edge_node[v] = true
                        push!(ws.edge_nodes, v)
                    end
                end
            end
        end
    end

    if isempty(ws.edge_nodes)
        return (false, NaN, "no connected frontier nodes")
    end

    empty!(ws.I_coo)
    empty!(ws.J_coo)
    empty!(ws.V_coo)
    n_unknowns = 0

    if mode == :uniform
        # Ground CENTRE_NODE_ID (p=0); all other connected nodes are unknowns
        @inbounds for idx in 2:length(ws.queue)
            u = ws.queue[idx]
            n_unknowns += 1
            ws.node_to_row[u] = n_unknowns
        end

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
        q_sink = Q0 / length(ws.edge_nodes)
        @inbounds for s in ws.edge_nodes
            rhs[ws.node_to_row[s]] = -q_sink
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

        resize!(ws.edge_flux, length(ws.edge_nodes))
        fill!(ws.edge_flux, q_sink)

        warn_msg = (!isfinite(res) || res > SOLVER_WARN_RES) ? "high residual $(res)" : ""
        return (true, res, warn_msg)
    else
        # --mode flux: Dirichlet p = 0 on all edge_nodes; unknowns = CENTRE_NODE_ID + interior nodes
        @inbounds for u in ws.queue
            if !ws.is_edge_node[u]
                n_unknowns += 1
                ws.node_to_row[u] = n_unknowns
            end
        end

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
        rhs[ws.node_to_row[CENTRE_NODE_ID]] = Q0

        p_red = A \ rhs
        res = norm(A * p_red - rhs) / max(norm(rhs), 1e-30)

        @inbounds for u in ws.queue
            ru = ws.node_to_row[u]
            ws.p_full[u] = ru > 0 ? p_red[ru] : 0.0
        end
        @inbounds for e in ws.comp_edges
            u = mesh.eu[e]
            v = mesh.ev[e]
            ws.q[e] = (D[e] / mesh.eL[e]) * (ws.p_full[u] - ws.p_full[v])
        end

        # Delivered flux J_s at each Dirichlet edge node s (sum of inflow from neighbors)
        resize!(ws.edge_flux, length(ws.edge_nodes))
        @inbounds for (k, s) in enumerate(ws.edge_nodes)
            js = 0.0
            for (w, e) in mesh.adj[s]
                if active[e] && D[e] > d_eps && ws.visited[w] && !ws.is_edge_node[w]
                    js += (D[e] / mesh.eL[e]) * ws.p_full[w]
                end
            end
            ws.edge_flux[k] = max(0.0, js)
        end

        warn_msg = (!isfinite(res) || res > SOLVER_WARN_RES) ? "high residual $(res)" : ""
        return (true, res, warn_msg)
    end
end

function deliver_flux_to_counters!(
    counter::Matrix{Float64},
    mesh::DelaunayMesh,
    edge_nodes::Vector{Int},
    edge_flux::Vector{Float64},
    empty_bnd::Vector{Tuple{Int,Int}},
    dt::Float64,
    fx::Vector{Float64},
    fy::Vector{Float64},
    assign::Vector{Int},
    counts::Vector{Int},
)::Tuple{Float64,Int}
    n_f = length(edge_nodes)
    n_b = length(empty_bnd)
    (n_f == 0 || n_b == 0) && return (0.0, 0)

    resize!(fx, n_f)
    resize!(fy, n_f)
    resize!(counts, n_f)
    fill!(counts, 0)
    resize!(assign, n_b)

    @inbounds for k in 1:n_f
        u = edge_nodes[k]
        fx[k] = mesh.xs[u]
        fy[k] = mesh.ys[u]
    end

    # Voronoi assignment: every empty boundary cell -> nearest frontier node
    @inbounds for b in 1:n_b
        ei, ej = empty_bnd[b]
        ex = Float64(ei)
        ey = Float64(ej)
        best_k = 1
        dx = ex - fx[1]
        dy = ey - fy[1]
        best_d2 = dx * dx + dy * dy
        for k in 2:n_f
            dx = ex - fx[k]
            dy = ey - fy[k]
            d2 = dx * dx + dy * dy
            if d2 < best_d2
                best_d2 = d2
                best_k = k
            end
        end
        assign[b] = best_k
        counts[best_k] += 1
    end

    delivered = 0.0
    n_fallback = 0

    # Share each frontier node's J_i * dt equally among its assigned cells
    @inbounds for b in 1:n_b
        k = assign[b]
        f_dt = edge_flux[k] * dt
        f_dt == 0.0 && continue
        share = f_dt / counts[k]
        ei, ej = empty_bnd[b]
        counter[ei, ej] += share
        delivered += share
    end

    # Fallback: any frontier node with no assigned cell delivers to nearest empty boundary cell
    @inbounds for k in 1:n_f
        counts[k] > 0 && continue
        f_dt = edge_flux[k] * dt
        f_dt == 0.0 && continue
        ux = fx[k]
        uy = fy[k]
        best_i, best_j = empty_bnd[1]
        dx = Float64(best_i) - ux
        dy = Float64(best_j) - uy
        best_d2 = dx * dx + dy * dy
        for b in 2:n_b
            ei, ej = empty_bnd[b]
            dx = Float64(ei) - ux
            dy = Float64(ej) - uy
            d2 = dx * dx + dy * dy
            if d2 < best_d2
                best_d2 = d2
                best_i = ei
                best_j = ej
            end
        end
        counter[best_i, best_j] += f_dt
        delivered += f_dt
        n_fallback += 1
    end

    return (delivered, n_fallback)
end

function smooth_counters!(
    counter::Matrix{Float64},
    buf::Vector{Float64},
    is_empty_bnd::BitMatrix,
    empty_bnd::Vector{Tuple{Int,Int}},
    sigma::Float64,
    dt::Float64,
    n_sub::Int,
)
    (sigma <= 0.0 || n_sub <= 0 || isempty(empty_bnd)) && return
    dt_sub = dt / n_sub
    coef = sigma * dt_sub
    n_b = length(empty_bnd)
    resize!(buf, n_b)

    for _ in 1:n_sub
        @inbounds for idx in 1:n_b
            i, j = empty_bnd[idx]
            cc = counter[i, j]
            lap = 0.0
            for dj in -1:1, di in -1:1
                (di == 0 && dj == 0) && continue
                ni, nj = i + di, j + dj
                if 1 <= ni <= GRID_W && 1 <= nj <= GRID_H && is_empty_bnd[ni, nj]
                    w = (di == 0 || dj == 0) ? SMOOTH_AXIAL_W : SMOOTH_DIAG_W
                    lap += w * (counter[ni, nj] - cc)
                end
            end
            buf[idx] = cc + coef * lap
        end
        @inbounds for idx in 1:n_b
            i, j = empty_bnd[idx]
            counter[i, j] = buf[idx]
        end
    end
end

function count_components_8(mask::BitMatrix)::Int
    W, H = size(mask)
    visited = falses(W, H)
    queue = sizehint!(Tuple{Int,Int}[], 1024)
    n_comp = 0
    @inbounds for j in 1:H, i in 1:W
        if mask[i, j] && !visited[i, j]
            n_comp += 1
            visited[i, j] = true
            empty!(queue)
            push!(queue, (i, j))
            head = 1
            while head <= length(queue)
                ci, cj = queue[head]
                head += 1
                for dj in -1:1, di in -1:1
                    (di == 0 && dj == 0) && continue
                    ni, nj = ci + di, cj + dj
                    if 1 <= ni <= W && 1 <= nj <= H && mask[ni, nj] && !visited[ni, nj]
                        visited[ni, nj] = true
                        push!(queue, (ni, nj))
                    end
                end
            end
        end
    end
    return n_comp
end

function count_holes_4(mask::BitMatrix)::Int
    W, H = size(mask)
    visited = falses(W, H)
    queue = sizehint!(Tuple{Int,Int}[], 4096)

    function bfs_bg!(si::Int, sj::Int)
        visited[si, sj] = true
        empty!(queue)
        push!(queue, (si, sj))
        head = 1
        @inbounds while head <= length(queue)
            ci, cj = queue[head]
            head += 1
            if ci > 1 && !mask[ci - 1, cj] && !visited[ci - 1, cj]
                visited[ci - 1, cj] = true; push!(queue, (ci - 1, cj))
            end
            if ci < W && !mask[ci + 1, cj] && !visited[ci + 1, cj]
                visited[ci + 1, cj] = true; push!(queue, (ci + 1, cj))
            end
            if cj > 1 && !mask[ci, cj - 1] && !visited[ci, cj - 1]
                visited[ci, cj - 1] = true; push!(queue, (ci, cj - 1))
            end
            if cj < H && !mask[ci, cj + 1] && !visited[ci, cj + 1]
                visited[ci, cj + 1] = true; push!(queue, (ci, cj + 1))
            end
        end
    end

    @inbounds for i in 1:W
        if !mask[i, 1] && !visited[i, 1]; bfs_bg!(i, 1); end
        if !mask[i, H] && !visited[i, H]; bfs_bg!(i, H); end
    end
    @inbounds for j in 2:(H - 1)
        if !mask[1, j] && !visited[1, j]; bfs_bg!(1, j); end
        if !mask[W, j] && !visited[W, j]; bfs_bg!(W, j); end
    end

    n_holes = 0
    @inbounds for j in 2:(H - 1), i in 2:(W - 1)
        if !mask[i, j] && !visited[i, j]
            n_holes += 1
            bfs_bg!(i, j)
        end
    end
    return n_holes
end

function front_radii_cells(occ::BitMatrix, inoc_xy::Tuple{Int,Int}, inoc::Symbol)::Vector{Float64}
    W, H = size(occ)
    cx, cy = Float64(inoc_xy[1]), Float64(inoc_xy[2])
    n_bins = inoc == :corner ? N_ANGLE_BINS_CORNER : N_ANGLE_BINS_CENTRE
    radii = zeros(Float64, n_bins)
    max_diag = hypot(Float64(W), Float64(H))

    for b in 1:n_bins
        θ = inoc == :corner ? (0.5 * π) * (b - 0.5) / n_bins : 2π * (b - 1) / n_bins
        ct, st = cos(θ), sin(θ)

        rmax = max_diag
        if ct > 1e-12
            rmax = min(rmax, (W - cx) / ct)
        elseif ct < -1e-12
            rmax = min(rmax, (1.0 - cx) / ct)
        end
        if st > 1e-12
            rmax = min(rmax, (H - cy) / st)
        elseif st < -1e-12
            rmax = min(rmax, (1.0 - cy) / st)
        end

        n_steps = floor(Int, rmax / RAY_STEP_CELLS)
        last_in = 0.0
        @inbounds for s_idx in 0:n_steps
            r = s_idx * RAY_STEP_CELLS
            gi = clamp(round(Int, cx + r * ct), 1, W)
            gj = clamp(round(Int, cy + r * st), 1, H)
            if occ[gi, gj]
                last_in = r
            end
        end
        radii[b] = last_in
    end
    return radii
end

function fourier_amplitudes(radii::Vector{Float64}, n_modes::Int)::Vector{Float64}
    N = length(radii)
    amps = zeros(Float64, n_modes)
    for n in 1:n_modes
        an = 0.0
        bn = 0.0
        @inbounds for b in 1:N
            θ = 2π * (b - 1) / N
            r = radii[b]
            an += r * cos(n * θ)
            bn += r * sin(n * θ)
        end
        amps[n] = hypot(2.0 * an / N, 2.0 * bn / N)
    end
    return amps
end

function count_lobes(radii::Vector{Float64}; periodic::Bool = true)::Int
    N = length(radii)
    smooth = Vector{Float64}(undef, N)
    if periodic
        win = 2 * LOBE_MA_HALF_WINDOW + 1
        @inbounds for b in 1:N
            acc = 0.0
            for k in (-LOBE_MA_HALF_WINDOW):LOBE_MA_HALF_WINDOW
                acc += radii[mod1(b + k, N)]
            end
            smooth[b] = acc / win
        end

        # Identify cyclic local maxima (one representative per plateau)
        peaks = Int[]
        @inbounds for i in 1:N
            prev = mod1(i - 1, N)
            if smooth[i] > smooth[prev]
                j = i
                steps = 0
                while steps < N && smooth[mod1(j + 1, N)] == smooth[i]
                    j = mod1(j + 1, N)
                    steps += 1
                end
                nxt = mod1(j + 1, N)
                if smooth[i] > smooth[nxt]
                    push!(peaks, i)
                end
            end
        end
        isempty(peaks) && return 0

        gmax = maximum(smooth)
        gmin = minimum(smooth)
        n_lobes = 0

        @inbounds for p in peaks
            h = smooth[p]
            if h >= gmax - 1e-12
                prom = h - gmin
            else
                min_l = h
                idx = mod1(p - 1, N)
                while idx != p && smooth[idx] <= h
                    smooth[idx] < min_l && (min_l = smooth[idx])
                    idx = mod1(idx - 1, N)
                end

                min_r = h
                idx = mod1(p + 1, N)
                while idx != p && smooth[idx] <= h
                    smooth[idx] < min_r && (min_r = smooth[idx])
                    idx = mod1(idx + 1, N)
                end
                prom = h - max(min_l, min_r)
            end
            prom >= LOBE_MIN_PROMINENCE && (n_lobes += 1)
        end
        return n_lobes
    else
        # Non-periodic moving average and interior peak prominence over 0-90 deg
        @inbounds for b in 1:N
            lo = max(1, b - LOBE_MA_HALF_WINDOW)
            hi = min(N, b + LOBE_MA_HALF_WINDOW)
            acc = 0.0
            for k in lo:hi
                acc += radii[k]
            end
            smooth[b] = acc / (hi - lo + 1)
        end

        peaks = Int[]
        @inbounds for i in 2:(N - 1)
            if smooth[i] > smooth[i - 1]
                j = i
                while j < N && smooth[j + 1] == smooth[i]
                    j += 1
                end
                if j < N && smooth[i] > smooth[j + 1]
                    push!(peaks, i)
                end
            end
        end
        isempty(peaks) && return 0

        n_lobes = 0
        @inbounds for p in peaks
            h = smooth[p]
            min_l = h
            idx = p - 1
            while idx >= 1 && smooth[idx] <= h
                smooth[idx] < min_l && (min_l = smooth[idx])
                idx -= 1
            end

            min_r = h
            idx = p + 1
            while idx <= N && smooth[idx] <= h
                smooth[idx] < min_r && (min_r = smooth[idx])
                idx += 1
            end
            prom = h - max(min_l, min_r)
            prom >= LOBE_MIN_PROMINENCE && (n_lobes += 1)
        end
        return n_lobes
    end
end

function compute_flux_concentration(edge_flux::Vector{Float64})::Float64
    isempty(edge_flux) && return NaN
    total = sum(edge_flux)
    total <= 0.0 && return NaN
    sorted = sort(edge_flux; rev = true)
    target = FLUX_CONC_FRAC * total
    acc = 0.0
    for (k, v) in enumerate(sorted)
        acc += v
        if acc >= target
            return k / length(sorted)
        end
    end
    return 1.0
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
    occ::BitMatrix,
    mesh::DelaunayMesh,
    active::BitVector,
    D::Vector{Float64},
    edge_flux::Vector{Float64},
    inoc_xy::Tuple{Int,Int},
    inoc::Symbol,
)::FrameRecord
    area    = count(occ)
    n_comp  = area > 0 ? count_components_8(occ) : 0
    n_holes = area > 0 ? count_holes_4(occ) : 0

    radii   = front_radii_cells(occ, inoc_xy, inoc)
    r_mean  = mean(radii)
    r_std   = std(radii; corrected = false)
    n_modes = inoc == :corner ? N_FOURIER_CORNER : N_FOURIER_CENTRE
    fourier = fourier_amplitudes(radii, n_modes)
    lobes   = count_lobes(radii; periodic = (inoc == :centre))
    f_conc  = compute_flux_concentration(edge_flux)

    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e] && D[e] > d_max
            d_max = D[e]
        end
    end
    draw_thresh = DRAW_MIN_REL_D * d_max

    draw_edges  = Int[]
    draw_D      = Float32[]
    orient_hist = zeros(Int, N_ORIENT_BINS)
    parent      = Dict{Int,Int}()

    n_veins  = 0
    cross_03 = 0
    cross_06 = 0
    cross_09 = 0
    rc_03 = CROSS_FRACS[1] * r_mean
    rc_06 = CROSS_FRACS[2] * r_mean
    rc_09 = CROSS_FRACS[3] * r_mean

    @inbounds for e in eachindex(D)
        active[e] || continue
        de = D[e]
        if d_max > 0.0 && de >= draw_thresh
            push!(draw_edges, e)
            push!(draw_D, Float32(de))
        end
        if de > FIXED_VEIN_D_THRESH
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
    n_vcomp = 0
    for k in keys(parent)
        uf_find(parent, k) == k && (n_vcomp += 1)
    end
    cycle_rank = n_veins - n_verts + n_vcomp

    if length(draw_edges) > 1
        ord = sortperm(draw_D)
        draw_edges = draw_edges[ord]
        draw_D     = draw_D[ord]
    end

    return FrameRecord(
        t, copy(occ), d_max, draw_edges, draw_D,
        area, n_comp, n_holes, r_mean, r_std, fourier, lobes, f_conc,
        n_veins, cycle_rank, cross_03, cross_06, cross_09, orient_hist,
    )
end

function check_inoc_connected_active(
    mesh::DelaunayMesh,
    active::BitVector,
    is_frontier::BitVector,
)::Tuple{Bool,Int}
    n_nodes = length(mesh.xs)
    vis = falses(n_nodes)
    q = Int[CENTRE_NODE_ID]
    vis[CENTRE_NODE_ID] = true
    head = 1
    n_conn_frontier = 0
    @inbounds while head <= length(q)
        u = q[head]
        head += 1
        for (v, e) in mesh.adj[u]
            if active[e] && !vis[v]
                vis[v] = true
                push!(q, v)
                if is_frontier[v]
                    n_conn_frontier += 1
                end
            end
        end
    end
    return (n_conn_frontier > 0, n_conn_frontier)
end

function print_debug_status(
    t::Float64,
    occ::BitMatrix,
    mesh::DelaunayMesh,
    active::BitVector,
    D::Vector{Float64},
    is_frontier::BitVector,
    ws::SolverWorkspace,
    empty_bnd::Vector{Tuple{Int,Int}},
    counter::Matrix{Float64},
    delivered::Float64,
    expected::Float64,
    step_fb::Int,
    fallback_total::Int,
    fill_thresh::Float64,
)
    n_active_nodes = 0
    n_frontier_all = 0
    @inbounds for u in eachindex(mesh.xs)
        if occ[mesh.cell_i[u], mesh.cell_j[u]]
            n_active_nodes += 1
            is_frontier[u] && (n_frontier_all += 1)
        end
    end
    n_active_edges = count(active)
    n_frontier_conn = length(ws.edge_nodes)
    inoc_conn_act, n_frontier_act = check_inoc_connected_active(mesh, active, is_frontier)
    inoc_conn_solve = n_frontier_conn > 0

    n_bnd_pos = 0
    max_ctr = 0.0
    @inbounds for (ei, ej) in empty_bnd
        c = counter[ei, ej]
        if c > 0.0
            n_bnd_pos += 1
            c > max_ctr && (max_ctr = c)
        end
    end

    active_D = Float64[D[e] for e in eachindex(D) if active[e]]
    d_max = isempty(active_D) ? 0.0 : maximum(active_D)
    d_med = isempty(active_D) ? 0.0 : median(active_D)

    println(
        "[DEBUG t=$(fmt_fixed(t, 1))] area=$(count(occ)) | active_nodes=$(n_active_nodes) active_edges=$(n_active_edges) " *
        "| N_frontier=$(n_frontier_all) (conn_act=$(n_frontier_act), conn_solve=$(n_frontier_conn)) " *
        "| inoc_conn=(act=$(inoc_conn_act), solve=$(inoc_conn_solve)) " *
        "| delivered=$(fmt_fixed(delivered, 6))/$(fmt_fixed(expected, 6)) " *
        "| fb=$(step_fb) (tot=$(fallback_total)) " *
        "| bnd_pos=$(n_bnd_pos)/$(length(empty_bnd)) " *
        "| max_ctr=$(fmt_fixed(max_ctr, 6))/$(fmt_fixed(fill_thresh, 6)) " *
        "| D_max=$(d_max) D_med=$(d_med)"
    )
end

function run_simulation(mesh::DelaunayMesh, cfg, n_smooth_sub::Int)
    n_nodes = length(mesh.xs)
    n_edges = length(mesh.eu)
    occ          = init_body_mask(cfg.inoc_xy)
    is_empty_bnd = falses(GRID_W, GRID_H)
    empty_bnd    = sizehint!(Tuple{Int,Int}[], 4096)
    is_frontier  = falses(n_nodes)
    counter      = zeros(Float64, GRID_W, GRID_H)
    smooth_buf   = Float64[]
    vor_fx       = sizehint!(Float64[], 1024)
    vor_fy       = sizehint!(Float64[], 1024)
    vor_assign   = sizehint!(Int[], 4096)
    vor_counts   = sizehint!(Int[], 1024)
    filled       = sizehint!(Tuple{Int,Int,Float64}[], 256)

    active = falses(n_edges)
    D      = zeros(Float64, n_edges)
    ws     = SolverWorkspace(n_nodes, n_edges)

    # Activate initial disc edges
    @inbounds for e in 1:n_edges
        u, v = mesh.eu[e], mesh.ev[e]
        if occ[mesh.cell_i[u], mesh.cell_j[u]] && occ[mesh.cell_i[v], mesh.cell_j[v]]
            active[e] = true
            D[e] = cfg.D0
        end
    end
    update_empty_boundary!(is_empty_bnd, empty_bnd, occ)
    update_frontier!(is_frontier, mesh, occ)
    solve_kirchhoff!(ws, mesh, active, D, is_frontier, cfg.mode, cfg.Q0, cfg.D0)

    n_max_steps     = round(Int, cfg.tmax / cfg.dt)
    frame_steps     = max(1, round(Int, cfg.frame_every / cfg.dt))
    debug_steps     = max(1, round(Int, DEBUG_INTERVAL_T / cfg.dt))
    max_stall_steps = max(1, round(Int, STALL_WINDOW_T / cfg.dt))
    fill_thresh     = 1.0 / cfg.fill_rate

    frames         = FrameRecord[]
    warnings       = String[]
    max_res        = 0.0
    max_mb_err     = 0.0
    fallback_total = 0
    stop_reason    = "tmax"
    last_area      = count(occ)
    last_growth_t  = 0.0
    stall_steps    = 0

    push!(frames, measure_frame(0.0, occ, mesh, active, D, ws.edge_flux, cfg.inoc_xy, cfg.inoc))

    for step in 1:n_max_steps
        t = step * cfg.dt

        ok, res, wmsg = solve_kirchhoff!(ws, mesh, active, D, is_frontier, cfg.mode, cfg.Q0, cfg.D0)
        if isfinite(res) && res > max_res
            max_res = res
        end
        if !isempty(wmsg)
            push!(warnings, "step $step (t=$(fmt_fixed(t, 2))): $wmsg")
        end

        step_delivered = 0.0
        step_fb = 0
        expected = cfg.Q0 * cfg.dt

        if ok
            delivered, n_fb = deliver_flux_to_counters!(
                counter, mesh, ws.edge_nodes, ws.edge_flux,
                empty_bnd, cfg.dt, vor_fx, vor_fy, vor_assign, vor_counts,
            )
            step_delivered = delivered
            step_fb = n_fb
            fallback_total += n_fb
            mb_err = abs(delivered - expected) / expected
            mb_err > max_mb_err && (max_mb_err = mb_err)
            @assert mb_err <= MASS_BALANCE_TOL "Mass-balance check failed at step $step: rel_err=$mb_err > $MASS_BALANCE_TOL (delivered=$delivered, expected=$expected)"

            if cfg.smooth > 0.0
                smooth_counters!(counter, smooth_buf, is_empty_bnd, empty_bnd, cfg.smooth, cfg.dt, n_smooth_sub)
            end

            # Grow body wherever counter >= 1/fill; subtract threshold and keep surplus
            empty!(filled)
            @inbounds for (ei, ej) in empty_bnd
                c = counter[ei, ej]
                if c >= fill_thresh
                    occ[ei, ej] = true
                    surplus = c - fill_thresh
                    counter[ei, ej] = 0.0
                    push!(filled, (ei, ej, surplus))
                end
            end

            if !isempty(filled)
                update_empty_boundary!(is_empty_bnd, empty_bnd, occ)
                update_frontier!(is_frontier, mesh, occ)

                # Transfer surplus to empty 8-neighbours (or nearest empty boundary cell if hole closed)
                @inbounds for (fi, fj, surplus) in filled
                    surplus <= 0.0 && continue
                    n_nbr = 0
                    for dj in -1:1, di in -1:1
                        (di == 0 && dj == 0) && continue
                        ni, nj = fi + di, fj + dj
                        if 1 <= ni <= GRID_W && 1 <= nj <= GRID_H && is_empty_bnd[ni, nj]
                            n_nbr += 1
                        end
                    end
                    if n_nbr > 0
                        share = surplus / n_nbr
                        for dj in -1:1, di in -1:1
                            (di == 0 && dj == 0) && continue
                            ni, nj = fi + di, fj + dj
                            if 1 <= ni <= GRID_W && 1 <= nj <= GRID_H && is_empty_bnd[ni, nj]
                                counter[ni, nj] += share
                            end
                        end
                    elseif !isempty(empty_bnd)
                        best_i, best_j = empty_bnd[1]
                        best_d2 = (best_i - fi)^2 + (best_j - fj)^2
                        for b in 2:length(empty_bnd)
                            ei, ej = empty_bnd[b]
                            d2 = (ei - fi)^2 + (ej - fj)^2
                            if d2 < best_d2
                                best_d2 = d2
                                best_i = ei
                                best_j = ej
                            end
                        end
                        counter[best_i, best_j] += surplus
                    end
                end

                @inbounds for e in 1:n_edges
                    active[e] && continue
                    u, v = mesh.eu[e], mesh.ev[e]
                    if occ[mesh.cell_i[u], mesh.cell_j[u]] && occ[mesh.cell_i[v], mesh.cell_j[v]]
                        active[e] = true
                        D[e] = cfg.D0
                    end
                end
            end
        end

        # Adapt vein conductivities
        mu = cfg.mu
        ad = cfg.ad
        r  = cfg.r
        dt = cfg.dt
        @inbounds for e in 1:n_edges
            active[e] || continue
            qm = abs(ws.q[e])^mu
            fq = qm / (1.0 + ad * qm)
            D[e] = max(0.0, D[e] + dt * (fq - r * D[e]))
        end

        cur_area = count(occ)
        if cur_area > last_area
            last_area = cur_area
            last_growth_t = t
            stall_steps = 0
        else
            stall_steps += 1
        end

        if cfg.debug && (step % debug_steps == 0)
            print_debug_status(
                t, occ, mesh, active, D, is_frontier, ws, empty_bnd, counter,
                step_delivered, expected, step_fb, fallback_total, fill_thresh,
            )
        end

        hit_stop = if cfg.stop == :wall
            near_wall(occ)
        elseif cfg.stop == :far
            near_far_point(occ)
        else
            false
        end

        if !hit_stop && step < n_max_steps && stall_steps >= max_stall_steps
            error("Stall detected at t=$(fmt_fixed(t, 2)): area=$(cur_area) has not increased for $(fmt_fixed(t - last_growth_t, 2)) time units (limit $(STALL_WINDOW_T)) while t < tmax=$(cfg.tmax) and stop=$(cfg.stop) not triggered.")
        end

        done = hit_stop || (step == n_max_steps)
        if hit_stop
            stop_reason = String(cfg.stop)
        end

        if (step % frame_steps == 0) || done
            push!(frames, measure_frame(t, occ, mesh, active, D, ws.edge_flux, cfg.inoc_xy, cfg.inoc))
        end

        done && break
    end

    return (
        frames         = frames,
        stop_reason    = stop_reason,
        max_res        = max_res,
        max_mb_err     = max_mb_err,
        fallback_total = fallback_total,
        warnings       = warnings,
    )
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

function draw_coupled_panel!(ax::Axis, mesh::DelaunayMesh, fr::FrameRecord, d_ref::Float64, xs, ys)
    body_z = Float32.(fr.occ)
    heatmap!(ax, xs, ys, body_z; colormap = [BG_COLOR, BODY_COLOR], colorrange = (0.0f0, 1.0f0))
    segs, widths, colors = build_segments(mesh, fr, d_ref)
    if !isempty(segs)
        linesegments!(ax, segs; linewidth = widths, color = colors,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end
    xlims!(ax, 1.0, Float64(GRID_W))
    ylims!(ax, 1.0, Float64(GRID_H))
end

function write_demo_mp4(
    mesh::DelaunayMesh,
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    d_ref::Float64,
    out_path::AbstractString,
)
    xs = collect(1.0:GRID_W)
    ys = collect(1.0:GRID_H)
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
        ax.title = "$(case_name) — t = $(fmt_fixed(fr.t, 1)) — area = $(fr.area) — lobes = $(fr.lobe_count)"
        draw_coupled_panel!(ax, mesh, fr, d_ref, xs, ys)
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
    xs = collect(1.0:GRID_W)
    ys = collect(1.0:GRID_H)
    t_final = frames[end].t
    selected = FrameRecord[
        argmin(fr -> abs(fr.t - frac * t_final), frames)
        for frac in KEYFRAME_FRACS
    ]

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    Label(fig[0, 1:KEYFRAME_COLS], "$(case_name) — keyframes (body + veins D^(1/4))";
          fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    for (k, fr) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x (cells)" : ""
        ylabel = col == 1 ? "y (cells)" : ""

        ax = Axis(fig[row, col];
                  title = "t = $(fmt_fixed(fr.t, 1)) — area = $(fr.area) — lobes = $(fr.lobe_count)",
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel,
                  backgroundcolor = BG_COLOR)
        draw_coupled_panel!(ax, mesh, fr, d_ref, xs, ys)
    end

    Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1];
             colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    save(out_path, fig)
    return out_path
end

function write_metrics_csv(frames::Vector{FrameRecord}, out_path::AbstractString)
    pairs = Pair{Symbol,AbstractVector}[
        :t            => Float64[fr.t for fr in frames],
        :area         => Int[fr.area for fr in frames],
        :n_components => Int[fr.n_components for fr in frames],
        :n_holes      => Int[fr.n_holes for fr in frames],
        :r_mean       => Float64[fr.r_mean for fr in frames],
        :r_std        => Float64[fr.r_std for fr in frames],
    ]
    n_fourier = isempty(frames) ? N_FOURIER_CENTRE : length(frames[1].fourier)
    for n in 1:n_fourier
        push!(pairs, Symbol("fourier_$(n)") => Float64[fr.fourier[n] for fr in frames])
    end
    push!(pairs, :lobe_count => Int[fr.lobe_count for fr in frames])
    push!(pairs, :flux_conc  => Float64[fr.flux_conc for fr in frames])
    push!(pairs, :n_veins    => Int[fr.n_veins for fr in frames])
    push!(pairs, :cycle_rank => Int[fr.cycle_rank for fr in frames])
    push!(pairs, :cross_03   => Int[fr.cross_03 for fr in frames])
    push!(pairs, :cross_06   => Int[fr.cross_06 for fr in frames])
    push!(pairs, :cross_09   => Int[fr.cross_09 for fr in frames])
    for b in 1:N_ORIENT_BINS
        lo = round(Int, (b - 1) * ORIENT_BIN_DEG)
        hi = round(Int, b * ORIENT_BIN_DEG)
        col_sym = Symbol("orient_$(lpad(lo, 3, '0'))_$(lpad(hi, 3, '0'))")
        push!(pairs, col_sym => Int[fr.orient_hist[b] for fr in frames])
    end
    CSV.write(out_path, (; pairs...))
    return out_path
end

function top_two_modes(fourier::Vector{Float64})
    order = sortperm(fourier; rev = true)
    return ((order[1], fourier[order[1]]), (order[2], fourier[order[2]]))
end

json_num(x::Float64) = isfinite(x) ? x : nothing

function write_rstar_png(
    mesh::DelaunayMesh,
    fr::FrameRecord,
    seed::Int,
    r_star::Float64,
    reached::Bool,
    d_ref::Float64,
    out_path::AbstractString,
)
    xs = collect(1.0:GRID_W)
    ys = collect(1.0:GRID_H)
    fig = Figure(size = RSTAR_FIG_SIZE)
    title_str = if reached
        "seed $(seed) | t=$(fmt_fixed(fr.t, 1)) | r=$(fmt_fixed(fr.r_mean, 1)) | lobes=$(fr.lobe_count)"
    else
        "seed $(seed) | R*=$(fmt_fixed(r_star, 0)) unreached (r=$(fmt_fixed(fr.r_mean, 1)))"
    end
    ax = Axis(fig[1, 1];
              title = title_str,
              titlesize = 13,
              aspect = DataAspect(),
              backgroundcolor = BG_COLOR)
    hidedecorations!(ax)
    draw_coupled_panel!(ax, mesh, fr, d_ref, xs, ys)
    save(out_path, fig)
    return out_path
end

function write_summary_json(
    cfg,
    sim,
    frames::Vector{FrameRecord},
    r_star::Float64,
    rstar_idx::Union{Int,Nothing},
    wall_s::Float64,
    out_path::AbstractString,
)
    final = frames[end]
    reached = rstar_idx !== nothing
    rfr = reached ? frames[rstar_idx] : nothing
    rstar_m1, rstar_a1 = if rfr === nothing
        (nothing, nothing)
    else
        (m1, a1), _ = top_two_modes(rfr.fourier)
        (m1, json_num(a1))
    end

    payload = (
        case_name           = cfg.case_name,
        mode                = String(cfg.mode),
        inoc                = String(cfg.inoc),
        stop_mode           = String(cfg.stop),
        seed                = cfg.seed,
        r_star              = r_star,
        r_star_reached      = reached,
        r_star_t            = rfr === nothing ? nothing : json_num(rfr.t),
        r_star_area         = rfr === nothing ? nothing : rfr.area,
        r_star_r_mean       = rfr === nothing ? nothing : json_num(rfr.r_mean),
        r_star_r_std        = rfr === nothing ? nothing : json_num(rfr.r_std),
        r_star_lobe_count   = rfr === nothing ? nothing : rfr.lobe_count,
        r_star_top_mode_n   = rstar_m1,
        r_star_top_mode_amp = rstar_a1,
        r_star_flux_conc    = rfr === nothing ? nothing : json_num(rfr.flux_conc),
        r_star_n_veins      = rfr === nothing ? nothing : rfr.n_veins,
        r_star_cycle_rank   = rfr === nothing ? nothing : rfr.cycle_rank,
        r_star_holes        = rfr === nothing ? nothing : rfr.n_holes,
        final_t             = json_num(final.t),
        final_area          = final.area,
        final_r_mean        = json_num(final.r_mean),
        stop_reason         = sim.stop_reason,
        fallbacks           = sim.fallback_total,
        max_mb_err          = json_num(sim.max_mb_err),
        max_res             = json_num(sim.max_res),
        wall_s              = json_num(wall_s),
    )
    open(out_path, "w") do io
        JSON3.pretty(io, payload)
        println(io)
    end
    return out_path
end

function run_single_case(cfg; log_smooth::Bool = true)
    wall_t0 = time()
    n_smooth_sub = if log_smooth
        check_smooth_stability(cfg)
    elseif cfg.smooth <= 0.0
        0
    else
        max(1, ceil(Int, cfg.dt * cfg.smooth * SMOOTH_MAX_WDEG / SMOOTH_CFL_SAFETY))
    end

    out_dir = joinpath(cfg.out_root, cfg.case_name)
    mkpath(out_dir)

    mesh = build_delaunay_mesh(cfg.nodes, cfg.inoc_xy, cfg.seed)
    sim  = run_simulation(mesh, cfg, n_smooth_sub)
    frames = sim.frames
    d_ref = maximum(fr -> fr.D_max, frames)
    d_ref = d_ref > 0.0 ? d_ref : FALLBACK_DREF

    r_star = cfg.inoc == :corner ? R_STAR_CORNER : R_STAR_CENTRE
    rstar_idx = findfirst(fr -> fr.r_mean >= r_star, frames)
    rstar_fr = rstar_idx === nothing ? frames[end] : frames[rstar_idx]

    write_demo_mp4(mesh, frames, cfg.case_name, d_ref, joinpath(out_dir, "demo.mp4"))
    write_keyframes_png(mesh, frames, cfg.case_name, d_ref, joinpath(out_dir, "keyframes.png"))
    write_metrics_csv(frames, joinpath(out_dir, "metrics.csv"))
    write_rstar_png(mesh, rstar_fr, cfg.seed, r_star, rstar_idx !== nothing, d_ref, joinpath(out_dir, "rstar.png"))

    for w in sim.warnings
        println(stderr, "Solver warning ($(cfg.case_name)): $w")
    end

    final = frames[end]
    (m1, a1), (m2, a2) = top_two_modes(final.fourier)
    wall_s = time() - wall_t0

    write_summary_json(cfg, sim, frames, r_star, rstar_idx, wall_s, joinpath(out_dir, "summary.json"))

    rstar_tag = rstar_idx === nothing ? "unreached" : "t=$(fmt_fixed(rstar_fr.t, 1)),rstd=$(fmt_fixed(rstar_fr.r_std, 2)),lobes=$(rstar_fr.lobe_count)"
    println("$(cfg.case_name) | mode=$(cfg.mode) | inoc=$(cfg.inoc) | seed=$(cfg.seed) | stop=$(sim.stop_reason) | t=$(fmt_fixed(final.t, 1)) | area=$(final.area) | comp=$(final.n_components) | holes=$(final.n_holes) | r_mean=$(fmt_fixed(final.r_mean, 2)) | r_std=$(fmt_fixed(final.r_std, 3)) | top_modes=n$(m1)($(fmt_fixed(a1, 3))),n$(m2)($(fmt_fixed(a2, 3))) | lobes=$(final.lobe_count) | flux_conc=$(fmt_fixed(final.flux_conc, 4)) | veins=$(final.n_veins) | cycle_rank=$(final.cycle_rank) | rstar=($(rstar_tag)) | fallbacks=$(sim.fallback_total) | max_mb_err=$(sim.max_mb_err) | max_res=$(sim.max_res) | wall_s=$(fmt_fixed(wall_s, 2))")
    flush(stdout)
end

function run_sweep(base_cfg)
    sweep_t0 = time()
    check_smooth_stability(base_cfg)
    specs = (
        (:flux,    :centre, :wall),
        (:uniform, :centre, :wall),
        (:flux,    :corner, :far),
        (:uniform, :corner, :far),
    )
    n_total = length(specs) * length(SWEEP_SEEDS)
    done_count = 0
    for (mode, inoc, stop_mode) in specs
        for seed in SWEEP_SEEDS
            done_count += 1
            run_cfg = merge(base_cfg, (
                case_name = joinpath("$(mode)_$(inoc)", "seed_$(seed)"),
                mode      = mode,
                inoc      = inoc,
                inoc_xy   = inoc == :centre ? INOC_CENTRE : INOC_CORNER,
                stop      = stop_mode,
                seed      = seed,
            ))
            run_single_case(run_cfg; log_smooth = false)
        end
    end
    total_s = time() - sweep_t0
    println("SWEEP COMPLETE: $(done_count)/$(n_total) runs finished in $(fmt_fixed(total_s, 2)) s")
    flush(stdout)
end

function main()
    cfg = parse_args(ARGS)
    if cfg.sweep
        run_sweep(cfg)
    else
        run_single_case(cfg)
    end
end

main()
