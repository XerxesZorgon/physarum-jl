# scripts/spikes/spike_veins_continuum.jl
#
# Spike S2b: Vein layer as a continuum field (N3, Hu-Cai) inside a prescribed growing disc.
# Usage:
#   julia --project scripts/spikes/spike_veins_continuum.jl [--case NAME] [--gamma FLOAT]
#       [--r0 FLOAT] [--Dm FLOAT] [--dt FLOAT] [--tgrow FLOAT] [--Q0 FLOAT]
#       [--seed N] [--frame-every FLOAT] [--out DIR]

include(joinpath(@__DIR__, "..", "cli_common.jl"))
using CairoMakie, CSV, LinearAlgebra, Random, SparseArrays, Statistics

const GRID_W                 = 300
const GRID_H                 = 300
const CELL_H                 = 1.0
const CENTRE_X               = 150
const CENTRE_Y               = 150
const R_START                = 5.0
const R_END                  = 140.0
const SOURCE_RADIUS          = 2.0
const EDGE_BAND_WIDTH        = 6.0

const DEFAULT_CASE           = "default"
const DEFAULT_OUT_DIR        = joinpath("figures", "spikes", "S2b")
const DEFAULT_R0             = 0.1
const DEFAULT_DM             = 0.5
const DEFAULT_GAMMA          = 0.75
const DEFAULT_DT             = 0.2
const DEFAULT_TGROW          = 200.0
const DEFAULT_Q0             = 1.0
const DEFAULT_SEED           = 1
const DEFAULT_FRAME_EVERY    = 2.0

const INIT_M_MAX             = 0.01
const M_DECAY_EPS            = 1e-12
const STABILITY_DIM_FACTOR   = 4.0
const SYM_ASSERT_TOL         = 1e-12
const RES_ASSERT_TOL         = 1e-8
const VEIN_THRESH_FRAC       = 0.10
const CROSS_FRACS            = (0.3, 0.6, 0.9)
const N_CIRCLE_SAMPLES       = 1440
const N_ORIENT_BINS          = 18
const ORIENT_BIN_DEG         = 10.0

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
const OUTLINE_LINEWIDTH      = 1.5
const HEATMAP_CMAP           = :inferno
const FALLBACK_VMAX          = 1e-4

struct FrameRecord
    t::Float64
    radius::Float64
    m2::Matrix{Float32}
    max_m2::Float64
    n_vein_cells::Int
    n_components::Int
    n_holes::Int
    cross_03::Int
    cross_06::Int
    cross_09::Int
    orient_hist::Vector{Float64}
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
    println("Usage: julia --project scripts/spikes/spike_veins_continuum.jl [options]")
    println("  --case NAME          Case subdirectory name (default: $DEFAULT_CASE)")
    println("  --gamma FLOAT        Metabolic exponent gamma > 0 (default: $DEFAULT_GAMMA)")
    println("  --r0 FLOAT           Background permeability r0 > 0 (default: $DEFAULT_R0)")
    println("  --Dm FLOAT           Conductivity diffusivity Dm >= 0 (default: $DEFAULT_DM)")
    println("  --dt FLOAT           Explicit m time step dt > 0 (default: $DEFAULT_DT)")
    println("  --tgrow FLOAT        Growth duration in model-time units (default: $DEFAULT_TGROW)")
    println("  --Q0 FLOAT           Total source inflow Q0 > 0 (default: $DEFAULT_Q0)")
    println("  --seed N             RNG seed (default: $DEFAULT_SEED)")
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
    r0          = DEFAULT_R0
    Dm          = DEFAULT_DM
    gamma       = DEFAULT_GAMMA
    dt          = DEFAULT_DT
    tgrow       = DEFAULT_TGROW
    Q0          = DEFAULT_Q0
    seed        = DEFAULT_SEED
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
        elseif arg == "--gamma"
            gamma = parse_float(require_flag_val(args, i, "--gamma", print_usage), "--gamma")
            i += 2
        elseif arg == "--r0"
            r0 = parse_float(require_flag_val(args, i, "--r0", print_usage), "--r0")
            i += 2
        elseif arg == "--Dm"
            Dm = parse_float(require_flag_val(args, i, "--Dm", print_usage), "--Dm"; allow_zero = true)
            i += 2
        elseif arg == "--dt"
            dt = parse_float(require_flag_val(args, i, "--dt", print_usage), "--dt")
            i += 2
        elseif arg == "--tgrow"
            tgrow = parse_float(require_flag_val(args, i, "--tgrow", print_usage), "--tgrow")
            i += 2
        elseif arg == "--Q0"
            Q0 = parse_float(require_flag_val(args, i, "--Q0", print_usage), "--Q0")
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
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
        r0          = r0,
        Dm          = Dm,
        gamma       = gamma,
        dt          = dt,
        tgrow       = tgrow,
        Q0          = Q0,
        seed        = seed,
        frame_every = frame_every,
    )
end

function check_stability(cfg)
    dt_max = cfg.Dm > 0.0 ? (CELL_H * CELL_H) / (STABILITY_DIM_FACTOR * cfg.Dm) : Inf
    if !(cfg.dt <= dt_max)
        println(stderr, "Stability check FAILED: dt=$(cfg.dt) > dt_diff_max=$(dt_max) (h=$CELL_H, D_m=$(cfg.Dm))")
        exit(1)
    end
    println("Stability check PASSED: dt=$(cfg.dt) <= dt_diff_max=$(dt_max) (h=$CELL_H, D_m=$(cfg.Dm)); decay guard eps=$(M_DECAY_EPS)")
end

function precompute_distances()::Matrix{Float64}
    dist = Matrix{Float64}(undef, GRID_W, GRID_H)
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        dist[i, j] = hypot(i - CENTRE_X, j - CENTRE_Y)
    end
    return dist
end

function update_body_and_seed_m!(
    in_body::BitMatrix,
    mx::Matrix{Float64},
    my::Matrix{Float64},
    dist::Matrix{Float64},
    R::Float64,
    rng::AbstractRNG,
)::Int
    n_active = 0
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        if dist[i, j] <= R
            if !in_body[i, j]
                in_body[i, j] = true
                θ = 2π * rand(rng)
                mag = INIT_M_MAX * sqrt(rand(rng))
                mx[i, j] = mag * cos(θ)
                my[i, j] = mag * sin(θ)
            end
            n_active += 1
        else
            in_body[i, j] = false
            mx[i, j] = 0.0
            my[i, j] = 0.0
        end
    end
    return n_active
end

mutable struct EllipticWorkspace
    row_of::Matrix{Int}
    active_i::Vector{Int}
    active_j::Vector{Int}
    Kxx::Matrix{Float64}
    Kxy::Matrix{Float64}
    Kyy::Matrix{Float64}
    I_coo::Vector{Int}
    J_coo::Vector{Int}
    V_coo::Vector{Float64}
    tri_deg::Vector{Int}
    p::Matrix{Float64}
    px::Matrix{Float64}
    py::Matrix{Float64}
    last_n_unknowns::Int
    last_factor::Any
end

function EllipticWorkspace()
    max_cells = GRID_W * GRID_H
    return EllipticWorkspace(
        zeros(Int, GRID_W, GRID_H),
        sizehint!(Int[], max_cells),
        sizehint!(Int[], max_cells),
        zeros(Float64, GRID_W, GRID_H),
        zeros(Float64, GRID_W, GRID_H),
        zeros(Float64, GRID_W, GRID_H),
        sizehint!(Int[], 9 * max_cells),
        sizehint!(Int[], 9 * max_cells),
        sizehint!(Float64[], 9 * max_cells),
        sizehint!(Int[], max_cells),
        zeros(Float64, GRID_W, GRID_H),
        zeros(Float64, GRID_W, GRID_H),
        zeros(Float64, GRID_W, GRID_H),
        -1,
        nothing,
    )
end

@inline function push_sym_tri!(
    I_coo::Vector{Int}, J_coo::Vector{Int}, V_coo::Vector{Float64},
    ra::Int, rb::Int, rc::Int,
    kxx::Float64, kxy::Float64, kyy::Float64,
    sxy::Float64,
)
    wxx = 0.25 * kxx
    wyy = 0.25 * kyy
    wxy = 0.25 * sxy * kxy

    maa = wxx + wyy + 2.0 * wxy
    mab = -wxx - wxy
    mac = -wyy - wxy
    mbc = wxy

    if ra > 0
        push!(I_coo, ra); push!(J_coo, ra); push!(V_coo, maa)
        if rb > 0
            push!(I_coo, ra); push!(J_coo, rb); push!(V_coo, mab)
            push!(I_coo, rb); push!(J_coo, ra); push!(V_coo, mab)
        end
        if rc > 0
            push!(I_coo, ra); push!(J_coo, rc); push!(V_coo, mac)
            push!(I_coo, rc); push!(J_coo, ra); push!(V_coo, mac)
        end
    end
    if rb > 0
        push!(I_coo, rb); push!(J_coo, rb); push!(V_coo, wxx)
        if rc > 0
            push!(I_coo, rb); push!(J_coo, rc); push!(V_coo, mbc)
            push!(I_coo, rc); push!(J_coo, rb); push!(V_coo, mbc)
        end
    end
    if rc > 0
        push!(I_coo, rc); push!(J_coo, rc); push!(V_coo, wyy)
    end
end

function solve_pressure!(
    ws::EllipticWorkspace,
    in_body::BitMatrix,
    dist::Matrix{Float64},
    mx::Matrix{Float64},
    my::Matrix{Float64},
    R::Float64,
    r0::Float64,
    Q0::Float64,
    check_sym::Bool,
)::Tuple{Float64,Float64}
    fill!(ws.row_of, 0)
    empty!(ws.active_i)
    empty!(ws.active_j)

    n_unknowns = 0
    n_src = 0
    n_sink = 0
    band_lo = max(0.0, R - EDGE_BAND_WIDTH)

    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        if in_body[i, j]
            mxi = mx[i, j]
            myi = my[i, j]
            ws.Kxx[i, j] = r0 + mxi * mxi
            ws.Kxy[i, j] = mxi * myi
            ws.Kyy[i, j] = r0 + myi * myi

            d = dist[i, j]
            if d <= SOURCE_RADIUS
                n_src += 1
            elseif d >= band_lo
                n_sink += 1
            end

            if !(i == CENTRE_X && j == CENTRE_Y)
                n_unknowns += 1
                ws.row_of[i, j] = n_unknowns
                push!(ws.active_i, i)
                push!(ws.active_j, j)
            end
        end
    end

    @assert n_src > 0 && n_sink > 0 "Expected positive source ($n_src) and sink ($n_sink) counts at R=$R"

    empty!(ws.I_coo)
    empty!(ws.J_coo)
    empty!(ws.V_coo)
    resize!(ws.tri_deg, n_unknowns)
    fill!(ws.tri_deg, 0)

    # Assemble 4-corner-triangle symmetric FE stiffness over all 2x2 plaquettes
    @inbounds for j in 1:(GRID_H - 1), i in 1:(GRID_W - 1)
        b00 = in_body[i, j]
        b10 = in_body[i + 1, j]
        b01 = in_body[i, j + 1]
        b11 = in_body[i + 1, j + 1]
        (b00 | b10 | b01 | b11) || continue

        r00 = ws.row_of[i, j]
        r10 = ws.row_of[i + 1, j]
        r01 = ws.row_of[i, j + 1]
        r11 = ws.row_of[i + 1, j + 1]

        # T1: corner (0,0), b=(1,0), c=(0,1), sx=+1, sy=+1 -> sxy=+1
        if b00 && b10 && b01
            kxx = (ws.Kxx[i, j] + ws.Kxx[i + 1, j] + ws.Kxx[i, j + 1]) / 3.0
            kxy = (ws.Kxy[i, j] + ws.Kxy[i + 1, j] + ws.Kxy[i, j + 1]) / 3.0
            kyy = (ws.Kyy[i, j] + ws.Kyy[i + 1, j] + ws.Kyy[i, j + 1]) / 3.0
            push_sym_tri!(ws.I_coo, ws.J_coo, ws.V_coo, r00, r10, r01, kxx, kxy, kyy, 1.0)
            r00 > 0 && (ws.tri_deg[r00] += 1)
            r10 > 0 && (ws.tri_deg[r10] += 1)
            r01 > 0 && (ws.tri_deg[r01] += 1)
        end

        # T2: corner (1,0), b=(0,0), c=(1,1), sx=-1, sy=+1 -> sxy=-1
        if b10 && b00 && b11
            kxx = (ws.Kxx[i + 1, j] + ws.Kxx[i, j] + ws.Kxx[i + 1, j + 1]) / 3.0
            kxy = (ws.Kxy[i + 1, j] + ws.Kxy[i, j] + ws.Kxy[i + 1, j + 1]) / 3.0
            kyy = (ws.Kyy[i + 1, j] + ws.Kyy[i, j] + ws.Kyy[i + 1, j + 1]) / 3.0
            push_sym_tri!(ws.I_coo, ws.J_coo, ws.V_coo, r10, r00, r11, kxx, kxy, kyy, -1.0)
            r10 > 0 && (ws.tri_deg[r10] += 1)
            r00 > 0 && (ws.tri_deg[r00] += 1)
            r11 > 0 && (ws.tri_deg[r11] += 1)
        end

        # T3: corner (0,1), b=(1,1), c=(0,0), sx=+1, sy=-1 -> sxy=-1
        if b01 && b11 && b00
            kxx = (ws.Kxx[i, j + 1] + ws.Kxx[i + 1, j + 1] + ws.Kxx[i, j]) / 3.0
            kxy = (ws.Kxy[i, j + 1] + ws.Kxy[i + 1, j + 1] + ws.Kxy[i, j]) / 3.0
            kyy = (ws.Kyy[i, j + 1] + ws.Kyy[i + 1, j + 1] + ws.Kyy[i, j]) / 3.0
            push_sym_tri!(ws.I_coo, ws.J_coo, ws.V_coo, r01, r11, r00, kxx, kxy, kyy, -1.0)
            r01 > 0 && (ws.tri_deg[r01] += 1)
            r11 > 0 && (ws.tri_deg[r11] += 1)
            r00 > 0 && (ws.tri_deg[r00] += 1)
        end

        # T4: corner (1,1), b=(0,1), c=(1,0), sx=-1, sy=-1 -> sxy=+1
        if b11 && b01 && b10
            kxx = (ws.Kxx[i + 1, j + 1] + ws.Kxx[i, j + 1] + ws.Kxx[i + 1, j]) / 3.0
            kxy = (ws.Kxy[i + 1, j + 1] + ws.Kxy[i, j + 1] + ws.Kxy[i + 1, j]) / 3.0
            kyy = (ws.Kyy[i + 1, j + 1] + ws.Kyy[i, j + 1] + ws.Kyy[i + 1, j]) / 3.0
            push_sym_tri!(ws.I_coo, ws.J_coo, ws.V_coo, r11, r01, r10, kxx, kxy, kyy, 1.0)
            r11 > 0 && (ws.tri_deg[r11] += 1)
            r01 > 0 && (ws.tri_deg[r01] += 1)
            r10 > 0 && (ws.tri_deg[r10] += 1)
        end
    end

    # Safety fallback for any 1-cell whisker on the circular boundary with zero triangles
    @inbounds for u in 1:n_unknowns
        ws.tri_deg[u] == 0 || continue
        i = ws.active_i[u]
        j = ws.active_j[u]
        for (di, dj) in ((-1, 0), (1, 0), (0, -1), (0, 1))
            ni, nj = i + di, j + dj
            if 1 <= ni <= GRID_W && 1 <= nj <= GRID_H && in_body[ni, nj]
                v = ws.row_of[ni, nj]
                k_edge = di != 0 ? 0.5 * (ws.Kxx[i, j] + ws.Kxx[ni, nj]) :
                                   0.5 * (ws.Kyy[i, j] + ws.Kyy[ni, nj])
                push!(ws.I_coo, u); push!(ws.J_coo, u); push!(ws.V_coo, k_edge)
                if v > 0
                    push!(ws.I_coo, v); push!(ws.J_coo, v); push!(ws.V_coo, k_edge)
                    push!(ws.I_coo, u); push!(ws.J_coo, v); push!(ws.V_coo, -k_edge)
                    push!(ws.I_coo, v); push!(ws.J_coo, u); push!(ws.V_coo, -k_edge)
                end
            end
        end
    end

    A = sparse(ws.I_coo, ws.J_coo, ws.V_coo, n_unknowns, n_unknowns)

    sym_err = 0.0
    if check_sym
        sym_err = norm(A - transpose(A)) / max(norm(A), 1e-30)
        @assert sym_err <= SYM_ASSERT_TOL "Elliptic matrix symmetry check failed: rel_err=$sym_err"
    end

    rhs = zeros(Float64, n_unknowns)
    s_src  =  Q0 / n_src
    s_sink = -Q0 / n_sink
    @inbounds for u in 1:n_unknowns
        d = dist[ws.active_i[u], ws.active_j[u]]
        if d <= SOURCE_RADIUS
            rhs[u] = s_src
        elseif d >= band_lo
            rhs[u] = s_sink
        end
    end

    if ws.last_n_unknowns == n_unknowns && ws.last_factor !== nothing
        cholesky!(ws.last_factor, Symmetric(A))
        p_red = ws.last_factor \ rhs
    else
        F = cholesky(Symmetric(A))
        ws.last_factor = F
        ws.last_n_unknowns = n_unknowns
        p_red = F \ rhs
    end

    res = norm(A * p_red - rhs) / max(norm(rhs), 1e-30)
    @assert isfinite(res) && res < RES_ASSERT_TOL "Elliptic solve residual check failed: res=$res >= $RES_ASSERT_TOL"

    fill!(ws.p, 0.0)
    @inbounds for u in 1:n_unknowns
        ws.p[ws.active_i[u], ws.active_j[u]] = p_red[u]
    end

    # Compute grad p inside the body
    fill!(ws.px, 0.0)
    fill!(ws.py, 0.0)
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        in_body[i, j] || continue
        has_l = i > 1 && in_body[i - 1, j]
        has_r = i < GRID_W && in_body[i + 1, j]
        if has_l && has_r
            ws.px[i, j] = 0.5 * (ws.p[i + 1, j] - ws.p[i - 1, j])
        elseif has_r
            ws.px[i, j] = ws.p[i + 1, j] - ws.p[i, j]
        elseif has_l
            ws.px[i, j] = ws.p[i, j] - ws.p[i - 1, j]
        end

        has_d = j > 1 && in_body[i, j - 1]
        has_u = j < GRID_H && in_body[i, j + 1]
        if has_d && has_u
            ws.py[i, j] = 0.5 * (ws.p[i, j + 1] - ws.p[i, j - 1])
        elseif has_u
            ws.py[i, j] = ws.p[i, j + 1] - ws.p[i, j]
        elseif has_d
            ws.py[i, j] = ws.p[i, j] - ws.p[i, j - 1]
        end
    end

    return (sym_err, res)
end

function step_m!(
    mx_next::Matrix{Float64}, my_next::Matrix{Float64},
    mx::Matrix{Float64}, my::Matrix{Float64},
    px::Matrix{Float64}, py::Matrix{Float64},
    in_body::BitMatrix,
    c2::Float64, Dm::Float64, gamma::Float64, dt::Float64,
)
    exp_g = gamma - 1.0
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        if !in_body[i, j]
            mx_next[i, j] = 0.0
            my_next[i, j] = 0.0
            continue
        end
        mxc = mx[i, j]
        myc = my[i, j]

        lap_mx = 0.0
        lap_my = 0.0
        if i > 1 && in_body[i - 1, j]
            lap_mx += mx[i - 1, j] - mxc
            lap_my += my[i - 1, j] - myc
        end
        if i < GRID_W && in_body[i + 1, j]
            lap_mx += mx[i + 1, j] - mxc
            lap_my += my[i + 1, j] - myc
        end
        if j > 1 && in_body[i, j - 1]
            lap_mx += mx[i, j - 1] - mxc
            lap_my += my[i, j - 1] - myc
        end
        if j < GRID_H && in_body[i, j + 1]
            lap_mx += mx[i, j + 1] - mxc
            lap_my += my[i, j + 1] - myc
        end

        pxc = px[i, j]
        pyc = py[i, j]
        m_dot_gp = mxc * pxc + myc * pyc
        m2 = mxc * mxc + myc * myc
        decay = (m2 + M_DECAY_EPS)^exp_g
        denom = 1.0 + dt * decay

        mx_next[i, j] = (mxc + dt * (c2 * m_dot_gp * pxc + Dm * lap_mx)) / denom
        my_next[i, j] = (myc + dt * (c2 * m_dot_gp * pyc + Dm * lap_my)) / denom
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

function count_circle_crossings(mask::BitMatrix, rc::Float64)::Int
    W, H = size(mask)
    ring = falses(N_CIRCLE_SAMPLES)
    @inbounds for k in 1:N_CIRCLE_SAMPLES
        θ = 2π * (k - 1) / N_CIRCLE_SAMPLES
        xi = clamp(round(Int, CENTRE_X + rc * cos(θ)), 1, W)
        yj = clamp(round(Int, CENTRE_Y + rc * sin(θ)), 1, H)
        ring[k] = mask[xi, yj]
    end
    all(ring) && return 1
    any(ring) || return 0
    n_runs = 0
    @inbounds for k in 1:N_CIRCLE_SAMPLES
        prev = k == 1 ? N_CIRCLE_SAMPLES : k - 1
        if ring[k] && !ring[prev]
            n_runs += 1
        end
    end
    return n_runs
end

function measure_frame(
    t::Float64,
    R::Float64,
    in_body::BitMatrix,
    mx::Matrix{Float64},
    my::Matrix{Float64},
)::FrameRecord
    m2_f32 = zeros(Float32, GRID_W, GRID_H)
    max_m2 = 0.0
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        if in_body[i, j]
            v = mx[i, j]^2 + my[i, j]^2
            m2_f32[i, j] = Float32(v)
            v > max_m2 && (max_m2 = v)
        end
    end

    thresh = VEIN_THRESH_FRAC * max_m2
    mask = falses(GRID_W, GRID_H)
    orient_hist = zeros(Float64, N_ORIENT_BINS)
    n_vein_cells = 0

    if max_m2 > 0.0
        @inbounds for j in 1:GRID_H, i in 1:GRID_W
            if in_body[i, j]
                v = mx[i, j]^2 + my[i, j]^2
                if v > thresh
                    mask[i, j] = true
                    n_vein_cells += 1
                    mag = sqrt(v)
                    θ_deg = mod(rad2deg(atan(my[i, j], mx[i, j])), 180.0)
                    b = clamp(floor(Int, θ_deg / ORIENT_BIN_DEG) + 1, 1, N_ORIENT_BINS)
                    orient_hist[b] += mag
                end
            end
        end
    end

    n_comp   = n_vein_cells > 0 ? count_components_8(mask) : 0
    n_holes  = n_vein_cells > 0 ? count_holes_4(mask) : 0
    cross_03 = n_vein_cells > 0 ? count_circle_crossings(mask, CROSS_FRACS[1] * R) : 0
    cross_06 = n_vein_cells > 0 ? count_circle_crossings(mask, CROSS_FRACS[2] * R) : 0
    cross_09 = n_vein_cells > 0 ? count_circle_crossings(mask, CROSS_FRACS[3] * R) : 0

    return FrameRecord(
        t, R, m2_f32, max_m2, n_vein_cells,
        n_comp, n_holes, cross_03, cross_06, cross_09, orient_hist,
    )
end

function run_simulation(cfg)
    rng = Xoshiro(cfg.seed)
    dist = precompute_distances()
    in_body = falses(GRID_W, GRID_H)
    mx = zeros(Float64, GRID_W, GRID_H)
    my = zeros(Float64, GRID_W, GRID_H)
    mx_next = zeros(Float64, GRID_W, GRID_H)
    my_next = zeros(Float64, GRID_W, GRID_H)
    ws = EllipticWorkspace()

    # Initial disc at t = 0
    update_body_and_seed_m!(in_body, mx, my, dist, R_START, rng)
    sym_err_0, res_0 = solve_pressure!(ws, in_body, dist, mx, my, R_START, cfg.r0, cfg.Q0, true)

    # Calibrate c^2 so initial mean of c^2 |grad p|^2 over the body equals 1
    gp2_sum = 0.0
    gp2_cnt = 0
    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        if in_body[i, j]
            gp2_sum += ws.px[i, j]^2 + ws.py[i, j]^2
            gp2_cnt += 1
        end
    end
    mean_gp2 = gp2_sum / gp2_cnt
    c2 = 1.0 / mean_gp2
    println("Calibrated c^2 = $(c2) (initial mean |grad p|^2 = $(mean_gp2), initial mean c^2|grad p|^2 = $(c2 * mean_gp2))")
    println("Initial elliptic checks PASSED: sym_rel_err=$(sym_err_0) (<= $SYM_ASSERT_TOL), res=$(res_0) (< $RES_ASSERT_TOL)")

    n_steps     = round(Int, cfg.tgrow / cfg.dt)
    frame_steps = max(1, round(Int, cfg.frame_every / cfg.dt))
    frames      = FrameRecord[]
    max_sym_err = sym_err_0
    max_res     = res_0

    push!(frames, measure_frame(0.0, R_START, in_body, mx, my))

    for step in 1:n_steps
        # Update m using current p (already solved at previous step / t = 0)
        step_m!(mx_next, my_next, mx, my, ws.px, ws.py, in_body, c2, cfg.Dm, cfg.gamma, cfg.dt)
        mx, mx_next = mx_next, mx
        my, my_next = my_next, my

        t = step * cfg.dt
        R = R_START + (R_END - R_START) * min(1.0, t / cfg.tgrow)
        update_body_and_seed_m!(in_body, mx, my, dist, R, rng)

        check_sym_now = (step % frame_steps == 0) || (step == n_steps)
        sym_err, res = solve_pressure!(ws, in_body, dist, mx, my, R, cfg.r0, cfg.Q0, check_sym_now)
        sym_err > max_sym_err && (max_sym_err = sym_err)
        res > max_res && (max_res = res)

        if (step % frame_steps == 0) || (step == n_steps)
            push!(frames, measure_frame(t, R, in_body, mx, my))
        end
    end

    println("All elliptic checks PASSED across $n_steps steps: max_sym_rel_err=$(max_sym_err) (<= $SYM_ASSERT_TOL), max_res=$(max_res) (< $RES_ASSERT_TOL)")
    return (frames = frames, c2 = c2, max_sym_err = max_sym_err, max_res = max_res)
end

function write_demo_mp4(
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    vmax::Float64,
    out_path::AbstractString,
)
    xs = collect(1.0:GRID_W)
    ys = collect(1.0:GRID_H)
    θs = range(0.0, 2π; length = CIRCLE_POINTS)

    z_obs     = Observable(frames[1].m2)
    rx_obs    = Observable(CENTRE_X .+ frames[1].radius .* cos.(θs))
    ry_obs    = Observable(CENTRE_Y .+ frames[1].radius .* sin.(θs))
    title_obs = Observable("$(case_name) — t = $(fmt_fixed(frames[1].t, 1)) — R = $(fmt_fixed(frames[1].radius, 1))")

    fig = Figure(size = VIDEO_FIG_SIZE)
    ax = Axis(fig[1, 1]; title = title_obs, aspect = DataAspect(), xlabel = "x (cells)", ylabel = "y (cells)")
    hm = heatmap!(ax, xs, ys, z_obs; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax))
    lines!(ax, rx_obs, ry_obs; color = (:cyan, 0.8), linestyle = :dash, linewidth = OUTLINE_LINEWIDTH)
    xlims!(ax, 1.0, Float64(GRID_W))
    ylims!(ax, 1.0, Float64(GRID_H))
    Colorbar(fig[1, 2], hm; label = "|m|²")

    record(fig, out_path, eachindex(frames); framerate = VIDEO_FPS) do idx
        fr = frames[idx]
        z_obs[]     = fr.m2
        rx_obs[]    = CENTRE_X .+ fr.radius .* cos.(θs)
        ry_obs[]    = CENTRE_Y .+ fr.radius .* sin.(θs)
        title_obs[] = "$(case_name) — t = $(fmt_fixed(fr.t, 1)) — R = $(fmt_fixed(fr.radius, 1))"
    end
    return out_path
end

function write_keyframes_png(
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    vmax::Float64,
    out_path::AbstractString,
)
    xs = collect(1.0:GRID_W)
    ys = collect(1.0:GRID_H)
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
    Label(fig[0, 1:KEYFRAME_COLS], "$(case_name) — keyframes (|m|²)";
          fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    last_hm = nothing
    for (k, fr) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x (cells)" : ""
        ylabel = col == 1 ? "y (cells)" : ""

        ax = Axis(fig[row, col];
                  title = "t = $(fmt_fixed(fr.t, 1)) — R = $(fmt_fixed(fr.radius, 1)) — comp = $(fr.n_components)",
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
        last_hm = heatmap!(ax, xs, ys, fr.m2; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax))
        lines!(ax, CENTRE_X .+ fr.radius .* cos.(θs), CENTRE_Y .+ fr.radius .* sin.(θs);
               color = (:cyan, 0.8), linestyle = :dash, linewidth = OUTLINE_LINEWIDTH)
        xlims!(ax, 1.0, Float64(GRID_W))
        ylims!(ax, 1.0, Float64(GRID_H))
    end

    last_hm !== nothing && Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1], last_hm; label = "|m|²")
    save(out_path, fig)
    return out_path
end

function orient_max_min_ratio(hist::Vector{Float64})::Float64
    lo = minimum(hist)
    hi = maximum(hist)
    return lo > 0.0 ? hi / lo : (hi == 0.0 ? NaN : Inf)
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
              title = "$(case_name) — |m|-weighted orientation (t=$(fmt_fixed(final_fr.t, 1)), max/min=$(fmt_fixed(ratio, 3)))",
              xlabel = "orientation angle (deg, 10° bins)",
              ylabel = "sum |m| (vein mask)",
              xticks = 0:30:180)
    barplot!(ax, centers, hist; width = ORIENT_BIN_DEG * 0.85, color = Makie.wong_colors()[1])
    hlines!(ax, [mean_c]; color = :black, linestyle = :dash, linewidth = 1.5, label = "uniform mean ($(fmt_fixed(mean_c, 2)))")
    xlims!(ax, 0.0, 180.0)
    axislegend(ax; position = :rt)
    save(out_path, fig)
    return out_path
end

function write_metrics_csv(frames::Vector{FrameRecord}, out_path::AbstractString)
    pairs = Pair{Symbol,AbstractVector}[
        :t            => Float64[fr.t for fr in frames],
        :radius       => Float64[fr.radius for fr in frames],
        :max_m2       => Float64[fr.max_m2 for fr in frames],
        :n_vein_cells => Int[fr.n_vein_cells for fr in frames],
        :n_components => Int[fr.n_components for fr in frames],
        :n_holes      => Int[fr.n_holes for fr in frames],
        :cross_03     => Int[fr.cross_03 for fr in frames],
        :cross_06     => Int[fr.cross_06 for fr in frames],
        :cross_09     => Int[fr.cross_09 for fr in frames],
    ]
    for b in 1:N_ORIENT_BINS
        lo = round(Int, (b - 1) * ORIENT_BIN_DEG)
        hi = round(Int, b * ORIENT_BIN_DEG)
        col_sym = Symbol("orient_$(lpad(lo, 3, '0'))_$(lpad(hi, 3, '0'))")
        push!(pairs, col_sym => Float64[fr.orient_hist[b] for fr in frames])
    end
    CSV.write(out_path, (; pairs...))
    return out_path
end

function main()
    wall_t0 = time()
    cfg = parse_args(ARGS)
    check_stability(cfg)

    out_dir = joinpath(cfg.out_root, cfg.case_name)
    mkpath(out_dir)

    sim = run_simulation(cfg)
    frames = sim.frames
    vmax = maximum(fr -> fr.max_m2, frames)
    vmax = vmax > 0.0 ? vmax : FALLBACK_VMAX

    write_demo_mp4(frames, cfg.case_name, vmax, joinpath(out_dir, "demo.mp4"))
    write_keyframes_png(frames, cfg.case_name, vmax, joinpath(out_dir, "keyframes.png"))
    write_orientation_png(frames[end], cfg.case_name, joinpath(out_dir, "orientation.png"))
    write_metrics_csv(frames, joinpath(out_dir, "metrics.csv"))

    final = frames[end]
    ratio = orient_max_min_ratio(final.orient_hist)
    wall_s = time() - wall_t0

    println("$(cfg.case_name) | gamma=$(cfg.gamma) | c2=$(sim.c2) | dt=$(cfg.dt) | max_m2=$(final.max_m2) | comp=$(final.n_components) | holes=$(final.n_holes) | cross=($(final.cross_03),$(final.cross_06),$(final.cross_09)) | orient_max_min=$(fmt_fixed(ratio, 3)) | max_sym=$(sim.max_sym_err) | max_res=$(sim.max_res) | wall_s=$(fmt_fixed(wall_s, 2))")
end

main()
