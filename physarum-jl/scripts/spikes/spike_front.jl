# scripts/spikes/spike_front.jl
#
# Spike S1: Schenz et al. (2017) leading-edge reaction-diffusion (u, v, w) alone in an open arena.
# Usage:
#   julia --project scripts/spikes/spike_front.jl [--case NAME] [--inoc centre|corner]
#       [--supply FLOAT] [--noise FLOAT] [--seed N] [--tmax FLOAT] [--frame-every FLOAT]
#       [--dt FLOAT] [--Du FLOAT] [--Dv FLOAT] [--alpha1 FLOAT] [--alpha2 FLOAT]
#       [--tau2 FLOAT] [--k FLOAT] [--wth FLOAT] [--wext FLOAT] [--win FLOAT] [--out DIR]

include(joinpath(@__DIR__, "..", "cli_common.jl"))
using CairoMakie, CSV, Random, Statistics

const GRID_W                 = 300
const GRID_H                 = 300
const DX                     = 0.02
const MM_PER_UNIT            = 10.0
const DX_MM                  = DX * MM_PER_UNIT
const CELL_AREA_MM2          = DX_MM * DX_MM
const WALL_MARGIN_CELLS      = 5
const INOC_RADIUS_CELLS      = 5
const INOC_CENTRE            = (150, 150)
const INOC_CORNER            = (65, 65)
const ALLOWED_INOC_MODES     = (:centre, :corner)

const INIT_U_BASE            = 3.0
const INIT_V_INOC            = 1.0
const INIT_W_VAL             = 0.0
const STABILITY_DIM_FACTOR   = 4.0

const DEFAULT_CASE           = "default"
const DEFAULT_OUT_DIR        = joinpath("figures", "spikes", "S1")
const DEFAULT_INOC           = :centre
const DEFAULT_SUPPLY         = 0.0
const DEFAULT_NOISE          = 0.01
const DEFAULT_SEED           = 1
const DEFAULT_TMAX           = 400.0
const DEFAULT_FRAME_EVERY    = 2.0
const DEFAULT_DT             = 0.005

const DEFAULT_DU             = 0.2
const DEFAULT_DV             = 0.02
const DEFAULT_ALPHA1         = 0.01
const DEFAULT_ALPHA2         = 0.1
const DEFAULT_TAU2           = 20.0
const DEFAULT_K              = 0.01
const DEFAULT_WTH            = 1.0
const DEFAULT_WEXT           = 0.1
const DEFAULT_WIN            = 0.9

const N_ANGLE_BINS           = 360
const N_FOURIER_MODES        = 8
const RAY_STEP_CELLS         = 0.5
const SPEED_FIT_LO_FRAC      = 0.25
const SPEED_FIT_HI_FRAC      = 0.75

const VIDEO_FPS              = 20
const VIDEO_FIG_SIZE         = (1120, 520)
const KEYFRAME_ROWS          = 2
const KEYFRAME_COLS          = 3
const KEYFRAME_PANEL_W       = 320
const KEYFRAME_PANEL_H       = 320
const KEYFRAME_COLORBAR_PAD  = 90
const KEYFRAME_TITLE_PAD     = 70
const KEYFRAME_SUPERTITLE_SZ = 18
const KEYFRAME_FRACS         = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
const V_CONTOUR_FRACS        = (0.25, 0.50, 0.75)
const CONTOUR_LINEWIDTH      = 1.2
const HEATMAP_CMAP           = :viridis
const FALLBACK_VMAX          = 1.0

struct FrameRecord
    t::Float64
    v::Matrix{Float32}
    w::Matrix{Float32}
    area_mm2::Float64
    n_components::Int
    n_holes::Int
    r_mean_mm::Float64
    r_std_mm::Float64
    fourier::Vector{Float64}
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
    println("Usage: julia --project scripts/spikes/spike_front.jl [options]")
    println("  --case NAME          Case subdirectory name (default: $DEFAULT_CASE)")
    println("  --inoc centre|corner Inoculum placement (default: centre)")
    println("  --supply FLOAT       Constant vein supply stand-in S >= 0 (default: $DEFAULT_SUPPLY)")
    println("  --noise FLOAT        Initial u noise amplitude >= 0 (default: $DEFAULT_NOISE)")
    println("  --seed N             RNG seed (default: $DEFAULT_SEED)")
    println("  --tmax FLOAT         Maximum model time (default: $DEFAULT_TMAX)")
    println("  --frame-every FLOAT  Record interval in model-time units (default: $DEFAULT_FRAME_EVERY)")
    println("  --dt FLOAT           Explicit Euler time step (default: $DEFAULT_DT)")
    println("  --Du FLOAT           Substrate diffusivity Du (default: $DEFAULT_DU)")
    println("  --Dv FLOAT           Activator diffusivity Dv (default: $DEFAULT_DV)")
    println("  --alpha1 FLOAT       Activator decay alpha1 (default: $DEFAULT_ALPHA1)")
    println("  --alpha2 FLOAT       Thickness growth alpha2 (default: $DEFAULT_ALPHA2)")
    println("  --tau2 FLOAT         Front time scale tau2 (default: $DEFAULT_TAU2)")
    println("  --k FLOAT            Vein-front coupling k (default: $DEFAULT_K)")
    println("  --wth FLOAT          Occupancy threshold wth (default: $DEFAULT_WTH)")
    println("  --wext FLOAT         Edge band lower bound wext (default: $DEFAULT_WEXT)")
    println("  --win FLOAT          Edge band upper bound win (default: $DEFAULT_WIN)")
    println("  --out DIR            Output root directory (default: $DEFAULT_OUT_DIR)")
end

function parse_float(raw::AbstractString, flag::AbstractString; allow_zero::Bool = true)::Float64
    val = tryparse(Float64, raw)
    bad = val === nothing || !isfinite(val) || (allow_zero ? val < 0.0 : val <= 0.0)
    bad && cli_error("$flag must be a $(allow_zero ? "non-negative" : "positive") finite number; got $raw.", print_usage)
    return val
end

function parse_args(args::Vector{String})
    case_name   = DEFAULT_CASE
    out_arg     = DEFAULT_OUT_DIR
    inoc        = DEFAULT_INOC
    supply      = DEFAULT_SUPPLY
    noise       = DEFAULT_NOISE
    seed        = DEFAULT_SEED
    tmax        = DEFAULT_TMAX
    frame_every = DEFAULT_FRAME_EVERY
    dt          = DEFAULT_DT
    Du          = DEFAULT_DU
    Dv          = DEFAULT_DV
    alpha1      = DEFAULT_ALPHA1
    alpha2      = DEFAULT_ALPHA2
    tau2        = DEFAULT_TAU2
    k           = DEFAULT_K
    wth         = DEFAULT_WTH
    wext        = DEFAULT_WEXT
    win         = DEFAULT_WIN

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--case"
            case_name = require_flag_val(args, i, "--case", print_usage)
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        elseif arg == "--inoc"
            raw = require_flag_val(args, i, "--inoc", print_usage)
            sym = Symbol(raw)
            sym in ALLOWED_INOC_MODES || cli_error("--inoc must be centre or corner; got '$raw'.", print_usage)
            inoc = sym
            i += 2
        elseif arg == "--supply"
            supply = parse_float(require_flag_val(args, i, "--supply", print_usage), "--supply")
            i += 2
        elseif arg == "--noise"
            noise = parse_float(require_flag_val(args, i, "--noise", print_usage), "--noise")
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
            i += 2
        elseif arg == "--tmax"
            tmax = parse_float(require_flag_val(args, i, "--tmax", print_usage), "--tmax"; allow_zero = false)
            i += 2
        elseif arg == "--frame-every"
            frame_every = parse_float(require_flag_val(args, i, "--frame-every", print_usage), "--frame-every"; allow_zero = false)
            i += 2
        elseif arg == "--dt"
            dt = parse_float(require_flag_val(args, i, "--dt", print_usage), "--dt"; allow_zero = false)
            i += 2
        elseif arg == "--Du"
            Du = parse_float(require_flag_val(args, i, "--Du", print_usage), "--Du")
            i += 2
        elseif arg == "--Dv"
            Dv = parse_float(require_flag_val(args, i, "--Dv", print_usage), "--Dv")
            i += 2
        elseif arg == "--alpha1"
            alpha1 = parse_float(require_flag_val(args, i, "--alpha1", print_usage), "--alpha1")
            i += 2
        elseif arg == "--alpha2"
            alpha2 = parse_float(require_flag_val(args, i, "--alpha2", print_usage), "--alpha2")
            i += 2
        elseif arg == "--tau2"
            tau2 = parse_float(require_flag_val(args, i, "--tau2", print_usage), "--tau2"; allow_zero = false)
            i += 2
        elseif arg == "--k"
            k = parse_float(require_flag_val(args, i, "--k", print_usage), "--k")
            i += 2
        elseif arg == "--wth"
            wth = parse_float(require_flag_val(args, i, "--wth", print_usage), "--wth"; allow_zero = false)
            i += 2
        elseif arg == "--wext"
            wext = parse_float(require_flag_val(args, i, "--wext", print_usage), "--wext")
            i += 2
        elseif arg == "--win"
            win = parse_float(require_flag_val(args, i, "--win", print_usage), "--win")
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    return (
        case_name   = case_name,
        out_root    = resolve_project_path(out_arg),
        inoc        = inoc,
        inoc_xy     = inoc == :centre ? INOC_CENTRE : INOC_CORNER,
        supply      = supply,
        noise       = noise,
        seed        = seed,
        tmax        = tmax,
        frame_every = frame_every,
        dt          = dt,
        Du          = Du,
        Dv          = Dv,
        alpha1      = alpha1,
        alpha2      = alpha2,
        tau2        = tau2,
        k           = k,
        wth         = wth,
        wext        = wext,
        win         = win,
    )
end

function check_stability(cfg)
    d_eff = max(cfg.Du, cfg.Dv) / cfg.tau2
    dt_max = d_eff > 0.0 ? (DX * DX) / (STABILITY_DIM_FACTOR * d_eff) : Inf
    if !(cfg.dt <= dt_max)
        println(stderr, "Stability check FAILED: dt=$(cfg.dt) > dt_max=$(dt_max) (dx=$DX, max(Du,Dv)/tau2=$d_eff)")
        exit(1)
    end
    println("Stability check PASSED: dt=$(cfg.dt) <= dt_max=$(dt_max) (dx=$DX, max(Du,Dv)/tau2=$d_eff)")
end

function init_fields(cfg)
    rng = Xoshiro(cfg.seed)
    u = Matrix{Float64}(undef, GRID_W, GRID_H)
    v = zeros(Float64, GRID_W, GRID_H)
    w = fill(INIT_W_VAL, GRID_W, GRID_H)

    @inbounds for j in 1:GRID_H, i in 1:GRID_W
        xi = 2.0 * rand(rng) - 1.0
        u[i, j] = INIT_U_BASE * (1.0 + cfg.noise * xi)
    end

    cx, cy = cfg.inoc_xy
    r2 = INOC_RADIUS_CELLS * INOC_RADIUS_CELLS
    @inbounds for j in max(1, cy - INOC_RADIUS_CELLS):min(GRID_H, cy + INOC_RADIUS_CELLS)
        dy = j - cy
        for i in max(1, cx - INOC_RADIUS_CELLS):min(GRID_W, cx + INOC_RADIUS_CELLS)
            dx_c = i - cx
            if dx_c * dx_c + dy * dy <= r2
                v[i, j] = INIT_V_INOC
            end
        end
    end
    return (u, v, w)
end

@inline function update_cell!(
    u_next::Matrix{Float64}, v_next::Matrix{Float64}, w_next::Matrix{Float64},
    u::Matrix{Float64}, v::Matrix{Float64}, w::Matrix{Float64},
    i::Int, j::Int, im::Int, ip::Int, jm::Int, jp::Int,
    dt_inv_tau2::Float64, du_dx2::Float64, dv_dx2::Float64,
    alpha1::Float64, alpha2::Float64, dt_k_supply::Float64,
    wext::Float64, win::Float64,
)
    @inbounds begin
        uc = u[i, j]
        vc = v[i, j]
        wc = w[i, j]
        lap_u = (u[im, j] + u[ip, j] + u[i, jm] + u[i, jp] - 4.0 * uc)
        lap_v = (v[im, j] + v[ip, j] + v[i, jm] + v[i, jp] - 4.0 * vc)
        uv2 = uc * vc * vc
        bw = ifelse((wc >= wext) & (wc <= win), 1.0, 0.0)

        u_next[i, j] = uc + dt_inv_tau2 * (du_dx2 * lap_u - uv2)
        v_next[i, j] = vc + dt_inv_tau2 * (dv_dx2 * lap_v + uv2 - alpha1 * vc) + dt_k_supply * bw
        w_next[i, j] = wc + dt_inv_tau2 * (alpha2 * vc)
    end
end

function euler_step!(
    u_next::Matrix{Float64}, v_next::Matrix{Float64}, w_next::Matrix{Float64},
    u::Matrix{Float64}, v::Matrix{Float64}, w::Matrix{Float64},
    cfg,
)
    W, H = size(u)
    inv_dx2     = 1.0 / (DX * DX)
    dt_inv_tau2 = cfg.dt / cfg.tau2
    du_dx2      = cfg.Du * inv_dx2
    dv_dx2      = cfg.Dv * inv_dx2
    alpha1      = cfg.alpha1
    alpha2      = cfg.alpha2
    dt_k_supply = cfg.dt * cfg.k * cfg.supply
    wext        = cfg.wext
    win         = cfg.win

    # Interior (branchless, SIMD-friendly)
    @inbounds for j in 2:(H - 1)
        jm = j - 1
        jp = j + 1
        @simd for i in 2:(W - 1)
            uc = u[i, j]
            vc = v[i, j]
            wc = w[i, j]
            lap_u = u[i - 1, j] + u[i + 1, j] + u[i, jm] + u[i, jp] - 4.0 * uc
            lap_v = v[i - 1, j] + v[i + 1, j] + v[i, jm] + v[i, jp] - 4.0 * vc
            uv2 = uc * vc * vc
            bw = ifelse((wc >= wext) & (wc <= win), 1.0, 0.0)

            u_next[i, j] = uc + dt_inv_tau2 * (du_dx2 * lap_u - uv2)
            v_next[i, j] = vc + dt_inv_tau2 * (dv_dx2 * lap_v + uv2 - alpha1 * vc) + dt_k_supply * bw
            w_next[i, j] = wc + dt_inv_tau2 * (alpha2 * vc)
        end
    end

    # Top and bottom edges (j = 1, H)
    for j in (1, H)
        jm = j > 1 ? j - 1 : 1
        jp = j < H ? j + 1 : H
        for i in 1:W
            im = i > 1 ? i - 1 : 1
            ip = i < W ? i + 1 : W
            update_cell!(u_next, v_next, w_next, u, v, w, i, j, im, ip, jm, jp,
                         dt_inv_tau2, du_dx2, dv_dx2, alpha1, alpha2, dt_k_supply, wext, win)
        end
    end

    # Left and right interior edges (i = 1, W; j = 2..H-1)
    for j in 2:(H - 1)
        jm = j - 1
        jp = j + 1
        for i in (1, W)
            im = i > 1 ? i - 1 : 1
            ip = i < W ? i + 1 : W
            update_cell!(u_next, v_next, w_next, u, v, w, i, j, im, ip, jm, jp,
                         dt_inv_tau2, du_dx2, dv_dx2, alpha1, alpha2, dt_k_supply, wext, win)
        end
    end
end

function near_wall(w::Matrix{Float64}, wth::Float64)::Bool
    W, H = size(w)
    m = WALL_MARGIN_CELLS
    @inbounds for j in 1:m, i in 1:W
        w[i, j] > wth && return true
    end
    @inbounds for j in (H - m + 1):H, i in 1:W
        w[i, j] > wth && return true
    end
    @inbounds for j in (m + 1):(H - m)
        for i in 1:m
            w[i, j] > wth && return true
        end
        for i in (W - m + 1):W
            w[i, j] > wth && return true
        end
    end
    return false
end

function count_components_8(occ::BitMatrix)::Int
    W, H = size(occ)
    visited = falses(W, H)
    queue = sizehint!(Tuple{Int,Int}[], 1024)
    n_comp = 0
    @inbounds for j in 1:H, i in 1:W
        if occ[i, j] && !visited[i, j]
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
                    if 1 <= ni <= W && 1 <= nj <= H && occ[ni, nj] && !visited[ni, nj]
                        visited[ni, nj] = true
                        push!(queue, (ni, nj))
                    end
                end
            end
        end
    end
    return n_comp
end

function count_holes_4(occ::BitMatrix)::Int
    W, H = size(occ)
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
            if ci > 1 && !occ[ci - 1, cj] && !visited[ci - 1, cj]
                visited[ci - 1, cj] = true; push!(queue, (ci - 1, cj))
            end
            if ci < W && !occ[ci + 1, cj] && !visited[ci + 1, cj]
                visited[ci + 1, cj] = true; push!(queue, (ci + 1, cj))
            end
            if cj > 1 && !occ[ci, cj - 1] && !visited[ci, cj - 1]
                visited[ci, cj - 1] = true; push!(queue, (ci, cj - 1))
            end
            if cj < H && !occ[ci, cj + 1] && !visited[ci, cj + 1]
                visited[ci, cj + 1] = true; push!(queue, (ci, cj + 1))
            end
        end
    end

    # Flood-fill exterior background from the four grid boundaries
    @inbounds for i in 1:W
        if !occ[i, 1] && !visited[i, 1]; bfs_bg!(i, 1); end
        if !occ[i, H] && !visited[i, H]; bfs_bg!(i, H); end
    end
    @inbounds for j in 2:(H - 1)
        if !occ[1, j] && !visited[1, j]; bfs_bg!(1, j); end
        if !occ[W, j] && !visited[W, j]; bfs_bg!(W, j); end
    end

    # Count remaining 4-connected background components (interior holes)
    n_holes = 0
    @inbounds for j in 2:(H - 1), i in 2:(W - 1)
        if !occ[i, j] && !visited[i, j]
            n_holes += 1
            bfs_bg!(i, j)
        end
    end
    return n_holes
end

@inline function sample_bilinear(field::Matrix{Float64}, x::Float64, y::Float64)::Float64
    W, H = size(field)
    xc = clamp(x, 1.0, Float64(W))
    yc = clamp(y, 1.0, Float64(H))
    i0 = min(floor(Int, xc), W - 1)
    j0 = min(floor(Int, yc), H - 1)
    fx = xc - i0
    fy = yc - j0
    @inbounds begin
        v00 = field[i0, j0]
        v10 = field[i0 + 1, j0]
        v01 = field[i0, j0 + 1]
        v11 = field[i0 + 1, j0 + 1]
    end
    return (1.0 - fy) * ((1.0 - fx) * v00 + fx * v10) + fy * ((1.0 - fx) * v01 + fx * v11)
end

function front_radii_mm(w::Matrix{Float64}, wth::Float64, inoc_xy::Tuple{Int,Int})::Vector{Float64}
    W, H = size(w)
    cx, cy = Float64(inoc_xy[1]), Float64(inoc_xy[2])
    radii = zeros(Float64, N_ANGLE_BINS)
    max_diag = hypot(Float64(W), Float64(H))

    for b in 1:N_ANGLE_BINS
        θ = 2π * (b - 1) / N_ANGLE_BINS
        ct, st = cos(θ), sin(θ)

        # Max ray distance before leaving [1, W] x [1, H]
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
        last_in_r = -1.0
        last_in_w = 0.0
        for s_idx in 0:n_steps
            r = s_idx * RAY_STEP_CELLS
            val = sample_bilinear(w, cx + r * ct, cy + r * st)
            if val > wth
                last_in_r = r
                last_in_w = val
            end
        end

        if last_in_r >= 0.0
            r_next = min(rmax, last_in_r + RAY_STEP_CELLS)
            if r_next > last_in_r
                w_next = sample_bilinear(w, cx + r_next * ct, cy + r_next * st)
                denom = last_in_w - w_next
                frac = denom > 1e-12 ? clamp((last_in_w - wth) / denom, 0.0, 1.0) : 0.0
                r_exact = last_in_r + frac * (r_next - last_in_r)
            else
                r_exact = last_in_r
            end
            radii[b] = r_exact * DX_MM
        end
    end
    return radii
end

function fourier_amplitudes(radii::Vector{Float64})::Vector{Float64}
    N = length(radii)
    amps = zeros(Float64, N_FOURIER_MODES)
    for n in 1:N_FOURIER_MODES
        an = 0.0
        bn = 0.0
        @inbounds for b in 1:N
            θ = 2π * (b - 1) / N
            r = radii[b]
            an += r * cos(n * θ)
            bn += r * sin(n * θ)
        end
        an *= 2.0 / N
        bn *= 2.0 / N
        amps[n] = hypot(an, bn)
    end
    return amps
end

function measure_frame(t::Float64, v::Matrix{Float64}, w::Matrix{Float64}, cfg)::FrameRecord
    occ = w .> cfg.wth
    n_occ = count(occ)
    area_mm2 = n_occ * CELL_AREA_MM2

    if n_occ == 0
        return FrameRecord(
            t, Float32.(v), Float32.(w),
            area_mm2, 0, 0, 0.0, 0.0, zeros(Float64, N_FOURIER_MODES),
        )
    end

    n_comp  = count_components_8(occ)
    n_holes = count_holes_4(occ)
    radii   = front_radii_mm(w, cfg.wth, cfg.inoc_xy)
    r_mean  = mean(radii)
    r_std   = std(radii; corrected = false)
    f_amps  = fourier_amplitudes(radii)

    return FrameRecord(
        t, Float32.(v), Float32.(w),
        area_mm2, n_comp, n_holes, r_mean, r_std, f_amps,
    )
end

function fit_front_speed(frames::Vector{FrameRecord})::Float64
    isempty(frames) && return NaN
    t_final = frames[end].t
    t_lo = SPEED_FIT_LO_FRAC * t_final
    t_hi = SPEED_FIT_HI_FRAC * t_final

    ts = Float64[]
    rs = Float64[]
    for fr in frames
        if t_lo <= fr.t <= t_hi
            push!(ts, fr.t)
            push!(rs, fr.r_mean_mm)
        end
    end
    length(ts) < 2 && return NaN

    tm = mean(ts)
    rm = mean(rs)
    num = 0.0
    den = 0.0
    for idx in eachindex(ts)
        dt_i = ts[idx] - tm
        num += dt_i * (rs[idx] - rm)
        den += dt_i * dt_i
    end
    return den > 0.0 ? num / den : NaN
end

function run_simulation(cfg)
    u, v, w = init_fields(cfg)
    u_next = similar(u)
    v_next = similar(v)
    w_next = similar(w)

    n_max_steps = round(Int, cfg.tmax / cfg.dt)
    frame_steps = max(1, round(Int, cfg.frame_every / cfg.dt))

    frames = FrameRecord[]
    push!(frames, measure_frame(0.0, v, w, cfg))

    stop_reason = "tmax"
    step = 0
    while step < n_max_steps
        euler_step!(u_next, v_next, w_next, u, v, w, cfg)
        u, u_next = u_next, u
        v, v_next = v_next, v
        w, w_next = w_next, w
        step += 1

        hit_wall = near_wall(w, cfg.wth)
        done = hit_wall || (step >= n_max_steps)
        if hit_wall
            stop_reason = "wall"
        end

        if (step % frame_steps == 0) || done
            t = step * cfg.dt
            push!(frames, measure_frame(t, v, w, cfg))
        end

        done && break
    end

    return (frames = frames, stop_reason = stop_reason)
end

function compute_vmax(frames::Vector{FrameRecord}, field::Symbol)::Float64
    vmax = maximum(fr -> Float64(maximum(getfield(fr, field))), frames)
    return vmax > 0.0 ? vmax : FALLBACK_VMAX
end

function write_demo_mp4(
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    vmax_v::Float64,
    vmax_w::Float64,
    out_path::AbstractString,
)
    xs = ((1:GRID_W) .- 0.5) .* DX_MM
    ys = ((1:GRID_H) .- 0.5) .* DX_MM

    v_obs     = Observable(frames[1].v)
    w_obs     = Observable(frames[1].w)
    title_obs = Observable("$(case_name) — t = $(fmt_fixed(frames[1].t, 2)) — area = $(fmt_fixed(frames[1].area_mm2, 2)) mm²")

    fig = Figure(size = VIDEO_FIG_SIZE)
    Label(fig[0, 1:4], title_obs; fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    ax_v = Axis(fig[1, 1]; title = "v (activator)", aspect = DataAspect(), xlabel = "x (mm)", ylabel = "y (mm)")
    hm_v = heatmap!(ax_v, xs, ys, v_obs; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax_v))
    xlims!(ax_v, 0.0, GRID_W * DX_MM)
    ylims!(ax_v, 0.0, GRID_H * DX_MM)
    Colorbar(fig[1, 2], hm_v; label = "v")

    ax_w = Axis(fig[1, 3]; title = "w (body thickness)", aspect = DataAspect(), xlabel = "x (mm)", ylabel = "")
    hm_w = heatmap!(ax_w, xs, ys, w_obs; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax_w))
    xlims!(ax_w, 0.0, GRID_W * DX_MM)
    ylims!(ax_w, 0.0, GRID_H * DX_MM)
    Colorbar(fig[1, 4], hm_w; label = "w")

    record(fig, out_path, eachindex(frames); framerate = VIDEO_FPS) do idx
        fr = frames[idx]
        v_obs[]     = fr.v
        w_obs[]     = fr.w
        title_obs[] = "$(case_name) — t = $(fmt_fixed(fr.t, 2)) — area = $(fmt_fixed(fr.area_mm2, 2)) mm²"
    end
    return out_path
end

function write_keyframes_png(
    frames::Vector{FrameRecord},
    case_name::AbstractString,
    vmax_v::Float64,
    vmax_w::Float64,
    out_path::AbstractString,
)
    xs = ((1:GRID_W) .- 0.5) .* DX_MM
    ys = ((1:GRID_H) .- 0.5) .* DX_MM
    t_final = frames[end].t
    v_levels = Float64[frac * vmax_v for frac in V_CONTOUR_FRACS]

    selected = FrameRecord[
        argmin(fr -> abs(fr.t - frac * t_final), frames)
        for frac in KEYFRAME_FRACS
    ]

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    Label(fig[0, 1:KEYFRAME_COLS], "$(case_name) — keyframes (w with v contour)";
          fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    last_hm = nothing
    for (k, fr) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x (mm)" : ""
        ylabel = col == 1 ? "y (mm)" : ""

        ax = Axis(fig[row, col];
                  title = "t = $(fmt_fixed(fr.t, 2)) — area = $(fmt_fixed(fr.area_mm2, 1)) mm²",
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
        last_hm = heatmap!(ax, xs, ys, fr.w; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax_w))

        vmin_p, vmax_p = extrema(fr.v)
        active_levels = Float64[lv for lv in v_levels if Float64(vmin_p) < lv < Float64(vmax_p)]
        if !isempty(active_levels)
            contour!(ax, xs, ys, fr.v; levels = active_levels, color = :white, linewidth = CONTOUR_LINEWIDTH)
        end

        xlims!(ax, 0.0, GRID_W * DX_MM)
        ylims!(ax, 0.0, GRID_H * DX_MM)
    end

    last_hm !== nothing && Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1], last_hm; label = "w")
    save(out_path, fig)
    return out_path
end

function write_metrics_csv(frames::Vector{FrameRecord}, out_path::AbstractString)
    cols = (
        t              = Float64[fr.t for fr in frames],
        area_mm2       = Float64[fr.area_mm2 for fr in frames],
        n_components   = Int[fr.n_components for fr in frames],
        n_holes        = Int[fr.n_holes for fr in frames],
        radius_mean_mm = Float64[fr.r_mean_mm for fr in frames],
        radius_std_mm  = Float64[fr.r_std_mm for fr in frames],
        fourier_1      = Float64[fr.fourier[1] for fr in frames],
        fourier_2      = Float64[fr.fourier[2] for fr in frames],
        fourier_3      = Float64[fr.fourier[3] for fr in frames],
        fourier_4      = Float64[fr.fourier[4] for fr in frames],
        fourier_5      = Float64[fr.fourier[5] for fr in frames],
        fourier_6      = Float64[fr.fourier[6] for fr in frames],
        fourier_7      = Float64[fr.fourier[7] for fr in frames],
        fourier_8      = Float64[fr.fourier[8] for fr in frames],
    )
    CSV.write(out_path, cols)
    return out_path
end

function top_two_modes(fourier::Vector{Float64})
    order = sortperm(fourier; rev = true)
    return ((order[1], fourier[order[1]]), (order[2], fourier[order[2]]))
end

function main()
    wall_t0 = time()
    cfg = parse_args(ARGS)
    check_stability(cfg)

    out_dir = joinpath(cfg.out_root, cfg.case_name)
    mkpath(out_dir)

    sim = run_simulation(cfg)
    frames = sim.frames
    vmax_v = compute_vmax(frames, :v)
    vmax_w = compute_vmax(frames, :w)

    write_demo_mp4(frames, cfg.case_name, vmax_v, vmax_w, joinpath(out_dir, "demo.mp4"))
    write_keyframes_png(frames, cfg.case_name, vmax_v, vmax_w, joinpath(out_dir, "keyframes.png"))
    write_metrics_csv(frames, joinpath(out_dir, "metrics.csv"))

    final = frames[end]
    speed = fit_front_speed(frames)
    (m1, a1), (m2, a2) = top_two_modes(final.fourier)
    wall_s = time() - wall_t0

    println("$(cfg.case_name) | stop=$(sim.stop_reason) | t=$(fmt_fixed(final.t, 2)) | area_mm2=$(fmt_fixed(final.area_mm2, 2)) | comp=$(final.n_components) | holes=$(final.n_holes) | r_mean_mm=$(fmt_fixed(final.r_mean_mm, 3)) | r_std_mm=$(fmt_fixed(final.r_std_mm, 4)) | top_modes=n$(m1)($(fmt_fixed(a1, 4))),n$(m2)($(fmt_fixed(a2, 4))) | speed_mm_per_t=$(fmt_fixed(speed, 4)) | wall_s=$(fmt_fixed(wall_s, 2))")
end

main()
