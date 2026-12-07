# scripts/snell_front.jl
#
# Task 090 (ADR-013, Milestone M16): Huygens front-collapse and first-arrival
# path test comparing :flux vs :uniform modes in the Snell geometry.
#
# Writes front.md, front.json, and 6 seed-1 diagnostic PNGs (one per (mode, side))
# into the output directory (default results/snell_front/).
#
# Usage:
#   julia --project scripts/snell_front.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS            = 10
const DEFAULT_FIRST_SEED         = 1
const DEFAULT_OUT_DIR            = joinpath("results", "snell_front")

const SNELL_K                    = 2.0
const SNELL_W                    = 4.0
const SNELL_FILL1                = 308.0
const SNELL_R                    = FrontVeinParams().r  # 0.15
const SNELL_W_GRID               = 300
const SNELL_H_GRID               = 300
const SNELL_X0                   = 80
const SNELL_DELTA                = 140
const SNELL_INOCULUM             = (80.0, 50.0)
const SNELL_TARGET               = (220.0, 250.0)
const SNELL_BOUNDARY_Y           = 150.0

const SNELL_MODES                = (:flux, :uniform)
const SNELL_SIDES                = (:A, :B, :C)
const NOMINAL_SPEEDS             = Dict{Symbol,Tuple{Float64,Float64}}(
    :A => (0.5, 1.0),
    :B => (1.0, 0.5),
    :C => (1.0, 1.0),
)

const T_MAX                      = 1500.0
const SNAPSHOT_EVERY             = 2.0
const SPEED_Y1_LO                = 100
const SPEED_Y1_HI                = 145
const SPEED_Y2_LO                = 155
const SPEED_Y2_HI                = 230
const N_COLLAPSE_BINS            = 20

# Pre-registered HUYGENS criteria (per mode, median over seeds for A and B)
const HUYGENS_MIN_RHO            = 0.95
const HUYGENS_MAX_ERR_FA         = 10.0
const NOT_HUYGENS_MAX_RHO        = 0.85
const NOT_HUYGENS_MIN_ERR_FA     = 30.0

# Pre-registered WINNER-TAKE-ALL criteria (flux vs uniform, for A and B)
const WTA_MIN_DIFF_CELLS         = 15.0
const WTA_MAX_PVAL               = 0.05
const WTA_NOT_SUP_MAX_DIFF_CELLS = 5.0

# Plotting constants (seed-1 PNGs)
const T_CMAP                     = :viridis
const UNREACHED_COLOR            = RGBf(0.08, 0.09, 0.12)
const TAU_CONTOUR_LEVELS         = 18
const TAU_CONTOUR_COLOR          = RGBAf(1.0, 1.0, 1.0, 0.42)
const FA_PATH_COLOR              = RGBf(0.30, 0.98, 0.40)
const MAIN_VEIN_COLOR            = RGBf(0.05, 0.92, 0.98)
const FERMAT_RAY_COLOR           = RGBf(1.00, 0.84, 0.15)
const BOUNDARY_COLOR             = RGBf(0.95, 0.95, 0.95)
const INOC_COLOR                 = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR               = RGBf(1.00, 0.84, 0.10)

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia --project scripts/snell_front.jl [--seeds N] [--first-seed K] [--out DIR]")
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

function average_ranks(x::Vector{Float64})::Vector{Float64}
    n = length(x)
    ranks = Vector{Float64}(undef, n)
    n == 0 && return ranks
    perm = sortperm(x)
    i = 1
    @inbounds while i <= n
        j = i
        xi = x[perm[i]]
        while j < n && x[perm[j + 1]] == xi
            j += 1
        end
        avg_r = 0.5 * (i + j)
        for k in i:j
            ranks[perm[k]] = avg_r
        end
        i = j + 1
    end
    return ranks
end

function spearman_rho(x::Vector{Float64}, y::Vector{Float64})::Float64
    length(x) == length(y) || throw(ArgumentError("spearman_rho: length mismatch"))
    length(x) < 2 && return NaN
    rx = average_ranks(x)
    ry = average_ranks(y)
    sx = std(rx)
    sy = std(ry)
    (sx > 0.0 && sy > 0.0) || return NaN
    return cor(rx, ry)
end

function mann_whitney_right(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    vx, vy = finite_vals(x), finite_vals(y)
    if length(vx) < 2 || length(vy) < 2
        return (U = NaN, p = NaN, nx = length(vx), ny = length(vy))
    end
    tst = MannWhitneyUTest(vx, vy)
    return (U = Float64(tst.U), p = pvalue(tst; tail = :right), nx = length(vx), ny = length(vy))
end

fmt_f(x::Real; digits::Int = 3) = isfinite(Float64(x)) ? string(round(Float64(x); digits = digits)) : "NaN"

function fmt_p(p::Float64)::String
    isfinite(p) || return "NaN"
    return p < 1e-4 ? @sprintf("%.3e", p) : @sprintf("%.6f", p)
end

function fmt_med_mean_sd(st; digits::Int = 3)::String
    st.n == 0 && return "NaN"
    return "$(fmt_f(st.median; digits = digits)) ($(fmt_f(st.mean; digits = digits)) ± $(fmt_f(st.sd; digits = digits)))"
end

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(t::Tuple) = [_json_clean(x) for x in t]
_json_clean(nt::NamedTuple) = Dict{String,Any}(string(k) => _json_clean(v) for (k, v) in pairs(nt))
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(s::Symbol) = String(s)
_json_clean(x) = x

# ── Travel-time distance τ, Huygens collapse & first-arrival path ────────────

"""
    compute_travel_time_field(habitat, fill_field, inoc) -> Matrix{Float64}

8-neighbour Dijkstra travel-time distance τ(x, y) from the inoculum cell `inoc`,
with edge step cost `(1 or √2) / v̄` where `v̄` is the mean of `v(x, y) = fill(x, y) / SNELL_FILL1`
at the two endpoints.
"""
function compute_travel_time_field(
    habitat::BitMatrix,
    fill_field::Matrix{Float64},
    inoc::Tuple{Float64,Float64},
)::Matrix{Float64}
    W, H = size(habitat)
    v = fill_field ./ SNELL_FILL1
    ix, iy = round(Int, inoc[1]), round(Int, inoc[2])
    tau = fill(Inf, W, H)
    tau[ix, iy] = 0.0

    heap_d = Float64[0.0]
    heap_u = Int[FrontVein._cell_idx(ix, iy, W)]

    @inbounds while !isempty(heap_d)
        d, u = FrontVein._heap_pop!(heap_d, heap_u)
        x, y = FrontVein._idx_to_xy(u, W)
        d > tau[x, y] && continue
        v_xy = v[x, y]

        for (dx, dy, step_len) in FrontVein.OFFSETS_8
            nx, ny = x + dx, y + dy
            (1 <= nx <= W && 1 <= ny <= H && habitat[nx, ny]) || continue
            v_bar = 0.5 * (v_xy + v[nx, ny])
            nd = d + step_len / v_bar
            if nd < tau[nx, ny]
                tau[nx, ny] = nd
                FrontVein._heap_push!(heap_d, heap_u, nd, FrontVein._cell_idx(nx, ny, W))
            end
        end
    end
    return tau
end

function compute_huygens_collapse(
    T::Matrix{Float64},
    tau::Matrix{Float64};
    n_bins::Int = N_COLLAPSE_BINS,
)
    W, H = size(T)
    tau_v = Float64[]
    T_v   = Float64[]
    sizehint!(tau_v, W * H ÷ 2)
    sizehint!(T_v,   W * H ÷ 2)
    @inbounds for j in 1:H, i in 1:W
        t_ij = T[i, j]
        tau_ij = tau[i, j]
        if isfinite(t_ij) && isfinite(tau_ij)
            push!(tau_v, tau_ij)
            push!(T_v, t_ij)
        end
    end

    n = length(T_v)
    n < 2 && return (rho = NaN, disp = NaN, n_cells = n)

    rho = spearman_rho(T_v, tau_v)

    perm = sortperm(tau_v)
    T_sorted = T_v[perm]
    bin_ratios = Float64[]
    for b in 1:n_bins
        lo = div((b - 1) * n, n_bins) + 1
        hi = div(b * n, n_bins)
        hi < lo && continue
        tb = @view T_sorted[lo:hi]
        q25, q50, q75 = quantile(tb, (0.25, 0.50, 0.75))
        if q50 > 0.0
            push!(bin_ratios, (q75 - q25) / q50)
        end
    end
    disp = isempty(bin_ratios) ? NaN : median(bin_ratios)
    return (rho = rho, disp = disp, n_cells = n)
end

"""
    trace_first_arrival_path(T, start_cell, inoc) -> Vector{Tuple{Float64,Float64}}

Trace the steepest-descent first-arrival path from `start_cell` back to the inoculum
(where `T == 0.0`), repeatedly stepping to the 8-neighbour with the smallest `T` strictly
smaller than the current `T` (breaking ties by smaller Euclidean distance to `inoc`).
Returns the path ordered from inoculum to target.
"""
function trace_first_arrival_path(
    T::Matrix{Float64},
    start_cell::Tuple{Int,Int},
    inoc::Tuple{Float64,Float64},
)::Vector{Tuple{Float64,Float64}}
    W, H = size(T)
    ix, iy = inoc
    cx, cy = start_cell
    isfinite(T[cx, cy]) || return Tuple{Float64,Float64}[]

    visited = falses(W, H)
    visited[cx, cy] = true
    rev_path = Tuple{Float64,Float64}[(Float64(cx), Float64(cy))]

    @inbounds while T[cx, cy] > 0.0
        cur_T = T[cx, cy]
        best_T = cur_T
        best_d2 = Inf
        best_nx, best_ny = 0, 0

        for (dx, dy, _) in FrontVein.OFFSETS_8
            nx, ny = cx + dx, cy + dy
            (1 <= nx <= W && 1 <= ny <= H) || continue
            nt = T[nx, ny]
            if nt < cur_T
                d2 = (Float64(nx) - ix)^2 + (Float64(ny) - iy)^2
                if nt < best_T || (nt == best_T && d2 < best_d2)
                    best_T = nt
                    best_d2 = d2
                    best_nx, best_ny = nx, ny
                end
            end
        end

        # Fallback only if a same-step cascade left no strictly-smaller neighbour:
        # step to the unvisited equal-T neighbour closest to the inoculum.
        if best_nx == 0
            eq_d2 = Inf
            for (dx, dy, _) in FrontVein.OFFSETS_8
                nx, ny = cx + dx, cy + dy
                (1 <= nx <= W && 1 <= ny <= H && !visited[nx, ny]) || continue
                if T[nx, ny] == cur_T
                    d2 = (Float64(nx) - ix)^2 + (Float64(ny) - iy)^2
                    if d2 < eq_d2
                        eq_d2 = d2
                        best_nx, best_ny = nx, ny
                    end
                end
            end
        end

        best_nx == 0 && break
        cx, cy = best_nx, best_ny
        visited[cx, cy] = true
        push!(rev_path, (Float64(cx), Float64(cy)))
    end

    reverse!(rev_path)
    return rev_path
end

# ── Network & snapshot helpers (matching snell_pilot.jl) ─────────────────────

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

function body_max_y(body::BitMatrix)::Int
    W, H = size(body)
    @inbounds for j in H:-1:1
        for i in 1:W
            body[i, j] && return j
        end
    end
    return 0
end

# ── Seed-1 PNG renderer ──────────────────────────────────────────────────────

function save_front_png(
    out_path::AbstractString,
    seed::Int,
    mode::Symbol,
    side::Symbol,
    T::Matrix{Float64},
    tau::Matrix{Float64},
    path_FA::Vector{Tuple{Float64,Float64}},
    vein_xy::Vector{Tuple{Float64,Float64}},
    meas,
)
    W, H = size(T)
    xs = collect(1.0:W)
    ys = collect(1.0:H)

    T_plot = Float32[isfinite(T[i, j]) ? Float32(T[i, j]) : NaN32 for i in 1:W, j in 1:H]
    t_max_fin = maximum(x -> isfinite(x) ? x : 0.0, T)
    t_hi = max(t_max_fin, 1.0)

    fig = Figure(size = (700, 620))
    title_str = @sprintf(
        "seed %d | mode :%s | side :%s — t=%.1f, rho=%.3f, disp=%.3f, xFA=%.1f (xF=%.1f, err=%.1f), xc=%.1f",
        seed, String(mode), String(side),
        meas.t, meas.rho, meas.disp, meas.x_FA, meas.x_F, meas.err_FA, meas.x_cross,
    )
    ax = Axis(fig[1, 1];
              title = title_str,
              titlesize = 12,
              aspect = DataAspect(),
              xlabel = "x (cells)",
              ylabel = "y (cells)",
              backgroundcolor = UNREACHED_COLOR)

    hm = heatmap!(ax, xs, ys, T_plot;
                  colormap = T_CMAP,
                  colorrange = (0.0f0, Float32(t_hi)),
                  nan_color = UNREACHED_COLOR)

    contour!(ax, xs, ys, Float32.(tau);
             levels = TAU_CONTOUR_LEVELS,
             color = TAU_CONTOUR_COLOR,
             linewidth = 1.0)

    # Boundary y = 150
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = 1.6)

    # Fermat ray (nominal speeds)
    if isfinite(meas.x_F)
        lines!(ax,
               Float32[SNELL_INOCULUM[1], meas.x_F, SNELL_TARGET[1]],
               Float32[SNELL_INOCULUM[2], SNELL_BOUNDARY_Y, SNELL_TARGET[2]];
               color = FERMAT_RAY_COLOR, linestyle = :dot, linewidth = 2.2)
    end

    # First-arrival path
    if length(path_FA) >= 2
        lines!(ax,
               Float32[p[1] for p in path_FA],
               Float32[p[2] for p in path_FA];
               color = FA_PATH_COLOR, linewidth = 2.4)
    end

    # Main vein (least-resistance path)
    if length(vein_xy) >= 2
        lines!(ax,
               Float32[p[1] for p in vein_xy],
               Float32[p[2] for p in vein_xy];
               color = MAIN_VEIN_COLOR, linewidth = 2.4)
    end

    scatter!(ax, [Float32(SNELL_INOCULUM[1])], [Float32(SNELL_INOCULUM[2])];
             marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 9.0)
    scatter!(ax, [Float32(SNELL_TARGET[1])], [Float32(SNELL_TARGET[2])];
             marker = :star5, color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 11.5)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)

    Colorbar(fig[1, 2], hm; label = "First-arrival time T (tu)")
    Label(fig[2, 1:2],
          "Contours: nominal τ | Green: first-arrival path | Cyan: main vein | Gold dotted: Fermat ray | White dashed: y=150";
          fontsize = 11, color = :gray30)

    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_front(
    seed::Int,
    mode::Symbol,
    side::Symbol,
    layout::FVLayout,
    fill_field::Matrix{Float64},
    tau::Matrix{Float64},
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

    W, H = size(m.body)
    T = fill(Inf, W, H)
    @inbounds for j in 1:H, i in 1:W
        m.body[i, j] && (T[i, j] = 0.0)
    end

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

        t_now = m.t
        @inbounds for j in 1:H, i in 1:W
            if m.body[i, j] && isinf(T[i, j])
                T[i, j] = t_now
            end
        end

        if t_now - last_snap_t >= SNAPSHOT_EVERY - TIME_MATCH_EPS
            last_snap_t = t_now
            my = body_max_y(m.body)
            if snap_y100 === nothing && my >= SPEED_Y1_LO
                snap_y100 = (t = t_now, body = copy(m.body))
            end
            if snap_y145 === nothing && my >= SPEED_Y1_HI
                snap_y145 = (t = t_now, body = copy(m.body))
            end
            if snap_y155 === nothing && my >= SPEED_Y2_LO
                snap_y155 = (t = t_now, body = copy(m.body))
            end
            if snap_y230 === nothing && my >= SPEED_Y2_HI
                snap_y230 = (t = t_now, body = copy(m.body))
            end
        end

        if m.body[tgt_ci, tgt_cj]
            arrived = true
            break
        end

        if status == :no_frontier || t_now >= T_MAX - FrontVein.TIME_EPS_FRAC * p.dt
            arrived = false
            break
        end
    end

    if !arrived
        return (
            seed        = seed,
            mode        = mode,
            side        = side,
            arrived     = false,
            no_arrival  = true,
            elapsed_s   = time() - t_wall0,
            meas        = nothing,
            png_payload = nothing,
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
    v_ratio = (isfinite(v1) && v1 > 0.0 && isfinite(v2) && v2 > 0.0) ? (v2 / v1) : NaN

    col = compute_huygens_collapse(T, tau; n_bins = N_COLLAPSE_BINS)
    path_FA = trace_first_arrival_path(T, (tgt_ci, tgt_cj), SNELL_INOCULUM)
    x_FA = crossing_x(path_FA, SNELL_BOUNDARY_Y)
    err_FA = abs(x_FA - x_F_nom)

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    lr = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, active_target)
    vein_xy = Tuple{Float64,Float64}[(m.net.xs[u], m.net.ys[u]) for u in lr.nodes]
    x_cross = crossing_x(vein_xy, SNELL_BOUNDARY_Y)
    abs_xc_minus_xFA = abs(x_cross - x_FA)

    meas = (
        t                = m.t,
        area             = count(m.body),
        n_collapse_cells = col.n_cells,
        rho              = col.rho,
        disp             = col.disp,
        x_FA             = x_FA,
        x_F              = x_F_nom,
        err_FA           = err_FA,
        x_cross          = x_cross,
        abs_xc_minus_xFA = abs_xc_minus_xFA,
        v1               = v1,
        v2               = v2,
        v_ratio          = v_ratio,
    )

    png_payload = capture_png ? (
        T       = T,
        path_FA = path_FA,
        vein_xy = vein_xy,
    ) : nothing

    return (
        seed        = seed,
        mode        = mode,
        side        = side,
        arrived     = true,
        no_arrival  = false,
        elapsed_s   = time() - t_wall0,
        meas        = meas,
        png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function evaluate_front(runs::Vector, seeds::Vector{Int})
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}()
    for r in runs
        by_key[(r.seed, r.mode, r.side)] = r
    end

    conditions = Dict{String,Any}()
    for M in SNELL_MODES, S in SNELL_SIDES
        key = "$(M)_$(S)"
        sub = [by_key[(s, M, S)] for s in seeds]
        arr = [x.meas for x in sub if x.arrived && x.meas !== nothing]
        conditions[key] = (
            mode             = M,
            side             = S,
            n_total          = length(sub),
            n_arrived        = length(arr),
            n_no_arrival     = length(sub) - length(arr),
            rho              = summary_stats([m.rho for m in arr]),
            disp             = summary_stats([m.disp for m in arr]),
            x_FA             = summary_stats([m.x_FA for m in arr]),
            x_F              = summary_stats([m.x_F for m in arr]),
            err_FA           = summary_stats([m.err_FA for m in arr]),
            x_cross          = summary_stats([m.x_cross for m in arr]),
            abs_xc_minus_xFA = summary_stats([m.abs_xc_minus_xFA for m in arr]),
            v1               = summary_stats([m.v1 for m in arr]),
            v2               = summary_stats([m.v2 for m in arr]),
            v_ratio          = summary_stats([m.v_ratio for m in arr]),
        )
    end

    # HUYGENS verdict per mode (sides A and B)
    huygens = Dict{String,Any}()
    for M in SNELL_MODES
        cA = conditions["$(M)_A"]
        cB = conditions["$(M)_B"]
        rho_A, err_A = cA.rho.median, cA.err_FA.median
        rho_B, err_B = cB.rho.median, cB.err_FA.median

        is_huygens = isfinite(rho_A) && isfinite(err_A) && isfinite(rho_B) && isfinite(err_B) &&
                     (rho_A >= HUYGENS_MIN_RHO && err_A <= HUYGENS_MAX_ERR_FA) &&
                     (rho_B >= HUYGENS_MIN_RHO && err_B <= HUYGENS_MAX_ERR_FA)
        is_not_huygens = (isfinite(rho_A) && rho_A < NOT_HUYGENS_MAX_RHO) ||
                         (isfinite(err_A) && err_A >= NOT_HUYGENS_MIN_ERR_FA) ||
                         (isfinite(rho_B) && rho_B < NOT_HUYGENS_MAX_RHO) ||
                         (isfinite(err_B) && err_B >= NOT_HUYGENS_MIN_ERR_FA)

        verdict = if is_huygens
            "HUYGENS-LIKE"
        elseif is_not_huygens
            "NOT HUYGENS"
        else
            "INTERMEDIATE"
        end

        huygens[String(M)] = (
            mode       = M,
            med_rho_A  = rho_A,
            med_err_A  = err_A,
            med_rho_B  = rho_B,
            med_err_B  = err_B,
            verdict    = verdict,
        )
    end

    # WINNER-TAKE-ALL verdict (flux vs uniform on err_FA for A and B)
    wta_sides = Dict{String,Any}()
    sup_flags = Bool[]
    notsup_flags = Bool[]
    for S in (:A, :B)
        fx_errs = Float64[by_key[(s, :flux, S)].meas.err_FA for s in seeds if by_key[(s, :flux, S)].arrived]
        un_errs = Float64[by_key[(s, :uniform, S)].meas.err_FA for s in seeds if by_key[(s, :uniform, S)].arrived]
        med_fx = isempty(finite_vals(fx_errs)) ? NaN : median(finite_vals(fx_errs))
        med_un = isempty(finite_vals(un_errs)) ? NaN : median(finite_vals(un_errs))
        diff = med_fx - med_un
        mw = mann_whitney_right(fx_errs, un_errs)

        side_sup    = isfinite(diff) && diff >= WTA_MIN_DIFF_CELLS && isfinite(mw.p) && mw.p < WTA_MAX_PVAL
        side_notsup = isfinite(diff) && diff <= WTA_NOT_SUP_MAX_DIFF_CELLS
        push!(sup_flags, side_sup)
        push!(notsup_flags, side_notsup)

        wta_sides[String(S)] = (
            side          = S,
            med_err_flux  = med_fx,
            med_err_unif  = med_un,
            diff_med_err  = diff,
            mw_U          = mw.U,
            mw_p_right    = mw.p,
            n_flux        = mw.nx,
            n_unif        = mw.ny,
            meets_support = side_sup,
            meets_notsup  = side_notsup,
        )
    end

    wta_verdict = if all(sup_flags)
        "WINNER-TAKE-ALL SUPPORTED"
    elseif all(notsup_flags)
        "WINNER-TAKE-ALL NOT SUPPORTED"
    else
        "INCONCLUSIVE"
    end

    return (
        conditions = conditions,
        huygens    = huygens,
        wta        = (sides = wta_sides, verdict = wta_verdict),
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_front_markdown(
    out_path::AbstractString,
    seeds::Vector{Int},
    runs::Vector,
    eval_res,
    png_files::Vector{String},
)
    n_total = length(runs)
    n_arr   = count(r -> r.arrived, runs)
    n_noarr = count(r -> r.no_arrival, runs)

    open(out_path, "w") do io
        println(io, "# Snell Front Huygens & Winner-Take-All Test (Task 090)")
        println(io)
        println(io, "## Declared constants and pre-registered criteria")
        println(io)
        println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 6 `(mode, side)` conditions; total runs = $n_total)")
        println(io, "- Conditions: `mode ∈ $(SNELL_MODES)`, `side ∈ $(SNELL_SIDES)`, `r = $SNELL_R`, no settle phase")
        println(io, "- Layout: `snell_layout(k = $SNELL_K, w = $SNELL_W, side = S, x0 = $SNELL_X0, Δ = $SNELL_DELTA, fill1 = $SNELL_FILL1, W = $SNELL_W_GRID, H = $SNELL_H_GRID)`")
        println(io, "- Inoculum: `$(SNELL_INOCULUM)`, Target: `$(SNELL_TARGET)`, Boundary: `y = $(SNELL_BOUNDARY_Y)`")
        println(io, "- Nominal speeds for `x_F`: `:A => (0.5, 1.0)`, `:B => (1.0, 0.5)`, `:C => (1.0, 1.0)`")
        println(io, "- Run protocol: `T_MAX = $T_MAX`, `SNAPSHOT_EVERY = $SNAPSHOT_EVERY`, `N_COLLAPSE_BINS = $N_COLLAPSE_BINS`")
        println(io, "- Speed windows: `v1` on `y < 150` from `max_y ≥ $SPEED_Y1_LO` to `≥ $SPEED_Y1_HI`; `v2` on `y > 150` from `max_y ≥ $SPEED_Y2_LO` to `≥ $SPEED_Y2_HI`")
        println(io, "- Pre-registered **HUYGENS** criteria (per mode, medians over seeds for A and B):")
        println(io, "  - `HUYGENS-LIKE` if `median(rho) ≥ $HUYGENS_MIN_RHO` AND `median(err_FA) ≤ $HUYGENS_MAX_ERR_FA` cells for both A and B.")
        println(io, "  - `NOT HUYGENS` if `median(rho) < $NOT_HUYGENS_MAX_RHO` OR `median(err_FA) ≥ $NOT_HUYGENS_MIN_ERR_FA` cells for A or B.")
        println(io, "  - Otherwise `INTERMEDIATE`.")
        println(io, "- Pre-registered **WINNER-TAKE-ALL** criteria (flux vs uniform on `err_FA` for A and B):")
        println(io, "  - `WINNER-TAKE-ALL SUPPORTED` if `median(err_FA, flux) − median(err_FA, uniform) ≥ $WTA_MIN_DIFF_CELLS` cells AND one-sided Mann–Whitney `p (flux > uniform) < $WTA_MAX_PVAL` for both A and B.")
        println(io, "  - `WINNER-TAKE-ALL NOT SUPPORTED` if that difference is `≤ $WTA_NOT_SUP_MAX_DIFF_CELLS` cells for both A and B.")
        println(io, "  - Otherwise `INCONCLUSIVE`.")
        println(io)

        println(io, "## Run counts")
        println(io)
        println(io, "- Total runs: **$n_total**")
        println(io, "- Arrived: **$n_arr**")
        println(io, "- `NO_ARRIVAL`: **$n_noarr**")
        println(io)

        println(io, "## Per-condition summary — median (mean ± sd)")
        println(io)
        println(io, "| Cond | Arrived | NO_ARRIVAL | rho | disp | x_FA | x_F | err_FA | x_cross | |x_cross − x_FA| | v1 | v2 | v2/v1 |")
        println(io, "|---|---:|---:|---|---|---|---|---|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            c = eval_res.conditions["$(M)_$(S)"]
            println(io,
                "| :$(M), :$(S) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | " *
                "$(fmt_med_mean_sd(c.rho; digits = 4)) | $(fmt_med_mean_sd(c.disp; digits = 4)) | " *
                "$(fmt_med_mean_sd(c.x_FA; digits = 2)) | $(fmt_f(c.x_F.median; digits = 2)) | " *
                "$(fmt_med_mean_sd(c.err_FA; digits = 2)) | $(fmt_med_mean_sd(c.x_cross; digits = 2)) | " *
                "$(fmt_med_mean_sd(c.abs_xc_minus_xFA; digits = 2)) | " *
                "$(fmt_med_mean_sd(c.v1; digits = 3)) | $(fmt_med_mean_sd(c.v2; digits = 3)) | " *
                "$(fmt_med_mean_sd(c.v_ratio; digits = 3)) |"
            )
        end
        println(io)

        println(io, "## Verdicts")
        println(io)
        println(io, "### 1. HUYGENS front collapse (sides :A and :B)")
        println(io)
        println(io, "| Mode | med rho (:A) | med err_FA (:A) | med rho (:B) | med err_FA (:B) | Verdict |")
        println(io, "|---|---:|---:|---:|---:|---|")
        for M in SNELL_MODES
            h = eval_res.huygens[String(M)]
            println(io,
                "| :$(M) | $(fmt_f(h.med_rho_A; digits = 4)) | $(fmt_f(h.med_err_A; digits = 2)) | " *
                "$(fmt_f(h.med_rho_B; digits = 4)) | $(fmt_f(h.med_err_B; digits = 2)) | **$(h.verdict)** |"
            )
        end
        println(io)

        wta = eval_res.wta
        println(io, "### 2. WINNER-TAKE-ALL (:flux vs :uniform) — **$(wta.verdict)**")
        println(io)
        println(io, "| Side | med err_FA (:flux) | med err_FA (:uniform) | diff (flux − unif) | Mann–Whitney U | p (flux > unif) | ≥ 15 & p < 0.05 | ≤ 5 |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|")
        for S in ("A", "B")
            ws = wta.sides[S]
            println(io,
                "| :$S | $(fmt_f(ws.med_err_flux; digits = 2)) | $(fmt_f(ws.med_err_unif; digits = 2)) | " *
                "$(fmt_f(ws.diff_med_err; digits = 2)) | $(fmt_f(ws.mw_U; digits = 1)) | $(fmt_p(ws.mw_p_right)) | " *
                "$(ws.meets_support) | $(ws.meets_notsup) |"
            )
        end
        println(io)

        println(io, "### 3. Control (:C, nominal x_F = 150.0)")
        println(io)
        println(io, "| Mode | med rho | med disp | med x_FA | med err_FA (mean ± sd) | med |x_cross − x_FA| |")
        println(io, "|---|---:|---:|---:|---|---|")
        for M in SNELL_MODES
            c = eval_res.conditions["$(M)_C"]
            println(io,
                "| :$(M) | $(fmt_f(c.rho.median; digits = 4)) | $(fmt_f(c.disp.median; digits = 4)) | " *
                "$(fmt_f(c.x_FA.median; digits = 2)) | $(fmt_med_mean_sd(c.err_FA; digits = 2)) | " *
                "$(fmt_f(c.abs_xc_minus_xFA.median; digits = 2)) |"
            )
        end
        println(io)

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

    # Precompute layout, fill field, nominal travel-time field τ, and nominal x_F per side
    side_data = Dict{Symbol,Any}()
    for S in SNELL_SIDES
        layout, fill_field = snell_layout(
            k = SNELL_K, w = SNELL_W, side = S,
            x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
            W = SNELL_W_GRID, H = SNELL_H_GRID,
        )
        tau = compute_travel_time_field(layout.habitat, fill_field, SNELL_INOCULUM)
        v1n, v2n = NOMINAL_SPEEDS[S]
        x_F_nom = fermat_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, v1n, v2n)
        side_data[S] = (layout = layout, fill_field = fill_field, tau = tau, x_F_nom = x_F_nom)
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
        res = run_single_front(
            seed, M, S, sd.layout, sd.fill_field, sd.tau, sd.x_F_nom,
            region1, region2; capture_png = do_png,
        )

        if do_png && res.arrived && res.png_payload !== nothing
            png_records[idx] = (
                seed        = seed,
                mode        = M,
                side        = S,
                tau         = sd.tau,
                png_payload = res.png_payload,
                meas        = res.meas,
            )
        end

        runs[idx] = (
            seed       = res.seed,
            mode       = res.mode,
            side       = res.side,
            arrived    = res.arrived,
            no_arrival = res.no_arrival,
            elapsed_s  = res.elapsed_s,
            meas       = res.meas,
        )

        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            if res.arrived
                m = res.meas
                @printf(
                    "[%2d/%2d] seed=%2d mode=:%-7s side=:%s | t=%.1f rho=%.4f disp=%.4f xFA=%.1f xF=%.1f err=%.1f xc=%.1f v2/v1=%.2f (%.1fs)\n",
                    k_done, total_runs, seed, String(M), String(S),
                    m.t, m.rho, m.disp, m.x_FA, m.x_F, m.err_FA, m.x_cross, m.v_ratio, res.elapsed_s,
                )
            else
                @printf(
                    "[%2d/%2d] seed=%2d mode=:%-7s side=:%s | NO_ARRIVAL (%.1fs)\n",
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
        save_front_png(
            png_path, rec.seed, rec.mode, rec.side,
            rec.png_payload.T, rec.tau, rec.png_payload.path_FA, rec.png_payload.vein_xy,
            rec.meas,
        )
        push!(png_files, png_path)
    end

    eval_res = evaluate_front(runs, seeds)
    md_path   = joinpath(cfg.out_dir, "front.md")
    json_path = joinpath(cfg.out_dir, "front.json")

    write_front_markdown(md_path, seeds, runs, eval_res, png_files)

    payload = Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds"                      => seeds,
            "modes"                      => SNELL_MODES,
            "sides"                      => SNELL_SIDES,
            "k"                          => SNELL_K,
            "w"                          => SNELL_W,
            "fill1"                      => SNELL_FILL1,
            "r"                          => SNELL_R,
            "W"                          => SNELL_W_GRID,
            "H"                          => SNELL_H_GRID,
            "x0"                         => SNELL_X0,
            "delta"                      => SNELL_DELTA,
            "inoculum"                   => SNELL_INOCULUM,
            "target"                     => SNELL_TARGET,
            "boundary_y"                 => SNELL_BOUNDARY_Y,
            "nominal_speeds"             => NOMINAL_SPEEDS,
            "T_MAX"                      => T_MAX,
            "SNAPSHOT_EVERY"             => SNAPSHOT_EVERY,
            "SPEED_Y1_LO"                => SPEED_Y1_LO,
            "SPEED_Y1_HI"                => SPEED_Y1_HI,
            "SPEED_Y2_LO"                => SPEED_Y2_LO,
            "SPEED_Y2_HI"                => SPEED_Y2_HI,
            "N_COLLAPSE_BINS"            => N_COLLAPSE_BINS,
            "HUYGENS_MIN_RHO"            => HUYGENS_MIN_RHO,
            "HUYGENS_MAX_ERR_FA"         => HUYGENS_MAX_ERR_FA,
            "NOT_HUYGENS_MAX_RHO"        => NOT_HUYGENS_MAX_RHO,
            "NOT_HUYGENS_MIN_ERR_FA"     => NOT_HUYGENS_MIN_ERR_FA,
            "WTA_MIN_DIFF_CELLS"         => WTA_MIN_DIFF_CELLS,
            "WTA_MAX_PVAL"               => WTA_MAX_PVAL,
            "WTA_NOT_SUP_MAX_DIFF_CELLS" => WTA_NOT_SUP_MAX_DIFF_CELLS,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived"    => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
        ),
        "elapsed_total_s" => time() - t_all0,
        "evaluation"      => eval_res,
        "png_files"       => [basename(pf) for pf in png_files],
        "runs"            => runs,
    )

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end

    @printf(
        "\nDone in %.1fs. HUYGENS(:flux)=%s | HUYGENS(:uniform)=%s | WTA=%s\nOutputs: %s, %s (%d PNGs)\n",
        time() - t_all0,
        eval_res.huygens["flux"].verdict,
        eval_res.huygens["uniform"].verdict,
        eval_res.wta.verdict,
        md_path, json_path, length(png_files),
    )
end

main()
