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
include(joinpath(@__DIR__, "snell_common.jl"))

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

# Formatting & statistics constants
const PVAL_SCI_THRESHOLD         = 1e-4
const QUARTILE_PROBS             = (0.25, 0.50, 0.75)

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
const FRONT_FIG_SIZE             = (700, 620)
const FRONT_TITLE_SIZE           = 12
const FRONT_FOOTER_SIZE          = 11
const TAU_CONTOUR_LW             = 1.0
const FERMAT_RAY_LW              = 2.2
const PATH_LW                    = 2.4
const FRONT_INOC_SIZE            = 9.0
const FRONT_TARGET_SIZE          = 11.5

# ── Front-specific statistical & formatting helpers ──────────────────────────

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
    (std(rx) > 0.0 && std(ry) > 0.0) || return NaN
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

function fmt_p(p::Float64)::String
    isfinite(p) || return "NaN"
    return p < PVAL_SCI_THRESHOLD ? @sprintf("%.3e", p) : @sprintf("%.6f", p)
end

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
            nd = d + step_len / (0.5 * (v_xy + v[nx, ny]))
            if nd < tau[nx, ny]
                tau[nx, ny] = nd
                FrontVein._heap_push!(heap_d, heap_u, nd, FrontVein._cell_idx(nx, ny, W))
            end
        end
    end
    return tau
end

function compute_huygens_collapse(T::Matrix{Float64}, tau::Matrix{Float64}; n_bins::Int = N_COLLAPSE_BINS)
    W, H = size(T)
    tau_v = Float64[]; sizehint!(tau_v, W * H ÷ 2)
    T_v   = Float64[]; sizehint!(T_v,   W * H ÷ 2)
    @inbounds for j in 1:H, i in 1:W
        if isfinite(T[i, j]) && isfinite(tau[i, j])
            push!(tau_v, tau[i, j]); push!(T_v, T[i, j])
        end
    end
    n = length(T_v)
    n < 2 && return (rho = NaN, disp = NaN, n_cells = n)

    rho = spearman_rho(T_v, tau_v)
    T_sorted = T_v[sortperm(tau_v)]
    bin_ratios = Float64[]
    for b in 1:n_bins
        lo = div((b - 1) * n, n_bins) + 1
        hi = div(b * n, n_bins)
        hi < lo && continue
        q25, q50, q75 = quantile(@view(T_sorted[lo:hi]), QUARTILE_PROBS)
        q50 > 0.0 && push!(bin_ratios, (q75 - q25) / q50)
    end
    return (rho = rho, disp = isempty(bin_ratios) ? NaN : median(bin_ratios), n_cells = n)
end

function _best_descent_neighbor(T::Matrix{Float64}, cx::Int, cy::Int, ix::Float64, iy::Float64)::Tuple{Int,Int}
    W, H = size(T)
    cur_T = T[cx, cy]
    best_T = cur_T
    best_d2 = Inf
    best_nx, best_ny = 0, 0
    @inbounds for (dx, dy, _) in FrontVein.OFFSETS_8
        nx, ny = cx + dx, cy + dy
        (1 <= nx <= W && 1 <= ny <= H) || continue
        nt = T[nx, ny]
        if nt < cur_T
            d2 = (Float64(nx) - ix)^2 + (Float64(ny) - iy)^2
            if nt < best_T || (nt == best_T && d2 < best_d2)
                best_T, best_d2, best_nx, best_ny = nt, d2, nx, ny
            end
        end
    end
    return (best_nx, best_ny)
end

function _best_equal_t_neighbor(
    T::Matrix{Float64}, visited::BitMatrix, cx::Int, cy::Int, ix::Float64, iy::Float64,
)::Tuple{Int,Int}
    W, H = size(T)
    cur_T = T[cx, cy]
    eq_d2 = Inf
    best_nx, best_ny = 0, 0
    @inbounds for (dx, dy, _) in FrontVein.OFFSETS_8
        nx, ny = cx + dx, cy + dy
        (1 <= nx <= W && 1 <= ny <= H && !visited[nx, ny] && T[nx, ny] == cur_T) || continue
        d2 = (Float64(nx) - ix)^2 + (Float64(ny) - iy)^2
        if d2 < eq_d2
            eq_d2, best_nx, best_ny = d2, nx, ny
        end
    end
    return (best_nx, best_ny)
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
        best_nx, best_ny = _best_descent_neighbor(T, cx, cy, ix, iy)
        if best_nx == 0
            best_nx, best_ny = _best_equal_t_neighbor(T, visited, cx, cy, ix, iy)
        end
        best_nx == 0 && break
        cx, cy = best_nx, best_ny
        visited[cx, cy] = true
        push!(rev_path, (Float64(cx), Float64(cy)))
    end
    reverse!(rev_path)
    return rev_path
end

# ── Seed-1 PNG renderer ──────────────────────────────────────────────────────

function _draw_xy_path!(ax::Axis, pts::Vector{Tuple{Float64,Float64}}; color, linewidth::Float64)
    length(pts) >= 2 || return
    lines!(ax, Float32[p[1] for p in pts], Float32[p[2] for p in pts]; color = color, linewidth = linewidth)
end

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
    xs, ys = collect(1.0:W), collect(1.0:H)
    T_plot = Float32[isfinite(T[i, j]) ? Float32(T[i, j]) : NaN32 for i in 1:W, j in 1:H]
    t_hi = max(maximum(x -> isfinite(x) ? x : 0.0, T), 1.0)

    fig = Figure(size = FRONT_FIG_SIZE)
    title_str = @sprintf(
        "seed %d | mode :%s | side :%s — t=%.1f, rho=%.3f, disp=%.3f, xFA=%.1f (xF=%.1f, err=%.1f), xc=%.1f",
        seed, String(mode), String(side),
        meas.t, meas.rho, meas.disp, meas.x_FA, meas.x_F, meas.err_FA, meas.x_cross,
    )
    ax = Axis(fig[1, 1];
              title = title_str, titlesize = FRONT_TITLE_SIZE, aspect = DataAspect(),
              xlabel = "x (cells)", ylabel = "y (cells)", backgroundcolor = UNREACHED_COLOR)

    hm = heatmap!(ax, xs, ys, T_plot; colormap = T_CMAP, colorrange = (0.0f0, Float32(t_hi)), nan_color = UNREACHED_COLOR)
    contour!(ax, xs, ys, Float32.(tau); levels = TAU_CONTOUR_LEVELS, color = TAU_CONTOUR_COLOR, linewidth = TAU_CONTOUR_LW)
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = DEFAULT_BOUNDARY_LW)

    if isfinite(meas.x_F)
        lines!(ax,
               Float32[SNELL_INOCULUM[1], meas.x_F, SNELL_TARGET[1]],
               Float32[SNELL_INOCULUM[2], SNELL_BOUNDARY_Y, SNELL_TARGET[2]];
               color = FERMAT_RAY_COLOR, linestyle = :dot, linewidth = FERMAT_RAY_LW)
    end
    _draw_xy_path!(ax, path_FA; color = FA_PATH_COLOR, linewidth = PATH_LW)
    _draw_xy_path!(ax, vein_xy; color = MAIN_VEIN_COLOR, linewidth = PATH_LW)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = FRONT_INOC_SIZE, target_size = FRONT_TARGET_SIZE)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
    Colorbar(fig[1, 2], hm; label = "First-arrival time T (tu)")
    Label(fig[2, 1:2],
          "Contours: nominal τ | Green: first-arrival path | Cyan: main vein | Gold dotted: Fermat ray | White dashed: y=150";
          fontsize = FRONT_FOOTER_SIZE, color = :gray30)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function _update_arrival_times!(T::Matrix{Float64}, body::BitMatrix, t_now::Float64)
    W, H = size(body)
    @inbounds for j in 1:H, i in 1:W
        if body[i, j] && isinf(T[i, j])
            T[i, j] = t_now
        end
    end
end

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
        seed = seed, mode = mode, fill = fill_field, r = SNELL_R,
        stop = :tmax, tmax = T_MAX,
    )
    m = init_model(p, layout)
    T = fill(Inf, size(m.body)...)
    _update_arrival_times!(T, m.body, 0.0)

    gr = grow_with_speeds!(
        m, SNELL_TARGET, layout, region1, region2;
        tmax = T_MAX, snapshot_every = SNAPSHOT_EVERY,
        y1_lo = SPEED_Y1_LO, y1_hi = SPEED_Y1_HI,
        y2_lo = SPEED_Y2_LO, y2_hi = SPEED_Y2_HI,
        on_step = ms -> _update_arrival_times!(T, ms.body, ms.t),
    )

    if !gr.arrived
        return (
            seed = seed, mode = mode, side = side,
            arrived = false, no_arrival = true,
            elapsed_s = time() - t_wall0, meas = nothing, png_payload = nothing,
        )
    end

    v_ratio = (isfinite(gr.v1) && gr.v1 > 0.0 && isfinite(gr.v2) && gr.v2 > 0.0) ? (gr.v2 / gr.v1) : NaN
    col = compute_huygens_collapse(T, tau; n_bins = N_COLLAPSE_BINS)
    path_FA = trace_first_arrival_path(T, gr.tgt_cell, SNELL_INOCULUM)
    x_FA = crossing_x(path_FA, SNELL_BOUNDARY_Y)

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    lr = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, active_target)
    vein_xy = path_coords(m.net, lr.nodes)
    x_cross = crossing_x(vein_xy, SNELL_BOUNDARY_Y)

    meas = (
        t = m.t, area = count(m.body), n_collapse_cells = col.n_cells,
        rho = col.rho, disp = col.disp,
        x_FA = x_FA, x_F = x_F_nom, err_FA = abs(x_FA - x_F_nom),
        x_cross = x_cross, abs_xc_minus_xFA = abs(x_cross - x_FA),
        v1 = gr.v1, v2 = gr.v2, v_ratio = v_ratio,
    )
    png_payload = capture_png ? (T = T, path_FA = path_FA, vein_xy = vein_xy) : nothing
    return (
        seed = seed, mode = mode, side = side,
        arrived = true, no_arrival = false,
        elapsed_s = time() - t_wall0, meas = meas, png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function summarize_front_conditions(by_key, seeds::Vector{Int})
    conditions = Dict{String,Any}()
    for M in SNELL_MODES, S in SNELL_SIDES
        sub = [by_key[(s, M, S)] for s in seeds]
        arr = [x.meas for x in sub if x.arrived && x.meas !== nothing]
        conditions["$(M)_$(S)"] = (
            mode = M, side = S,
            n_total = length(sub), n_arrived = length(arr), n_no_arrival = length(sub) - length(arr),
            rho = summary_stats([m.rho for m in arr]),
            disp = summary_stats([m.disp for m in arr]),
            x_FA = summary_stats([m.x_FA for m in arr]),
            x_F = summary_stats([m.x_F for m in arr]),
            err_FA = summary_stats([m.err_FA for m in arr]),
            x_cross = summary_stats([m.x_cross for m in arr]),
            abs_xc_minus_xFA = summary_stats([m.abs_xc_minus_xFA for m in arr]),
            v1 = summary_stats([m.v1 for m in arr]),
            v2 = summary_stats([m.v2 for m in arr]),
            v_ratio = summary_stats([m.v_ratio for m in arr]),
        )
    end
    return conditions
end

function evaluate_huygens(conditions)
    huygens = Dict{String,Any}()
    for M in SNELL_MODES
        cA, cB = conditions["$(M)_A"], conditions["$(M)_B"]
        rho_A, err_A = cA.rho.median, cA.err_FA.median
        rho_B, err_B = cB.rho.median, cB.err_FA.median

        is_huygens = isfinite(rho_A) && isfinite(err_A) && isfinite(rho_B) && isfinite(err_B) &&
                     (rho_A >= HUYGENS_MIN_RHO && err_A <= HUYGENS_MAX_ERR_FA) &&
                     (rho_B >= HUYGENS_MIN_RHO && err_B <= HUYGENS_MAX_ERR_FA)
        is_not_huygens = (isfinite(rho_A) && rho_A < NOT_HUYGENS_MAX_RHO) ||
                         (isfinite(err_A) && err_A >= NOT_HUYGENS_MIN_ERR_FA) ||
                         (isfinite(rho_B) && rho_B < NOT_HUYGENS_MAX_RHO) ||
                         (isfinite(err_B) && err_B >= NOT_HUYGENS_MIN_ERR_FA)

        verdict = is_huygens ? "HUYGENS-LIKE" : (is_not_huygens ? "NOT HUYGENS" : "INTERMEDIATE")
        huygens[String(M)] = (
            mode = M, med_rho_A = rho_A, med_err_A = err_A,
            med_rho_B = rho_B, med_err_B = err_B, verdict = verdict,
        )
    end
    return huygens
end

function evaluate_wta(by_key, seeds::Vector{Int})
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
            side = S, med_err_flux = med_fx, med_err_unif = med_un, diff_med_err = diff,
            mw_U = mw.U, mw_p_right = mw.p, n_flux = mw.nx, n_unif = mw.ny,
            meets_support = side_sup, meets_notsup = side_notsup,
        )
    end
    verdict = all(sup_flags) ? "WINNER-TAKE-ALL SUPPORTED" :
              (all(notsup_flags) ? "WINNER-TAKE-ALL NOT SUPPORTED" : "INCONCLUSIVE")
    return (sides = wta_sides, verdict = verdict)
end

function evaluate_front(runs::Vector, seeds::Vector{Int})
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}((r.seed, r.mode, r.side) => r for r in runs)
    conditions = summarize_front_conditions(by_key, seeds)
    return (conditions = conditions, huygens = evaluate_huygens(conditions), wta = evaluate_wta(by_key, seeds))
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_front_header_md!(io::IO, seeds::Vector{Int}, runs::Vector)
    n_total = length(runs)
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
    println(io, "- Arrived: **$(count(r -> r.arrived, runs))**")
    println(io, "- `NO_ARRIVAL`: **$(count(r -> r.no_arrival, runs))**")
    println(io)
end

function write_front_verdicts_md!(io::IO, eval_res)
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
end

function write_front_markdown(out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res, png_files::Vector{String})
    open(out_path, "w") do io
        write_front_header_md!(io, seeds, runs)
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
        write_front_verdicts_md!(io, eval_res)
        write_png_list_md!(io, "Diagnostic PNGs", png_files)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function precompute_front_side_data()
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
    return side_data
end

function build_front_payload(seeds::Vector{Int}, runs::Vector, eval_res, png_files::Vector{String}, elapsed_total::Float64)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "modes" => SNELL_MODES, "sides" => SNELL_SIDES,
            "k" => SNELL_K, "w" => SNELL_W, "fill1" => SNELL_FILL1, "r" => SNELL_R,
            "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "x0" => SNELL_X0, "delta" => SNELL_DELTA,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET, "boundary_y" => SNELL_BOUNDARY_Y,
            "nominal_speeds" => NOMINAL_SPEEDS,
            "T_MAX" => T_MAX, "SNAPSHOT_EVERY" => SNAPSHOT_EVERY,
            "SPEED_Y1_LO" => SPEED_Y1_LO, "SPEED_Y1_HI" => SPEED_Y1_HI,
            "SPEED_Y2_LO" => SPEED_Y2_LO, "SPEED_Y2_HI" => SPEED_Y2_HI,
            "N_COLLAPSE_BINS" => N_COLLAPSE_BINS,
            "HUYGENS_MIN_RHO" => HUYGENS_MIN_RHO, "HUYGENS_MAX_ERR_FA" => HUYGENS_MAX_ERR_FA,
            "NOT_HUYGENS_MAX_RHO" => NOT_HUYGENS_MAX_RHO, "NOT_HUYGENS_MIN_ERR_FA" => NOT_HUYGENS_MIN_ERR_FA,
            "WTA_MIN_DIFF_CELLS" => WTA_MIN_DIFF_CELLS, "WTA_MAX_PVAL" => WTA_MAX_PVAL,
            "WTA_NOT_SUP_MAX_DIFF_CELLS" => WTA_NOT_SUP_MAX_DIFF_CELLS,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived" => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_res,
        "png_files" => [basename(pf) for pf in png_files],
        "runs" => runs,
    )
end

function log_front_progress(k_done::Int, total_runs::Int, res)
    if res.arrived
        m = res.meas
        @printf(
            "[%2d/%2d] seed=%2d mode=:%-7s side=:%s | t=%.1f rho=%.4f disp=%.4f xFA=%.1f xF=%.1f err=%.1f xc=%.1f v2/v1=%.2f (%.1fs)\n",
            k_done, total_runs, res.seed, String(res.mode), String(res.side),
            m.t, m.rho, m.disp, m.x_FA, m.x_F, m.err_FA, m.x_cross, m.v_ratio, res.elapsed_s,
        )
    else
        @printf("[%2d/%2d] seed=%2d mode=:%-7s side=:%s | NO_ARRIVAL (%.1fs)\n",
                k_done, total_runs, res.seed, String(res.mode), String(res.side), res.elapsed_s)
    end
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/snell_front.jl",
        default_n_seeds = DEFAULT_N_SEEDS, default_first_seed = DEFAULT_FIRST_SEED,
        default_out_dir = DEFAULT_OUT_DIR, threads_flag = false,
    )
    mkpath(cfg.out_dir)

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)
    region1, region2 = build_speed_regions(SNELL_W_GRID, SNELL_H_GRID, SNELL_BOUNDARY_Y)
    side_data = precompute_front_side_data()

    jobs = [(seed, M, S) for seed in seeds for M in SNELL_MODES for S in SNELL_SIDES]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, M, S = job
            sd = side_data[S]
            do_png = (seed == png_seed)
            res = run_single_front(
                seed, M, S, sd.layout, sd.fill_field, sd.tau, sd.x_F_nom,
                region1, region2; capture_png = do_png,
            )
            png_rec = (do_png && res.arrived && res.png_payload !== nothing) ? (
                seed = seed, mode = M, side = S, tau = sd.tau,
                png_payload = res.png_payload, meas = res.meas,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, res)
        end,
        log_front_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_path = joinpath(cfg.out_dir, @sprintf("seed%d_%s_%s.png", rec.seed, String(rec.mode), String(rec.side)))
        save_front_png(
            png_path, rec.seed, rec.mode, rec.side,
            rec.png_payload.T, rec.tau, rec.png_payload.path_FA, rec.png_payload.vein_xy, rec.meas,
        )
        push!(png_files, png_path)
    end

    eval_res  = evaluate_front(par.runs, seeds)
    md_path   = joinpath(cfg.out_dir, "front.md")
    json_path = joinpath(cfg.out_dir, "front.json")

    write_front_markdown(md_path, seeds, par.runs, eval_res, png_files)
    save_json_pretty(json_path, build_front_payload(seeds, par.runs, eval_res, png_files, time() - t_all0))

    @printf(
        "\nDone in %.1fs. HUYGENS(:flux)=%s | HUYGENS(:uniform)=%s | WTA=%s\nOutputs: %s, %s (%d PNGs)\n",
        time() - t_all0,
        eval_res.huygens["flux"].verdict, eval_res.huygens["uniform"].verdict, eval_res.wta.verdict,
        md_path, json_path, length(png_files),
    )
end

main()
