# scripts/nakagaki_sheet.jl
#
# Task 094 (ADR-014 §2, Milestone M17): N1 — Nakagaki-faithful sheet validation.
# Starts from a full-arena sheet of small noisy tubes (no growth phase), applies
# spatial vein decay r(x, y) = light_field(ρ, side), and evolves Kirchhoff flow
# + vein adaptation between inoculum (80, 50) and sink near (220, 250) to steady
# state. Tests convergence to `risk_optimal_path` (minimising Σ r_e L_e).
#
# Primary arm:     μ = 1.0, a_d = 0.0
# Record-only arm: μ = 1.3, a_d = 0.01
#
# Writes sheet.md, sheet.json, and 8 seed-1 PNGs (primary arm, side × ρ) into
# the output directory (default results/nakagaki_sheet/).
#
# Usage:
#   julia -t auto --project scripts/nakagaki_sheet.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, JSON3, LinearAlgebra, Printf, Random, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS        = 10
const DEFAULT_FIRST_SEED     = 1
const DEFAULT_OUT_DIR        = joinpath("results", "nakagaki_sheet")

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
const SIDES                  = (:A, :B)
const RHOS                   = (1.0, 1.5, 2.0, 3.0)

const ARMS = (
    (name = :mu1,  label = "μ = 1.0, a_d = 0.0 (primary)",      μ = 1.0, a_d = 0.0,  is_primary = true),
    (name = :mu13, label = "μ = 1.3, a_d = 0.01 (record-only)", μ = 1.3, a_d = 0.01, is_primary = false),
)

const INIT_NOISE_AMP         = 0.1
const INIT_NOISE_SEED_OFFSET = 100_000

const T_MIN_STEADY           = 10.0
const STEADY_REL_RATE_TOL    = 1e-4
const T_MAX                  = 500.0
const THICK_CROSS_REL        = THICK_REL  # 0.1

# Pre-registered N1 criteria (primary arm)
const PASS_TOL_CELLS         = 3.0
const PASS_MIN_FRAC          = 0.9   # >= 9 of 10 seeds

# Plotting constants (seed-1 primary-arm PNGs)
const DRAW_MIN_REL_D         = 1e-3
const FALLBACK_DREF          = 1.0
const VEIN_CMAP              = :inferno
const THIN_VEIN_LINEWIDTH    = 2.2
const THICK_VEIN_LINEWIDTH   = 3.8
const THICK_VEIN_MIN_WIDTH   = 1.4
const MAIN_VEIN_LINEWIDTH    = 2.6
const OPT_PATH_LINEWIDTH     = 2.2
const HAB_DARK_COLOR         = RGBf(0.14, 0.15, 0.19)
const LIT_TINT_COLOR         = RGBAf(1.00, 0.92, 0.55, 0.16)
const MAIN_VEIN_COLOR        = RGBf(0.05, 0.92, 0.98)
const OPT_PATH_COLOR         = RGBf(0.28, 0.96, 0.38)
const BOUNDARY_COLOR         = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR       = RGBf(1.00, 0.84, 0.10)
const XSTAR_TICK_HALF_H      = 9.0
const INOC_COLOR             = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR           = RGBf(1.00, 0.84, 0.10)

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia -t auto --project scripts/nakagaki_sheet.jl [--seeds N] [--first-seed K] [--out DIR]")
    println("  --seeds N       Number of seeds (default: $DEFAULT_N_SEEDS)")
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

fmt_f(x::Real; digits::Int = 2) = isfinite(Float64(x)) ? string(round(Float64(x); digits = digits)) : "NaN"

function fmt_med_mean_sd(st; digits::Int = 2)::String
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

# ── Network & observable helpers ─────────────────────────────────────────────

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

function count_thick_boundary_crossings(
    net::FVNetwork,
    D::AbstractVector{Float64},
    active::AbstractVector{Bool},
    yb::Float64;
    rel::Float64 = THICK_CROSS_REL,
)::Int
    d_max = max_active_D(D, active)
    d_max <= 0.0 && return 0
    thr = rel * d_max
    cnt = 0
    ys = net.ys
    edges = net.edges
    @inbounds for e in eachindex(edges)
        (active[e] && D[e] >= thr) || continue
        u, v = edges[e]
        yu, yv = ys[u], ys[v]
        if (yu <= yb && yv > yb) || (yv <= yb && yu > yb)
            cnt += 1
        end
    end
    return cnt
end

# ── Plotting for seed 1 (primary arm) ────────────────────────────────────────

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

function extract_vein_snapshot(m::FVModel, tube_nodes::Vector{Int}, opt_nodes::Vector{Int})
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
        thin_e     = thin_e,
        thin_d     = thin_d,
        thick_e    = thick_e,
        thick_d    = thick_d,
        d_max      = d_max,
        tube_nodes = copy(tube_nodes),
        opt_nodes  = copy(opt_nodes),
    )
end

function save_sheet_png(
    out_path::AbstractString,
    seed::Int,
    side::Symbol,
    ρ::Float64,
    net::FVNetwork,
    snap,
    meas,
)
    W, H = SNELL_W_GRID, SNELL_H_GRID
    d_ref = max(snap.d_max, FALLBACK_DREF)

    fig = Figure(size = (680, 620))
    title_str = @sprintf(
        "N1 sheet (μ=1.0) — seed %d, side :%s, ρ=%.1f | xc=%.1f, xopt=%.1f, x*=%.1f, t=%.1f, thick=%d",
        seed, String(side), ρ, meas.x_cross, meas.x_opt, meas.x_star, meas.t_end, meas.n_thick_cross,
    )
    ax = Axis(fig[1, 1];
              title = title_str,
              titlesize = 12,
              aspect = DataAspect(),
              xlabel = "x (cells)",
              ylabel = "y (cells)",
              backgroundcolor = HAB_DARK_COLOR)

    # Lightly shade the lit half when ρ != 1.0
    if ρ != 1.0
        y_lo, y_hi = side == :A ? (0.5f0, Float32(SNELL_BOUNDARY_Y)) :
                                  (Float32(SNELL_BOUNDARY_Y), Float32(H) + 0.5f0)
        poly!(ax, Rect2f(0.5f0, y_lo, Float32(W), y_hi - y_lo);
              color = LIT_TINT_COLOR, strokewidth = 0)
    end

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

    # Boundary y = 150
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = 1.5)

    # Vertical tick at x_star on the boundary
    if isfinite(meas.x_star)
        lines!(ax,
               Float32[meas.x_star, meas.x_star],
               Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
               color = XSTAR_TICK_COLOR, linewidth = 2.6)
    end

    # Final tube (cyan)
    if length(snap.tube_nodes) >= 2
        lines!(ax,
               Float32[net.xs[u] for u in snap.tube_nodes],
               Float32[net.ys[u] for u in snap.tube_nodes];
               color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    end

    # Risk-optimal path (green dashed)
    if length(snap.opt_nodes) >= 2
        lines!(ax,
               Float32[net.xs[u] for u in snap.opt_nodes],
               Float32[net.ys[u] for u in snap.opt_nodes];
               color = OPT_PATH_COLOR, linestyle = :dash, linewidth = OPT_PATH_LINEWIDTH)
    end

    scatter!(ax, [Float32(SNELL_INOCULUM[1])], [Float32(SNELL_INOCULUM[2])];
             marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 8.5)
    scatter!(ax, [Float32(SNELL_TARGET[1])], [Float32(SNELL_TARGET[2])];
             marker = :star5, color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 11.0)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)

    Colorbar(fig[1, 2]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[2, 1:2],
          "Cyan: final tube | Green dashed: risk-optimal path | Gold tick: x* | White dashed: y=150 | Shaded: lit half";
          fontsize = 10.5, color = :gray30)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_sheet(
    seed::Int,
    side::Symbol,
    ρ::Float64,
    arm,
    layout::FVLayout,
    r_field::Matrix{Float64},
    x_star::Float64;
    capture_png::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed,
        r = r_field,
        μ = arm.μ,
        a_d = arm.a_d,
        mode = :flux,
        stop = :tmax,
        tmax = T_MAX,
    )
    m = init_model(p, layout)

    # Sheet initialisation: whole habitat occupied, all edges active with D0*(1 + u)
    m.body .= layout.habitat
    activate_edges!(m.active, m.D, m.net, m.body, p)

    rng_init = Xoshiro(seed + INIT_NOISE_SEED_OFFSET)
    @inbounds for e in eachindex(m.D)
        if m.active[e]
            u = (2.0 * rand(rng_init) - 1.0) * INIT_NOISE_AMP
            m.D[e] *= (1.0 + u)
        end
    end

    source = m.net.inoc_node
    sink   = nearest_network_node(m.net, SNELL_TARGET)
    settle_frontier = Int[sink]
    n_max_steps = round(Int, T_MAX / p.dt)
    D_prev = similar(m.D)

    solve_failed = false
    not_steady   = true
    last_rel_rate = NaN

    for s in 1:n_max_steps
        _, st = solve_flow!(m.q, m.p_node, m.net, m.D, m.active, settle_frontier, :flux, p.Q0)
        if st != :ok
            solve_failed = true
            not_steady   = false
            break
        end
        copyto!(D_prev, m.D)
        adapt!(m.D, m.q, m.active, p, m.r_edge)
        m.step += 1
        m.t = m.step * p.dt
        m.frontier = settle_frontier

        if m.t >= T_MIN_STEADY - TIME_MATCH_EPS
            max_diff = 0.0
            max_d = 0.0
            @inbounds for e in eachindex(m.D)
                if m.active[e]
                    dn = m.D[e]
                    df = abs(dn - D_prev[e])
                    df > max_diff && (max_diff = df)
                    dn > max_d && (max_d = dn)
                end
            end
            last_rel_rate = max_d > 0.0 ? (max_diff / p.dt) / max_d : Inf
            if last_rel_rate < STEADY_REL_RATE_TOL
                not_steady = false
                break
            end
        end
    end

    net = m.net
    tube = least_resistance_path(net, m.D, m.active, source, sink)
    opt  = risk_optimal_path(net, m.r_edge, m.active, source, sink)

    tube_xy = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in tube.nodes]
    opt_xy  = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in opt.nodes]

    x_cross = crossing_x(tube_xy, SNELL_BOUNDARY_Y)
    x_opt   = crossing_x(opt_xy, SNELL_BOUNDARY_Y)
    n_thick = count_thick_boundary_crossings(net, m.D, m.active, SNELL_BOUNDARY_Y; rel = THICK_CROSS_REL)
    same_p  = (!isempty(tube.nodes) && tube.nodes == opt.nodes)
    err_opt = abs(x_cross - x_opt)

    meas = (
        t_end              = m.t,
        steps              = m.step,
        last_rel_rate      = last_rel_rate,
        solve_failed       = solve_failed,
        not_steady         = not_steady,
        x_cross            = x_cross,
        x_opt              = x_opt,
        x_star             = x_star,
        abs_err_opt        = err_opt,
        xcross_minus_xopt  = x_cross - x_opt,
        xcross_minus_xstar = x_cross - x_star,
        xopt_minus_xstar   = x_opt - x_star,
        n_thick_cross      = n_thick,
        same_path          = same_p,
        within_tol         = (!solve_failed && isfinite(err_opt) && err_opt <= PASS_TOL_CELLS),
        max_D              = max_active_D(m.D, m.active),
    )

    png_payload = capture_png ? (
        net  = net,
        snap = extract_vein_snapshot(m, tube.nodes, opt.nodes),
    ) : nothing

    return (
        seed        = seed,
        arm         = arm.name,
        μ           = arm.μ,
        a_d         = arm.a_d,
        side        = side,
        ρ           = ρ,
        elapsed_s   = time() - t_wall0,
        meas        = meas,
        png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function evaluate_sheet(runs::Vector, seeds::Vector{Int})
    n_seeds = length(seeds)
    req_pass = ceil(Int, PASS_MIN_FRAC * n_seeds)

    by_cell = Dict{Tuple{Symbol,Symbol,Float64},Vector{Any}}()
    for arm in ARMS, S in SIDES, ρ in RHOS
        by_cell[(arm.name, S, ρ)] = Any[]
    end
    for r in runs
        push!(by_cell[(r.arm, r.side, r.ρ)], r)
    end

    arm_summaries = Dict{String,Any}()
    primary_all_pass = true

    for arm in ARMS
        cells = Dict{String,Any}()
        for S in SIDES, ρ in RHOS
            ckey = "$(S)_rho$(ρ)"
            sub = by_cell[(arm.name, S, ρ)]
            ms = [x.meas for x in sub]
            ok_ms = [m for m in ms if !m.solve_failed]

            n_pass       = count(m -> m.within_tol, ms)
            n_same       = count(m -> m.same_path, ms)
            n_not_steady = count(m -> m.not_steady, ms)
            n_failed     = count(m -> m.solve_failed, ms)

            cell_pass = (n_pass >= req_pass)
            if arm.is_primary && !cell_pass
                primary_all_pass = false
            end

            cells[ckey] = (
                side               = S,
                ρ                  = ρ,
                n_total            = length(ms),
                n_pass             = n_pass,
                req_pass           = req_pass,
                verdict            = arm.is_primary ? (cell_pass ? "PASS" : "FAIL") : "RECORD_ONLY",
                n_same_path        = n_same,
                n_not_steady       = n_not_steady,
                n_solve_failed     = n_failed,
                x_cross            = summary_stats([m.x_cross for m in ok_ms]),
                x_opt              = summary_stats([m.x_opt for m in ok_ms]),
                x_star             = summary_stats([m.x_star for m in ok_ms]),
                abs_err_opt        = summary_stats([m.abs_err_opt for m in ok_ms]),
                xcross_minus_xstar = summary_stats([m.xcross_minus_xstar for m in ok_ms]),
                xopt_minus_xstar   = summary_stats([m.xopt_minus_xstar for m in ok_ms]),
                t_end              = summary_stats([m.t_end for m in ok_ms]),
                n_thick_cross      = summary_stats([m.n_thick_cross for m in ok_ms]),
            )
        end
        arm_summaries[String(arm.name)] = (
            arm_name   = arm.name,
            label      = arm.label,
            μ          = arm.μ,
            a_d        = arm.a_d,
            is_primary = arm.is_primary,
            cells      = cells,
        )
    end

    return (
        req_pass   = req_pass,
        n1_verdict = primary_all_pass ? "N1 PASS" : "N1 FAIL",
        arms       = arm_summaries,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_sheet_markdown(
    out_path::AbstractString,
    seeds::Vector{Int},
    runs::Vector,
    eval_res,
    png_files::Vector{String},
    elapsed_total::Float64,
)
    open(out_path, "w") do io
        println(io, "# N1 — Nakagaki-Faithful Sheet Validation Pilot (ADR-014 §2, Task 094)")
        println(io)
        println(io, "## Declared constants and pre-registered criteria")
        println(io)
        println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)); total runs = $(length(runs)))")
        println(io, "- Layout: `snell_layout(k = 1.0, side = :C)` (`W = $SNELL_W_GRID`, `H = $SNELL_H_GRID`, inoculum `$(SNELL_INOCULUM)`, sink nearest `$(SNELL_TARGET)`, boundary `y = $(SNELL_BOUNDARY_Y)`)")
        println(io, "- Light field: `light_field(ρ, side; w = $LIGHT_W, r_dark = $R_DARK, yb = $SNELL_BOUNDARY_Y)` for `side ∈ $(SIDES)`, `ρ ∈ $(RHOS)`")
        println(io, "- Sheet initialisation: full-habitat body, `activate_edges!`, multiplicative noise `1 + u` with `u ~ Uniform(−$(INIT_NOISE_AMP), $(INIT_NOISE_AMP))` from `Xoshiro(seed + $(INIT_NOISE_SEED_OFFSET))`")
        println(io, "- Arms: Primary (`μ = 1.0, a_d = 0.0`) and Record-only (`μ = 1.3, a_d = 0.01`)")
        println(io, "- Dynamics: `:flux` flow with `[sink]` only, then 5-arg `adapt!(D, q, active, p, r_edge)` (no growth)")
        println(io, "- Stop rule: steady when `max_e(|D_new − D_old| / dt) / max_e(D_new) < $(STEADY_REL_RATE_TOL)` for `t ≥ $(T_MIN_STEADY)` tu, or `T_MAX = $(T_MAX)` tu (`NOT_STEADY`)")
        println(io, "- Pre-registered **N1** criteria (primary arm `μ = 1.0, a_d = 0.0` only):")
        println(io, "  - Per `(side, ρ)`: **PASS** if `|x_cross − x_opt| ≤ $(PASS_TOL_CELLS)` cells in `≥ $(eval_res.req_pass)/$(length(seeds))` seeds; else **FAIL**.")
        println(io, "  - **N1 VERDICT**: `N1 PASS` if all 8 `(side, ρ)` cells pass; `N1 FAIL` otherwise.")
        println(io)

        println(io, "## Verdict & Runtime")
        println(io)
        println(io, "- **N1 VERDICT (primary arm μ = 1.0, a_d = 0.0): `$(eval_res.n1_verdict)`**")
        println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
        println(io)

        for arm in ARMS
            as = eval_res.arms[String(arm.name)]
            println(io, "## Arm: $(arm.label)")
            println(io)
            verdict_hdr = arm.is_primary ? "Verdict" : "Tally (no verdict)"
            println(io, "| Side | ρ | |xc−xopt|≤3 | $verdict_hdr | same_path | NOT_STEADY | SOLVE_FAILED | med x_cross | med x_opt | x_star | x_cross − x_star (med, mean ± sd) | x_opt − x_star (med, mean ± sd) | t_end (med, mean ± sd) | n_thick_cross (med, mean ± sd) |")
            println(io, "|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---|---|---|---|")
            for S in SIDES, ρ in RHOS
                c = as.cells["$(S)_rho$(ρ)"]
                v_str = arm.is_primary ? "**$(c.verdict)**" : "$(c.n_pass)/$(c.n_total)"
                println(io,
                    "| :$(S) | $(ρ) | $(c.n_pass)/$(c.n_total) | $v_str | $(c.n_same_path)/$(c.n_total) | " *
                    "$(c.n_not_steady) | $(c.n_solve_failed) | " *
                    "$(fmt_f(c.x_cross.median; digits = 2)) | $(fmt_f(c.x_opt.median; digits = 2)) | $(fmt_f(c.x_star.median; digits = 2)) | " *
                    "$(fmt_med_mean_sd(c.xcross_minus_xstar; digits = 2)) | " *
                    "$(fmt_med_mean_sd(c.xopt_minus_xstar; digits = 2)) | " *
                    "$(fmt_med_mean_sd(c.t_end; digits = 1)) | " *
                    "$(fmt_med_mean_sd(c.n_thick_cross; digits = 2)) |"
                )
            end
            println(io)
        end

        if !isempty(png_files)
            println(io, "## Seed-1 Diagnostic PNGs (primary arm μ = 1.0, a_d = 0.0)")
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

    layout, _ = snell_layout(
        k = 1.0, side = :C,
        x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )

    # Precompute light fields and theoretical continuous x_star per (side, ρ)
    cond_data = Dict{Tuple{Symbol,Float64},Any}()
    for S in SIDES, ρ in RHOS
        rf = light_field(ρ, S; w = LIGHT_W, r_dark = R_DARK, W = SNELL_W_GRID, H = SNELL_H_GRID, yb = SNELL_BOUNDARY_Y)
        n1, n2 = (S == :A) ? (ρ, 1.0) : (1.0, ρ)
        x_star = risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, n1, n2)
        cond_data[(S, ρ)] = (r_field = rf, x_star = x_star)
    end

    jobs = Tuple{Int,Int,Symbol,Float64}[]
    for (arm_idx, _) in enumerate(ARMS), S in SIDES, ρ in RHOS, seed in seeds
        push!(jobs, (seed, arm_idx, S, ρ))
    end
    total_runs = length(jobs)
    runs = Vector{Any}(undef, total_runs)
    png_records = Vector{Any}(undef, total_runs)
    fill!(png_records, nothing)

    io_lock = ReentrantLock()
    done_count = Threads.Atomic{Int}(0)
    t_all0 = time()

    Threads.@threads :dynamic for idx in 1:total_runs
        seed, arm_idx, S, ρ = jobs[idx]
        arm = ARMS[arm_idx]
        cd = cond_data[(S, ρ)]
        do_png = (seed == png_seed && arm.is_primary)

        res = run_single_sheet(
            seed, S, ρ, arm, layout, cd.r_field, cd.x_star;
            capture_png = do_png,
        )

        if do_png && res.png_payload !== nothing
            png_records[idx] = (
                seed        = seed,
                side        = S,
                ρ           = ρ,
                png_payload = res.png_payload,
                meas        = res.meas,
            )
        end

        runs[idx] = (
            seed      = res.seed,
            arm       = res.arm,
            μ         = res.μ,
            a_d       = res.a_d,
            side      = res.side,
            ρ         = res.ρ,
            elapsed_s = res.elapsed_s,
            meas      = res.meas,
        )

        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            m = res.meas
            flags = String[]
            m.same_path && push!(flags, "SAME")
            m.not_steady && push!(flags, "NOT_STEADY")
            m.solve_failed && push!(flags, "SOLVE_FAILED")
            fstr = isempty(flags) ? "" : " [" * join(flags, ",") * "]"
            @printf(
                "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | t=%5.1f xc=%6.2f xopt=%6.2f x*=%6.2f |Δ|=%5.2f thick=%d%s (%.1fs)\n",
                k_done, total_runs, seed, String(arm.name), String(S), ρ,
                m.t_end, m.x_cross, m.x_opt, m.x_star, m.abs_err_opt, m.n_thick_cross, fstr, res.elapsed_s,
            )
            flush(stdout)
        end
    end

    png_files = String[]
    for rec in png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_rho%.1f.png", rec.seed, String(rec.side), rec.ρ)
        png_path = joinpath(cfg.out_dir, png_name)
        save_sheet_png(png_path, rec.seed, rec.side, rec.ρ, rec.png_payload.net, rec.png_payload.snap, rec.meas)
        push!(png_files, png_path)
    end

    eval_res = evaluate_sheet(runs, seeds)
    elapsed_total = time() - t_all0

    md_path   = joinpath(cfg.out_dir, "sheet.md")
    json_path = joinpath(cfg.out_dir, "sheet.json")
    write_sheet_markdown(md_path, seeds, runs, eval_res, png_files, elapsed_total)

    payload = Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds"                  => seeds,
            "W"                      => SNELL_W_GRID,
            "H"                      => SNELL_H_GRID,
            "inoculum"               => SNELL_INOCULUM,
            "target"                 => SNELL_TARGET,
            "boundary_y"             => SNELL_BOUNDARY_Y,
            "light_w"                => LIGHT_W,
            "r_dark"                 => R_DARK,
            "sides"                  => SIDES,
            "rhos"                   => RHOS,
            "arms"                   => ARMS,
            "init_noise_amp"         => INIT_NOISE_AMP,
            "init_noise_seed_offset" => INIT_NOISE_SEED_OFFSET,
            "t_min_steady"           => T_MIN_STEADY,
            "steady_rel_rate_tol"    => STEADY_REL_RATE_TOL,
            "t_max"                  => T_MAX,
            "thick_cross_rel"        => THICK_CROSS_REL,
            "pass_tol_cells"         => PASS_TOL_CELLS,
            "pass_min_frac"          => PASS_MIN_FRAC,
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation"      => eval_res,
        "png_files"       => [basename(pf) for pf in png_files],
        "runs"            => runs,
    )

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end

    @printf(
        "\nDone in %.1fs. N1 VERDICT = %s\nOutputs: %s, %s (%d PNGs)\n",
        elapsed_total, eval_res.n1_verdict, md_path, json_path, length(png_files),
    )
end

main()
