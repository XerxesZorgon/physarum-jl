# scripts/nakagaki_grown.jl
#
# Task 095 (ADR-014 §3, Milestone M17): N2 — grown network under a lit region,
# then 200-tu settle.
#
# Paired design across μ-arm ∈ {(1.3, 0.01), (1.0, 0.0)}, side ∈ {:A, :B}, and
# ρ ∈ {1.0, 1.5, 2.0, 3.0} in :flux mode on uniform-fill snell_layout(k=1, :C)
# with spatial vein decay r = light_field(ρ, side), followed by a 200-tu settle.
#
# Writes grown.md, grown.json, 4 four-panel seed-1 ρ=2 PNGs, and xcross_vs_rho.png
# into the output directory (default results/nakagaki_grown/).
#
# Usage:
#   julia -t auto --project scripts/nakagaki_grown.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS       = 10
const DEFAULT_FIRST_SEED    = 1
const DEFAULT_OUT_DIR       = joinpath("results", "nakagaki_grown")

const SNELL_W_GRID          = 300
const SNELL_H_GRID          = 300
const SNELL_X0              = 80
const SNELL_DELTA           = 140
const SNELL_FILL1           = 308.0
const SNELL_INOCULUM        = (80.0, 50.0)
const SNELL_TARGET          = (220.0, 250.0)
const SNELL_BOUNDARY_Y      = 150.0
const SNELL_STRAIGHT_X      = 150.0

const LIGHT_W               = 4.0
const R_DARK                = 0.15
const SIDES                 = (:A, :B)
const RHOS                  = (1.0, 1.5, 2.0, 3.0)
const TEST_RHOS             = (1.5, 2.0, 3.0)

const ARMS = (
    (name = :mu13, label = "μ = 1.3, a_d = 0.01", μ = 1.3, a_d = 0.01),
    (name = :mu1,  label = "μ = 1.0, a_d = 0.0",  μ = 1.0, a_d = 0.0),
)

const T_MAX                 = 1500.0
const SETTLE_LONG_DURATION  = 200.0
const CHECKPOINT_TIMES      = (0.0, 20.0, 100.0, 200.0)
const THICK_CROSS_REL       = THICK_REL  # 0.1
const TRUNK_GAP_REL         = THICK_REL  # 0.1

# Pre-registered criteria constants
const CI_LEVEL              = 0.95
const PRIMARY_CHECKPOINT    = 200.0
const SECONDARY_CHECKPOINTS = (0.0, 100.0)
const RISK_BAND_CELLS       = 10.0

# Plotting constants
const PNG_RHO               = 2.0
const DRAW_MIN_REL_D        = 1e-3
const FALLBACK_DREF         = 1.0
const VEIN_CMAP             = :inferno
const THIN_VEIN_LINEWIDTH   = 2.2
const THICK_VEIN_LINEWIDTH  = 3.8
const THICK_VEIN_MIN_WIDTH  = 1.4
const MAIN_VEIN_LINEWIDTH   = 2.5
const OPT_PATH_LINEWIDTH    = 2.0
const HAB_EMPTY_COLOR       = RGBf(0.14, 0.15, 0.19)
const BODY_COLOR            = RGBf(0.45, 0.47, 0.52)
const LIT_TINT_COLOR        = RGBAf(1.00, 0.92, 0.55, 0.16)
const MAIN_VEIN_COLOR       = RGBf(0.05, 0.92, 0.98)
const OPT_PATH_COLOR        = RGBf(0.28, 0.96, 0.38)
const BOUNDARY_COLOR        = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR      = RGBf(1.00, 0.84, 0.10)
const XSTAR_TICK_HALF_H     = 9.0
const INOC_COLOR            = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR          = RGBf(1.00, 0.84, 0.10)

const SIDE_COLORS           = Dict{Symbol,RGBf}(
    :A => RGBf(0.85, 0.25, 0.20),
    :B => RGBf(0.18, 0.48, 0.85),
)

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia -t auto --project scripts/nakagaki_grown.jl [--seeds N] [--first-seed K] [--out DIR]")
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

fmt_f(x::Real; digits::Int = 2) = isfinite(Float64(x)) ? string(round(Float64(x); digits = digits)) : "NaN"
fmt_e(x::Real) = isfinite(Float64(x)) ? @sprintf("%.2e", Float64(x)) : "NaN"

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

function measure_checkpoint(
    m::FVModel,
    target_node::Int,
    x_star::Float64,
    t_settle::Float64;
    conv_indicator::Float64 = NaN,
)
    net = m.net
    source = net.inoc_node

    tube = least_resistance_path(net, m.D, m.active, source, target_node)
    opt  = risk_optimal_path(net, m.r_edge, m.active, source, target_node)

    tube_xy = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in tube.nodes]
    opt_xy  = Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in opt.nodes]

    x_cross = crossing_x(tube_xy, SNELL_BOUNDARY_Y)
    x_opt   = crossing_x(opt_xy, SNELL_BOUNDARY_Y)
    n_thick = count_thick_boundary_crossings(net, m.D, m.active, SNELL_BOUNDARY_Y; rel = THICK_CROSS_REL)
    tr      = trunk_reach(net, m.D, m.active, m.body, source; rel = TRUNK_GAP_REL)

    return (
        t_sim              = m.t,
        t_settle           = t_settle,
        area               = count(m.body),
        target_node        = target_node,
        tube_nodes         = tube.nodes,
        opt_nodes          = opt.nodes,
        x_cross            = x_cross,
        x_opt              = x_opt,
        x_star             = x_star,
        xcross_minus_xstar = x_cross - x_star,
        abs_xcross_xopt    = abs(x_cross - x_opt),
        n_thick_cross      = n_thick,
        trunk_gap          = tr.gap,
        max_D              = max_active_D(m.D, m.active),
        conv_indicator     = conv_indicator,
    )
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
        body       = copy(m.body),
        thin_e     = thin_e,
        thin_d     = thin_d,
        thick_e    = thick_e,
        thick_d    = thick_d,
        d_max      = d_max,
        tube_nodes = copy(tube_nodes),
        opt_nodes  = copy(opt_nodes),
    )
end

function draw_grown_panel!(
    ax::Axis,
    layout::FVLayout,
    net::FVNetwork,
    side::Symbol,
    snap,
    d_ref::Float64,
    x_star::Float64,
)
    W, H = size(layout.habitat)
    xs = collect(1.0:W)
    ys = collect(1.0:H)
    z = Float32[snap.body[i, j] ? 1.0f0 : 0.0f0 for i in 1:W, j in 1:H]
    heatmap!(ax, xs, ys, z; colormap = [HAB_EMPTY_COLOR, BODY_COLOR], colorrange = (0.0f0, 1.0f0))

    # Shade lit half lightly
    y_lo, y_hi = side == :A ? (0.5f0, Float32(SNELL_BOUNDARY_Y)) :
                              (Float32(SNELL_BOUNDARY_Y), Float32(H) + 0.5f0)
    poly!(ax, Rect2f(0.5f0, y_lo, Float32(W), y_hi - y_lo);
          color = LIT_TINT_COLOR, strokewidth = 0)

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

    # Boundary y = 150 and gold tick at x_star
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR, linestyle = :dash, linewidth = 1.5)
    if isfinite(x_star)
        lines!(ax,
               Float32[x_star, x_star],
               Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
               color = XSTAR_TICK_COLOR, linewidth = 2.6)
    end

    # Tube (cyan)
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
             marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 8.0)
    scatter!(ax, [Float32(SNELL_TARGET[1])], [Float32(SNELL_TARGET[2])];
             marker = :star5, color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 10.5)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_four_panel_png(
    out_path::AbstractString,
    seed::Int,
    arm,
    side::Symbol,
    ρ::Float64,
    layout::FVLayout,
    net::FVNetwork,
    snaps::Dict{Float64,Any},
    cps::Dict{Float64,Any},
    x_star::Float64,
)
    d_ref = FALLBACK_DREF
    for t_cp in CHECKPOINT_TIMES
        sn = get(snaps, t_cp, nothing)
        sn !== nothing && (d_ref = max(d_ref, sn.d_max))
    end

    fig = Figure(size = (1040, 960))
    arr_m = get(cps, 0.0, nothing)
    t_arr_str = arr_m === nothing ? "NaN" : @sprintf("%.1f", arr_m.t_sim)
    supertitle = @sprintf(
        "N2 grown — seed %d, %s, side :%s, ρ=%.1f (arrival t=%s, x*=%.2f)",
        seed, arm.label, String(side), ρ, t_arr_str, x_star,
    )
    Label(fig[0, 1:2], supertitle; fontsize = 15, font = :bold)

    positions = ((1, 1), (1, 2), (2, 1), (2, 2))
    for (idx, t_cp) in enumerate(CHECKPOINT_TIMES)
        r_idx, c_idx = positions[idx]
        sn = get(snaps, t_cp, nothing)
        mm = get(cps, t_cp, nothing)
        ttl = if mm !== nothing
            @sprintf("%s: xc=%.1f, xopt=%.1f, thick=%d, gap=%.1f",
                     cp_label(t_cp), mm.x_cross, mm.x_opt, mm.n_thick_cross, mm.trunk_gap)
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
            draw_grown_panel!(ax, layout, net, side, sn, d_ref, x_star)
        else
            xlims!(ax, 0.5, Float64(SNELL_W_GRID) + 0.5)
            ylims!(ax, 0.5, Float64(SNELL_H_GRID) + 0.5)
        end
    end

    Colorbar(fig[1:2, 3]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[3, 1:2],
          "Cyan: final tube | Green dashed: risk-optimal path | Gold tick: x* | White dashed: y=150 | Shaded: lit half";
          fontsize = 11, color = :gray30)
    save(out_path, fig)
    return out_path
end

function save_xcross_vs_rho_png(
    out_path::AbstractString,
    eval_res,
    n_seeds::Int,
)
    rho_grid = collect(range(1.0, 3.0; length = 100))
    xstar_A = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, r, 1.0) for r in rho_grid]
    xstar_B = Float64[risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 1.0, r) for r in rho_grid]
    rhos_vec = collect(RHOS)

    fig = Figure(size = (1120, 480))
    Label(fig[0, 1:2], "N2 grown: mean x_cross at settle 200 tu (95% t-CI) vs ρ and continuum x*(ρ)";
          fontsize = 15, font = :bold)

    legend_handles = Any[]
    legend_labels  = String[]

    for (col, arm) in enumerate(ARMS)
        ax = Axis(fig[1, col];
                  title = "$(arm.label) (N = $n_seeds)",
                  xlabel = "Light decay ratio ρ = r_lit / r_dark",
                  ylabel = col == 1 ? "x_cross at y = 150 (cells)" : "")

        h_str = hlines!(ax, [SNELL_STRAIGHT_X]; color = RGBf(0.45, 0.45, 0.45), linestyle = :dash, linewidth = 1.2)
        c_A = lines!(ax, rho_grid, xstar_A; color = SIDE_COLORS[:A], linestyle = :dot, linewidth = 2.0)
        c_B = lines!(ax, rho_grid, xstar_B; color = SIDE_COLORS[:B], linestyle = :dot, linewidth = 2.0)

        for S in SIDES
            means = Float64[]
            los   = Float64[]
            his   = Float64[]
            for ρ in rhos_vec
                ci = eval_res.conditions["$(arm.name)_$(S)_rho$(ρ)"].checkpoints["t200"].x_cross_ci
                push!(means, ci.mean)
                push!(los, ci.lo)
                push!(his, ci.hi)
            end
            col_s = SIDE_COLORS[S]
            if all(isfinite, los) && all(isfinite, his)
                rangebars!(ax, rhos_vec, los, his; color = col_s, whiskerwidth = 8.0, linewidth = 1.8)
            end
            sc = scatterlines!(ax, rhos_vec, means; color = col_s, linewidth = 2.2, markersize = 8.0)
            if col == 1
                push!(legend_handles, sc)
                push!(legend_labels, "Side :$(S) mean ± 95% CI")
            end
        end

        if col == 1
            push!(legend_handles, c_A, c_B, h_str)
            push!(legend_labels, "x*(ρ) :A", "x*(ρ) :B", "Straight (150)")
        end

        xlims!(ax, 0.85, 3.15)
        ylims!(ax, 60.0, 270.0)
    end

    Legend(fig[2, 1:2], legend_handles, legend_labels;
           orientation = :horizontal, framevisible = false, nbanks = 1)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_grown(
    seed::Int,
    arm,
    side::Symbol,
    ρ::Float64,
    layout::FVLayout,
    r_field::Matrix{Float64},
    x_star::Float64;
    capture_png::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed,
        mode = :flux,
        fill = SNELL_FILL1,
        r = r_field,
        μ = arm.μ,
        a_d = arm.a_d,
        stop = :tmax,
        tmax = T_MAX,
    )
    m = init_model(p, layout)

    geom_target_node = nearest_network_node(m.net, SNELL_TARGET)
    tgt_ci = m.net.cell_i[geom_target_node]
    tgt_cj = m.net.cell_j[geom_target_node]

    arrived = false
    while true
        status = fv_step!(m)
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
            seed           = seed,
            arm            = arm.name,
            μ              = arm.μ,
            a_d            = arm.a_d,
            side           = side,
            ρ              = ρ,
            arrived        = false,
            no_arrival     = true,
            settle_ok      = false,
            settle_failed  = false,
            settle_steps   = 0,
            t_arrival      = NaN,
            conv_indicator = NaN,
            elapsed_s      = time() - t_wall0,
            checkpoints    = Dict{Float64,Any}(),
            png_payload    = nothing,
        )
    end

    t_arrival = m.t
    active_target = nearest_active_reachable_node(m, SNELL_TARGET)

    cp_step_to_time = Dict{Int,Float64}()
    for t_cp in CHECKPOINT_TIMES
        t_cp > 0.0 && (cp_step_to_time[round(Int, t_cp / p.dt)] = t_cp)
    end
    n_settle_steps = round(Int, SETTLE_LONG_DURATION / p.dt)
    D_before_last = similar(m.D)
    conv_ind_ref = Ref(NaN)

    checkpoints = Dict{Float64,Any}()
    png_snaps   = Dict{Float64,Any}()

    # Arrival checkpoint (t_settle = 0.0)
    m0 = measure_checkpoint(m, active_target, x_star, 0.0)
    checkpoints[0.0] = m0
    if capture_png
        png_snaps[0.0] = extract_vein_snapshot(m, m0.tube_nodes, m0.opt_nodes)
    end

    settle_ok, steps_done = run_settle_phase!(
        m, active_target;
        duration = SETTLE_LONG_DURATION,
        on_step = (ms, s) -> begin
            if s == n_settle_steps - 1
                copyto!(D_before_last, ms.D)
            end
            if haskey(cp_step_to_time, s)
                t_cp = cp_step_to_time[s]
                ci_val = NaN
                if s == n_settle_steps
                    max_diff = 0.0
                    max_d = 0.0
                    @inbounds for e in eachindex(ms.D)
                        if ms.active[e]
                            dn = ms.D[e]
                            df = abs(dn - D_before_last[e])
                            df > max_diff && (max_diff = df)
                            dn > max_d && (max_d = dn)
                        end
                    end
                    ci_val = max_d > 0.0 ? (max_diff / p.dt) / max_d : NaN
                    conv_ind_ref[] = ci_val
                end
                mc = measure_checkpoint(ms, active_target, x_star, t_cp; conv_indicator = ci_val)
                checkpoints[t_cp] = mc
                if capture_png
                    png_snaps[t_cp] = extract_vein_snapshot(ms, mc.tube_nodes, mc.opt_nodes)
                end
            end
        end,
    )

    png_payload = capture_png ? (
        layout = layout,
        net    = m.net,
        snaps  = png_snaps,
    ) : nothing

    return (
        seed           = seed,
        arm            = arm.name,
        μ              = arm.μ,
        a_d            = arm.a_d,
        side           = side,
        ρ              = ρ,
        arrived        = true,
        no_arrival     = false,
        settle_ok      = settle_ok,
        settle_failed  = !settle_ok,
        settle_steps   = steps_done,
        t_arrival      = t_arrival,
        conv_indicator = conv_ind_ref[],
        elapsed_s      = time() - t_wall0,
        checkpoints    = checkpoints,
        png_payload    = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function classify_risk(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    if ci.lo > -RISK_BAND_CELLS && ci.hi < RISK_BAND_CELLS
        return "RISK-CONSISTENT"
    elseif ci.lo > RISK_BAND_CELLS || ci.hi < -RISK_BAND_CELLS
        return "RISK-INCONSISTENT"
    else
        return "INCONCLUSIVE"
    end
end

function classify_shift(ci, side::Symbol)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "NO SHIFT"
    if side == :A
        # Predicted negative shift
        ci.hi < 0.0 && return "SHIFT CONFIRMED"
        ci.lo > 0.0 && return "SHIFT WRONG SIGN"
        return "NO SHIFT"
    else
        # Predicted positive shift
        ci.lo > 0.0 && return "SHIFT CONFIRMED"
        ci.hi < 0.0 && return "SHIFT WRONG SIGN"
        return "NO SHIFT"
    end
end

function evaluate_verdicts_at(by_key, seeds::Vector{Int}, t_cp::Float64)
    risk_tests  = Dict{String,Any}()
    shift_tests = Dict{String,Any}()

    for arm in ARMS, S in SIDES, ρ in TEST_RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"

        # 1. RISK test on x_cross - x_star
        risk_diffs = Float64[]
        for s in seeds
            m = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            if m !== nothing && isfinite(m.xcross_minus_xstar)
                push!(risk_diffs, m.xcross_minus_xstar)
            end
        end
        ci_risk = mean_t_ci(risk_diffs)
        risk_tests[key] = (
            arm     = arm.name,
            side    = S,
            ρ       = ρ,
            ci      = ci_risk,
            verdict = classify_risk(ci_risk),
        )

        # 2. SHIFT test on paired x_cross(ρ) - x_cross(ρ=1)
        shift_diffs = Float64[]
        for s in seeds
            m_r = get(by_key[(s, arm.name, S, ρ)].checkpoints, t_cp, nothing)
            m_1 = get(by_key[(s, arm.name, S, 1.0)].checkpoints, t_cp, nothing)
            if m_r !== nothing && m_1 !== nothing && isfinite(m_r.x_cross) && isfinite(m_1.x_cross)
                push!(shift_diffs, m_r.x_cross - m_1.x_cross)
            end
        end
        ci_shift = mean_t_ci(shift_diffs)
        shift_tests[key] = (
            arm     = arm.name,
            side    = S,
            ρ       = ρ,
            ci      = ci_shift,
            verdict = classify_shift(ci_shift, S),
        )
    end

    return (
        t_cp        = t_cp,
        risk_tests  = risk_tests,
        shift_tests = shift_tests,
    )
end

function evaluate_all(runs::Vector, seeds::Vector{Int}, xstar_by_cond)
    by_key = Dict{Tuple{Int,Symbol,Symbol,Float64},Any}()
    for r in runs
        by_key[(r.seed, r.arm, r.side, r.ρ)] = r
    end

    conditions = Dict{String,Any}()
    for arm in ARMS, S in SIDES, ρ in RHOS
        key = "$(arm.name)_$(S)_rho$(ρ)"
        sub = [by_key[(s, arm.name, S, ρ)] for s in seeds]
        arr = [r for r in sub if r.arrived]

        cp_stats = Dict{String,Any}()
        for t_cp in CHECKPOINT_TIMES
            ms = [get(r.checkpoints, t_cp, nothing) for r in sub]
            ms = [m for m in ms if m !== nothing]
            cp_stats[cp_key(t_cp)] = (
                t_settle           = t_cp,
                n_avail            = length(ms),
                x_cross            = summary_stats([m.x_cross for m in ms]),
                x_cross_ci         = mean_t_ci([m.x_cross for m in ms]),
                x_opt              = summary_stats([m.x_opt for m in ms]),
                xcross_minus_xstar = summary_stats([m.xcross_minus_xstar for m in ms]),
                abs_xcross_xopt    = summary_stats([m.abs_xcross_xopt for m in ms]),
                n_thick_cross      = summary_stats([m.n_thick_cross for m in ms]),
                trunk_gap          = summary_stats([m.trunk_gap for m in ms]),
            )
        end

        conditions[key] = (
            arm             = arm.name,
            side            = S,
            ρ               = ρ,
            x_star          = xstar_by_cond[(S, ρ)],
            n_total         = length(sub),
            n_arrived       = length(arr),
            n_no_arrival    = count(r -> r.no_arrival, sub),
            n_settle_failed = count(r -> r.settle_failed, sub),
            t_arrival       = summary_stats([r.t_arrival for r in arr]),
            conv_indicator  = summary_stats([r.conv_indicator for r in arr]),
            checkpoints     = cp_stats,
        )
    end

    verdicts_200 = evaluate_verdicts_at(by_key, seeds, PRIMARY_CHECKPOINT)
    verdicts_0   = evaluate_verdicts_at(by_key, seeds, 0.0)
    verdicts_100 = evaluate_verdicts_at(by_key, seeds, 100.0)

    return (
        conditions   = conditions,
        verdicts_200 = verdicts_200,
        verdicts_0   = verdicts_0,
        verdicts_100 = verdicts_100,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_verdicts_table!(io::IO, v_res, eval_res, heading::AbstractString)
    t_key = cp_key(v_res.t_cp)
    println(io, "## $heading")
    println(io)
    for arm in ARMS
        println(io, "### $(arm.label)")
        println(io)
        println(io, "| Side | ρ | x* | mean x_cross [95% CI] | RISK: mean(xc − x*) [95% CI] | RISK Verdict | SHIFT: mean Δ(ρ − 1) [95% CI] | SHIFT Verdict |")
        println(io, "|---|---:|---:|---|---|---|---|---|")
        for S in SIDES
            c1 = eval_res.conditions["$(arm.name)_$(S)_rho1.0"]
            println(io,
                "| :$(S) | 1.0 | $(fmt_f(c1.x_star; digits = 2)) | $(fmt_ci(c1.checkpoints[t_key].x_cross_ci; digits = 2)) | — (baseline) | — | — (baseline) | — |"
            )
            for ρ in TEST_RHOS
                key = "$(arm.name)_$(S)_rho$(ρ)"
                c = eval_res.conditions[key]
                rt = v_res.risk_tests[key]
                st = v_res.shift_tests[key]
                println(io,
                    "| :$(S) | $(ρ) | $(fmt_f(c.x_star; digits = 2)) | $(fmt_ci(c.checkpoints[t_key].x_cross_ci; digits = 2)) | " *
                    "$(fmt_ci(rt.ci; digits = 2)) | **$(rt.verdict)** | $(fmt_ci(st.ci; digits = 2)) | **$(st.verdict)** |"
                )
            end
        end
        println(io)
    end
end

function write_grown_markdown(
    out_path::AbstractString,
    seeds::Vector{Int},
    runs::Vector,
    eval_res,
    png_files::Vector{String},
    rho_png::String,
    elapsed_total::Float64,
)
    n_total = length(runs)
    n_arr   = count(r -> r.arrived, runs)
    n_noarr = count(r -> r.no_arrival, runs)
    n_fail  = count(r -> r.settle_failed, runs)

    open(out_path, "w") do io
        println(io, "# N2 — Grown Network Under Light, Then Settle (ADR-014 §3, Task 095)")
        println(io)
        println(io, "## Declared constants and pre-registered criteria")
        println(io)
        println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 16 `(μ-arm, side, ρ)` conditions; total runs = $n_total)")
        println(io, "- Layout: `snell_layout(k = 1.0, side = :C)` (uniform `fill = $(SNELL_FILL1)`, `W = $SNELL_W_GRID`, `H = $SNELL_H_GRID`, inoculum `$(SNELL_INOCULUM)`, target `$(SNELL_TARGET)`, boundary `y = $(SNELL_BOUNDARY_Y)`)")
        println(io, "- Light field: `light_field(ρ, side; w = $LIGHT_W, r_dark = $R_DARK, yb = $SNELL_BOUNDARY_Y)` for `side ∈ $(SIDES)`, `ρ ∈ $(RHOS)`")
        println(io, "- Primary μ-arms: `(μ = 1.3, a_d = 0.01)` and `(μ = 1.0, a_d = 0.0)` in `:flux` mode")
        println(io, "- Search: `fv_step!` until target node's cell joins body, or `T_MAX = $T_MAX` (`NO_ARRIVAL`)")
        println(io, "- Settle: `run_settle_phase!` for `$(SETTLE_LONG_DURATION)` tu; checkpoints at `$(CHECKPOINT_TIMES)` tu")
        println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`, `RISK_BAND_CELLS = ±$(RISK_BAND_CELLS)` cells; primary at 200 tu, secondary at 0 and 100 tu, per `(μ, side, ρ ≠ 1)`):")
        println(io, "  - **RISK** on `x_cross − x*`: `RISK-CONSISTENT` if CI inside `(−10, 10)`; `RISK-INCONSISTENT` if CI entirely outside `[−10, 10]`; else `INCONCLUSIVE`.")
        println(io, "  - **SHIFT** on paired `Δ = x_cross(ρ) − x_cross(1)` (predicted `< 0` for `:A`, `> 0` for `:B`): `SHIFT CONFIRMED` if CI excludes 0 with predicted sign; `SHIFT WRONG SIGN` if CI excludes 0 with opposite sign; else `NO SHIFT`.")
        println(io)

        println(io, "## Overall run counts & runtime")
        println(io)
        println(io, "- Total runs: **$n_total** | Arrived: **$n_arr** | `NO_ARRIVAL`: **$n_noarr** | `SETTLE_FAILED`: **$n_fail**")
        println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
        println(io)

        for arm in ARMS
            println(io, "## Per-condition summaries — $(arm.label)")
            println(io)
            println(io, "### Arrival, convergence & crossing summary — median (mean ± sd)")
            println(io)
            println(io, "| Side | ρ | Arrived | NO_ARR | S_FAIL | x* | t_arrival | x_cross(0) | x_cross(20) | x_cross(100) | x_cross(200) | n_thick(200) | conv_ind(200) |")
            println(io, "|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|")
            for S in SIDES, ρ in RHOS
                c = eval_res.conditions["$(arm.name)_$(S)_rho$(ρ)"]
                xcs = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].x_cross; digits = 1) for t in CHECKPOINT_TIMES]
                println(io,
                    "| :$(S) | $(ρ) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_settle_failed) | " *
                    "$(fmt_f(c.x_star; digits = 2)) | $(fmt_med_mean_sd(c.t_arrival; digits = 1)) | " *
                    "$(join(xcs, " | ")) | $(fmt_med_mean_sd(c.checkpoints["t200"].n_thick_cross; digits = 1)) | " *
                    "$(fmt_e(c.conv_indicator.median)) |"
                )
            end
            println(io)

            println(io, "### `|x_cross − x_opt|` and `trunk_gap` across checkpoints — median (mean ± sd)")
            println(io)
            println(io, "| Side | ρ | |xc−xopt|(0) | |xc−xopt|(20) | |xc−xopt|(100) | |xc−xopt|(200) | gap(0) | gap(20) | gap(100) | gap(200) |")
            println(io, "|---|---:|---|---|---|---|---|---|---|---|")
            for S in SIDES, ρ in RHOS
                c = eval_res.conditions["$(arm.name)_$(S)_rho$(ρ)"]
                errs = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].abs_xcross_xopt; digits = 1) for t in CHECKPOINT_TIMES]
                gaps = [fmt_med_mean_sd(c.checkpoints[cp_key(t)].trunk_gap; digits = 1) for t in CHECKPOINT_TIMES]
                println(io, "| :$(S) | $(ρ) | $(join(errs, " | ")) | $(join(gaps, " | ")) |")
            end
            println(io)
        end

        write_verdicts_table!(io, eval_res.verdicts_200, eval_res, "Primary Verdicts — Settle 200 tu")
        write_verdicts_table!(io, eval_res.verdicts_0,   eval_res, "Secondary Verdicts — Arrival (Settle 0 tu)")
        write_verdicts_table!(io, eval_res.verdicts_100, eval_res, "Secondary Verdicts — Settle 100 tu")

        println(io, "## Diagnostic PNGs")
        println(io)
        println(io, "- `$(basename(rho_png))`")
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

    layout, _ = snell_layout(
        k = 1.0, side = :C,
        x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )

    cond_data = Dict{Tuple{Symbol,Float64},Any}()
    xstar_by_cond = Dict{Tuple{Symbol,Float64},Float64}()
    for S in SIDES, ρ in RHOS
        rf = light_field(ρ, S; w = LIGHT_W, r_dark = R_DARK, W = SNELL_W_GRID, H = SNELL_H_GRID, yb = SNELL_BOUNDARY_Y)
        n1, n2 = (S == :A) ? (ρ, 1.0) : (1.0, ρ)
        xs = risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, n1, n2)
        cond_data[(S, ρ)] = (r_field = rf, x_star = xs)
        xstar_by_cond[(S, ρ)] = xs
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
        do_png = (seed == png_seed && ρ == PNG_RHO)

        res = run_single_grown(
            seed, arm, S, ρ, layout, cd.r_field, cd.x_star;
            capture_png = do_png,
        )

        if do_png && res.arrived && res.png_payload !== nothing
            png_records[idx] = (
                seed        = seed,
                arm         = arm,
                side        = S,
                ρ           = ρ,
                x_star      = cd.x_star,
                png_payload = res.png_payload,
                checkpoints = res.checkpoints,
            )
        end

        runs[idx] = (
            seed           = res.seed,
            arm            = res.arm,
            μ              = res.μ,
            a_d            = res.a_d,
            side           = res.side,
            ρ              = res.ρ,
            arrived        = res.arrived,
            no_arrival     = res.no_arrival,
            settle_ok      = res.settle_ok,
            settle_failed  = res.settle_failed,
            settle_steps   = res.settle_steps,
            t_arrival      = res.t_arrival,
            conv_indicator = res.conv_indicator,
            elapsed_s      = res.elapsed_s,
            checkpoints    = res.checkpoints,
        )

        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            if res.arrived
                xc0   = haskey(res.checkpoints, 0.0)   ? res.checkpoints[0.0].x_cross   : NaN
                xc100 = haskey(res.checkpoints, 100.0) ? res.checkpoints[100.0].x_cross : NaN
                xc200 = haskey(res.checkpoints, 200.0) ? res.checkpoints[200.0].x_cross : NaN
                tk200 = haskey(res.checkpoints, 200.0) ? res.checkpoints[200.0].n_thick_cross : -1
                tag = res.settle_failed ? " [SETTLE_FAILED]" : ""
                @printf(
                    "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | t_arr=%5.1f xc: 0=%5.1f -> 100=%5.1f -> 200=%5.1f (x*=%5.1f) thick=%d conv=%.1e%s (%.1fs)\n",
                    k_done, total_runs, seed, String(arm.name), String(S), ρ,
                    res.t_arrival, xc0, xc100, xc200, cd.x_star, tk200, res.conv_indicator, tag, res.elapsed_s,
                )
            else
                @printf(
                    "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | NO_ARRIVAL (%.1fs)\n",
                    k_done, total_runs, seed, String(arm.name), String(S), ρ, res.elapsed_s,
                )
            end
            flush(stdout)
        end
    end

    png_files = String[]
    for rec in png_records
        rec === nothing && continue
        png_name = @sprintf("seed%d_%s_%s_rho%.1f.png", rec.seed, String(rec.arm.name), String(rec.side), rec.ρ)
        png_path = joinpath(cfg.out_dir, png_name)
        save_four_panel_png(
            png_path, rec.seed, rec.arm, rec.side, rec.ρ,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.snaps, rec.checkpoints, rec.x_star,
        )
        push!(png_files, png_path)
    end

    eval_res = evaluate_all(runs, seeds, xstar_by_cond)
    rho_png = joinpath(cfg.out_dir, "xcross_vs_rho.png")
    save_xcross_vs_rho_png(rho_png, eval_res, length(seeds))

    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "grown.md")
    json_path = joinpath(cfg.out_dir, "grown.json")
    write_grown_markdown(md_path, seeds, runs, eval_res, png_files, rho_png, elapsed_total)

    clean_cp(m) = (
        t_sim              = m.t_sim,
        t_settle           = m.t_settle,
        area               = m.area,
        target_node        = m.target_node,
        x_cross            = m.x_cross,
        x_opt              = m.x_opt,
        x_star             = m.x_star,
        xcross_minus_xstar = m.xcross_minus_xstar,
        abs_xcross_xopt    = m.abs_xcross_xopt,
        n_thick_cross      = m.n_thick_cross,
        trunk_gap          = m.trunk_gap,
        max_D              = m.max_D,
        conv_indicator     = m.conv_indicator,
    )

    payload = Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds"                 => seeds,
            "W"                     => SNELL_W_GRID,
            "H"                     => SNELL_H_GRID,
            "fill1"                 => SNELL_FILL1,
            "inoculum"              => SNELL_INOCULUM,
            "target"                => SNELL_TARGET,
            "boundary_y"            => SNELL_BOUNDARY_Y,
            "light_w"               => LIGHT_W,
            "r_dark"                => R_DARK,
            "sides"                 => SIDES,
            "rhos"                  => RHOS,
            "arms"                  => ARMS,
            "T_MAX"                 => T_MAX,
            "SETTLE_LONG_DURATION"  => SETTLE_LONG_DURATION,
            "CHECKPOINT_TIMES"      => CHECKPOINT_TIMES,
            "THICK_CROSS_REL"       => THICK_CROSS_REL,
            "TRUNK_GAP_REL"         => TRUNK_GAP_REL,
            "CI_LEVEL"              => CI_LEVEL,
            "PRIMARY_CHECKPOINT"    => PRIMARY_CHECKPOINT,
            "SECONDARY_CHECKPOINTS" => SECONDARY_CHECKPOINTS,
            "RISK_BAND_CELLS"       => RISK_BAND_CELLS,
        ),
        "counts" => Dict{String,Any}(
            "total_runs"    => length(runs),
            "arrived"       => count(r -> r.arrived, runs),
            "no_arrival"    => count(r -> r.no_arrival, runs),
            "settle_failed" => count(r -> r.settle_failed, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation"      => eval_res,
        "png_files"       => vcat([basename(rho_png)], [basename(pf) for pf in png_files]),
        "runs" => [
            Dict{String,Any}(
                "seed"           => r.seed,
                "arm"            => r.arm,
                "μ"              => r.μ,
                "a_d"            => r.a_d,
                "side"           => r.side,
                "ρ"              => r.ρ,
                "arrived"        => r.arrived,
                "no_arrival"     => r.no_arrival,
                "settle_ok"      => r.settle_ok,
                "settle_failed"  => r.settle_failed,
                "settle_steps"   => r.settle_steps,
                "t_arrival"      => r.t_arrival,
                "conv_indicator" => r.conv_indicator,
                "elapsed_s"      => r.elapsed_s,
                "checkpoints"    => Dict{String,Any}(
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
        "\nDone in %.1fs. Outputs: %s, %s (%d seed-1 PNGs + xcross_vs_rho.png)\n",
        elapsed_total, md_path, json_path, length(png_files),
    )
end

main()
