# scripts/snell_common.jl
#
# Shared CLI, statistics, formatting, JSON, network/growth, and plotting helpers
# for Snell (M16) and Nakagaki (M17) experiment scripts.
# Expects `cli_common.jl`, `FrontVein`, and `frontvein_common.jl` to be loaded.

using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

const COMMON_CI_LEVEL        = 0.95
const VEIN_RAD_EXPONENT      = 0.25
const VEIN_RAD_EXPONENT_F32  = 0.25f0
const VEIN_MIN_LINEWIDTH     = 0.4
const DEFAULT_DRAW_MIN_REL_D = 1e-3
const DEFAULT_FALLBACK_DREF  = 1.0
const DEFAULT_BOUNDARY_LW    = 1.6
const DEFAULT_INOC_STROKE    = 1.2
const DEFAULT_TARGET_STROKE  = 1.0
const DEFAULT_INOC_SIZE      = 8.5
const DEFAULT_TARGET_SIZE    = 11.0
const FOUR_PANEL_SIZE        = (1040, 960)
const FOUR_PANEL_POSITIONS   = ((1, 1), (1, 2), (2, 1), (2, 2))
const FOUR_PANEL_TITLE_SIZE  = 12
const FOUR_PANEL_FOOTER_SIZE = 11

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_snell_usage(
    script_path::AbstractString,
    default_n_seeds::Int,
    default_first_seed::Int,
    default_out_dir::AbstractString;
    threads_flag::Bool = true,
    seeds_desc::AbstractString = "Number of paired seeds",
)
    tflag = threads_flag ? "-t auto " : ""
    println("Usage: julia $(tflag)--project $(script_path) [--seeds N] [--first-seed K] [--out DIR]")
    println("  --seeds N       $(seeds_desc) (default: $(default_n_seeds))")
    println("  --first-seed K  First RNG seed (default: $(default_first_seed))")
    println("  --out DIR       Output directory (default: $(default_out_dir))")
end

function parse_snell_args(
    args::Vector{String};
    script_path::AbstractString,
    default_n_seeds::Int,
    default_first_seed::Int,
    default_out_dir::AbstractString,
    threads_flag::Bool = true,
    seeds_desc::AbstractString = "Number of paired seeds",
)
    usage = () -> print_snell_usage(
        script_path, default_n_seeds, default_first_seed, default_out_dir;
        threads_flag = threads_flag, seeds_desc = seeds_desc,
    )
    n_seeds    = default_n_seeds
    first_seed = default_first_seed
    out_dir    = default_out_dir
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seeds"
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", usage), "--seeds", usage)
            i += 2
        elseif arg == "--first-seed"
            first_seed = parse_pos_int(require_flag_val(args, i, "--first-seed", usage), "--first-seed", usage)
            i += 2
        elseif arg == "--out"
            out_dir = require_flag_val(args, i, "--out", usage)
            i += 2
        elseif arg == "-h" || arg == "--help"
            usage()
            exit(0)
        else
            cli_error("unknown argument '$arg'.", usage)
        end
    end
    return (n_seeds = n_seeds, first_seed = first_seed, out_dir = resolve_project_path(out_dir))
end

# ── Statistics, formatting & JSON helpers ────────────────────────────────────

finite_vals(xs::AbstractVector{<:Real})::Vector{Float64} =
    Float64[Float64(x) for x in xs if isfinite(Float64(x))]

function summary_stats(xs::AbstractVector{<:Real})
    v = finite_vals(xs)
    n = length(v)
    n == 0 && return (n = 0, median = NaN, mean = NaN, sd = NaN)
    return (n = n, median = median(v), mean = mean(v), sd = n > 1 ? std(v) : 0.0)
end

function mean_t_ci(xs::AbstractVector{<:Real}; level::Float64 = COMMON_CI_LEVEL)
    v = finite_vals(xs)
    n = length(v)
    n == 0 && return (n = 0, mean = NaN, sd = NaN, lo = NaN, hi = NaN)
    n == 1 && return (n = 1, mean = v[1], sd = NaN, lo = NaN, hi = NaN)
    m = mean(v)
    s = std(v)
    s == 0.0 && return (n = n, mean = m, sd = 0.0, lo = m, hi = m)
    lo, hi = confint(OneSampleTTest(v); level = level)
    return (n = n, mean = m, sd = s, lo = Float64(lo), hi = Float64(hi))
end

fmt_f(x::Real; digits::Int = 3) =
    isfinite(Float64(x)) ? string(round(Float64(x); digits = digits)) : "NaN"

fmt_e(x::Real) = isfinite(Float64(x)) ? @sprintf("%.2e", Float64(x)) : "NaN"

function fmt_med_mean_sd(st; digits::Int = 3)::String
    st.n == 0 && return "NaN"
    return "$(fmt_f(st.median; digits = digits)) ($(fmt_f(st.mean; digits = digits)) ± $(fmt_f(st.sd; digits = digits)))"
end

function fmt_ci(ci; digits::Int = 3)::String
    ci.n == 0 && return "n=0"
    if !isfinite(ci.lo) || !isfinite(ci.hi)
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

function save_json_pretty(path::AbstractString, payload)
    open(path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end
    return path
end

omit_fields(::Nothing, ::Tuple{Vararg{Symbol}}) = nothing
function omit_fields(nt::NamedTuple, drop::Tuple{Vararg{Symbol}})
    keep = Tuple(k for k in keys(nt) if !(k in drop))
    return NamedTuple{keep}(Tuple(getfield(nt, k) for k in keep))
end

# ── Network, geometry & growth helpers ───────────────────────────────────────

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

path_coords(net::FVNetwork, nodes::AbstractVector{Int})::Vector{Tuple{Float64,Float64}} =
    Tuple{Float64,Float64}[(net.xs[u], net.ys[u]) for u in nodes]

function check_thin_crossing(
    net::FVNetwork,
    D::AbstractVector{Float64},
    active::AbstractVector{Bool},
    path_nodes::Vector{Int},
    yb::Float64;
    window::Float64 = 30.0,
    rel::Float64 = THICK_REL,
)::Bool
    length(path_nodes) < 2 && return false
    maxD = max_active_D(D, active)
    maxD <= 0.0 && return true
    thr = rel * maxD
    @inbounds for k in 1:(length(path_nodes) - 1)
        u, v = path_nodes[k], path_nodes[k + 1]
        y_mid = 0.5 * (net.ys[u] + net.ys[v])
        if abs(y_mid - yb) <= window
            e = find_edge(net, u, v)
            (e == 0 || !active[e] || D[e] < thr) && return true
        end
    end
    return false
end

function count_thick_boundary_crossings(
    net::FVNetwork,
    D::AbstractVector{Float64},
    active::AbstractVector{Bool},
    yb::Float64;
    rel::Float64 = THICK_REL,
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

function max_rel_D_rate(
    D_new::AbstractVector{Float64},
    D_old::AbstractVector{Float64},
    active::AbstractVector{Bool},
    dt::Float64;
    zero_val::Float64 = Inf,
)::Float64
    max_diff = 0.0
    max_d = 0.0
    @inbounds for e in eachindex(D_new)
        if active[e]
            dn = D_new[e]
            df = abs(dn - D_old[e])
            df > max_diff && (max_diff = df)
            dn > max_d && (max_d = dn)
        end
    end
    return max_d > 0.0 ? (max_diff / dt) / max_d : zero_val
end

function build_speed_regions(W::Int, H::Int, boundary_y::Float64)
    yb = Int(boundary_y)
    region1 = BitMatrix([j < yb for _ in 1:W, j in 1:H])
    region2 = BitMatrix([j > yb for _ in 1:W, j in 1:H])
    return (region1, region2)
end

function build_step_map(times, dt::Float64)::Dict{Int,Float64}
    step_map = Dict{Int,Float64}()
    for t_val in times
        t_val > 0.0 && (step_map[round(Int, t_val / dt)] = Float64(t_val))
    end
    return step_map
end

function precompute_light_conditions(
    sides,
    rhos,
    inoc::Tuple{Float64,Float64},
    target::Tuple{Float64,Float64},
    boundary_y::Float64,
    light_w::Float64,
    r_dark::Float64,
    W::Int,
    H::Int,
)
    cond_data = Dict{Tuple{Symbol,Float64},Any}()
    for S in sides, ρ in rhos
        rf = light_field(ρ, S; w = light_w, r_dark = r_dark, W = W, H = H, yb = boundary_y)
        n1, n2 = (S == :A) ? (ρ, 1.0) : (1.0, ρ)
        x_star = risk_crossing(inoc, target, boundary_y, n1, n2)
        cond_data[(S, ρ)] = (r_field = rf, x_star = x_star)
    end
    return cond_data
end

function grow_to_target!(
    m::FVModel,
    target::Tuple{Float64,Float64};
    tmax::Float64,
    on_step = nothing,
)
    geom_target_node = nearest_network_node(m.net, target)
    tgt_ci = m.net.cell_i[geom_target_node]
    tgt_cj = m.net.cell_j[geom_target_node]
    t_limit = tmax - FrontVein.TIME_EPS_FRAC * m.params.dt

    arrived = false
    while true
        status = fv_step!(m)
        on_step === nothing || on_step(m)
        if m.body[tgt_ci, tgt_cj]
            arrived = true
            break
        end
        if status == :no_frontier || m.t >= t_limit
            arrived = false
            break
        end
    end
    return (arrived = arrived, tgt_cell = (tgt_ci, tgt_cj))
end

function _region_speed_from_snaps(s_lo, s_hi, habitat::BitMatrix, region::BitMatrix)::Float64
    (s_lo !== nothing && s_hi !== nothing && s_hi.t > s_lo.t) || return NaN
    return region_front_speed(s_lo.body, s_hi.body, habitat, region, s_hi.t - s_lo.t)
end

function grow_with_speeds!(
    m::FVModel,
    target::Tuple{Float64,Float64},
    layout::FVLayout,
    region1::BitMatrix,
    region2::BitMatrix;
    tmax::Float64,
    snapshot_every::Float64,
    y1_lo::Int,
    y1_hi::Int,
    y2_lo::Int,
    y2_hi::Int,
    on_step = nothing,
)
    snaps = Any[nothing, nothing, nothing, nothing]
    thresholds = (y1_lo, y1_hi, y2_lo, y2_hi)
    last_snap_t = Ref(0.0)

    res = grow_to_target!(
        m, target;
        tmax = tmax,
        on_step = ms -> begin
            on_step === nothing || on_step(ms)
            if ms.t - last_snap_t[] >= snapshot_every - TIME_MATCH_EPS
                last_snap_t[] = ms.t
                my = body_max_y(ms.body)
                for k in 1:4
                    if snaps[k] === nothing && my >= thresholds[k]
                        snaps[k] = (t = ms.t, body = copy(ms.body))
                    end
                end
            end
        end,
    )

    if res.arrived && snaps[4] === nothing && body_max_y(m.body) >= y2_hi
        snaps[4] = (t = m.t, body = copy(m.body))
    end
    v1 = res.arrived ? _region_speed_from_snaps(snaps[1], snaps[2], layout.habitat, region1) : NaN
    v2 = res.arrived ? _region_speed_from_snaps(snaps[3], snaps[4], layout.habitat, region2) : NaN
    return (arrived = res.arrived, tgt_cell = res.tgt_cell, v1 = v1, v2 = v2)
end

# ── Parallel runner ──────────────────────────────────────────────────────────

function run_parallel_jobs(jobs::Vector, worker_fn::Function, log_fn::Function)
    if Threads.nthreads() > 1
        BLAS.set_num_threads(1)
    end
    total = length(jobs)
    runs = Vector{Any}(undef, total)
    png_records = Vector{Any}(undef, total)
    fill!(png_records, nothing)
    io_lock = ReentrantLock()
    done_count = Threads.Atomic{Int}(0)

    Threads.@threads :dynamic for idx in 1:total
        run_rec, png_rec, log_item = worker_fn(jobs[idx])
        runs[idx] = run_rec
        png_rec !== nothing && (png_records[idx] = png_rec)
        k_done = Threads.atomic_add!(done_count, 1) + 1
        lock(io_lock) do
            log_fn(k_done, total, log_item)
            flush(stdout)
        end
    end
    return (runs = runs, png_records = png_records)
end

# ── Vein snapshots & plotting helpers ────────────────────────────────────────

function build_vein_segments(
    net::FVNetwork,
    edges_idx::Vector{Int},
    Ds::Vector{Float32},
    d_ref::Float64,
    max_lw::Float64;
    min_lw::Float64 = VEIN_MIN_LINEWIDTH,
)
    n = length(edges_idx)
    segs   = Vector{Point2f}(undef, 2n)
    widths = Vector{Float32}(undef, 2n)
    colors = Vector{Float32}(undef, 2n)
    inv_ref_q = Float32(1.0 / (d_ref^VEIN_RAD_EXPONENT))
    max_lw_f  = Float32(max_lw)
    min_lw_f  = Float32(min_lw)
    @inbounds for k in 1:n
        e = edges_idx[k]
        u, v = net.edges[e]
        segs[2k - 1] = Point2f(net.xs[u], net.ys[u])
        segs[2k]     = Point2f(net.xs[v], net.ys[v])
        rel = clamp((Ds[k]^VEIN_RAD_EXPONENT_F32) * inv_ref_q, 0.0f0, 1.0f0)
        w = max(min_lw_f, max_lw_f * rel)
        widths[2k - 1] = w
        widths[2k]     = w
        colors[2k - 1] = rel
        colors[2k]     = rel
    end
    return (segs, widths, colors)
end

function _collect_vein_edges(m::FVModel, min_rel_d::Float64, thick_rel::Float64)
    d_max = max_active_D(m.D, m.active)
    min_d = min_rel_d * d_max
    thick_thr = thick_rel * d_max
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
    return (thin_e = thin_e, thin_d = thin_d, thick_e = thick_e, thick_d = thick_d, d_max = d_max)
end

function extract_vein_snapshot(
    m::FVModel,
    path_nodes::Vector{Int};
    min_rel_d::Float64 = DEFAULT_DRAW_MIN_REL_D,
    thick_rel::Float64 = THICK_REL,
)
    e = _collect_vein_edges(m, min_rel_d, thick_rel)
    return (
        body = copy(m.body),
        thin_e = e.thin_e, thin_d = e.thin_d,
        thick_e = e.thick_e, thick_d = e.thick_d,
        d_max = e.d_max,
        path_nodes = copy(path_nodes),
    )
end

function extract_vein_snapshot(
    m::FVModel,
    tube_nodes::Vector{Int},
    opt_nodes::Vector{Int};
    include_body::Bool = true,
    min_rel_d::Float64 = DEFAULT_DRAW_MIN_REL_D,
    thick_rel::Float64 = THICK_REL,
)
    e = _collect_vein_edges(m, min_rel_d, thick_rel)
    base = (
        thin_e = e.thin_e, thin_d = e.thin_d,
        thick_e = e.thick_e, thick_d = e.thick_d,
        d_max = e.d_max,
        tube_nodes = copy(tube_nodes),
        opt_nodes = copy(opt_nodes),
    )
    return include_body ? merge((body = copy(m.body),), base) : base
end

function draw_body_heatmap!(ax::Axis, body::BitMatrix, empty_color, body_color)
    W, H = size(body)
    z = Float32[body[i, j] ? 1.0f0 : 0.0f0 for i in 1:W, j in 1:H]
    heatmap!(ax, collect(1.0:W), collect(1.0:H), z;
             colormap = [empty_color, body_color], colorrange = (0.0f0, 1.0f0))
end

function draw_lit_tint!(ax::Axis, W::Int, H::Int, boundary_y::Float64, side::Symbol, tint_color)
    y_lo, y_hi = side == :A ? (0.5f0, Float32(boundary_y)) :
                              (Float32(boundary_y), Float32(H) + 0.5f0)
    poly!(ax, Rect2f(0.5f0, y_lo, Float32(W), y_hi - y_lo); color = tint_color, strokewidth = 0)
end

function draw_vein_layers!(
    ax::Axis,
    net::FVNetwork,
    snap,
    d_ref::Float64;
    thin_lw::Float64,
    thick_lw::Float64,
    thick_min_lw::Float64,
    cmap::Symbol,
)
    thin_segs, thin_w, thin_c = build_vein_segments(net, snap.thin_e, snap.thin_d, d_ref, thin_lw)
    if !isempty(thin_segs)
        linesegments!(ax, thin_segs; linewidth = thin_w, color = thin_c,
                      colormap = cmap, colorrange = (0.0f0, 1.0f0))
    end
    thick_segs, thick_w, thick_c = build_vein_segments(
        net, snap.thick_e, snap.thick_d, d_ref, thick_lw; min_lw = thick_min_lw,
    )
    if !isempty(thick_segs)
        linesegments!(ax, thick_segs; linewidth = thick_w, color = thick_c,
                      colormap = cmap, colorrange = (0.0f0, 1.0f0))
    end
end

function draw_polyline_nodes!(
    ax::Axis,
    net::FVNetwork,
    nodes::AbstractVector{Int};
    color,
    linewidth::Float64,
    linestyle = :solid,
)
    length(nodes) >= 2 || return
    lines!(ax, Float32[net.xs[u] for u in nodes], Float32[net.ys[u] for u in nodes];
           color = color, linewidth = linewidth, linestyle = linestyle)
end

function draw_endpoints!(
    ax::Axis,
    inoc::Tuple{Float64,Float64},
    target::Tuple{Float64,Float64};
    inoc_color,
    target_color,
    inoc_size::Float64 = DEFAULT_INOC_SIZE,
    target_size::Float64 = DEFAULT_TARGET_SIZE,
)
    scatter!(ax, [Float32(inoc[1])], [Float32(inoc[2])];
             marker = :circle, color = inoc_color, strokecolor = :black,
             strokewidth = DEFAULT_INOC_STROKE, markersize = inoc_size)
    scatter!(ax, [Float32(target[1])], [Float32(target[2])];
             marker = :star5, color = target_color, strokecolor = :black,
             strokewidth = DEFAULT_TARGET_STROKE, markersize = target_size)
end

function draw_boundary_and_tick!(
    ax::Axis,
    boundary_y::Float64,
    x_star::Float64,
    boundary_color,
    tick_color,
    tick_half_h::Float64;
    boundary_lw::Float64 = 1.5,
    tick_lw::Float64 = 2.6,
)
    hlines!(ax, [boundary_y]; color = boundary_color, linestyle = :dash, linewidth = boundary_lw)
    if isfinite(x_star)
        lines!(ax, Float32[x_star, x_star], Float32[boundary_y - tick_half_h, boundary_y + tick_half_h];
               color = tick_color, linewidth = tick_lw)
    end
end

function draw_snell_vein_panel!(
    ax::Axis,
    layout::FVLayout,
    net::FVNetwork,
    snap,
    d_ref::Float64,
    x_F::Float64;
    boundary_y::Float64,
    inoc::Tuple{Float64,Float64},
    target::Tuple{Float64,Float64},
    empty_color,
    body_color,
    thin_lw::Float64,
    thick_lw::Float64,
    thick_min_lw::Float64,
    main_lw::Float64,
    cmap::Symbol,
    boundary_color,
    fermat_color,
    fermat_lw::Float64,
    main_color,
    inoc_color,
    target_color,
    inoc_size::Float64 = DEFAULT_INOC_SIZE,
    target_size::Float64 = DEFAULT_TARGET_SIZE,
)
    W, H = size(layout.habitat)
    draw_body_heatmap!(ax, snap.body, empty_color, body_color)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = thin_lw, thick_lw = thick_lw, thick_min_lw = thick_min_lw, cmap = cmap)
    hlines!(ax, [boundary_y]; color = boundary_color, linestyle = :dash, linewidth = DEFAULT_BOUNDARY_LW)
    if isfinite(x_F)
        lines!(ax, Float32[inoc[1], x_F, target[1]], Float32[inoc[2], boundary_y, target[2]];
               color = fermat_color, linestyle = :dot, linewidth = fermat_lw)
    end
    draw_polyline_nodes!(ax, net, snap.path_nodes; color = main_color, linewidth = main_lw)
    draw_endpoints!(ax, inoc, target;
                    inoc_color = inoc_color, target_color = target_color,
                    inoc_size = inoc_size, target_size = target_size)
    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function save_four_panel_grid_png(
    out_path::AbstractString,
    supertitle::AbstractString,
    supertitle_size::Int,
    footer::AbstractString,
    checkpoint_times,
    snaps::Dict{Float64,Any},
    cps::Dict{Float64,Any},
    d_ref_fallback::Float64,
    W::Int,
    H::Int,
    empty_color,
    cmap::Symbol,
    title_fn::Function,
    draw_panel_fn::Function,
)
    d_ref = d_ref_fallback
    for t_cp in checkpoint_times
        sn = get(snaps, t_cp, nothing)
        sn !== nothing && (d_ref = max(d_ref, sn.d_max))
    end

    fig = Figure(size = FOUR_PANEL_SIZE)
    Label(fig[0, 1:2], supertitle; fontsize = supertitle_size, font = :bold)

    for (idx, t_cp) in enumerate(checkpoint_times)
        r_idx, c_idx = FOUR_PANEL_POSITIONS[idx]
        sn = get(snaps, t_cp, nothing)
        mm = get(cps, t_cp, nothing)
        ax = Axis(fig[r_idx, c_idx];
                  title = title_fn(t_cp, mm),
                  titlesize = FOUR_PANEL_TITLE_SIZE,
                  aspect = DataAspect(),
                  xlabel = r_idx == 2 ? "x (cells)" : "",
                  ylabel = c_idx == 1 ? "y (cells)" : "",
                  backgroundcolor = empty_color)
        if sn !== nothing
            draw_panel_fn(ax, sn, d_ref)
        else
            xlims!(ax, 0.5, Float64(W) + 0.5)
            ylims!(ax, 0.5, Float64(H) + 0.5)
        end
    end

    Colorbar(fig[1:2, 3]; colormap = cmap, limits = (0.0, d_ref^VEIN_RAD_EXPONENT), label = "D^(1/4)")
    Label(fig[3, 1:2], footer; fontsize = FOUR_PANEL_FOOTER_SIZE, color = :gray30)
    save(out_path, fig)
    return out_path
end

function write_png_list_md!(io::IO, heading::AbstractString, png_files::Vector{String}; lead_png = nothing)
    (lead_png === nothing && isempty(png_files)) && return
    println(io, "## $heading")
    println(io)
    lead_png === nothing || println(io, "- `$(basename(lead_png))`")
    for pf in png_files
        println(io, "- `$(basename(pf))`")
    end
    println(io)
end
