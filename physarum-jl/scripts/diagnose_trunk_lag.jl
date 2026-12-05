# scripts/diagnose_trunk_lag.jl
#
# Diagnostic D2 (Task 082): tests three hypotheses for why vein-driven (:flux)
# trunks lag further behind the front than uniform-delivery (:uniform) trunks
# at r̄ = 100 in the centre layout:
#   - H1:  rim spreading (flux |q| falloff near the rim vs 30–40 cells back)
#   - H1b: rim-hugging artefact check (frontier-frontier edge fraction,
#          truncated paths at first frontier node, pooled 5-cell |q| profile)
#   - H2:  threshold artefact (trunk_reach gap at fixed absolute D thresholds)
#   - H3a: per-sector front speed vs sector trunk gap correlation in flux mode
#   - H3b: speed-matched uniform control (fill = 308 * v_flux / v_unif)
#
# Writes trunk_lag.md and trunk_lag.json into the output directory (default
# results/frontvein_fidelity/trunk_lag/). Leaves report.* and report_v2.* untouched.
#
# Usage:
#   julia --project scripts/diagnose_trunk_lag.jl [--seeds N] [--vein-decay R] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using HypothesisTests, JSON3, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Fixed simulation and hypothesis criteria constants (declared pre-run) ────

const DEFAULT_N_SEEDS               = 8
const DEFAULT_OUT_DIR               = joinpath("results", "frontvein_fidelity", "trunk_lag")
const DEFAULT_FILL                  = 308.0
const DEFAULT_VEIN_DECAY            = FrontVeinParams().r
const FRAME_EVERY                   = 2.0
const R_MID                         = 80.0
const R_STOP                        = 100.0
const F8_MID_LO_FRAC                = 0.25
const F8_MID_HI_FRAC                = 0.75
const N_SECTORS                     = 16

# H1 — rim spreading
const H1_NEAR_BAND                  = (0.0, 10.0)
const H1_FAR_BAND                   = (30.0, 40.0)
const H1_MAX_FLUX_FALLOFF           = 0.5
const H1_MAX_PVAL                   = 0.05

# H1b — rim-hugging artefact check & truncated paths
const H1B_ARTEFACT_MAX_FF_FRAC      = 0.5
const H1B_MAX_FLUX_FALLOFF          = 0.5
const H1B_MAX_PVAL                  = 0.05
const H1B_PROFILE_BIN_WIDTH         = 5.0
const H1B_PROFILE_MAX_DIST          = 60.0
const H1B_PROFILE_N_BINS            = Int(H1B_PROFILE_MAX_DIST / H1B_PROFILE_BIN_WIDTH)
const H1B_NORM_BAND                 = (30.0, 40.0)

# H2 — threshold artefact
const H2_THRESHOLDS                 = (0.1, 0.2, 0.3, 0.5)
const H2_MIN_THRESHOLDS             = 3
const H2_SUPPORT_MAX_DIFF_CELLS     = 5.0
const H2_NOT_SUPPORT_MAX_PVAL       = 0.05

# H3a — per-sector speed vs gap (flux mode)
const H3A_MIN_MEDIAN_RHO            = 0.3
const H3A_MAX_PVAL                  = 0.05
const H3A_NOT_SUPPORT_MAX_RHO       = 0.0

# H3b — speed-matched control
const H3B_MIN_CLOSURE               = 0.5
const H3B_MAX_PVAL                  = 0.05
const H3B_NOT_SUPPORT_MAX_CLOSURE   = 0.25
const H3B_SPEED_TOL_FRAC            = 0.05

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia --project scripts/diagnose_trunk_lag.jl [--seeds N] [--vein-decay R] [--out DIR]")
end

function parse_pos_float(raw::AbstractString, flag::AbstractString, usage::Function)::Float64
    val = tryparse(Float64, raw)
    (val === nothing || !isfinite(val) || val <= 0.0) &&
        cli_error("$flag must be a positive finite number; got $raw.", usage)
    return val
end

function parse_args(args::Vector{String})
    n_seeds = DEFAULT_N_SEEDS
    vein_decay = DEFAULT_VEIN_DECAY
    out_dir = DEFAULT_OUT_DIR
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seeds"
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", print_usage), "--seeds", print_usage)
            i += 2
        elseif arg == "--vein-decay"
            vein_decay = parse_pos_float(require_flag_val(args, i, "--vein-decay", print_usage), "--vein-decay", print_usage)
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
    return (n_seeds = n_seeds, vein_decay = vein_decay, out_dir = resolve_project_path(out_dir))
end

# ── Statistical & formatting helpers ─────────────────────────────────────────

finite_vals(xs::AbstractVector{<:Real})::Vector{Float64} =
    Float64[Float64(x) for x in xs if isfinite(Float64(x))]

function safe_median(xs::AbstractVector{<:Real})::Float64
    v = finite_vals(xs)
    return isempty(v) ? NaN : median(v)
end

function mean_sd(xs::AbstractVector{<:Real})::Tuple{Float64,Float64}
    v = finite_vals(xs)
    isempty(v) && return (NaN, NaN)
    m = mean(v)
    s = length(v) > 1 ? std(v) : 0.0
    return (m, s)
end

fmt_f(x::Float64; digits::Int = 4) = isfinite(x) ? string(round(x; digits = digits)) : "NaN"

function fmt_p(p::Float64)::String
    isfinite(p) || return "NaN"
    return p < 1e-4 ? @sprintf("%.3e", p) : @sprintf("%.6f", p)
end

function ols_slope(ts::Vector{Float64}, ys::Vector{Float64})::Float64
    n = length(ts)
    n < 2 && return NaN
    tm = mean(ts)
    ym = mean(ys)
    num = 0.0
    den = 0.0
    @inbounds for k in 1:n
        dt = ts[k] - tm
        num += dt * (ys[k] - ym)
        den += dt * dt
    end
    return den > 0.0 ? num / den : NaN
end

function compute_f8_speed(frames, final_t::Float64)::Float64
    mid_ts = Float64[]
    mid_rs = Float64[]
    lo = F8_MID_LO_FRAC * final_t
    hi = F8_MID_HI_FRAC * final_t
    for fr in frames
        if lo <= fr.t <= hi
            push!(mid_ts, fr.t)
            push!(mid_rs, fr.r_mean)
        end
    end
    return ols_slope(mid_ts, mid_rs)
end

"""
    average_ranks(x::Vector{Float64}) -> Vector{Float64}

Compute 1-based ranks of `x` with average ranks assigned to ties.
"""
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

function spearman_rho(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})::Float64
    length(x) == length(y) || throw(ArgumentError("spearman_rho: length mismatch"))
    xf = Float64[]
    yf = Float64[]
    @inbounds for i in eachindex(x)
        xi, yi = Float64(x[i]), Float64(y[i])
        if isfinite(xi) && isfinite(yi)
            push!(xf, xi)
            push!(yf, yi)
        end
    end
    length(xf) < 2 && return NaN
    rx = average_ranks(xf)
    ry = average_ranks(yf)
    sx = std(rx)
    sy = std(ry)
    (sx > 0.0 && sy > 0.0) || return NaN
    return cor(rx, ry)
end

function mann_whitney_test(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; tail::Symbol = :both)
    vx, vy = finite_vals(x), finite_vals(y)
    if length(vx) < 2 || length(vy) < 2
        return (U = NaN, p = NaN, nx = length(vx), ny = length(vy))
    end
    tst = MannWhitneyUTest(vx, vy)
    return (U = Float64(tst.U), p = pvalue(tst; tail = tail), nx = length(vx), ny = length(vy))
end

function wilcoxon_signed_rank_test(x::AbstractVector{<:Real}; tail::Symbol = :right)
    v = finite_vals(x)
    if length(v) < 2
        return (W = NaN, p = NaN, n = length(v))
    end
    if all(==(0.0), v)
        return (W = 0.0, p = 1.0, n = length(v))
    end
    tst = SignedRankTest(v)
    return (W = Float64(tst.W), p = pvalue(tst; tail = tail), n = length(v))
end

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(x) = x

# ── Sector geometry & path measurements ──────────────────────────────────────

function bin_profile_to_sectors(radii::Vector{Float64}; n_sectors::Int = N_SECTORS)::Vector{Float64}
    n_bins = length(radii)
    sums = zeros(Float64, n_sectors)
    cnts = zeros(Int, n_sectors)
    sec_w = 2π / n_sectors
    @inbounds for b in 1:n_bins
        θ = 2π * (b - 1) / n_bins
        s = clamp(floor(Int, θ / sec_w) + 1, 1, n_sectors)
        sums[s] += radii[b]
        cnts[s] += 1
    end
    return Float64[cnts[s] > 0 ? sums[s] / cnts[s] : NaN for s in 1:n_sectors]
end

function find_edge(net::FVNetwork, u::Int, v::Int)::Int
    @inbounds for (nbr, e) in net.adj[u]
        nbr == v && return e
    end
    return 0
end

function measure_sector_paths(
    m::FVModel;
    n_sectors::Int = N_SECTORS,
    rel::Float64 = THICK_REL,
)
    net = m.net
    inoc = net.inoc_node
    ix, iy = m.layout.inoculum
    fr_nodes = frontier_nodes(net, m.body, m.active)
    is_thick = thick_mask(m.D, m.active; rel = rel)

    # Frontier sink mask: nodes held at p = 0 in solve_flow! (m.frontier \ {inoc}),
    # guaranteed to contain fr_nodes since body only grows during deliver_and_fill!.
    is_frontier = falses(length(net.xs))
    @inbounds for u in m.frontier
        u != inoc && (is_frontier[u] = true)
    end
    @inbounds for u in fr_nodes
        u != inoc && (is_frontier[u] = true)
    end

    sec_w = 2π / n_sectors
    # Collect candidate frontier nodes per sector sorted by angular distance to sector centre
    sector_cands = [Tuple{Float64,Int}[] for _ in 1:n_sectors]
    @inbounds for u in fr_nodes
        u == inoc && continue
        θ = mod2pi(atan(net.ys[u] - iy, net.xs[u] - ix))
        s = clamp(floor(Int, θ / sec_w) + 1, 1, n_sectors)
        θ_c = (s - 0.5) * sec_w
        da = abs(rem2pi(θ - θ_c, RoundNearest))
        push!(sector_cands[s], (da, u))
    end
    for s in 1:n_sectors
        sort!(sector_cands[s])
    end

    sector_results = Vector{NamedTuple}(undef, n_sectors)
    valid_falloffs = Float64[]
    valid_ff_fracs = Float64[]
    valid_zq_fracs = Float64[]
    valid_falloffs_trunc = Float64[]
    valid_gaps_trunc = Float64[]
    profile_bins_q = [Float64[] for _ in 1:H1B_PROFILE_N_BINS]
    profile_norm_q = Float64[]

    for s in 1:n_sectors
        chosen_f = 0
        chosen_path = nothing
        for (_, u) in sector_cands[s]
            p = least_resistance_path(net, m.D, m.active, inoc, u)
            if !isempty(p.nodes)
                chosen_f = u
                chosen_path = p
                break
            end
        end

        if chosen_path === nothing || length(chosen_path.nodes) < 2
            sector_results[s] = (
                sector = s, frontier_node = chosen_f, path_length = NaN,
                gap_s = NaN, falloff_s = NaN,
                n_near = 0, n_far = 0, med_near_q = NaN, med_far_q = NaN,
                ff_frac = NaN, zero_q_frac = NaN,
                trunc_length = NaN, gap_s_trunc = NaN, falloff_trunc = NaN,
            )
            continue
        end

        p_nodes = chosen_path.nodes
        n_pe = length(p_nodes) - 1
        p_edges = Vector{Int}(undef, n_pe)
        @inbounds for idx in 1:n_pe
            e = find_edge(net, p_nodes[idx], p_nodes[idx + 1])
            e > 0 || error("Missing edge between path nodes $(p_nodes[idx]) and $(p_nodes[idx + 1])")
            p_edges[idx] = e
        end

        # (i) gap_s: arc length from the last edge with D >= 0.1*maxD
        # (walking out from inoculum while every edge is thick) to frontier end
        last_thick_idx = 0
        @inbounds for idx in 1:n_pe
            if is_thick[p_edges[idx]]
                last_thick_idx = idx
            else
                break
            end
        end
        gap_s = 0.0
        @inbounds for idx in (last_thick_idx + 1):n_pe
            gap_s += net.L[p_edges[idx]]
        end

        # (ii) edge midpoint arc distance from frontier end and |q|, plus H1b rim-band fractions
        near_q = Float64[]
        far_q  = Float64[]
        n_near_ff = 0
        n_near_zq = 0
        dist_from_front = 0.0
        @inbounds for idx in n_pe:-1:1
            e = p_edges[idx]
            le = net.L[e]
            d_mid = dist_from_front + 0.5 * le
            aq = abs(m.q[e])
            if H1_NEAR_BAND[1] <= d_mid <= H1_NEAR_BAND[2]
                push!(near_q, aq)
                u_e, v_e = net.edges[e]
                (is_frontier[u_e] && is_frontier[v_e]) && (n_near_ff += 1)
                (aq == 0.0) && (n_near_zq += 1)
            end
            if H1_FAR_BAND[1] <= d_mid <= H1_FAR_BAND[2]
                push!(far_q, aq)
            end
            dist_from_front += le
        end

        med_near = isempty(near_q) ? NaN : median(near_q)
        med_far  = isempty(far_q)  ? NaN : median(far_q)
        falloff_s = (isfinite(med_near) && isfinite(med_far) && med_far > 0.0) ? (med_near / med_far) : NaN
        isfinite(falloff_s) && push!(valid_falloffs, falloff_s)

        ff_frac = isempty(near_q) ? NaN : (n_near_ff / length(near_q))
        zero_q_frac = isempty(near_q) ? NaN : (n_near_zq / length(near_q))
        isfinite(ff_frac) && push!(valid_ff_fracs, ff_frac)
        isfinite(zero_q_frac) && push!(valid_zq_fracs, zero_q_frac)

        # H1b: truncate path at the FIRST node (walking out from inoculum) that is a frontier node
        trunc_node_idx = length(p_nodes)
        @inbounds for idx in 2:length(p_nodes)
            if is_frontier[p_nodes[idx]]
                trunc_node_idx = idx
                break
            end
        end
        n_te = trunc_node_idx - 1
        trunc_length = 0.0
        @inbounds for idx in 1:n_te
            trunc_length += net.L[p_edges[idx]]
        end
        last_thick_trunc = min(last_thick_idx, n_te)
        gap_s_trunc = 0.0
        @inbounds for idx in (last_thick_trunc + 1):n_te
            gap_s_trunc += net.L[p_edges[idx]]
        end
        push!(valid_gaps_trunc, gap_s_trunc)

        t_near_q = Float64[]
        t_far_q  = Float64[]
        dist_from_trunc = 0.0
        @inbounds for idx in n_te:-1:1
            e = p_edges[idx]
            le = net.L[e]
            d_mid = dist_from_trunc + 0.5 * le
            aq = abs(m.q[e])
            if H1_NEAR_BAND[1] <= d_mid <= H1_NEAR_BAND[2]
                push!(t_near_q, aq)
            end
            if H1_FAR_BAND[1] <= d_mid <= H1_FAR_BAND[2]
                push!(t_far_q, aq)
            end
            if 0.0 <= d_mid <= H1B_PROFILE_MAX_DIST
                b = clamp(floor(Int, d_mid / H1B_PROFILE_BIN_WIDTH) + 1, 1, H1B_PROFILE_N_BINS)
                push!(profile_bins_q[b], aq)
            end
            if H1B_NORM_BAND[1] <= d_mid <= H1B_NORM_BAND[2]
                push!(profile_norm_q, aq)
            end
            dist_from_trunc += le
        end

        t_med_near = isempty(t_near_q) ? NaN : median(t_near_q)
        t_med_far  = isempty(t_far_q)  ? NaN : median(t_far_q)
        falloff_trunc = (isfinite(t_med_near) && isfinite(t_med_far) && t_med_far > 0.0) ? (t_med_near / t_med_far) : NaN
        isfinite(falloff_trunc) && push!(valid_falloffs_trunc, falloff_trunc)

        sector_results[s] = (
            sector        = s,
            frontier_node = chosen_f,
            path_length   = chosen_path.length,
            gap_s         = gap_s,
            falloff_s     = falloff_s,
            n_near        = length(near_q),
            n_far         = length(far_q),
            med_near_q    = med_near,
            med_far_q     = med_far,
            ff_frac       = ff_frac,
            zero_q_frac   = zero_q_frac,
            trunc_length  = trunc_length,
            gap_s_trunc   = gap_s_trunc,
            falloff_trunc = falloff_trunc,
        )
    end

    return (
        sectors           = sector_results,
        run_falloff       = safe_median(valid_falloffs),
        n_valid_h1        = length(valid_falloffs),
        run_ff_frac       = safe_median(valid_ff_fracs),
        run_zero_q_frac   = safe_median(valid_zq_fracs),
        run_falloff_trunc = safe_median(valid_falloffs_trunc),
        n_valid_h1b       = length(valid_falloffs_trunc),
        run_med_gap_trunc = safe_median(valid_gaps_trunc),
        run_min_gap_trunc = isempty(valid_gaps_trunc) ? NaN : minimum(valid_gaps_trunc),
        profile_bins_q    = profile_bins_q,
        profile_norm_q    = profile_norm_q,
    )
end

# ── Single-run driver stopping at r̄ >= 100 ──────────────────────────────────

function run_case_to_r100(p::FrontVeinParams, layout::FVLayout)
    t0 = time()
    m = init_model(p, layout)
    far_target = layout.target === nothing ?
        (Float64(p.far_point[1]), Float64(p.far_point[2])) :
        layout.target

    last_area = count(m.body)
    last_growth_t = m.t
    last_frame_t = 0.0
    frames = NamedTuple{(:t, :r_mean),Tuple{Float64,Float64}}[]

    snap80 = nothing
    snap100 = nothing
    stop_reason = :r100

    while true
        status = fv_step!(m)

        cur_area = count(m.body)
        if cur_area > last_area
            last_area = cur_area
            last_growth_t = m.t
        end

        if m.t - last_frame_t >= FRAME_EVERY - FrontVein.TIME_EPS_FRAC * p.dt
            prof = front_radius_profile(m.body, layout.inoculum; angle_range = :full)
            push!(frames, (t = m.t, r_mean = prof.mean))
            last_frame_t = m.t

            if snap80 === nothing && prof.mean >= R_MID
                snap80 = (
                    t        = m.t,
                    r_mean   = prof.mean,
                    r_std    = prof.std,
                    sector_r = bin_profile_to_sectors(prof.r),
                )
            end

            if prof.mean >= R_STOP
                maxD = max_active_D(m.D, m.active)
                tr_rel = trunk_reach(m.net, m.D, m.active, m.body, m.net.inoc_node; rel = THICK_REL)

                # H2: absolute thresholds D >= {0.1, 0.2, 0.3, 0.5} via rel = thr / maxD
                abs_gaps = Dict{Float64,Float64}()
                abs_exceeded = Dict{Float64,Bool}()
                for thr in H2_THRESHOLDS
                    exceeded = !(maxD > 0.0) || (thr > maxD)
                    abs_exceeded[thr] = exceeded
                    rel_thr = maxD > 0.0 ? (thr / maxD) : 2.0
                    tr_abs = trunk_reach(m.net, m.D, m.active, m.body, m.net.inoc_node; rel = rel_thr)
                    abs_gaps[thr] = tr_abs.gap
                end

                sec_meas = measure_sector_paths(m; n_sectors = N_SECTORS, rel = THICK_REL)
                snap100 = (
                    t                 = m.t,
                    r_mean            = prof.mean,
                    r_std             = prof.std,
                    sector_r          = bin_profile_to_sectors(prof.r),
                    max_D             = maxD,
                    trunk_gap         = tr_rel.gap,
                    abs_gaps          = abs_gaps,
                    abs_exceeded      = abs_exceeded,
                    sectors           = sec_meas.sectors,
                    run_falloff       = sec_meas.run_falloff,
                    n_valid_h1        = sec_meas.n_valid_h1,
                    run_ff_frac       = sec_meas.run_ff_frac,
                    run_zero_q_frac   = sec_meas.run_zero_q_frac,
                    run_falloff_trunc = sec_meas.run_falloff_trunc,
                    n_valid_h1b       = sec_meas.n_valid_h1b,
                    run_med_gap_trunc = sec_meas.run_med_gap_trunc,
                    run_min_gap_trunc = sec_meas.run_min_gap_trunc,
                    profile_bins_q    = sec_meas.profile_bins_q,
                    profile_norm_q    = sec_meas.profile_norm_q,
                )
                stop_reason = :r100
                break
            end
        end

        reason = FrontVein._check_stop(m, far_target)
        if reason !== nothing
            stop_reason = reason
            break
        end

        stalled_for = m.t - last_growth_t
        if stalled_for >= p.stall_window - FrontVein.TIME_EPS_FRAC * p.dt
            error(
                "FrontVein stall detected at t=$(round(m.t; digits = 4)): " *
                "area=$cur_area has not increased for $(round(stalled_for; digits = 4)) time units " *
                "(limit $(p.stall_window)); frontier_size=$(length(m.frontier)), " *
                "last_flow_status=:$status",
            )
        end
    end

    elapsed = time() - t0
    final_t = m.t
    f8_speed = compute_f8_speed(frames, final_t)

    # Per-sector speed from r̄ = 80 to r̄ = 100 and Spearman correlation with gap_s
    sector_speeds = fill(NaN, N_SECTORS)
    sector_gaps   = fill(NaN, N_SECTORS)
    rho_speed_gap = NaN
    if snap80 !== nothing && snap100 !== nothing && snap100.t > snap80.t
        dt_80_100 = snap100.t - snap80.t
        for s in 1:N_SECTORS
            sector_speeds[s] = (snap100.sector_r[s] - snap80.sector_r[s]) / dt_80_100
            sector_gaps[s]   = snap100.sectors[s].gap_s
        end
        rho_speed_gap = spearman_rho(sector_speeds, sector_gaps)
    end

    return (
        seed          = p.seed,
        mode          = p.mode,
        fill          = p.fill,
        stop_reason   = stop_reason,
        elapsed       = elapsed,
        final_t       = final_t,
        f8_speed      = f8_speed,
        snap80        = snap80,
        snap100       = snap100,
        sector_speeds = sector_speeds,
        sector_gaps   = sector_gaps,
        rho_speed_gap = rho_speed_gap,
    )
end

# ── Hypothesis evaluations ───────────────────────────────────────────────────

function evaluate_h1(flux_runs, unif_runs)
    fx = Float64[r.snap100 === nothing ? NaN : r.snap100.run_falloff for r in flux_runs]
    un = Float64[r.snap100 === nothing ? NaN : r.snap100.run_falloff for r in unif_runs]
    med_fx = safe_median(fx)
    med_un = safe_median(un)
    mw = mann_whitney_test(fx, un; tail = :left) # H1 alternative: flux < uniform

    verdict = if isfinite(med_fx) && isfinite(med_un)
        if med_fx < H1_MAX_FLUX_FALLOFF && med_fx < med_un && isfinite(mw.p) && mw.p < H1_MAX_PVAL
            "SUPPORTED"
        elseif med_fx >= med_un
            "NOT SUPPORTED"
        else
            "INCONCLUSIVE"
        end
    else
        "INCONCLUSIVE"
    end

    return (
        flux_per_seed    = fx,
        unif_per_seed    = un,
        flux_n_valid     = [r.snap100 === nothing ? 0 : r.snap100.n_valid_h1 for r in flux_runs],
        unif_n_valid     = [r.snap100 === nothing ? 0 : r.snap100.n_valid_h1 for r in unif_runs],
        flux_median      = med_fx,
        unif_median      = med_un,
        mw_U             = mw.U,
        mw_p_left        = mw.p,
        verdict          = verdict,
    )
end

function evaluate_h1b(flux_runs, unif_runs)
    # 1. Rim-band diagnosis on original 16 sector paths
    fx_ff = Float64[r.snap100 === nothing ? NaN : r.snap100.run_ff_frac for r in flux_runs]
    un_ff = Float64[r.snap100 === nothing ? NaN : r.snap100.run_ff_frac for r in unif_runs]
    fx_zq = Float64[r.snap100 === nothing ? NaN : r.snap100.run_zero_q_frac for r in flux_runs]
    un_zq = Float64[r.snap100 === nothing ? NaN : r.snap100.run_zero_q_frac for r in unif_runs]
    med_fx_ff = safe_median(fx_ff)
    med_un_ff = safe_median(un_ff)
    med_fx_zq = safe_median(fx_zq)
    med_un_zq = safe_median(un_zq)
    artefact_flag = isfinite(med_fx_ff) && med_fx_ff > H1B_ARTEFACT_MAX_FF_FRAC

    # 2. Truncated path falloff & gaps
    fx_fo = Float64[r.snap100 === nothing ? NaN : r.snap100.run_falloff_trunc for r in flux_runs]
    un_fo = Float64[r.snap100 === nothing ? NaN : r.snap100.run_falloff_trunc for r in unif_runs]
    fx_nv = Int[r.snap100 === nothing ? 0 : r.snap100.n_valid_h1b for r in flux_runs]
    un_nv = Int[r.snap100 === nothing ? 0 : r.snap100.n_valid_h1b for r in unif_runs]
    med_fx_fo = safe_median(fx_fo)
    med_un_fo = safe_median(un_fo)
    mw_fo = mann_whitney_test(fx_fo, un_fo; tail = :left) # alternative: flux < uniform

    verdict = if isfinite(med_fx_fo) && isfinite(med_un_fo)
        if med_fx_fo < H1B_MAX_FLUX_FALLOFF && med_fx_fo < med_un_fo && isfinite(mw_fo.p) && mw_fo.p < H1B_MAX_PVAL
            "SUPPORTED"
        elseif med_fx_fo >= med_un_fo
            "NOT SUPPORTED"
        else
            "INCONCLUSIVE"
        end
    else
        "INCONCLUSIVE"
    end

    fx_med_gap = Float64[r.snap100 === nothing ? NaN : r.snap100.run_med_gap_trunc for r in flux_runs]
    un_med_gap = Float64[r.snap100 === nothing ? NaN : r.snap100.run_med_gap_trunc for r in unif_runs]
    fx_min_gap = Float64[r.snap100 === nothing ? NaN : r.snap100.run_min_gap_trunc for r in flux_runs]
    un_min_gap = Float64[r.snap100 === nothing ? NaN : r.snap100.run_min_gap_trunc for r in unif_runs]
    med_fx_min_gap = safe_median(fx_min_gap)
    med_un_min_gap = safe_median(un_min_gap)
    mw_gap = mann_whitney_test(fx_min_gap, un_min_gap; tail = :right) # alternative: flux > uniform

    # 3. Pooled 5-cell |q| profile from 0 to 60 cells, normalised by mode's 30–40 median |q|
    fx_bins = [Float64[] for _ in 1:H1B_PROFILE_N_BINS]
    un_bins = [Float64[] for _ in 1:H1B_PROFILE_N_BINS]
    fx_norm_pool = Float64[]
    un_norm_pool = Float64[]
    for r in flux_runs
        r.snap100 === nothing && continue
        for b in 1:H1B_PROFILE_N_BINS
            append!(fx_bins[b], r.snap100.profile_bins_q[b])
        end
        append!(fx_norm_pool, r.snap100.profile_norm_q)
    end
    for r in unif_runs
        r.snap100 === nothing && continue
        for b in 1:H1B_PROFILE_N_BINS
            append!(un_bins[b], r.snap100.profile_bins_q[b])
        end
        append!(un_norm_pool, r.snap100.profile_norm_q)
    end
    fx_norm_q = safe_median(fx_norm_pool)
    un_norm_q = safe_median(un_norm_pool)

    profile = NamedTuple[]
    for b in 1:H1B_PROFILE_N_BINS
        lo = (b - 1) * H1B_PROFILE_BIN_WIDTH
        hi = b * H1B_PROFILE_BIN_WIDTH
        fm = safe_median(fx_bins[b])
        um = safe_median(un_bins[b])
        fn = (isfinite(fm) && isfinite(fx_norm_q) && fx_norm_q > 0.0) ? (fm / fx_norm_q) : NaN
        un_val = (isfinite(um) && isfinite(un_norm_q) && un_norm_q > 0.0) ? (um / un_norm_q) : NaN
        push!(profile, (
            bin_lo    = lo,
            bin_hi    = hi,
            flux_n    = length(fx_bins[b]),
            flux_raw  = fm,
            flux_norm = fn,
            unif_n    = length(un_bins[b]),
            unif_raw  = um,
            unif_norm = un_val,
        ))
    end

    return (
        flux_ff_per_seed       = fx_ff,
        unif_ff_per_seed       = un_ff,
        flux_zq_per_seed       = fx_zq,
        unif_zq_per_seed       = un_zq,
        flux_ff_median         = med_fx_ff,
        unif_ff_median         = med_un_ff,
        flux_zq_median         = med_fx_zq,
        unif_zq_median         = med_un_zq,
        artefact_flag          = artefact_flag,
        flux_falloff_per_seed  = fx_fo,
        unif_falloff_per_seed  = un_fo,
        flux_n_valid           = fx_nv,
        unif_n_valid           = un_nv,
        flux_falloff_median    = med_fx_fo,
        unif_falloff_median    = med_un_fo,
        mw_U                   = mw_fo.U,
        mw_p_left              = mw_fo.p,
        verdict                = verdict,
        flux_med_gap_per_seed  = fx_med_gap,
        unif_med_gap_per_seed  = un_med_gap,
        flux_min_gap_per_seed  = fx_min_gap,
        unif_min_gap_per_seed  = un_min_gap,
        flux_min_gap_median    = med_fx_min_gap,
        unif_min_gap_median    = med_un_min_gap,
        gap_mw_U               = mw_gap.U,
        gap_mw_p_right         = mw_gap.p,
        flux_norm_q_30_40      = fx_norm_q,
        unif_norm_q_30_40      = un_norm_q,
        profile                = profile,
    )
end

function evaluate_h2(flux_runs, unif_runs)
    per_thr = NamedTuple[]
    n_support = 0
    n_not_support = 0

    for thr in H2_THRESHOLDS
        fx = Float64[r.snap100 === nothing ? NaN : r.snap100.abs_gaps[thr] for r in flux_runs]
        un = Float64[r.snap100 === nothing ? NaN : r.snap100.abs_gaps[thr] for r in unif_runs]
        fx_exc = count(r -> r.snap100 !== nothing && r.snap100.abs_exceeded[thr], flux_runs)
        un_exc = count(r -> r.snap100 !== nothing && r.snap100.abs_exceeded[thr], unif_runs)
        med_fx = safe_median(fx)
        med_un = safe_median(un)
        diff = med_fx - med_un
        mw = mann_whitney_test(fx, un; tail = :right) # alternative: flux > uniform

        is_sup = isfinite(diff) && diff < H2_SUPPORT_MAX_DIFF_CELLS
        is_not = isfinite(med_fx) && isfinite(med_un) && med_fx > med_un &&
                 isfinite(mw.p) && mw.p < H2_NOT_SUPPORT_MAX_PVAL
        is_sup && (n_support += 1)
        is_not && (n_not_support += 1)

        push!(per_thr, (
            thr              = thr,
            flux_per_seed    = fx,
            unif_per_seed    = un,
            flux_exceeded_n  = fx_exc,
            unif_exceeded_n  = un_exc,
            flux_median      = med_fx,
            unif_median      = med_un,
            diff_median      = diff,
            mw_U             = mw.U,
            mw_p_right       = mw.p,
            meets_support    = is_sup,
            meets_nonsupport = is_not,
        ))
    end

    verdict = if n_support >= H2_MIN_THRESHOLDS
        "SUPPORTED"
    elseif n_not_support >= H2_MIN_THRESHOLDS
        "NOT SUPPORTED"
    else
        "INCONCLUSIVE"
    end

    return (
        per_threshold  = per_thr,
        n_support      = n_support,
        n_not_support  = n_not_support,
        verdict        = verdict,
    )
end

function evaluate_h3a(flux_runs)
    rhos = Float64[r.rho_speed_gap for r in flux_runs]
    med_rho = safe_median(rhos)
    sr = wilcoxon_signed_rank_test(rhos; tail = :right) # alternative: median > 0

    verdict = if isfinite(med_rho)
        if med_rho >= H3A_MIN_MEDIAN_RHO && isfinite(sr.p) && sr.p < H3A_MAX_PVAL
            "SUPPORTED"
        elseif med_rho <= H3A_NOT_SUPPORT_MAX_RHO
            "NOT SUPPORTED"
        else
            "INCONCLUSIVE"
        end
    else
        "INCONCLUSIVE"
    end

    return (
        rhos_per_seed = rhos,
        median_rho    = med_rho,
        wilcoxon_W    = sr.W,
        wilcoxon_p    = sr.p,
        verdict       = verdict,
    )
end

function evaluate_h3b(
    flux_runs,
    unif_runs,
    matched_runs,
    v_flux::Float64,
    v_unif::Float64,
    matched_fill::Float64,
    v_matched::Float64,
)
    fx = Float64[r.snap100 === nothing ? NaN : r.snap100.trunk_gap for r in flux_runs]
    un = Float64[r.snap100 === nothing ? NaN : r.snap100.trunk_gap for r in unif_runs]
    mt = Float64[r.snap100 === nothing ? NaN : r.snap100.trunk_gap for r in matched_runs]

    med_fx = safe_median(fx)
    med_un = safe_median(un)
    med_mt = safe_median(mt)
    delta  = med_fx - med_un
    closure = (isfinite(delta) && delta != 0.0) ? ((med_mt - med_un) / delta) : NaN
    mw = mann_whitney_test(mt, un; tail = :right) # alternative: uniform_matched > uniform

    speed_rel_diff = (isfinite(v_flux) && v_flux > 0.0 && isfinite(v_matched)) ?
        abs(v_matched - v_flux) / v_flux : NaN
    speed_match_ok = isfinite(speed_rel_diff) && speed_rel_diff <= H3B_SPEED_TOL_FRAC

    verdict = if !speed_match_ok || !isfinite(closure)
        "INCONCLUSIVE"
    elseif closure >= H3B_MIN_CLOSURE && isfinite(mw.p) && mw.p < H3B_MAX_PVAL
        "SUPPORTED"
    elseif closure < H3B_NOT_SUPPORT_MAX_CLOSURE
        "NOT SUPPORTED"
    else
        "INCONCLUSIVE"
    end

    return (
        flux_per_seed    = fx,
        unif_per_seed    = un,
        matched_per_seed = mt,
        flux_median      = med_fx,
        unif_median      = med_un,
        matched_median   = med_mt,
        delta            = delta,
        closure          = closure,
        mw_U             = mw.U,
        mw_p_right       = mw.p,
        v_flux           = v_flux,
        v_unif           = v_unif,
        matched_fill     = matched_fill,
        v_matched        = v_matched,
        speed_rel_diff   = speed_rel_diff,
        speed_match_ok   = speed_match_ok,
        verdict          = verdict,
    )
end

# ── Report writers ───────────────────────────────────────────────────────────

function write_markdown_report(
    md_path::String,
    n_seeds::Int,
    vein_decay::Float64,
    wall_s::Float64,
    flux_runs,
    unif_runs,
    matched_runs,
    h1, h1b, h2, h3a, h3b,
)
    v_fx_m, v_fx_s = mean_sd([r.f8_speed for r in flux_runs])
    v_un_m, v_un_s = mean_sd([r.f8_speed for r in unif_runs])
    v_mt_m, v_mt_s = mean_sd([r.f8_speed for r in matched_runs])
    g_fx_m, g_fx_s = mean_sd(h3b.flux_per_seed)
    g_un_m, g_un_s = mean_sd(h3b.unif_per_seed)
    g_mt_m, g_mt_s = mean_sd(h3b.matched_per_seed)

    open(md_path, "w") do io
        println(io, "# FrontVein Trunk-Lag Diagnostic Report (D2, Task 082)")
        println(io)
        r_note = vein_decay == DEFAULT_VEIN_DECAY ? "" : ", `r = $(vein_decay)`"
        println(io, "- **Layout:** centre (`300 × 300`, default `FrontVeinParams`$(r_note), stop at `r̄ ≥ $(R_STOP)`)")
        println(io, "- **Seeds:** 1–$n_seeds (`$(3 * n_seeds)` total runs: `flux`, `uniform`, `uniform_matched`)")
        println(io, "- **Wall-clock time:** $(round(wall_s; digits = 1)) s")
        println(io, "- **Baseline F8 middle-half speeds (to `r̄ = 100`):** flux = `$(fmt_f(v_fx_m)) ± $(fmt_f(v_fx_s))`, uniform = `$(fmt_f(v_un_m)) ± $(fmt_f(v_un_s))` cells/tu")
        println(io, "- **Matched control:** `fill = $(fmt_f(h3b.matched_fill; digits = 4))` (`308 × v_flux / v_unif`), measured speed = `$(fmt_f(v_mt_m)) ± $(fmt_f(v_mt_s))` cells/tu (relative diff vs `v_flux`: `$(fmt_f(100.0 * h3b.speed_rel_diff; digits = 2))%`)")
        println(io, "- **Relative trunk gap (`rel = $(THICK_REL)`) at `r̄ = 100`:** flux = `$(fmt_f(g_fx_m; digits = 2)) ± $(fmt_f(g_fx_s; digits = 2))` (median `$(fmt_f(h3b.flux_median; digits = 2))`), uniform = `$(fmt_f(g_un_m; digits = 2)) ± $(fmt_f(g_un_s; digits = 2))` (median `$(fmt_f(h3b.unif_median; digits = 2))`), uniform_matched = `$(fmt_f(g_mt_m; digits = 2)) ± $(fmt_f(g_mt_s; digits = 2))` (median `$(fmt_f(h3b.matched_median; digits = 2))`) cells")
        println(io)
        println(io, "| Hypothesis | Summary | Test statistic & p-value | Verdict |")
        println(io, "|---|---|---|---|")
        println(io, "| H1 (rim spreading) | median falloff: flux `$(fmt_f(h1.flux_median))` vs unif `$(fmt_f(h1.unif_median))` | MW `U = $(fmt_f(h1.mw_U; digits = 1))`, one-sided `p = $(fmt_p(h1.mw_p_left))` | **$(h1.verdict)** |")
        art_tag = h1b.artefact_flag ? "artefact=YES" : "artefact=NO"
        println(io, "| H1b (rim-hugging check / truncated) | median trunc falloff: flux `$(fmt_f(h1b.flux_falloff_median))` vs unif `$(fmt_f(h1b.unif_falloff_median))` ($art_tag; ff frac flux `$(fmt_f(h1b.flux_ff_median))` vs unif `$(fmt_f(h1b.unif_ff_median))`) | MW `U = $(fmt_f(h1b.mw_U; digits = 1))`, one-sided `p = $(fmt_p(h1b.mw_p_left))` | **$(h1b.verdict)** |")
        h2_sum = join(["D≥$(t.thr): Δ=$(fmt_f(t.diff_median; digits = 2)) (p=$(fmt_p(t.mw_p_right)))" for t in h2.per_threshold], "; ")
        println(io, "| H2 (threshold artefact) | $(h2.n_support)/4 with Δ<5; $(h2.n_not_support)/4 with flux>unif & p<0.05 | $h2_sum | **$(h2.verdict)** |")
        println(io, "| H3a (sector speed vs gap) | median Spearman `ρ = $(fmt_f(h3a.median_rho))` | Wilcoxon `W = $(fmt_f(h3a.wilcoxon_W; digits = 1))`, one-sided `p = $(fmt_p(h3a.wilcoxon_p))` | **$(h3a.verdict)** |")
        println(io, "| H3b (speed-matched control) | median gap: matched `$(fmt_f(h3b.matched_median; digits = 2))` vs unif `$(fmt_f(h3b.unif_median; digits = 2))` (closure `$(fmt_f(h3b.closure))`) | MW `U = $(fmt_f(h3b.mw_U; digits = 1))`, one-sided `p = $(fmt_p(h3b.mw_p_right))` | **$(h3b.verdict)** |")

        # ── H1 ──
        println(io)
        println(io, "## H1 — Rim spreading")
        println(io)
        println(io, "- **Declared criterion:** Per sector path (16 sectors), `falloff = median(|q| at 0–10 cells from frontier) / median(|q| at 30–40 cells from frontier)`; per run, median across valid sectors at `r̄ = 100`. **SUPPORTED** if `median(flux falloff) < $(H1_MAX_FLUX_FALLOFF)` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < $(H1_MAX_PVAL)`. **NOT SUPPORTED** if `median(flux falloff) ≥ median(uniform falloff)`. Otherwise **INCONCLUSIVE**.")
        println(io)
        println(io, "| Seed | Flux falloff | Flux valid sectors | Uniform falloff | Uniform valid sectors |")
        println(io, "|---|---|---|---|---|")
        for k in 1:n_seeds
            println(io, "| $k | $(fmt_f(h1.flux_per_seed[k])) | $(h1.flux_n_valid[k])/$N_SECTORS | $(fmt_f(h1.unif_per_seed[k])) | $(h1.unif_n_valid[k])/$N_SECTORS |")
        end
        println(io)
        println(io, "- **Medians:** flux = `$(fmt_f(h1.flux_median))`, uniform = `$(fmt_f(h1.unif_median))`")
        println(io, "- **Test statistic & p-value:** Mann–Whitney `U = $(fmt_f(h1.mw_U; digits = 1))`, one-sided (flux < uniform) `p = $(fmt_p(h1.mw_p_left))`")
        println(io, "- **Verdict:** **$(h1.verdict)**")

        # ── H1b ──
        println(io)
        println(io, "## H1b — Rim-hugging artefact check and truncated paths")
        println(io)
        println(io, "- **Declared criteria:**")
        println(io, "  - **Artefact flag:** if the median (over flux runs) fraction of frontier–frontier edges in the 0–10 band of the original 16 sector paths is `> $(H1B_ARTEFACT_MAX_FF_FRAC)`, state \"H1 verdict is a rim-hugging artefact\".")
        println(io, "  - **Truncated-path verdict (`falloff_trunc`):** truncate each of the 16 sector paths at the FIRST frontier node reached walking out from the inoculum; recompute `falloff_trunc` (0–10 vs 30–40 cells from the truncated end). **SUPPORTED** if `median(flux) < $(H1B_MAX_FLUX_FALLOFF)` AND `median(flux) < median(uniform)` with one-sided Mann–Whitney (flux < uniform) `p < $(H1B_MAX_PVAL)`. **NOT SUPPORTED** if `median(flux) ≥ median(uniform)`. Otherwise **INCONCLUSIVE**.")
        println(io, "  - **Gap check (reported only):** median of the per-run minimum `gap_s_trunc` over the 16 sectors, flux vs uniform, with one-sided Mann–Whitney `p` (flux > uniform).")
        println(io)
        println(io, "### Rim-band diagnosis (original 16 sector paths, 0–10 cells)")
        println(io)
        println(io, "| Seed | Flux FF frac | Flux |q|==0 frac | Uniform FF frac | Uniform |q|==0 frac |")
        println(io, "|---|---|---|---|---|")
        for k in 1:n_seeds
            println(io, "| $k | $(fmt_f(h1b.flux_ff_per_seed[k])) | $(fmt_f(h1b.flux_zq_per_seed[k])) | $(fmt_f(h1b.unif_ff_per_seed[k])) | $(fmt_f(h1b.unif_zq_per_seed[k])) |")
        end
        println(io)
        println(io, "- **Medians (frontier–frontier fraction):** flux = `$(fmt_f(h1b.flux_ff_median))`, uniform = `$(fmt_f(h1b.unif_ff_median))`")
        println(io, "- **Medians (`|q| == 0` fraction):** flux = `$(fmt_f(h1b.flux_zq_median))`, uniform = `$(fmt_f(h1b.unif_zq_median))`")
        if h1b.artefact_flag
            println(io, "- **Artefact flag:** FIRED (`$(fmt_f(h1b.flux_ff_median)) > $(H1B_ARTEFACT_MAX_FF_FRAC)`): **H1 verdict is a rim-hugging artefact**.")
        else
            println(io, "- **Artefact flag:** not triggered (`$(fmt_f(h1b.flux_ff_median)) ≤ $(H1B_ARTEFACT_MAX_FF_FRAC)`).")
        end
        println(io)
        println(io, "### Truncated-path falloff and gap (cut at first frontier node)")
        println(io)
        println(io, "| Seed | Flux falloff_trunc | Flux valid | Unif falloff_trunc | Unif valid | Flux med gap_trunc | Unif med gap_trunc | Flux min gap_trunc | Unif min gap_trunc |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for k in 1:n_seeds
            println(io, "| $k | $(fmt_f(h1b.flux_falloff_per_seed[k])) | $(h1b.flux_n_valid[k])/$N_SECTORS | $(fmt_f(h1b.unif_falloff_per_seed[k])) | $(h1b.unif_n_valid[k])/$N_SECTORS | $(fmt_f(h1b.flux_med_gap_per_seed[k]; digits = 2)) | $(fmt_f(h1b.unif_med_gap_per_seed[k]; digits = 2)) | $(fmt_f(h1b.flux_min_gap_per_seed[k]; digits = 2)) | $(fmt_f(h1b.unif_min_gap_per_seed[k]; digits = 2)) |")
        end
        println(io)
        println(io, "- **Truncated falloff medians:** flux = `$(fmt_f(h1b.flux_falloff_median))`, uniform = `$(fmt_f(h1b.unif_falloff_median))`")
        println(io, "- **Truncated falloff test:** Mann–Whitney `U = $(fmt_f(h1b.mw_U; digits = 1))`, one-sided (flux < uniform) `p = $(fmt_p(h1b.mw_p_left))`")
        println(io, "- **H1b verdict:** **$(h1b.verdict)**")
        println(io, "- **Gap check (reported only):** median per-run minimum `gap_s_trunc`: flux = `$(fmt_f(h1b.flux_min_gap_median; digits = 2))` vs uniform = `$(fmt_f(h1b.unif_min_gap_median; digits = 2))` cells; Mann–Whitney `U = $(fmt_f(h1b.gap_mw_U; digits = 1))`, one-sided (flux > uniform) `p = $(fmt_p(h1b.gap_mw_p_right))`")
        println(io)
        println(io, "### Pooled flux profile from truncated end (normalised by 30–40 cell median |q|)")
        println(io)
        println(io, "- **Normalisation denominators (pooled 30–40 cell median `|q|`):** flux = `$(fmt_f(h1b.flux_norm_q_30_40; digits = 6))`, uniform = `$(fmt_f(h1b.unif_norm_q_30_40; digits = 6))`")
        println(io)
        println(io, "| Arc dist from trunc end (cells) | Flux n | Flux median |q| | Flux norm |q| | Uniform n | Uniform median |q| | Uniform norm |q| |")
        println(io, "|---|---|---|---|---|---|---|")
        for row in h1b.profile
            lbl = "$(Int(row.bin_lo))–$(Int(row.bin_hi))"
            println(io, "| $lbl | $(row.flux_n) | $(fmt_f(row.flux_raw; digits = 6)) | $(fmt_f(row.flux_norm)) | $(row.unif_n) | $(fmt_f(row.unif_raw; digits = 6)) | $(fmt_f(row.unif_norm)) |")
        end

        # ── H2 ──
        println(io)
        println(io, "## H2 — Threshold artefact")
        println(io)
        println(io, "- **Declared criterion:** At `r̄ = 100`, `trunk_reach` gap at absolute thresholds `D ≥ $(H2_THRESHOLDS)` via `rel = thr / maxD`. **SUPPORTED** if at ≥ $(H2_MIN_THRESHOLDS) of 4 thresholds `median(flux gap) − median(uniform gap) < $(H2_SUPPORT_MAX_DIFF_CELLS)` cells. **NOT SUPPORTED** if at ≥ $(H2_MIN_THRESHOLDS) of 4 thresholds `median(flux gap) > median(uniform gap)` with one-sided Mann–Whitney (flux > uniform) `p < $(H2_NOT_SUPPORT_MAX_PVAL)`. Otherwise **INCONCLUSIVE**.")
        println(io)
        println(io, "| Seed | Flux maxD | Unif maxD | Flux D≥0.1 | Unif D≥0.1 | Flux D≥0.2 | Unif D≥0.2 | Flux D≥0.3 | Unif D≥0.3 | Flux D≥0.5 | Unif D≥0.5 |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
        for k in 1:n_seeds
            fmax = flux_runs[k].snap100 === nothing ? NaN : flux_runs[k].snap100.max_D
            umax = unif_runs[k].snap100 === nothing ? NaN : unif_runs[k].snap100.max_D
            cells = String[fmt_f(fmax; digits = 3), fmt_f(umax; digits = 3)]
            for t in h2.per_threshold
                push!(cells, fmt_f(t.flux_per_seed[k]; digits = 2))
                push!(cells, fmt_f(t.unif_per_seed[k]; digits = 2))
            end
            println(io, "| $k | " * join(cells, " | ") * " |")
        end
        println(io)
        println(io, "| Threshold | Flux median gap | Uniform median gap | Δ (flux − unif) | MW U | One-sided p (flux > unif) | thr > maxD (flux/unif) |")
        println(io, "|---|---|---|---|---|---|---|")
        for t in h2.per_threshold
            println(io, "| D ≥ $(t.thr) | $(fmt_f(t.flux_median; digits = 2)) | $(fmt_f(t.unif_median; digits = 2)) | $(fmt_f(t.diff_median; digits = 2)) | $(fmt_f(t.mw_U; digits = 1)) | $(fmt_p(t.mw_p_right)) | $(t.flux_exceeded_n)/$(t.unif_exceeded_n) |")
        end
        println(io)
        println(io, "- **Threshold counts:** Δ < $(H2_SUPPORT_MAX_DIFF_CELLS) at `$(h2.n_support)/4` thresholds; flux > unif with `p < $(H2_NOT_SUPPORT_MAX_PVAL)` at `$(h2.n_not_support)/4` thresholds.")
        println(io, "- **Verdict:** **$(h2.verdict)**")

        # ── H3a ──
        println(io)
        println(io, "## H3a — Per-sector speed vs gap (flux mode)")
        println(io)
        println(io, "- **Declared criterion:** Per sector (`16` sectors), speed `v_s = (r_s(r̄=100) − r_s(r̄=80)) / (t100 − t80)` correlated via Spearman rank correlation (with tie-averaging) against sector arc-length gap `gap_s` at `r̄ = 100`. One-sided Wilcoxon signed-rank test (`SignedRankTest`) across seeds that `ρ > 0`. **SUPPORTED** if `median(ρ) ≥ $(H3A_MIN_MEDIAN_RHO)` AND `p < $(H3A_MAX_PVAL)`. **NOT SUPPORTED** if `median(ρ) ≤ $(H3A_NOT_SUPPORT_MAX_RHO)`. Otherwise **INCONCLUSIVE**.")
        println(io)
        println(io, "| Seed | t80 | t100 | Mean sector speed | Median sector gap_s | Spearman ρ |")
        println(io, "|---|---|---|---|---|---|")
        for k in 1:n_seeds
            r = flux_runs[k]
            t80 = r.snap80 === nothing ? NaN : r.snap80.t
            t100 = r.snap100 === nothing ? NaN : r.snap100.t
            ms = mean_sd(r.sector_speeds)[1]
            mg = safe_median(r.sector_gaps)
            println(io, "| $k | $(fmt_f(t80; digits = 1)) | $(fmt_f(t100; digits = 1)) | $(fmt_f(ms)) | $(fmt_f(mg; digits = 2)) | $(fmt_f(h3a.rhos_per_seed[k])) |")
        end
        println(io)
        println(io, "- **Median Spearman ρ:** `$(fmt_f(h3a.median_rho))`")
        println(io, "- **Test statistic & p-value:** Wilcoxon signed-rank `W = $(fmt_f(h3a.wilcoxon_W; digits = 1))`, one-sided (ρ > 0) `p = $(fmt_p(h3a.wilcoxon_p))`")
        println(io, "- **Verdict:** **$(h3a.verdict)**")

        # ── H3b ──
        println(io)
        println(io, "## H3b — Speed-matched control")
        println(io)
        println(io, "- **Declared criterion:** Run `uniform_matched` with `fill = 308 × v_flux / v_unif` (using this script's own F8 speeds). At `r̄ = 100`, compare relative trunk gap (`trunk_reach`, `rel = $(THICK_REL)`): `Δ = median(flux) − median(uniform)`, `closure = (median(uniform_matched) − median(uniform)) / Δ`. **SUPPORTED** if `closure ≥ $(H3B_MIN_CLOSURE)` AND one-sided Mann–Whitney (`uniform_matched > uniform`) `p < $(H3B_MAX_PVAL)`. **NOT SUPPORTED** if `closure < $(H3B_NOT_SUPPORT_MAX_CLOSURE)`. Otherwise **INCONCLUSIVE** (also **INCONCLUSIVE** if `|v_matched − v_flux| / v_flux > $(H3B_SPEED_TOL_FRAC)`).")
        println(io)
        println(io, "| Seed | Flux speed | Uniform speed | Matched speed | Flux gap | Uniform gap | Matched gap |")
        println(io, "|---|---|---|---|---|---|---|")
        for k in 1:n_seeds
            println(io, "| $k | $(fmt_f(flux_runs[k].f8_speed)) | $(fmt_f(unif_runs[k].f8_speed)) | $(fmt_f(matched_runs[k].f8_speed)) | $(fmt_f(h3b.flux_per_seed[k]; digits = 2)) | $(fmt_f(h3b.unif_per_seed[k]; digits = 2)) | $(fmt_f(h3b.matched_per_seed[k]; digits = 2)) |")
        end
        println(io)
        println(io, "- **Speed matching:** `v_flux = $(fmt_f(h3b.v_flux))`, `v_unif = $(fmt_f(h3b.v_unif))`, `matched_fill = $(fmt_f(h3b.matched_fill; digits = 4))`, `v_matched = $(fmt_f(h3b.v_matched))` (relative diff `$(fmt_f(100.0 * h3b.speed_rel_diff; digits = 2))%`, within 5%: `$(h3b.speed_match_ok)`)")
        println(io, "- **Medians:** flux = `$(fmt_f(h3b.flux_median; digits = 2))`, uniform = `$(fmt_f(h3b.unif_median; digits = 2))`, uniform_matched = `$(fmt_f(h3b.matched_median; digits = 2))` cells; `Δ = $(fmt_f(h3b.delta; digits = 2))`, `closure = $(fmt_f(h3b.closure))`")
        println(io, "- **Test statistic & p-value:** Mann–Whitney `U = $(fmt_f(h3b.mw_U; digits = 1))`, one-sided (uniform_matched > uniform) `p = $(fmt_p(h3b.mw_p_right))`")
        println(io, "- **Verdict:** **$(h3b.verdict)**")
    end
end

function write_json_report(
    json_path::String,
    n_seeds::Int,
    vein_decay::Float64,
    wall_s::Float64,
    flux_runs,
    unif_runs,
    matched_runs,
    h1, h1b, h2, h3a, h3b,
)
    payload = Dict{String,Any}(
        "meta" => Dict(
            "n_seeds"      => n_seeds,
            "vein_decay"   => vein_decay,
            "wall_clock_s" => wall_s,
            "layout"       => "centre",
            "r_mid"        => R_MID,
            "r_stop"       => R_STOP,
            "n_sectors"    => N_SECTORS,
            "default_fill" => DEFAULT_FILL,
            "v_flux"       => h3b.v_flux,
            "v_unif"       => h3b.v_unif,
            "matched_fill" => h3b.matched_fill,
            "v_matched"    => h3b.v_matched,
            "speed_rel_diff" => h3b.speed_rel_diff,
        ),
        "criteria" => Dict(
            "H1"  => Dict("near_band" => collect(H1_NEAR_BAND), "far_band" => collect(H1_FAR_BAND),
                          "max_flux_falloff" => H1_MAX_FLUX_FALLOFF, "max_pval" => H1_MAX_PVAL),
            "H1b" => Dict("artefact_max_ff_frac" => H1B_ARTEFACT_MAX_FF_FRAC,
                          "max_flux_falloff" => H1B_MAX_FLUX_FALLOFF, "max_pval" => H1B_MAX_PVAL,
                          "profile_bin_width" => H1B_PROFILE_BIN_WIDTH,
                          "profile_max_dist" => H1B_PROFILE_MAX_DIST,
                          "norm_band" => collect(H1B_NORM_BAND)),
            "H2"  => Dict("thresholds" => collect(H2_THRESHOLDS), "min_thresholds" => H2_MIN_THRESHOLDS,
                          "support_max_diff_cells" => H2_SUPPORT_MAX_DIFF_CELLS,
                          "not_support_max_pval" => H2_NOT_SUPPORT_MAX_PVAL),
            "H3a" => Dict("min_median_rho" => H3A_MIN_MEDIAN_RHO, "max_pval" => H3A_MAX_PVAL,
                          "not_support_max_rho" => H3A_NOT_SUPPORT_MAX_RHO),
            "H3b" => Dict("min_closure" => H3B_MIN_CLOSURE, "max_pval" => H3B_MAX_PVAL,
                          "not_support_max_closure" => H3B_NOT_SUPPORT_MAX_CLOSURE,
                          "speed_tol_frac" => H3B_SPEED_TOL_FRAC),
        ),
        "H1" => Dict(
            "flux_per_seed"  => h1.flux_per_seed,
            "unif_per_seed"  => h1.unif_per_seed,
            "flux_n_valid"   => h1.flux_n_valid,
            "unif_n_valid"   => h1.unif_n_valid,
            "flux_median"    => h1.flux_median,
            "unif_median"    => h1.unif_median,
            "mw_U"           => h1.mw_U,
            "mw_p_left"      => h1.mw_p_left,
            "verdict"        => h1.verdict,
        ),
        "H1b" => Dict(
            "flux_ff_per_seed"      => h1b.flux_ff_per_seed,
            "unif_ff_per_seed"      => h1b.unif_ff_per_seed,
            "flux_zq_per_seed"      => h1b.flux_zq_per_seed,
            "unif_zq_per_seed"      => h1b.unif_zq_per_seed,
            "flux_ff_median"        => h1b.flux_ff_median,
            "unif_ff_median"        => h1b.unif_ff_median,
            "flux_zq_median"        => h1b.flux_zq_median,
            "unif_zq_median"        => h1b.unif_zq_median,
            "artefact_flag"         => h1b.artefact_flag,
            "flux_falloff_per_seed" => h1b.flux_falloff_per_seed,
            "unif_falloff_per_seed" => h1b.unif_falloff_per_seed,
            "flux_n_valid"          => h1b.flux_n_valid,
            "unif_n_valid"          => h1b.unif_n_valid,
            "flux_falloff_median"   => h1b.flux_falloff_median,
            "unif_falloff_median"   => h1b.unif_falloff_median,
            "mw_U"                  => h1b.mw_U,
            "mw_p_left"             => h1b.mw_p_left,
            "verdict"               => h1b.verdict,
            "flux_med_gap_per_seed" => h1b.flux_med_gap_per_seed,
            "unif_med_gap_per_seed" => h1b.unif_med_gap_per_seed,
            "flux_min_gap_per_seed" => h1b.flux_min_gap_per_seed,
            "unif_min_gap_per_seed" => h1b.unif_min_gap_per_seed,
            "flux_min_gap_median"   => h1b.flux_min_gap_median,
            "unif_min_gap_median"   => h1b.unif_min_gap_median,
            "gap_mw_U"              => h1b.gap_mw_U,
            "gap_mw_p_right"        => h1b.gap_mw_p_right,
            "flux_norm_q_30_40"     => h1b.flux_norm_q_30_40,
            "unif_norm_q_30_40"     => h1b.unif_norm_q_30_40,
            "profile" => [
                Dict(
                    "bin_lo"    => row.bin_lo,
                    "bin_hi"    => row.bin_hi,
                    "flux_n"    => row.flux_n,
                    "flux_raw"  => row.flux_raw,
                    "flux_norm" => row.flux_norm,
                    "unif_n"    => row.unif_n,
                    "unif_raw"  => row.unif_raw,
                    "unif_norm" => row.unif_norm,
                ) for row in h1b.profile
            ],
        ),
        "H2" => Dict(
            "thresholds" => [
                Dict(
                    "thr"              => t.thr,
                    "flux_per_seed"    => t.flux_per_seed,
                    "unif_per_seed"    => t.unif_per_seed,
                    "flux_exceeded_n"  => t.flux_exceeded_n,
                    "unif_exceeded_n"  => t.unif_exceeded_n,
                    "flux_median"      => t.flux_median,
                    "unif_median"      => t.unif_median,
                    "diff_median"      => t.diff_median,
                    "mw_U"             => t.mw_U,
                    "mw_p_right"       => t.mw_p_right,
                    "meets_support"    => t.meets_support,
                    "meets_nonsupport" => t.meets_nonsupport,
                ) for t in h2.per_threshold
            ],
            "n_support"     => h2.n_support,
            "n_not_support" => h2.n_not_support,
            "verdict"       => h2.verdict,
        ),
        "H3a" => Dict(
            "rhos_per_seed" => h3a.rhos_per_seed,
            "median_rho"    => h3a.median_rho,
            "wilcoxon_W"    => h3a.wilcoxon_W,
            "wilcoxon_p"    => h3a.wilcoxon_p,
            "per_seed_sectors" => [
                Dict(
                    "seed"          => r.seed,
                    "t80"           => r.snap80 === nothing ? NaN : r.snap80.t,
                    "t100"          => r.snap100 === nothing ? NaN : r.snap100.t,
                    "sector_speeds" => r.sector_speeds,
                    "sector_gaps"   => r.sector_gaps,
                ) for r in flux_runs
            ],
            "verdict"       => h3a.verdict,
        ),
        "H3b" => Dict(
            "flux_per_seed"    => h3b.flux_per_seed,
            "unif_per_seed"    => h3b.unif_per_seed,
            "matched_per_seed" => h3b.matched_per_seed,
            "flux_speeds"      => [r.f8_speed for r in flux_runs],
            "unif_speeds"      => [r.f8_speed for r in unif_runs],
            "matched_speeds"   => [r.f8_speed for r in matched_runs],
            "flux_median"      => h3b.flux_median,
            "unif_median"      => h3b.unif_median,
            "matched_median"   => h3b.matched_median,
            "delta"            => h3b.delta,
            "closure"          => h3b.closure,
            "mw_U"             => h3b.mw_U,
            "mw_p_right"       => h3b.mw_p_right,
            "v_flux"           => h3b.v_flux,
            "v_unif"           => h3b.v_unif,
            "matched_fill"     => h3b.matched_fill,
            "v_matched"        => h3b.v_matched,
            "speed_rel_diff"   => h3b.speed_rel_diff,
            "speed_match_ok"   => h3b.speed_match_ok,
            "verdict"          => h3b.verdict,
        ),
    )

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end
end

# ── Main ─────────────────────────────────────────────────────────────────────

function main()
    cfg = parse_args(ARGS)
    n_seeds = cfg.n_seeds
    vein_decay = cfg.vein_decay
    out_dir = cfg.out_dir
    mkpath(out_dir)

    t_start = time()
    println("FrontVein trunk-lag diagnostic (D2): seeds = 1:$n_seeds, r = $vein_decay, out = $out_dir")

    lay_centre = layout_centre()

    flux_runs = Any[]
    unif_runs = Any[]
    for k in 1:n_seeds
        println("  Seed $k/$n_seeds: flux (fill=$DEFAULT_FILL, r=$vein_decay) ...")
        push!(flux_runs, run_case_to_r100(
            FrontVeinParams(seed = k, mode = :flux, fill = DEFAULT_FILL, r = vein_decay, stop = :wall),
            lay_centre,
        ))

        println("  Seed $k/$n_seeds: uniform (fill=$DEFAULT_FILL, r=$vein_decay) ...")
        push!(unif_runs, run_case_to_r100(
            FrontVeinParams(seed = k, mode = :uniform, fill = DEFAULT_FILL, r = vein_decay, stop = :wall),
            lay_centre,
        ))
    end

    v_flux = mean(finite_vals([r.f8_speed for r in flux_runs]))
    v_unif = mean(finite_vals([r.f8_speed for r in unif_runs]))
    matched_fill = DEFAULT_FILL * (v_flux / v_unif)
    println("  Measured F8 speeds: v_flux = $(fmt_f(v_flux)), v_unif = $(fmt_f(v_unif)) -> matched fill = $(fmt_f(matched_fill; digits = 4))")

    matched_runs = Any[]
    for k in 1:n_seeds
        println("  Seed $k/$n_seeds: uniform_matched (fill=$(fmt_f(matched_fill; digits = 4)), r=$vein_decay) ...")
        push!(matched_runs, run_case_to_r100(
            FrontVeinParams(seed = k, mode = :uniform, fill = matched_fill, r = vein_decay, stop = :wall),
            lay_centre,
        ))
    end
    v_matched = mean(finite_vals([r.f8_speed for r in matched_runs]))

    wall_s = time() - t_start

    h1  = evaluate_h1(flux_runs, unif_runs)
    h1b = evaluate_h1b(flux_runs, unif_runs)
    h2  = evaluate_h2(flux_runs, unif_runs)
    h3a = evaluate_h3a(flux_runs)
    h3b = evaluate_h3b(flux_runs, unif_runs, matched_runs, v_flux, v_unif, matched_fill, v_matched)

    md_path   = joinpath(out_dir, "trunk_lag.md")
    json_path = joinpath(out_dir, "trunk_lag.json")
    write_markdown_report(md_path, n_seeds, vein_decay, wall_s, flux_runs, unif_runs, matched_runs, h1, h1b, h2, h3a, h3b)
    write_json_report(json_path, n_seeds, vein_decay, wall_s, flux_runs, unif_runs, matched_runs, h1, h1b, h2, h3a, h3b)

    println()
    println("=== FrontVein Trunk-Lag Diagnostic Verdicts (seeds 1:$n_seeds, r=$vein_decay, $(round(wall_s; digits = 1)) s) ===")
    println("  Matched fill: $(fmt_f(matched_fill; digits = 4)) (v_flux=$(fmt_f(v_flux)), v_unif=$(fmt_f(v_unif)), v_matched=$(fmt_f(v_matched)))")
    println("  H1  (rim spreading):         $(h1.verdict)")
    println("  H1b (truncated / artefact):  $(h1b.verdict) (artefact_flag=$(h1b.artefact_flag))")
    println("  H2  (threshold artefact):    $(h2.verdict)")
    println("  H3a (sector speed vs gap):   $(h3a.verdict)")
    println("  H3b (speed-matched control): $(h3b.verdict)")
    println("Reports written to: $md_path and $json_path")
end

main()
