# scripts/diagnose_shells.jl
#
# Shell diagnostic (Task 083 + Task 084):
# - T083: distinguishes parallel rim paths, flow concentration, and loop recirculation
#         in FrontVein at r̄ = 100 on the centre layout across shells b ∈ {2.5, 5, ..., 60}.
# - T084: measures radial conductance D profile, decay length L, threshold crossing b*,
#         and whether parallel spreading predicts the trunk gap difference.
#
# Writes shells.md and shells.json into the output directory (default
# results/frontvein_fidelity/shells/). Leaves report.* and report_v2.* untouched.
#
# Usage:
#   julia --project scripts/diagnose_shells.jl [--first-seed K] [--seeds N] [--vein-decay R] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using HypothesisTests, JSON3, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))

# ── Fixed simulation and hypothesis criteria constants (declared pre-run) ────

const DEFAULT_FIRST_SEED            = 1
const DEFAULT_N_SEEDS               = 8
const DEFAULT_OUT_DIR               = joinpath("results", "frontvein_fidelity", "shells")
const DEFAULT_FILL                  = 308.0
const DEFAULT_VEIN_DECAY            = FrontVeinParams().r
const FRAME_EVERY                   = 2.0
const R_STOP                        = 100.0

const SHELL_BOUNDARIES              = (2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0)
const JUDGE_MIN_B                   = 5.0
const CARRY_Q0_FRAC                 = 0.01

# PARALLEL criterion (judged on the 12 boundaries b >= 5)
const PARALLEL_MIN_BOUNDARIES       = 8
const PARALLEL_MIN_NPART_RATIO      = 1.5
const PARALLEL_SNET_RATIO_LO        = 0.9
const PARALLEL_SNET_RATIO_HI        = 1.1

# CONCENTRATION criterion (judged on the 12 boundaries b >= 5)
const CONC_MIN_BOUNDARIES           = 8
const CONC_MAX_NPART_RATIO          = 0.8
const CONC_MEANQ_RATIO_LO           = 0.8
const CONC_MEANQ_RATIO_HI           = 1.25
const CONC_MAX_MEDIANQ_RATIO        = 0.7

# RECIRCULATION criterion (judged on the 12 boundaries b >= 5)
const RECIRC_MIN_BOUNDARIES         = 6
const RECIRC_MIN_FLUX_RECIRC        = 1.5
const RECIRC_MIN_RATIO              = 1.3

# T084 — Radial D profile criteria (declared pre-run)
const T084_L_FIT_BOUNDARIES         = (5.0, 10.0, 15.0, 20.0, 25.0, 30.0)
const T084_R_BAND_BOUNDARIES        = (10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0)
const T084_MU                       = 1.3
const T084_MIN_DB_OBS_CELLS         = 3.0
const T084_SUFF_PRED_FRAC           = 0.75
const T084_SUFF_MIN_L_UNIF          = 15.0
const T084_INSUFF_PRED_FRAC         = 0.5
const T084_INSUFF_MAX_L_UNIF        = 10.0

# T084b — Trunk-based radial test criteria (declared pre-run)
const T084B_BT_MIN_B                = 10.0
const T084B_LT_FIT_BOUNDARIES       = (15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0)
const T084B_RT_BOUNDARIES           = (25.0, 30.0, 35.0, 40.0)
const T084B_MU                      = 1.3
const T084B_MIN_DBT_OBS_CELLS       = 5.0
const T084B_SUFF_RATIO_LO           = 0.75
const T084B_SUFF_RATIO_HI           = 1.33
const T084B_INSUFF_RATIO_MAX        = 0.5

# T085 — r-sweep comparison criteria (declared pre-run)
const T085_BASELINE_JSON            = joinpath("results", "frontvein_fidelity", "shells", "shells.json")
const T085_BAND_MIN_B               = 10.0
const T085_BAND_MIN_RATIO           = 1.2
const T085_CONF_MIN_UPPER           = 60.0
const T085_CONF_MIN_LOWER           = 15.0
const T085_CONF_MIN_GAP_RATIO       = 1.5
const T085_REF_MAX_UPPER            = 45.0
const T085_REF_MAX_GAP_RATIO        = 1.2
const T085_LEVER_MIN_SHIFT          = 5.0

# ── CLI ──────────────────────────────────────────────────────────────────────

function print_usage()
    println("Usage: julia --project scripts/diagnose_shells.jl [--first-seed K] [--seeds N] [--vein-decay R] [--out DIR]")
end

function parse_pos_float(raw::AbstractString, flag::AbstractString, usage::Function)::Float64
    val = tryparse(Float64, raw)
    (val === nothing || !isfinite(val) || val <= 0.0) &&
        cli_error("$flag must be a positive finite number; got $raw.", usage)
    return val
end

function parse_args(args::Vector{String})
    first_seed = DEFAULT_FIRST_SEED
    n_seeds = DEFAULT_N_SEEDS
    vein_decay = DEFAULT_VEIN_DECAY
    out_dir = DEFAULT_OUT_DIR
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--first-seed"
            first_seed = parse_pos_int(require_flag_val(args, i, "--first-seed", print_usage), "--first-seed", print_usage)
            i += 2
        elseif arg == "--seeds"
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
    return (first_seed = first_seed, n_seeds = n_seeds, vein_decay = vein_decay, out_dir = resolve_project_path(out_dir))
end

# ── Statistical & formatting helpers ─────────────────────────────────────────

finite_vals(xs::AbstractVector{<:Real})::Vector{Float64} =
    Float64[Float64(x) for x in xs if isfinite(Float64(x))]

function safe_median(xs::AbstractVector{<:Real})::Float64
    v = finite_vals(xs)
    return isempty(v) ? NaN : median(v)
end

function median_keep_inf(xs::AbstractVector{<:Real})::Float64
    v = Float64[Float64(x) for x in xs if !isnan(Float64(x))]
    return isempty(v) ? NaN : median(v)
end

function ols_slope(xs::Vector{Float64}, ys::Vector{Float64})::Float64
    n = length(xs)
    n < 2 && return NaN
    xm = mean(xs)
    ym = mean(ys)
    num = 0.0
    den = 0.0
    @inbounds for k in 1:n
        dx = xs[k] - xm
        num += dx * (ys[k] - ym)
        den += dx * dx
    end
    return den > 0.0 ? num / den : NaN
end

function safe_ratio(a::Float64, b::Float64)::Float64
    return (isfinite(a) && isfinite(b) && b != 0.0) ? (a / b) : NaN
end

fmt_f(x::Float64; digits::Int = 4) = isfinite(x) ? string(round(x; digits = digits)) : "NaN"
fmt_f_inf(x::Float64; digits::Int = 4) = isinf(x) ? (x > 0 ? "Inf" : "-Inf") : fmt_f(x; digits = digits)

function fmt_p(p::Float64)::String
    isfinite(p) || return "NaN"
    return p < 1e-4 ? @sprintf("%.3e", p) : @sprintf("%.6f", p)
end

function gini_coefficient(xs::AbstractVector{<:Real})::Float64
    n = length(xs)
    n == 0 && return NaN
    v = sort(Float64.(xs))
    total = sum(v)
    total <= 0.0 && return 0.0
    weighted = 0.0
    @inbounds for i in 1:n
        weighted += (2 * i - n - 1) * v[i]
    end
    return weighted / (n * total)
end

function mann_whitney_test(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; tail::Symbol = :right)
    vx, vy = finite_vals(x), finite_vals(y)
    if length(vx) < 2 || length(vy) < 2
        return (U = NaN, p = NaN, nx = length(vx), ny = length(vy))
    end
    tst = MannWhitneyUTest(vx, vy)
    return (U = Float64(tst.U), p = pvalue(tst; tail = tail), nx = length(vx), ny = length(vy))
end

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(x) = x

# ── Shell geometry & crossing-edge measurements ──────────────────────────────

"""
    rim_distances(m::FVModel) -> Vector{Float64}

Compute Euclidean distance (in cells) from each active node to the nearest frontier sink
node (`m.frontier`, excluding `inoc_node`). Frontier nodes get `0.0`; inactive nodes get `NaN`.
"""
function rim_distances(m::FVModel)::Vector{Float64}
    net = m.net
    n_nodes = length(net.xs)
    inoc = net.inoc_node

    is_active_node = falses(n_nodes)
    @inbounds for e in eachindex(m.active)
        if m.active[e] && m.D[e] > 0.0
            u, v = net.edges[e]
            is_active_node[u] = true
            is_active_node[v] = true
        end
    end

    is_fr = falses(n_nodes)
    fr_xs = Float64[]
    fr_ys = Float64[]
    @inbounds for f in m.frontier
        f == inoc && continue
        if !is_fr[f]
            is_fr[f] = true
            push!(fr_xs, net.xs[f])
            push!(fr_ys, net.ys[f])
        end
    end

    d = fill(NaN, n_nodes)
    isempty(fr_xs) && return d

    @inbounds for u in 1:n_nodes
        is_active_node[u] || continue
        if is_fr[u]
            d[u] = 0.0
            continue
        end
        ux, uy = net.xs[u], net.ys[u]
        best_d2 = Inf
        for k in eachindex(fr_xs)
            dx = ux - fr_xs[k]
            dy = uy - fr_ys[k]
            d2 = dx * dx + dy * dy
            d2 < best_d2 && (best_d2 = d2)
        end
        d[u] = sqrt(best_d2)
    end
    return d
end

function measure_shells(m::FVModel; boundaries = SHELL_BOUNDARIES)
    net = m.net
    d = rim_distances(m)
    carry_thr = CARRY_Q0_FRAC * m.params.Q0
    maxD = max_active_D(m.D, m.active)
    thick_thr = THICK_REL * maxD

    # Pre-collect active positive-D edges with finite endpoint distances
    act_edges = Int[]
    @inbounds for e in eachindex(m.active)
        if m.active[e] && m.D[e] > 0.0 && isfinite(m.D[e])
            u, v = net.edges[e]
            (isfinite(d[u]) && isfinite(d[v])) && push!(act_edges, e)
        end
    end

    out = Dict{Float64,NamedTuple}()
    for b in boundaries
        qs_abs = Float64[]
        ds_val = Float64[]
        s_net = 0.0
        s_abs = 0.0
        sum_q2 = 0.0
        n_carry = 0
        n_thick = 0
        sum_dp_L = 0.0

        @inbounds for e in act_edges
            u, v = net.edges[e]
            du, dv = d[u], d[v]
            if du >= b && dv < b
                # u is inner (larger d), v is outer (smaller d); q[e] > 0 flows u -> v
                q_rim = m.q[e]
                dp_L = (m.p_node[u] - m.p_node[v]) / net.L[e]
            elseif dv >= b && du < b
                # v is inner (larger d), u is outer (smaller d); -q[e] > 0 flows v -> u
                q_rim = -m.q[e]
                dp_L = (m.p_node[v] - m.p_node[u]) / net.L[e]
            else
                continue
            end
            aq = abs(q_rim)
            de = Float64(m.D[e])
            push!(qs_abs, aq)
            push!(ds_val, de)
            s_net += q_rim
            s_abs += aq
            sum_q2 += aq * aq
            aq >= carry_thr && (n_carry += 1)
            (maxD > 0.0 && de >= thick_thr) && (n_thick += 1)
            sum_dp_L += dp_L
        end

        n_cross = length(qs_abs)
        recirc = (n_cross > 0 && s_net != 0.0) ? (s_abs / s_net) : NaN
        mean_q = n_cross > 0 ? (s_abs / n_cross) : NaN
        median_q = n_cross > 0 ? median(qs_abs) : NaN
        gini = gini_coefficient(qs_abs)
        n_part = (n_cross > 0 && sum_q2 > 0.0) ? ((s_abs * s_abs) / sum_q2) : NaN
        dp_per_L = n_cross > 0 ? (sum_dp_L / n_cross) : NaN

        d_med = n_cross > 0 ? median(ds_val) : NaN
        d_p90 = n_cross > 0 ? quantile(ds_val, 0.90) : NaN
        d_max = n_cross > 0 ? maximum(ds_val) : NaN

        out[b] = (
            b        = b,
            N_cross  = n_cross,
            S_abs    = s_abs,
            S_net    = s_net,
            recirc   = recirc,
            mean_q   = mean_q,
            median_q = median_q,
            gini     = gini,
            N_part   = n_part,
            N_carry  = n_carry,
            dp_per_L = dp_per_L,
            D_med    = d_med,
            D_p90    = d_p90,
            D_max    = d_max,
            N_thick  = n_thick,
        )
    end
    return out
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
    stop_reason = :r100
    shells = nothing
    r_mean_stop = NaN
    max_D_stop = NaN
    trunk_gap_stop = NaN

    while true
        status = fv_step!(m)

        cur_area = count(m.body)
        if cur_area > last_area
            last_area = cur_area
            last_growth_t = m.t
        end

        if m.t - last_frame_t >= FRAME_EVERY - FrontVein.TIME_EPS_FRAC * p.dt
            prof = front_radius_profile(m.body, layout.inoculum; angle_range = :full)
            last_frame_t = m.t
            if prof.mean >= R_STOP
                r_mean_stop = prof.mean
                max_D_stop = max_active_D(m.D, m.active)
                shells = measure_shells(m; boundaries = SHELL_BOUNDARIES)
                tr_rel = trunk_reach(m.net, m.D, m.active, m.body, m.net.inoc_node; rel = THICK_REL)
                trunk_gap_stop = tr_rel.gap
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

    return (
        seed        = p.seed,
        mode        = p.mode,
        stop_reason = stop_reason,
        final_t     = m.t,
        r_mean      = r_mean_stop,
        max_D       = max_D_stop,
        trunk_gap   = trunk_gap_stop,
        elapsed     = time() - t0,
        shells      = shells,
    )
end

# ── Aggregation and verdict evaluation ───────────────────────────────────────

function evaluate_shells(flux_runs, unif_runs)
    per_b = NamedTuple[]

    n_judged = 0
    n_parallel = 0
    n_conc = 0
    n_recirc = 0

    for b in SHELL_BOUNDARIES
        ext(runs, sym) = Float64[r.shells === nothing ? NaN : Float64(getfield(r.shells[b], sym)) for r in runs]

        f_ncross = ext(flux_runs, :N_cross);  u_ncross = ext(unif_runs, :N_cross)
        f_sabs   = ext(flux_runs, :S_abs);    u_sabs   = ext(unif_runs, :S_abs)
        f_snet   = ext(flux_runs, :S_net);    u_snet   = ext(unif_runs, :S_net)
        f_recirc = ext(flux_runs, :recirc);   u_recirc = ext(unif_runs, :recirc)
        f_meanq  = ext(flux_runs, :mean_q);   u_meanq  = ext(unif_runs, :mean_q)
        f_medq   = ext(flux_runs, :median_q); u_medq   = ext(unif_runs, :median_q)
        f_gini   = ext(flux_runs, :gini);     u_gini   = ext(unif_runs, :gini)
        f_npart  = ext(flux_runs, :N_part);   u_npart  = ext(unif_runs, :N_part)
        f_ncarry = ext(flux_runs, :N_carry);  u_ncarry = ext(unif_runs, :N_carry)
        f_dpL    = ext(flux_runs, :dp_per_L); u_dpL    = ext(unif_runs, :dp_per_L)

        mf_ncross = safe_median(f_ncross); mu_ncross = safe_median(u_ncross)
        mf_sabs   = safe_median(f_sabs);   mu_sabs   = safe_median(u_sabs)
        mf_snet   = safe_median(f_snet);   mu_snet   = safe_median(u_snet)
        mf_recirc = safe_median(f_recirc); mu_recirc = safe_median(u_recirc)
        mf_meanq  = safe_median(f_meanq);  mu_meanq  = safe_median(u_meanq)
        mf_medq   = safe_median(f_medq);   mu_medq   = safe_median(u_medq)
        mf_gini   = safe_median(f_gini);   mu_gini   = safe_median(u_gini)
        mf_npart  = safe_median(f_npart);  mu_npart  = safe_median(u_npart)
        mf_ncarry = safe_median(f_ncarry); mu_ncarry = safe_median(u_ncarry)
        mf_dpL    = safe_median(f_dpL);    mu_dpL    = safe_median(u_dpL)

        r_snet   = safe_ratio(mf_snet,   mu_snet)
        r_recirc = safe_ratio(mf_recirc, mu_recirc)
        r_meanq  = safe_ratio(mf_meanq,  mu_meanq)
        r_medq   = safe_ratio(mf_medq,   mu_medq)
        r_npart  = safe_ratio(mf_npart,  mu_npart)
        r_gini   = safe_ratio(mf_gini,   mu_gini)
        r_ncross = safe_ratio(mf_ncross, mu_ncross)
        r_ncarry = safe_ratio(mf_ncarry, mu_ncarry)
        r_dpL    = safe_ratio(mf_dpL,    mu_dpL)

        mw_npart = mann_whitney_test(f_npart, u_npart; tail = :right) # flux > uniform
        mw_gini  = mann_whitney_test(f_gini,  u_gini;  tail = :right) # flux > uniform

        judged = b >= JUDGE_MIN_B
        meets_par = isfinite(r_npart) && r_npart >= PARALLEL_MIN_NPART_RATIO &&
                    isfinite(r_snet) && (PARALLEL_SNET_RATIO_LO <= r_snet <= PARALLEL_SNET_RATIO_HI)
        meets_conc = isfinite(r_npart) && r_npart <= CONC_MAX_NPART_RATIO &&
                     isfinite(mf_gini) && isfinite(mu_gini) && mf_gini > mu_gini &&
                     isfinite(r_meanq) && (CONC_MEANQ_RATIO_LO <= r_meanq <= CONC_MEANQ_RATIO_HI) &&
                     isfinite(r_medq) && r_medq <= CONC_MAX_MEDIANQ_RATIO
        meets_rec = isfinite(mf_recirc) && mf_recirc > RECIRC_MIN_FLUX_RECIRC &&
                    isfinite(r_recirc) && r_recirc > RECIRC_MIN_RATIO

        if judged
            n_judged += 1
            meets_par  && (n_parallel += 1)
            meets_conc && (n_conc += 1)
            meets_rec  && (n_recirc += 1)
        end

        push!(per_b, (
            b = b, judged = judged,
            flux_N_cross = mf_ncross, unif_N_cross = mu_ncross, ratio_N_cross = r_ncross,
            flux_S_abs   = mf_sabs,   unif_S_abs   = mu_sabs,
            flux_S_net   = mf_snet,   unif_S_net   = mu_snet,   ratio_S_net   = r_snet,
            flux_recirc  = mf_recirc, unif_recirc  = mu_recirc, ratio_recirc  = r_recirc,
            flux_mean_q  = mf_meanq,  unif_mean_q  = mu_meanq,  ratio_mean_q  = r_meanq,
            flux_med_q   = mf_medq,   unif_med_q   = mu_medq,   ratio_med_q   = r_medq,
            flux_gini    = mf_gini,   unif_gini    = mu_gini,   ratio_gini    = r_gini,
            flux_N_part  = mf_npart,  unif_N_part  = mu_npart,  ratio_N_part  = r_npart,
            flux_N_carry = mf_ncarry, unif_N_carry = mu_ncarry, ratio_N_carry = r_ncarry,
            flux_dp_per_L = mf_dpL,   unif_dp_per_L = mu_dpL,   ratio_dp_per_L = r_dpL,
            mw_npart_U = mw_npart.U, mw_npart_p = mw_npart.p,
            mw_gini_U  = mw_gini.U,  mw_gini_p  = mw_gini.p,
            meets_parallel = meets_par, meets_conc = meets_conc, meets_recirc = meets_rec,
            per_seed = Dict(
                "flux_N_cross" => f_ncross, "unif_N_cross" => u_ncross,
                "flux_S_abs"   => f_sabs,   "unif_S_abs"   => u_sabs,
                "flux_S_net"   => f_snet,   "unif_S_net"   => u_snet,
                "flux_recirc"  => f_recirc, "unif_recirc"  => u_recirc,
                "flux_mean_q"  => f_meanq,  "unif_mean_q"  => u_meanq,
                "flux_med_q"   => f_medq,   "unif_med_q"   => u_medq,
                "flux_gini"    => f_gini,   "unif_gini"    => u_gini,
                "flux_N_part"  => f_npart,  "unif_N_part"  => u_npart,
                "flux_N_carry" => f_ncarry, "unif_N_carry" => u_ncarry,
                "flux_dp_per_L" => f_dpL,   "unif_dp_per_L" => u_dpL,
            ),
        ))
    end

    parallel_supported = n_parallel >= PARALLEL_MIN_BOUNDARIES
    conc_supported     = n_conc >= CONC_MIN_BOUNDARIES
    recirc_flagged     = n_recirc >= RECIRC_MIN_BOUNDARIES

    parallel_verdict = parallel_supported ? "SUPPORTED" : "NOT SUPPORTED"
    conc_verdict     = conc_supported ? "SUPPORTED" : "NOT SUPPORTED"
    recirc_verdict   = recirc_flagged ? "FLAGGED" : "NOT FLAGGED"
    primary_verdict  = if parallel_supported && !conc_supported
        "PARALLEL SUPPORTED"
    elseif conc_supported && !parallel_supported
        "CONCENTRATION SUPPORTED"
    else
        "MIXED / INCONCLUSIVE"
    end

    # S_net conservation ranges over all runs & all boundaries
    all_flux_snet = Float64[]
    all_unif_snet = Float64[]
    for row in per_b
        append!(all_flux_snet, finite_vals(row.per_seed["flux_S_net"]))
        append!(all_unif_snet, finite_vals(row.per_seed["unif_S_net"]))
    end
    flux_snet_range = isempty(all_flux_snet) ? (NaN, NaN) : (minimum(all_flux_snet), maximum(all_flux_snet))
    unif_snet_range = isempty(all_unif_snet) ? (NaN, NaN) : (minimum(all_unif_snet), maximum(all_unif_snet))

    return (
        per_boundary     = per_b,
        n_judged         = n_judged,
        n_parallel       = n_parallel,
        n_conc           = n_conc,
        n_recirc         = n_recirc,
        parallel_verdict = parallel_verdict,
        conc_verdict     = conc_verdict,
        recirc_verdict   = recirc_verdict,
        primary_verdict  = primary_verdict,
        flux_snet_range  = flux_snet_range,
        unif_snet_range  = unif_snet_range,
    )
end

# ── T084 Radial D profile evaluation ─────────────────────────────────────────

function _compute_run_t084(r, unif_med_npart::Dict{Float64,Float64})
    if r.shells === nothing
        return (
            seed = r.seed, mode = r.mode, max_D = r.max_D, trunk_gap = r.trunk_gap,
            slope = NaN, L = NaN, L_nonpos = true,
            bstar = NaN, bstar_unreached = true,
            R_band = NaN,
        )
    end

    # 1. Decay length L: OLS of ln(D_p90) vs b over b in {5, 10, 15, 20, 25, 30}
    bs = Float64[]
    lnd = Float64[]
    for b in T084_L_FIT_BOUNDARIES
        dp90 = r.shells[b].D_p90
        if isfinite(dp90) && dp90 > 0.0
            push!(bs, b)
            push!(lnd, log(dp90))
        end
    end
    slope = ols_slope(bs, lnd)
    L_nonpos = !(isfinite(slope) && slope > 0.0)
    L_val = L_nonpos ? Inf : (1.0 / slope)

    # 2. Threshold crossing b*: smallest b where D_p90 >= 0.1*maxD (linearly interpolated)
    thr = THICK_REL * r.max_D
    b_list = collect(SHELL_BOUNDARIES)
    y_list = Float64[r.shells[b].D_p90 for b in b_list]
    bstar = b_list[end]
    bstar_unreached = true
    if isfinite(thr) && thr > 0.0
        if isfinite(y_list[1]) && y_list[1] >= thr
            bstar = b_list[1]
            bstar_unreached = false
        else
            for i in 2:length(b_list)
                y0, y1 = y_list[i - 1], y_list[i]
                if isfinite(y1) && y1 >= thr
                    if isfinite(y0) && y1 > y0
                        frac = (thr - y0) / (y1 - y0)
                        bstar = b_list[i - 1] + frac * (b_list[i] - b_list[i - 1])
                    else
                        bstar = b_list[i]
                    end
                    bstar_unreached = false
                    break
                end
            end
        end
    end

    # 3. R_band: median over b in {10, 15, ..., 45} of run's N_part / median uniform N_part
    r_ratios = Float64[
        safe_ratio(Float64(r.shells[b].N_part), unif_med_npart[b])
        for b in T084_R_BAND_BOUNDARIES
    ]
    R_band = safe_median(r_ratios)

    return (
        seed = r.seed, mode = r.mode, max_D = r.max_D, trunk_gap = r.trunk_gap,
        slope = slope, L = L_val, L_nonpos = L_nonpos,
        bstar = bstar, bstar_unreached = bstar_unreached,
        R_band = R_band,
    )
end

function evaluate_t084(flux_runs, unif_runs, t083_res)
    unif_med_npart = Dict{Float64,Float64}(r.b => r.unif_N_part for r in t083_res.per_boundary)

    per_b = NamedTuple[]
    for b in SHELL_BOUNDARIES
        ext(runs, sym) = Float64[r.shells === nothing ? NaN : Float64(getfield(r.shells[b], sym)) for r in runs]
        f_dmed = ext(flux_runs, :D_med);   u_dmed = ext(unif_runs, :D_med)
        f_dp90 = ext(flux_runs, :D_p90);   u_dp90 = ext(unif_runs, :D_p90)
        f_dmax = ext(flux_runs, :D_max);   u_dmax = ext(unif_runs, :D_max)
        f_nthk = ext(flux_runs, :N_thick); u_nthk = ext(unif_runs, :N_thick)

        push!(per_b, (
            b = b,
            flux_D_med = safe_median(f_dmed), unif_D_med = safe_median(u_dmed),
            flux_D_p90 = safe_median(f_dp90), unif_D_p90 = safe_median(u_dp90),
            flux_D_max = safe_median(f_dmax), unif_D_max = safe_median(u_dmax),
            flux_N_thick = safe_median(f_nthk), unif_N_thick = safe_median(u_nthk),
            per_seed = Dict(
                "flux_D_med" => f_dmed, "unif_D_med" => u_dmed,
                "flux_D_p90" => f_dp90, "unif_D_p90" => u_dp90,
                "flux_D_max" => f_dmax, "unif_D_max" => u_dmax,
                "flux_N_thick" => f_nthk, "unif_N_thick" => u_nthk,
            ),
        ))
    end

    flux_per_run = [_compute_run_t084(r, unif_med_npart) for r in flux_runs]
    unif_per_run = [_compute_run_t084(r, unif_med_npart) for r in unif_runs]

    L_flux     = median_keep_inf([r.L for r in flux_per_run])
    L_unif     = median_keep_inf([r.L for r in unif_per_run])
    bstar_flux = safe_median([r.bstar for r in flux_per_run])
    bstar_unif = safe_median([r.bstar for r in unif_per_run])
    db_obs     = bstar_flux - bstar_unif
    R_med      = safe_median([r.R_band for r in flux_per_run])
    db_pred    = if isfinite(L_unif) && isfinite(R_med) && R_med > 0.0
        L_unif * T084_MU * log(R_med)
    elseif L_unif == Inf && isfinite(R_med) && R_med > 1.0
        Inf
    else
        NaN
    end

    gap_flux   = safe_median([r.trunk_gap for r in flux_per_run])
    gap_unif   = safe_median([r.trunk_gap for r in unif_per_run])
    dgap_obs   = gap_flux - gap_unif

    verdict = if !isfinite(db_obs) || db_obs <= T084_MIN_DB_OBS_CELLS
        "METRIC MISMATCH"
    elseif isfinite(db_pred) && db_pred >= T084_SUFF_PRED_FRAC * db_obs && L_unif >= T084_SUFF_MIN_L_UNIF
        "SPREADING SUFFICIENT"
    elseif (isfinite(db_pred) && db_pred <= T084_INSUFF_PRED_FRAC * db_obs) || (isfinite(L_unif) && L_unif <= T084_INSUFF_MAX_L_UNIF)
        "SPREADING INSUFFICIENT"
    else
        "INCONCLUSIVE"
    end

    return (
        per_boundary          = per_b,
        flux_per_run          = flux_per_run,
        unif_per_run          = unif_per_run,
        L_flux                = L_flux,
        L_unif                = L_unif,
        bstar_flux            = bstar_flux,
        bstar_unif            = bstar_unif,
        db_obs                = db_obs,
        R_med                 = R_med,
        db_pred               = db_pred,
        gap_flux              = gap_flux,
        gap_unif              = gap_unif,
        dgap_obs              = dgap_obs,
        n_flux_L_nonpos       = count(r -> r.L_nonpos, flux_per_run),
        n_unif_L_nonpos       = count(r -> r.L_nonpos, unif_per_run),
        n_flux_bstar_unreach  = count(r -> r.bstar_unreached, flux_per_run),
        n_unif_bstar_unreach  = count(r -> r.bstar_unreached, unif_per_run),
        verdict               = verdict,
    )
end

# ── T084b Trunk-based radial test ────────────────────────────────────────────

function _compute_run_t084b(r, unif_med_npart::Dict{Float64,Float64})
    if r.shells === nothing
        return (
            seed = r.seed, mode = r.mode, max_D = r.max_D, trunk_gap = r.trunk_gap,
            bT = NaN, bT_unreached = true,
            slope_T = NaN, LT = NaN, LT_nonpos = true,
            R_T = NaN,
        )
    end

    # bT: smallest b >= 10 where D_max(b) >= 0.1*maxD, linearly interpolated from previous boundary
    thr = THICK_REL * r.max_D
    b_list = collect(SHELL_BOUNDARIES)
    y_list = Float64[r.shells[b].D_max for b in b_list]
    bT = b_list[end]
    bT_unreached = true
    if isfinite(thr) && thr > 0.0
        for i in eachindex(b_list)
            b_list[i] >= T084B_BT_MIN_B || continue
            y1 = y_list[i]
            if isfinite(y1) && y1 >= thr
                if i > 1
                    y0 = y_list[i - 1]
                    if isfinite(y0) && y0 < thr && y1 > y0
                        frac = (thr - y0) / (y1 - y0)
                        bT = b_list[i - 1] + frac * (b_list[i] - b_list[i - 1])
                    else
                        bT = b_list[i]
                    end
                else
                    bT = b_list[i]
                end
                bT_unreached = false
                break
            end
        end
    end

    # LT: 1 / slope of OLS fit of ln(D_max) vs b over b in {15, 20, 25, 30, 35, 40, 45}
    bs = Float64[]
    lnd = Float64[]
    for b in T084B_LT_FIT_BOUNDARIES
        dm = r.shells[b].D_max
        if isfinite(dm) && dm > 0.0
            push!(bs, b)
            push!(lnd, log(dm))
        end
    end
    slope_T = ols_slope(bs, lnd)
    LT_nonpos = !(isfinite(slope_T) && slope_T > 0.0)
    LT_val = LT_nonpos ? Inf : (1.0 / slope_T)

    # R_T: median over b in {25, 30, 35, 40} of run N_part / median uniform N_part(b)
    rt_ratios = Float64[
        safe_ratio(Float64(r.shells[b].N_part), unif_med_npart[b])
        for b in T084B_RT_BOUNDARIES
    ]
    R_T = safe_median(rt_ratios)

    return (
        seed = r.seed, mode = r.mode, max_D = r.max_D, trunk_gap = r.trunk_gap,
        bT = bT, bT_unreached = bT_unreached,
        slope_T = slope_T, LT = LT_val, LT_nonpos = LT_nonpos,
        R_T = R_T,
    )
end

function evaluate_t084b(flux_runs, unif_runs, t083_res, t084_res)
    unif_med_npart = Dict{Float64,Float64}(r.b => r.unif_N_part for r in t083_res.per_boundary)
    t083_by_b = Dict{Float64,NamedTuple}(r.b => r for r in t083_res.per_boundary)
    t084_by_b = Dict{Float64,NamedTuple}(r.b => r for r in t084_res.per_boundary)

    flux_per_run = [_compute_run_t084b(r, unif_med_npart) for r in flux_runs]
    unif_per_run = [_compute_run_t084b(r, unif_med_npart) for r in unif_runs]

    bT_flux   = safe_median([r.bT for r in flux_per_run])
    bT_unif   = safe_median([r.bT for r in unif_per_run])
    dbT_obs   = bT_flux - bT_unif
    LT_flux   = median_keep_inf([r.LT for r in flux_per_run])
    LT_unif   = median_keep_inf([r.LT for r in unif_per_run])
    R_T_flux  = safe_median([r.R_T for r in flux_per_run])
    maxD_flux = safe_median([r.max_D for r in flux_per_run])
    maxD_unif = safe_median([r.max_D for r in unif_per_run])

    spread_term = (isfinite(LT_unif) && isfinite(R_T_flux) && R_T_flux > 0.0) ?
        (LT_unif * T084B_MU * log(R_T_flux)) : NaN
    maxd_term = (isfinite(LT_unif) && isfinite(maxD_flux) && isfinite(maxD_unif) && maxD_flux > 0.0 && maxD_unif > 0.0) ?
        (LT_unif * log(maxD_flux / maxD_unif)) : NaN
    dbT_pred = (isfinite(spread_term) && isfinite(maxd_term)) ? (spread_term + maxd_term) :
        (LT_unif == Inf ? Inf : NaN)
    pred_obs_ratio = safe_ratio(dbT_pred, dbT_obs)

    verdict = if !isfinite(dbT_obs) || dbT_obs < T084B_MIN_DBT_OBS_CELLS
        "NO RADIAL GAP"
    elseif isfinite(pred_obs_ratio) && (T084B_SUFF_RATIO_LO <= pred_obs_ratio <= T084B_SUFF_RATIO_HI)
        "SPREADING SUFFICIENT"
    elseif isfinite(pred_obs_ratio) && pred_obs_ratio <= T084B_INSUFF_RATIO_MAX
        "SPREADING INSUFFICIENT"
    else
        "INCONCLUSIVE"
    end

    # Per-ring comparison for b >= 10: D_max ratio vs R(b)^(-1.3)
    per_ring = NamedTuple[]
    for b in SHELL_BOUNDARIES
        b >= T084B_BT_MIN_B || continue
        r83 = t083_by_b[b]
        r84 = t084_by_b[b]
        dmax_ratio = safe_ratio(r84.flux_D_max, r84.unif_D_max)
        r_b = r83.ratio_N_part
        r_pred = (isfinite(r_b) && r_b > 0.0) ? (r_b^(-T084B_MU)) : NaN
        push!(per_ring, (
            b          = b,
            flux_D_max = r84.flux_D_max,
            unif_D_max = r84.unif_D_max,
            D_max_ratio = dmax_ratio,
            R_b        = r_b,
            R_pred     = r_pred,
        ))
    end

    return (
        flux_per_run       = flux_per_run,
        unif_per_run       = unif_per_run,
        bT_flux            = bT_flux,
        bT_unif            = bT_unif,
        dbT_obs            = dbT_obs,
        LT_flux            = LT_flux,
        LT_unif            = LT_unif,
        R_T_flux           = R_T_flux,
        maxD_flux          = maxD_flux,
        maxD_unif          = maxD_unif,
        spread_term        = spread_term,
        maxd_term          = maxd_term,
        dbT_pred           = dbT_pred,
        pred_obs_ratio     = pred_obs_ratio,
        n_flux_bT_unreach  = count(r -> r.bT_unreached, flux_per_run),
        n_unif_bT_unreach  = count(r -> r.bT_unreached, unif_per_run),
        n_flux_LT_nonpos   = count(r -> r.LT_nonpos, flux_per_run),
        n_unif_LT_nonpos   = count(r -> r.LT_nonpos, unif_per_run),
        per_ring           = per_ring,
        verdict            = verdict,
    )
end

# ── T085 r-sweep comparison ──────────────────────────────────────────────────

function _largest_contiguous_band(bs::Vector{Float64}, ratios::Vector{Float64})
    best_lo = 0
    best_hi = -1
    cur_lo = 0
    for i in eachindex(bs)
        if bs[i] >= T085_BAND_MIN_B && isfinite(ratios[i]) && ratios[i] >= T085_BAND_MIN_RATIO
            if cur_lo == 0
                cur_lo = i
            end
            if (i - cur_lo + 1) > (best_hi - best_lo + 1)
                best_lo = cur_lo
                best_hi = i
            end
        else
            cur_lo = 0
        end
    end
    if best_lo == 0
        return (lower = NaN, upper = NaN, count = 0, boundaries = Float64[])
    end
    return (
        lower      = bs[best_lo],
        upper      = bs[best_hi],
        count      = best_hi - best_lo + 1,
        boundaries = bs[best_lo:best_hi],
    )
end

function evaluate_t085(vein_decay::Float64, flux_runs, unif_runs, t083_res, t084_res, t084b_res)
    base_path = resolve_project_path(T085_BASELINE_JSON)
    isfile(base_path) || error("T085 baseline JSON not found at $base_path")
    base = JSON3.read(read(base_path, String))

    base_bs = Float64[Float64(row.b) for row in base.boundaries]
    base_rs = Float64[row.ratio_N_part === nothing ? NaN : Float64(row.ratio_N_part) for row in base.boundaries]
    band_base = _largest_contiguous_band(base_bs, base_rs)

    cur_bs = Float64[r.b for r in t083_res.per_boundary]
    cur_rs = Float64[r.ratio_N_part for r in t083_res.per_boundary]
    band_cur = _largest_contiguous_band(cur_bs, cur_rs)

    base_gap_flux = Float64(base.t084.medians.gap_flux)
    base_gap_unif = Float64(base.t084.medians.gap_unif)
    cur_gap_flux  = t084_res.gap_flux
    cur_gap_unif  = t084_res.gap_unif
    gap_ratio_flux = safe_ratio(cur_gap_flux, base_gap_flux)
    gap_ratio_unif = safe_ratio(cur_gap_unif, base_gap_unif)

    pred_verdict = if isfinite(band_cur.upper) && isfinite(band_cur.lower) &&
                      band_cur.upper >= T085_CONF_MIN_UPPER &&
                      band_cur.lower >= T085_CONF_MIN_LOWER &&
                      isfinite(gap_ratio_flux) && gap_ratio_flux >= T085_CONF_MIN_GAP_RATIO
        "PREDICTION CONFIRMED"
    elseif (!isfinite(band_cur.upper) || band_cur.upper <= T085_REF_MAX_UPPER) &&
           isfinite(gap_ratio_flux) && gap_ratio_flux <= T085_REF_MAX_GAP_RATIO
        "PREDICTION REFUTED"
    else
        "PARTIAL"
    end

    base_dbT_obs = Float64(base.t084b.medians.dbT_obs)
    cur_dbT_obs  = t084b_res.dbT_obs
    dbt_shift    = cur_dbT_obs - base_dbT_obs
    lever_verdict = (isfinite(dbt_shift) && abs(dbt_shift) >= T085_LEVER_MIN_SHIFT) ?
        "LEVER YES" : "LEVER NO"

    flux_non_r100 = [(r.seed, r.stop_reason, r.final_t, r.r_mean) for r in flux_runs if r.stop_reason != :r100]
    unif_non_r100 = [(r.seed, r.stop_reason, r.final_t, r.r_mean) for r in unif_runs if r.stop_reason != :r100]

    return (
        vein_decay     = vein_decay,
        baseline_r     = DEFAULT_VEIN_DECAY,
        baseline_path  = base_path,
        band_base      = band_base,
        band_cur       = band_cur,
        base_gap_flux  = base_gap_flux,
        base_gap_unif  = base_gap_unif,
        cur_gap_flux   = cur_gap_flux,
        cur_gap_unif   = cur_gap_unif,
        gap_ratio_flux = gap_ratio_flux,
        gap_ratio_unif = gap_ratio_unif,
        base_dbT_obs   = base_dbT_obs,
        cur_dbT_obs    = cur_dbT_obs,
        dbt_shift      = dbt_shift,
        pred_verdict   = pred_verdict,
        lever_verdict  = lever_verdict,
        flux_non_r100  = flux_non_r100,
        unif_non_r100  = unif_non_r100,
    )
end

# ── Report writers ───────────────────────────────────────────────────────────

function write_markdown_report(md_path::String, first_seed::Int, n_seeds::Int, vein_decay::Float64, wall_s::Float64, res, t084, t084b, t085)
    last_seed = first_seed + n_seeds - 1
    b25 = first(r for r in res.per_boundary if r.b == 2.5)
    open(md_path, "w") do io
        println(io, "# FrontVein Shell Diagnostic Report (Task 083)")
        println(io)
        r_note = vein_decay == DEFAULT_VEIN_DECAY ? "" : ", `r = $(vein_decay)`"
        println(io, "- **Layout:** centre (`300 × 300`, default `FrontVeinParams`, `fill = $(DEFAULT_FILL)`, `Q0 = 1.0`$(r_note), stop at `r̄ ≥ $(R_STOP)`)")
        println(io, "- **Seeds:** $(first_seed)–$(last_seed) (`$(2 * n_seeds)` total runs: `flux`, `uniform`)")
        println(io, "- **Wall-clock time:** $(round(wall_s; digits = 1)) s")
        println(io, "- **Shell boundaries:** `$(collect(SHELL_BOUNDARIES))` cells from nearest frontier node (judged on the `$(res.n_judged)` boundaries `b ≥ $(JUDGE_MIN_B)`)")
        println(io)
        println(io, "## Declared Criteria")
        println(io)
        println(io, "Per-boundary medians over the $n_seeds seeds; ratio = `median(flux) / median(uniform)`; judged on the $(res.n_judged) boundaries `b ≥ $(JUDGE_MIN_B)`:")
        println(io, "- **PARALLEL SUPPORTED** if, at ≥ $(PARALLEL_MIN_BOUNDARIES) of $(res.n_judged) boundaries, `N_part ratio ≥ $(PARALLEL_MIN_NPART_RATIO)` AND `S_net ratio ∈ [$(PARALLEL_SNET_RATIO_LO), $(PARALLEL_SNET_RATIO_HI)]`.")
        println(io, "- **CONCENTRATION SUPPORTED** if, at ≥ $(CONC_MIN_BOUNDARIES) of $(res.n_judged) boundaries, ALL hold: `N_part ratio ≤ $(CONC_MAX_NPART_RATIO)`, `gini(flux) > gini(uniform)`, `mean_q ratio ∈ [$(CONC_MEANQ_RATIO_LO), $(CONC_MEANQ_RATIO_HI)]`, and `median_q ratio ≤ $(CONC_MAX_MEDIANQ_RATIO)`.")
        println(io, "- **RECIRCULATION FLAGGED** if, at ≥ $(RECIRC_MIN_BOUNDARIES) of $(res.n_judged) boundaries, `median(flux recirc) > $(RECIRC_MIN_FLUX_RECIRC)` AND `recirc ratio > $(RECIRC_MIN_RATIO)`.")
        println(io, "- If neither PARALLEL nor CONCENTRATION is supported: **MIXED / INCONCLUSIVE**.")
        println(io)
        println(io, "## Verdicts")
        println(io)
        println(io, "- **Primary verdict:** **$(res.primary_verdict)**")
        println(io, "- **PARALLEL:** **$(res.parallel_verdict)** (`$(res.n_parallel)/$(res.n_judged)` boundaries met)")
        println(io, "- **CONCENTRATION:** **$(res.conc_verdict)** (`$(res.n_conc)/$(res.n_judged)` boundaries met)")
        println(io, "- **RECIRCULATION:** **$(res.recirc_verdict)** (`$(res.n_recirc)/$(res.n_judged)` boundaries met)")
        println(io)
        println(io, "## Conservation Check (`S_net`) and Near-Rim Pressure Gradient (`b = 2.5`)")
        println(io)
        println(io, "- **Flux `S_net` range across all seeds and boundaries:** `[$(fmt_f(res.flux_snet_range[1]; digits = 6)), $(fmt_f(res.flux_snet_range[2]; digits = 6))]` (expected `Q0 = 1.0`)")
        println(io, "- **Uniform `S_net` range across all seeds and boundaries:** `[$(fmt_f(res.unif_snet_range[1]; digits = 6)), $(fmt_f(res.unif_snet_range[2]; digits = 6))]` (expected `Q0 = 1.0`)")
        println(io, "- **Pressure gradient `dp_per_L` at `b = 2.5` (medians):** flux = `$(fmt_f(b25.flux_dp_per_L; digits = 6))`, uniform = `$(fmt_f(b25.unif_dp_per_L; digits = 6))` (ratio = `$(fmt_f(b25.ratio_dp_per_L))`)")
        println(io)
        println(io, "## Per-Boundary Medians, Ratios, and Mann–Whitney p-values")
        println(io)
        println(io, "### Flow Distribution (`N_part`, `gini`, `mean_q`, `median_q`, `recirc`)")
        println(io)
        println(io, "| b | Flux N_part | Unif N_part | N_part ratio | p (N_part F>U) | Flux gini | Unif gini | p (gini F>U) | Flux mean_q | Unif mean_q | mean_q ratio | Flux med_q | Unif med_q | med_q ratio | Flux recirc | Unif recirc | recirc ratio |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in res.per_boundary
            blbl = r.b == floor(r.b) ? string(Int(r.b)) : string(r.b)
            println(io, "| $blbl | $(fmt_f(r.flux_N_part; digits = 2)) | $(fmt_f(r.unif_N_part; digits = 2)) | $(fmt_f(r.ratio_N_part; digits = 3)) | $(fmt_p(r.mw_npart_p)) | $(fmt_f(r.flux_gini; digits = 4)) | $(fmt_f(r.unif_gini; digits = 4)) | $(fmt_p(r.mw_gini_p)) | $(fmt_f(r.flux_mean_q; digits = 6)) | $(fmt_f(r.unif_mean_q; digits = 6)) | $(fmt_f(r.ratio_mean_q; digits = 3)) | $(fmt_f(r.flux_med_q; digits = 6)) | $(fmt_f(r.unif_med_q; digits = 6)) | $(fmt_f(r.ratio_med_q; digits = 3)) | $(fmt_f(r.flux_recirc; digits = 4)) | $(fmt_f(r.unif_recirc; digits = 4)) | $(fmt_f(r.ratio_recirc; digits = 3)) |")
        end
        println(io)
        println(io, "### Shell Counts, Conservation (`S_net`, `S_abs`), and Pressure Gradient (`dp_per_L`)")
        println(io)
        println(io, "| b | Flux N_cross | Unif N_cross | Flux N_carry | Unif N_carry | Flux S_net | Unif S_net | S_net ratio | Flux S_abs | Unif S_abs | Flux dp_per_L | Unif dp_per_L |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in res.per_boundary
            blbl = r.b == floor(r.b) ? string(Int(r.b)) : string(r.b)
            println(io, "| $blbl | $(fmt_f(r.flux_N_cross; digits = 1)) | $(fmt_f(r.unif_N_cross; digits = 1)) | $(fmt_f(r.flux_N_carry; digits = 1)) | $(fmt_f(r.unif_N_carry; digits = 1)) | $(fmt_f(r.flux_S_net; digits = 6)) | $(fmt_f(r.unif_S_net; digits = 6)) | $(fmt_f(r.ratio_S_net; digits = 4)) | $(fmt_f(r.flux_S_abs; digits = 4)) | $(fmt_f(r.unif_S_abs; digits = 4)) | $(fmt_f(r.flux_dp_per_L; digits = 6)) | $(fmt_f(r.unif_dp_per_L; digits = 6)) |")
        end

        # ── T084 Radial D profile ──
        println(io)
        println(io, "## T084 Radial D profile")
        println(io)
        println(io, "### Declared Criteria")
        println(io)
        println(io, "- Per run: `L = 1 / slope` from OLS fit of `ln(D_p90)` vs `b` over `b ∈ $(collect(T084_L_FIT_BOUNDARIES))` (`L = Inf` if slope ≤ 0); `b*` = smallest `b` where `D_p90 ≥ 0.1·maxD` (linearly interpolated, `60` if unreached); `R_band` = median over `b ∈ $(collect(T084_R_BAND_BOUNDARIES))` of `run N_part / median uniform N_part(b)`.")
        println(io, "- Across seeds (medians): `Δb_obs = bstar_flux − bstar_unif`, `R_med = median(flux R_band)`, `Δb_pred = L_unif · $(T084_MU) · ln(R_med)`.")
        println(io, "- **METRIC MISMATCH** if `Δb_obs ≤ $(T084_MIN_DB_OBS_CELLS)` cells (report both `Δb_obs` and `Δgap_obs`).")
        println(io, "- **SPREADING SUFFICIENT** if `Δb_pred ≥ $(T084_SUFF_PRED_FRAC) · Δb_obs` AND `L_unif ≥ $(T084_SUFF_MIN_L_UNIF)` cells.")
        println(io, "- **SPREADING INSUFFICIENT** if `Δb_pred ≤ $(T084_INSUFF_PRED_FRAC) · Δb_obs` OR `L_unif ≤ $(T084_INSUFF_MAX_L_UNIF)` cells.")
        println(io, "- Otherwise **INCONCLUSIVE**.")
        println(io)
        println(io, "### Per-Boundary Conductance Profile (`D_med`, `D_p90`, `D_max`, `N_thick`)")
        println(io)
        println(io, "| b | Flux D_med | Unif D_med | Flux D_p90 | Unif D_p90 | Flux D_max | Unif D_max | Flux N_thick | Unif N_thick |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for r in t084.per_boundary
            blbl = r.b == floor(r.b) ? string(Int(r.b)) : string(r.b)
            println(io, "| $blbl | $(fmt_f(r.flux_D_med; digits = 5)) | $(fmt_f(r.unif_D_med; digits = 5)) | $(fmt_f(r.flux_D_p90; digits = 5)) | $(fmt_f(r.unif_D_p90; digits = 5)) | $(fmt_f(r.flux_D_max; digits = 4)) | $(fmt_f(r.unif_D_max; digits = 4)) | $(fmt_f(r.flux_N_thick; digits = 1)) | $(fmt_f(r.unif_N_thick; digits = 1)) |")
        end
        println(io)
        println(io, "### Per-Run Summary (`L`, `b*`, `R_band`, `trunk_gap`)")
        println(io)
        println(io, "| Seed | Mode | maxD | L (cells) | b* (cells) | b* unreached | R_band | trunk_gap (cells) |")
        println(io, "|---|---|---|---|---|---|---|---|")
        for k in 1:n_seeds
            rf = t084.flux_per_run[k]
            ru = t084.unif_per_run[k]
            println(io, "| $(rf.seed) | flux | $(fmt_f(rf.max_D; digits = 4)) | $(fmt_f_inf(rf.L; digits = 2)) | $(fmt_f(rf.bstar; digits = 2)) | $(rf.bstar_unreached) | $(fmt_f(rf.R_band; digits = 3)) | $(fmt_f(rf.trunk_gap; digits = 2)) |")
            println(io, "| $(ru.seed) | uniform | $(fmt_f(ru.max_D; digits = 4)) | $(fmt_f_inf(ru.L; digits = 2)) | $(fmt_f(ru.bstar; digits = 2)) | $(ru.bstar_unreached) | $(fmt_f(ru.R_band; digits = 3)) | $(fmt_f(ru.trunk_gap; digits = 2)) |")
        end
        println(io)
        println(io, "### Medians and Verdict")
        println(io)
        println(io, "- **Decay length `L` (medians):** `L_flux = $(fmt_f_inf(t084.L_flux; digits = 2))` cells (`$(t084.n_flux_L_nonpos)/$n_seeds` non-positive slope), `L_unif = $(fmt_f_inf(t084.L_unif; digits = 2))` cells (`$(t084.n_unif_L_nonpos)/$n_seeds` non-positive slope)")
        println(io, "- **Threshold crossing `b*` (medians):** `bstar_flux = $(fmt_f(t084.bstar_flux; digits = 2))` cells (`$(t084.n_flux_bstar_unreach)/$n_seeds` unreached), `bstar_unif = $(fmt_f(t084.bstar_unif; digits = 2))` cells (`$(t084.n_unif_bstar_unreach)/$n_seeds` unreached) → **`Δb_obs = $(fmt_f(t084.db_obs; digits = 2))` cells**")
        println(io, "- **Cross-check `trunk_reach` (`rel = 0.1`) gap (medians):** flux = `$(fmt_f(t084.gap_flux; digits = 2))`, uniform = `$(fmt_f(t084.gap_unif; digits = 2))` → **`Δgap_obs = $(fmt_f(t084.dgap_obs; digits = 2))` cells**")
        println(io, "- **Spreading prediction:** `R_med = $(fmt_f(t084.R_med; digits = 4))`, `Δb_pred = L_unif · $(T084_MU) · ln(R_med) = $(fmt_f_inf(t084.db_pred; digits = 2))` cells (ratio `Δb_pred / Δb_obs = $(fmt_f(safe_ratio(t084.db_pred, t084.db_obs); digits = 3))`)")
        println(io, "- **T084 Verdict:** **$(t084.verdict)**")

        # ── T084b Trunk radial test ──
        println(io)
        println(io, "## T084b Trunk radial test")
        println(io)
        println(io, "### Declared Criteria")
        println(io)
        println(io, "- Per run: `bT` = smallest `b ≥ $(Int(T084B_BT_MIN_B))` where `D_max(b) ≥ 0.1·maxD` (linearly interpolated from the previous boundary; `60` if unreached); `LT = 1 / slope` from OLS fit of `ln(D_max)` vs `b` over `b ∈ $(collect(T084B_LT_FIT_BOUNDARIES))` (`Inf` if slope ≤ 0); `R_T` = median over `b ∈ $(collect(T084B_RT_BOUNDARIES))` of `run N_part / median uniform N_part(b)`.")
        println(io, "- Across seeds (medians): `ΔbT_obs = median(bT_flux) − median(bT_unif)`, `ΔbT_pred = LT_unif · $(T084B_MU) · ln(median R_T,flux) + LT_unif · ln(median maxD_flux / median maxD_unif)`.")
        println(io, "- **SPREADING SUFFICIENT** if `$(T084B_SUFF_RATIO_LO) ≤ ΔbT_pred / ΔbT_obs ≤ $(T084B_SUFF_RATIO_HI)` AND `ΔbT_obs ≥ $(T084B_MIN_DBT_OBS_CELLS)` cells.")
        println(io, "- **SPREADING INSUFFICIENT** if `ΔbT_pred / ΔbT_obs ≤ $(T084B_INSUFF_RATIO_MAX)` AND `ΔbT_obs ≥ $(T084B_MIN_DBT_OBS_CELLS)` cells.")
        println(io, "- **NO RADIAL GAP** if `ΔbT_obs < $(T084B_MIN_DBT_OBS_CELLS)` cells.")
        println(io, "- Otherwise **INCONCLUSIVE**.")
        println(io)
        println(io, "### Per-Run Summary (`bT`, `LT`, `R_T`, `maxD`)")
        println(io)
        println(io, "| Seed | Mode | maxD | bT (cells) | bT unreached | LT (cells) | LT non-pos | R_T | trunk_gap (cells) |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for k in 1:n_seeds
            rf = t084b.flux_per_run[k]
            ru = t084b.unif_per_run[k]
            println(io, "| $(rf.seed) | flux | $(fmt_f(rf.max_D; digits = 4)) | $(fmt_f(rf.bT; digits = 2)) | $(rf.bT_unreached) | $(fmt_f_inf(rf.LT; digits = 2)) | $(rf.LT_nonpos) | $(fmt_f(rf.R_T; digits = 3)) | $(fmt_f(rf.trunk_gap; digits = 2)) |")
            println(io, "| $(ru.seed) | uniform | $(fmt_f(ru.max_D; digits = 4)) | $(fmt_f(ru.bT; digits = 2)) | $(ru.bT_unreached) | $(fmt_f_inf(ru.LT; digits = 2)) | $(ru.LT_nonpos) | $(fmt_f(ru.R_T; digits = 3)) | $(fmt_f(ru.trunk_gap; digits = 2)) |")
        end
        println(io)
        println(io, "### Medians and Verdict")
        println(io)
        println(io, "- **Radial crossing `bT` (medians):** `bT_flux = $(fmt_f(t084b.bT_flux; digits = 2))` cells (`$(t084b.n_flux_bT_unreach)/$n_seeds` unreached), `bT_unif = $(fmt_f(t084b.bT_unif; digits = 2))` cells (`$(t084b.n_unif_bT_unreach)/$n_seeds` unreached) → **`ΔbT_obs = $(fmt_f(t084b.dbT_obs; digits = 2))` cells**")
        println(io, "- **Growth length `LT` (medians):** `LT_flux = $(fmt_f_inf(t084b.LT_flux; digits = 2))` cells (`$(t084b.n_flux_LT_nonpos)/$n_seeds` non-positive), `LT_unif = $(fmt_f_inf(t084b.LT_unif; digits = 2))` cells (`$(t084b.n_unif_LT_nonpos)/$n_seeds` non-positive)")
        println(io, "- **Band ratio & `maxD` medians:** `R_T,flux = $(fmt_f(t084b.R_T_flux; digits = 4))`, `maxD_flux = $(fmt_f(t084b.maxD_flux; digits = 4))`, `maxD_unif = $(fmt_f(t084b.maxD_unif; digits = 4))`")
        println(io, "- **Predicted shift:** `ΔbT_pred = $(fmt_f_inf(t084b.spread_term; digits = 2)) (spreading) + $(fmt_f_inf(t084b.maxd_term; digits = 2)) (maxD ratio) = $(fmt_f_inf(t084b.dbT_pred; digits = 2))` cells")
        println(io, "- **Prediction / observation ratio:** `ΔbT_pred / ΔbT_obs = $(fmt_f(t084b.pred_obs_ratio; digits = 3))`")
        println(io, "- **T084b Verdict:** **$(t084b.verdict)**")
        println(io)
        println(io, "### Per-Ring `D_max` Ratio vs `R(b)^(-1.3)` (`b ≥ 10`)")
        println(io)
        println(io, "| b | Flux D_max | Unif D_max | D_max ratio (F/U) | R(b) = N_part ratio | Predicted R(b)^(-1.3) |")
        println(io, "|---|---|---|---|---|---|")
        for row in t084b.per_ring
            blbl = row.b == floor(row.b) ? string(Int(row.b)) : string(row.b)
            println(io, "| $blbl | $(fmt_f(row.flux_D_max; digits = 4)) | $(fmt_f(row.unif_D_max; digits = 4)) | $(fmt_f(row.D_max_ratio; digits = 3)) | $(fmt_f(row.R_b; digits = 3)) | $(fmt_f(row.R_pred; digits = 3)) |")
        end

        if t085 !== nothing
            println(io)
            println(io, "## T085 r-sweep comparison")
            println(io)
            println(io, "### Declared Criteria")
            println(io)
            println(io, "- Baseline (`r = $(t085.baseline_r)`, seeds 1–8) loaded from `$(T085_BASELINE_JSON)`.")
            println(io, "- **Band:** largest contiguous set of boundaries `b ≥ $(Int(T085_BAND_MIN_B))` with median `N_part ratio ≥ $(T085_BAND_MIN_RATIO)`.")
            println(io, "- **Gap ratios:** `gap_ratio_flux = median flux trunk_gap(r=$(t085.vein_decay)) / median flux trunk_gap(r=$(t085.baseline_r))`; `gap_ratio_unif` defined identically.")
            println(io, "- **PREDICTION CONFIRMED** if band upper edge ≥ `$(Int(T085_CONF_MIN_UPPER))` AND band lower edge ≥ `$(Int(T085_CONF_MIN_LOWER))` AND `gap_ratio_flux ≥ $(T085_CONF_MIN_GAP_RATIO)`.")
            println(io, "- **PREDICTION REFUTED** if band upper edge ≤ `$(Int(T085_REF_MAX_UPPER))` AND `gap_ratio_flux ≤ $(T085_REF_MAX_GAP_RATIO)`.")
            println(io, "- Otherwise **PARTIAL**.")
            println(io, "- **LEVER YES** if `|ΔbT_obs(r=$(t085.vein_decay)) − ΔbT_obs(r=$(t085.baseline_r))| ≥ $(T085_LEVER_MIN_SHIFT)` cells, else **LEVER NO**.")
            println(io)
            println(io, "### Comparison Summary (`r = $(t085.baseline_r)` vs `r = $(t085.vein_decay)`)")
            println(io)
            b_base_str = t085.band_base.count > 0 ? "$(Int(t085.band_base.lower))–$(Int(t085.band_base.upper)) ($(t085.band_base.count) rings)" : "none"
            b_cur_str  = t085.band_cur.count > 0 ? "$(Int(t085.band_cur.lower))–$(Int(t085.band_cur.upper)) ($(t085.band_cur.count) rings)" : "none"
            println(io, "| Metric | Baseline (`r = $(t085.baseline_r)`) | Sweep (`r = $(t085.vein_decay)`) | Ratio / Shift |")
            println(io, "|---|---|---|---|")
            println(io, "| Spreading band (`N_part ratio ≥ 1.2`, `b ≥ 10`) | $b_base_str | $b_cur_str | — |")
            println(io, "| Median flux trunk gap (`rel = 0.1`, cells) | $(fmt_f(t085.base_gap_flux; digits = 2)) | $(fmt_f(t085.cur_gap_flux; digits = 2)) | ratio `$(fmt_f(t085.gap_ratio_flux; digits = 3))` |")
            println(io, "| Median uniform trunk gap (`rel = 0.1`, cells) | $(fmt_f(t085.base_gap_unif; digits = 2)) | $(fmt_f(t085.cur_gap_unif; digits = 2)) | ratio `$(fmt_f(t085.gap_ratio_unif; digits = 3))` |")
            println(io, "| `ΔbT_obs` (cells) | $(fmt_f(t085.base_dbT_obs; digits = 2)) | $(fmt_f(t085.cur_dbT_obs; digits = 2)) | shift `$(fmt_f(t085.dbt_shift; digits = 2))` |")
            println(io)
            println(io, "- **T084b metrics at `r = $(t085.vein_decay)`:** `bT_flux = $(fmt_f(t084b.bT_flux; digits = 2))`, `bT_unif = $(fmt_f(t084b.bT_unif; digits = 2))`, `LT_flux = $(fmt_f_inf(t084b.LT_flux; digits = 2))`, `LT_unif = $(fmt_f_inf(t084b.LT_unif; digits = 2))`, `ΔbT_obs = $(fmt_f(t084b.dbT_obs; digits = 2))`, `ΔbT_pred = $(fmt_f_inf(t084b.dbT_pred; digits = 2))` (ratio `$(fmt_f(t084b.pred_obs_ratio; digits = 3))`), verdict **$(t084b.verdict)**")
            println(io, "- **Early stops before `r̄ = 100`:** flux = `$(length(t085.flux_non_r100))/$n_seeds`, uniform = `$(length(t085.unif_non_r100))/$n_seeds`")
            println(io, "- **T085 PREDICTION verdict:** **$(t085.pred_verdict)**")
            println(io, "- **T085 LEVER verdict:** **$(t085.lever_verdict)**")
        end
    end
end

function write_json_report(json_path::String, first_seed::Int, n_seeds::Int, vein_decay::Float64, wall_s::Float64, res, t084, t084b, t085)
    last_seed = first_seed + n_seeds - 1
    payload = Dict{String,Any}(
        "meta" => Dict(
            "first_seed"   => first_seed,
            "last_seed"    => last_seed,
            "n_seeds"      => n_seeds,
            "vein_decay"   => vein_decay,
            "wall_clock_s" => wall_s,
            "layout"       => "centre",
            "default_fill" => DEFAULT_FILL,
            "r_stop"       => R_STOP,
            "boundaries"   => collect(SHELL_BOUNDARIES),
            "judge_min_b"  => JUDGE_MIN_B,
            "carry_q0_frac" => CARRY_Q0_FRAC,
        ),
        "criteria" => Dict(
            "parallel" => Dict(
                "min_boundaries" => PARALLEL_MIN_BOUNDARIES,
                "min_npart_ratio" => PARALLEL_MIN_NPART_RATIO,
                "snet_ratio_range" => [PARALLEL_SNET_RATIO_LO, PARALLEL_SNET_RATIO_HI],
            ),
            "concentration" => Dict(
                "min_boundaries" => CONC_MIN_BOUNDARIES,
                "max_npart_ratio" => CONC_MAX_NPART_RATIO,
                "meanq_ratio_range" => [CONC_MEANQ_RATIO_LO, CONC_MEANQ_RATIO_HI],
                "max_medianq_ratio" => CONC_MAX_MEDIANQ_RATIO,
            ),
            "recirculation" => Dict(
                "min_boundaries" => RECIRC_MIN_BOUNDARIES,
                "min_flux_recirc" => RECIRC_MIN_FLUX_RECIRC,
                "min_ratio" => RECIRC_MIN_RATIO,
            ),
        ),
        "verdicts" => Dict(
            "primary"       => res.primary_verdict,
            "parallel"      => res.parallel_verdict,
            "concentration" => res.conc_verdict,
            "recirculation" => res.recirc_verdict,
            "n_judged"      => res.n_judged,
            "n_parallel"    => res.n_parallel,
            "n_conc"        => res.n_conc,
            "n_recirc"      => res.n_recirc,
        ),
        "conservation" => Dict(
            "flux_snet_min" => res.flux_snet_range[1],
            "flux_snet_max" => res.flux_snet_range[2],
            "unif_snet_min" => res.unif_snet_range[1],
            "unif_snet_max" => res.unif_snet_range[2],
        ),
        "boundaries" => [
            Dict(
                "b"              => r.b,
                "judged"         => r.judged,
                "flux_N_cross"   => r.flux_N_cross,
                "unif_N_cross"   => r.unif_N_cross,
                "ratio_N_cross"  => r.ratio_N_cross,
                "flux_S_abs"     => r.flux_S_abs,
                "unif_S_abs"     => r.unif_S_abs,
                "flux_S_net"     => r.flux_S_net,
                "unif_S_net"     => r.unif_S_net,
                "ratio_S_net"    => r.ratio_S_net,
                "flux_recirc"    => r.flux_recirc,
                "unif_recirc"    => r.unif_recirc,
                "ratio_recirc"   => r.ratio_recirc,
                "flux_mean_q"    => r.flux_mean_q,
                "unif_mean_q"    => r.unif_mean_q,
                "ratio_mean_q"   => r.ratio_mean_q,
                "flux_median_q"  => r.flux_med_q,
                "unif_median_q"  => r.unif_med_q,
                "ratio_median_q" => r.ratio_med_q,
                "flux_gini"      => r.flux_gini,
                "unif_gini"      => r.unif_gini,
                "ratio_gini"     => r.ratio_gini,
                "flux_N_part"    => r.flux_N_part,
                "unif_N_part"    => r.unif_N_part,
                "ratio_N_part"   => r.ratio_N_part,
                "flux_N_carry"   => r.flux_N_carry,
                "unif_N_carry"   => r.unif_N_carry,
                "ratio_N_carry"  => r.ratio_N_carry,
                "flux_dp_per_L"  => r.flux_dp_per_L,
                "unif_dp_per_L"  => r.unif_dp_per_L,
                "ratio_dp_per_L" => r.ratio_dp_per_L,
                "mw_npart_U"     => r.mw_npart_U,
                "mw_npart_p"     => r.mw_npart_p,
                "mw_gini_U"      => r.mw_gini_U,
                "mw_gini_p"      => r.mw_gini_p,
                "meets_parallel" => r.meets_parallel,
                "meets_conc"     => r.meets_conc,
                "meets_recirc"   => r.meets_recirc,
                "per_seed"       => r.per_seed,
            ) for r in res.per_boundary
        ],
        "t084" => Dict(
            "criteria" => Dict(
                "l_fit_boundaries"  => collect(T084_L_FIT_BOUNDARIES),
                "r_band_boundaries" => collect(T084_R_BAND_BOUNDARIES),
                "mu"                => T084_MU,
                "min_db_obs_cells"  => T084_MIN_DB_OBS_CELLS,
                "suff_pred_frac"    => T084_SUFF_PRED_FRAC,
                "suff_min_l_unif"   => T084_SUFF_MIN_L_UNIF,
                "insuff_pred_frac"  => T084_INSUFF_PRED_FRAC,
                "insuff_max_l_unif" => T084_INSUFF_MAX_L_UNIF,
            ),
            "medians" => Dict(
                "L_flux"     => t084.L_flux,
                "L_unif"     => t084.L_unif,
                "bstar_flux" => t084.bstar_flux,
                "bstar_unif" => t084.bstar_unif,
                "db_obs"     => t084.db_obs,
                "R_med"      => t084.R_med,
                "db_pred"    => t084.db_pred,
                "gap_flux"   => t084.gap_flux,
                "gap_unif"   => t084.gap_unif,
                "dgap_obs"   => t084.dgap_obs,
            ),
            "verdict" => t084.verdict,
            "boundaries" => [
                Dict(
                    "b"            => r.b,
                    "flux_D_med"   => r.flux_D_med,
                    "unif_D_med"   => r.unif_D_med,
                    "flux_D_p90"   => r.flux_D_p90,
                    "unif_D_p90"   => r.unif_D_p90,
                    "flux_D_max"   => r.flux_D_max,
                    "unif_D_max"   => r.unif_D_max,
                    "flux_N_thick" => r.flux_N_thick,
                    "unif_N_thick" => r.unif_N_thick,
                    "per_seed"     => r.per_seed,
                ) for r in t084.per_boundary
            ],
            "flux_per_run" => [
                Dict(
                    "seed" => r.seed, "max_D" => r.max_D, "slope" => r.slope,
                    "L" => r.L, "L_nonpos" => r.L_nonpos,
                    "bstar" => r.bstar, "bstar_unreached" => r.bstar_unreached,
                    "R_band" => r.R_band, "trunk_gap" => r.trunk_gap,
                ) for r in t084.flux_per_run
            ],
            "unif_per_run" => [
                Dict(
                    "seed" => r.seed, "max_D" => r.max_D, "slope" => r.slope,
                    "L" => r.L, "L_nonpos" => r.L_nonpos,
                    "bstar" => r.bstar, "bstar_unreached" => r.bstar_unreached,
                    "R_band" => r.R_band, "trunk_gap" => r.trunk_gap,
                ) for r in t084.unif_per_run
            ],
        ),
        "t084b" => Dict(
            "criteria" => Dict(
                "bt_min_b"          => T084B_BT_MIN_B,
                "lt_fit_boundaries" => collect(T084B_LT_FIT_BOUNDARIES),
                "rt_boundaries"     => collect(T084B_RT_BOUNDARIES),
                "mu"                => T084B_MU,
                "min_dbt_obs_cells" => T084B_MIN_DBT_OBS_CELLS,
                "suff_ratio_range"  => [T084B_SUFF_RATIO_LO, T084B_SUFF_RATIO_HI],
                "insuff_ratio_max"  => T084B_INSUFF_RATIO_MAX,
            ),
            "medians" => Dict(
                "bT_flux"        => t084b.bT_flux,
                "bT_unif"        => t084b.bT_unif,
                "dbT_obs"        => t084b.dbT_obs,
                "LT_flux"        => t084b.LT_flux,
                "LT_unif"        => t084b.LT_unif,
                "R_T_flux"       => t084b.R_T_flux,
                "maxD_flux"      => t084b.maxD_flux,
                "maxD_unif"      => t084b.maxD_unif,
                "spread_term"    => t084b.spread_term,
                "maxd_term"      => t084b.maxd_term,
                "dbT_pred"       => t084b.dbT_pred,
                "pred_obs_ratio" => t084b.pred_obs_ratio,
            ),
            "verdict" => t084b.verdict,
            "per_ring" => [
                Dict(
                    "b"           => row.b,
                    "flux_D_max"  => row.flux_D_max,
                    "unif_D_max"  => row.unif_D_max,
                    "D_max_ratio" => row.D_max_ratio,
                    "R_b"         => row.R_b,
                    "R_pred"      => row.R_pred,
                ) for row in t084b.per_ring
            ],
            "flux_per_run" => [
                Dict(
                    "seed" => r.seed, "max_D" => r.max_D, "bT" => r.bT,
                    "bT_unreached" => r.bT_unreached, "slope_T" => r.slope_T,
                    "LT" => r.LT, "LT_nonpos" => r.LT_nonpos,
                    "R_T" => r.R_T, "trunk_gap" => r.trunk_gap,
                ) for r in t084b.flux_per_run
            ],
            "unif_per_run" => [
                Dict(
                    "seed" => r.seed, "max_D" => r.max_D, "bT" => r.bT,
                    "bT_unreached" => r.bT_unreached, "slope_T" => r.slope_T,
                    "LT" => r.LT, "LT_nonpos" => r.LT_nonpos,
                    "R_T" => r.R_T, "trunk_gap" => r.trunk_gap,
                ) for r in t084b.unif_per_run
            ],
        ),
    )

    if t085 !== nothing
        payload["t085"] = Dict(
            "criteria" => Dict(
                "band_min_b"          => T085_BAND_MIN_B,
                "band_min_ratio"      => T085_BAND_MIN_RATIO,
                "conf_min_upper"      => T085_CONF_MIN_UPPER,
                "conf_min_lower"      => T085_CONF_MIN_LOWER,
                "conf_min_gap_ratio"  => T085_CONF_MIN_GAP_RATIO,
                "ref_max_upper"       => T085_REF_MAX_UPPER,
                "ref_max_gap_ratio"   => T085_REF_MAX_GAP_RATIO,
                "lever_min_shift"     => T085_LEVER_MIN_SHIFT,
            ),
            "baseline_r"     => t085.baseline_r,
            "vein_decay"     => t085.vein_decay,
            "band_base"      => Dict("lower" => t085.band_base.lower, "upper" => t085.band_base.upper,
                                     "count" => t085.band_base.count, "boundaries" => t085.band_base.boundaries),
            "band_cur"       => Dict("lower" => t085.band_cur.lower, "upper" => t085.band_cur.upper,
                                     "count" => t085.band_cur.count, "boundaries" => t085.band_cur.boundaries),
            "base_gap_flux"  => t085.base_gap_flux,
            "base_gap_unif"  => t085.base_gap_unif,
            "cur_gap_flux"   => t085.cur_gap_flux,
            "cur_gap_unif"   => t085.cur_gap_unif,
            "gap_ratio_flux" => t085.gap_ratio_flux,
            "gap_ratio_unif" => t085.gap_ratio_unif,
            "base_dbT_obs"   => t085.base_dbT_obs,
            "cur_dbT_obs"    => t085.cur_dbT_obs,
            "dbt_shift"      => t085.dbt_shift,
            "pred_verdict"   => t085.pred_verdict,
            "lever_verdict"  => t085.lever_verdict,
            "flux_non_r100_count" => length(t085.flux_non_r100),
            "unif_non_r100_count" => length(t085.unif_non_r100),
        )
    end

    open(json_path, "w") do io
        JSON3.pretty(io, _json_clean(payload))
    end
end

# ── Main ─────────────────────────────────────────────────────────────────────

function main()
    cfg = parse_args(ARGS)
    first_seed = cfg.first_seed
    n_seeds = cfg.n_seeds
    vein_decay = cfg.vein_decay
    last_seed = first_seed + n_seeds - 1
    out_dir = cfg.out_dir
    mkpath(out_dir)

    t_start = time()
    println("FrontVein shell diagnostic (Task 083/084/084b/085): seeds = $(first_seed):$(last_seed), r = $(vein_decay), out = $out_dir")

    lay_centre = layout_centre()
    flux_runs = Any[]
    unif_runs = Any[]

    for (idx, k) in enumerate(first_seed:last_seed)
        println("  Seed $k ($idx/$n_seeds): flux (fill=$DEFAULT_FILL, r=$vein_decay) ...")
        push!(flux_runs, run_case_to_r100(
            FrontVeinParams(seed = k, mode = :flux, fill = DEFAULT_FILL, r = vein_decay, stop = :wall),
            lay_centre,
        ))
        println("  Seed $k ($idx/$n_seeds): uniform (fill=$DEFAULT_FILL, r=$vein_decay) ...")
        push!(unif_runs, run_case_to_r100(
            FrontVeinParams(seed = k, mode = :uniform, fill = DEFAULT_FILL, r = vein_decay, stop = :wall),
            lay_centre,
        ))
    end

    wall_s = time() - t_start
    res = evaluate_shells(flux_runs, unif_runs)
    t084 = evaluate_t084(flux_runs, unif_runs, res)
    t084b = evaluate_t084b(flux_runs, unif_runs, res, t084)
    t085 = (vein_decay != DEFAULT_VEIN_DECAY) ?
        evaluate_t085(vein_decay, flux_runs, unif_runs, res, t084, t084b) : nothing

    md_path   = joinpath(out_dir, "shells.md")
    json_path = joinpath(out_dir, "shells.json")
    write_markdown_report(md_path, first_seed, n_seeds, vein_decay, wall_s, res, t084, t084b, t085)
    write_json_report(json_path, first_seed, n_seeds, vein_decay, wall_s, res, t084, t084b, t085)

    println()
    println("=== FrontVein Shell Diagnostic Verdicts (seeds $(first_seed):$(last_seed), r=$(vein_decay), $(round(wall_s; digits = 1)) s) ===")
    println("  Primary verdict: $(res.primary_verdict)")
    println("  PARALLEL:        $(res.parallel_verdict) ($(res.n_parallel)/$(res.n_judged))")
    println("  CONCENTRATION:   $(res.conc_verdict) ($(res.n_conc)/$(res.n_judged))")
    println("  RECIRCULATION:   $(res.recirc_verdict) ($(res.n_recirc)/$(res.n_judged))")
    println("  S_net range:     flux=[$(fmt_f(res.flux_snet_range[1]; digits = 6)), $(fmt_f(res.flux_snet_range[2]; digits = 6))], uniform=[$(fmt_f(res.unif_snet_range[1]; digits = 6)), $(fmt_f(res.unif_snet_range[2]; digits = 6))]")
    println("  T084 Radial D:   $(t084.verdict) (L_flux=$(fmt_f_inf(t084.L_flux; digits = 2)), L_unif=$(fmt_f_inf(t084.L_unif; digits = 2)), Δb_obs=$(fmt_f(t084.db_obs; digits = 2)), Δb_pred=$(fmt_f_inf(t084.db_pred; digits = 2)), Δgap_obs=$(fmt_f(t084.dgap_obs; digits = 2)))")
    println("  T084b Trunk:     $(t084b.verdict) (bT_flux=$(fmt_f(t084b.bT_flux; digits = 2)), bT_unif=$(fmt_f(t084b.bT_unif; digits = 2)), ΔbT_obs=$(fmt_f(t084b.dbT_obs; digits = 2)), LT_unif=$(fmt_f_inf(t084b.LT_unif; digits = 2)), ΔbT_pred=$(fmt_f_inf(t084b.dbT_pred; digits = 2)), ratio=$(fmt_f(t084b.pred_obs_ratio; digits = 3)))")
    if t085 !== nothing
        b_cur_str = t085.band_cur.count > 0 ? "$(Int(t085.band_cur.lower))–$(Int(t085.band_cur.upper))" : "none"
        println("  T085 r-sweep:    $(t085.pred_verdict) | $(t085.lever_verdict) (band=$(b_cur_str), gap_ratio_flux=$(fmt_f(t085.gap_ratio_flux; digits = 3)), gap_ratio_unif=$(fmt_f(t085.gap_ratio_unif; digits = 3)), ΔbT_shift=$(fmt_f(t085.dbt_shift; digits = 2)))")
    end
    println("Reports written to: $md_path and $json_path")
end

main()
