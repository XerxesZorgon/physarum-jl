# scripts/fidelity_frontvein.jl
#
# FrontVein fidelity runner v2 (Milestone M15, Task 080): runs checks F1–F9,
# F5b and D1 over seeds 1..N (default 8) and writes:
#   - results/frontvein_fidelity/report_v2.md
#   - results/frontvein_fidelity/report_v2.json
#   - per-run outputs under results/frontvein_fidelity/v2/<case>/seed_<k>/
# Leaves v1 report.md and report.json untouched.
#
# Usage:
#   julia --project scripts/fidelity_frontvein.jl [--seeds N] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using HypothesisTests, JSON3, Printf, Statistics

const DEFAULT_N_SEEDS        = 8
const DEFAULT_OUT_DIR        = joinpath("results", "frontvein_fidelity")
const V2_SUBDIR              = "v2"
const FRAME_EVERY            = 2.0
const R_STAR_CENTRE          = 100.0
const R_STAR_CORNER          = 150.0
const F4_RADII               = (60.0, 80.0, 100.0, 120.0)
const D1_TIMES               = (40.0, 80.0, 120.0)
const D1_RADII               = (60.0, 100.0)
const VEIN_THR               = 1.0
const THICK_REL              = 0.1
const RIM_TOL_CELLS          = 10.0
const CELL_SIZE_MM           = 0.2
const F1_MAX_HOLES           = 2
const F2_MAX_CYCLE_RANK      = 2
const F3_TARGET_RATIO        = 1.06
const F3_RATIO_TOL           = 0.03
const F3_SETTLE_DURATION     = 20.0
const F4_MIN_RATIO           = 1.5
const F4_MAX_PVAL            = 0.01
const F5_FAST_FRONT_Q0       = 1.0
const F5_FAST_FRONT_FILL     = 616.0
const F5_MAX_PVAL            = 0.05
const F5B_FAST_Q0            = 2.0
const F5B_FAST_FILL          = 154.0
const F7_BASE_R_LO           = 10.0
const F7_BASE_R_HI           = 20.0
const F7_MULT_THRESHOLD      = 2.0
const F8_MID_LO_FRAC         = 0.25
const F8_MID_HI_FRAC         = 0.75
const F9_TARGET_ANGLE_DEG    = 45.0
const F9_ANGLE_TOL_DEG       = 22.5
const TIME_MATCH_EPS         = 1e-9

# U-corridor geometry derived directly from FrontVein 077a layout constants (300x300, width=25,
# U_ARM_GAP=100, U_OUTER_HEIGHT=88): left arm x=76:100, right arm x=201:225, y=107:194,
# bottom bar y=107:131; continuous habitat spans [i-0.5, i+0.5) x [j-0.5, j+0.5).
const U_W                    = FrontVein.U_DEFAULT_WIDTH
const U_GAP                  = FrontVein.U_ARM_GAP
const U_OUTER_H              = FrontVein.U_OUTER_HEIGHT
const U_OUTER_W              = 2 * U_W + U_GAP
const U_X_LEFT_0             = div(FrontVein.DEFAULT_W - U_OUTER_W, 2) + 1
const U_X_LEFT_1             = U_X_LEFT_0 + U_W - 1
const U_X_RIGHT_0            = U_X_LEFT_1 + U_GAP + 1
const U_X_RIGHT_1            = U_X_RIGHT_0 + U_W - 1
const U_Y_BOT_0              = div(FrontVein.DEFAULT_H - U_OUTER_H, 2) + 1
const U_Y_BOT_1              = U_Y_BOT_0 + U_W - 1
const U_Y_TOP_1              = U_Y_BOT_0 + U_OUTER_H - 1
const U_LEFT_X_HI            = U_X_LEFT_1 + 0.5
const U_RIGHT_X_LO           = U_X_RIGHT_0 - 0.5
const U_BEND_Y_HI            = U_Y_BOT_1 + 0.5
const U_LEFT_CX              = U_X_LEFT_0 + (U_W - 1) / 2.0
const U_RIGHT_CX             = U_X_RIGHT_0 + (U_W - 1) / 2.0
const U_BEND_CY              = U_Y_BOT_0 + (U_W - 1) / 2.0
const U_TOP_CY               = U_Y_TOP_1 - (U_W - 1) / 2.0

# Exact Euclidean geodesic inside the continuous habitat polygon from inoculum (88.0, 182.0)
# through the two reflex inner-wall corners (100.5, 131.5) and (200.5, 131.5) to target (213.0, 182.0):
#   leg dx = U_LEFT_X_HI - U_LEFT_CX = width/2 = 12.5
#   leg dy = U_TOP_CY - U_BEND_Y_HI  = U_OUTER_HEIGHT - 1.5*width = 50.5
#   bar    = U_RIGHT_X_LO - U_LEFT_X_HI = U_ARM_GAP = 100.0
#   L_eucl = 2 * hypot(12.5, 50.5) + 100.0 ≈ 204.0481
const U_EUCL_LEG_DX          = U_LEFT_X_HI - U_LEFT_CX
const U_EUCL_LEG_DY          = U_TOP_CY - U_BEND_Y_HI
const U_EUCL_BAR_SPAN        = U_RIGHT_X_LO - U_LEFT_X_HI
const U_EUCL_GEODESIC        = 2.0 * hypot(U_EUCL_LEG_DX, U_EUCL_LEG_DY) + U_EUCL_BAR_SPAN

function print_usage()
    println("Usage: julia --project scripts/fidelity_frontvein.jl [--seeds N] [--out DIR]")
end

function parse_args(args::Vector{String})
    n_seeds = DEFAULT_N_SEEDS
    out_dir = DEFAULT_OUT_DIR
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seeds"
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", print_usage), "--seeds", print_usage)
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
    return (n_seeds = n_seeds, out_dir = resolve_project_path(out_dir))
end

# ── Statistical & formatting helpers ─────────────────────────────────────────

function finite_vals(xs::AbstractVector{<:Real})::Vector{Float64}
    return Float64[Float64(x) for x in xs if isfinite(Float64(x))]
end

function mean_sd(xs::AbstractVector{<:Real})::Tuple{Float64,Float64}
    v = finite_vals(xs)
    isempty(v) && return (NaN, NaN)
    m = mean(v)
    s = length(v) > 1 ? std(v) : 0.0
    return (m, s)
end

fmt_pm(m::Float64, s::Float64; digits::Int = 2) =
    isfinite(m) ? "$(round(m; digits = digits)) ± $(round(s; digits = digits))" : "NaN"

fmt_f(x::Float64; digits::Int = 4) = isfinite(x) ? string(round(x; digits = digits)) : "NaN"

function mann_whitney_p(x::Vector{Float64}, y::Vector{Float64}; tail::Symbol = :both)::Float64
    vx, vy = finite_vals(x), finite_vals(y)
    (length(vx) < 2 || length(vy) < 2) && return NaN
    return pvalue(MannWhitneyUTest(vx, vy); tail = tail)
end

function ols_slope(ts::Vector{Float64}, ys::Vector{Float64})::Float64
    n = length(ts)
    n < 2 && return NaN
    tm = mean(ts)
    ym = mean(ys)
    num = 0.0
    den = 0.0
    for k in 1:n
        dt = ts[k] - tm
        num += dt * (ys[k] - ym)
        den += dt * dt
    end
    return den > 0.0 ? num / den : NaN
end

_json_clean(x::Float64) = isfinite(x) ? x : nothing
_json_clean(v::AbstractVector) = [_json_clean(x) for x in v]
_json_clean(d::AbstractDict) = Dict{String,Any}(string(k) => _json_clean(val) for (k, val) in d)
_json_clean(x) = x

# ── Relative thick-vein & trunk-reach helpers (M15) ──────────────────────────

function max_active_D(D::AbstractVector{<:Real}, active::AbstractVector{Bool})::Float64
    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e]
            de = Float64(D[e])
            if isfinite(de) && de > d_max
                d_max = de
            end
        end
    end
    return d_max
end

function thick_graph_stats(net::FVNetwork, mask::BitVector)
    parent = Dict{Int,Int}()
    n_veins = 0
    @inbounds for e in eachindex(mask)
        if mask[e]
            n_veins += 1
            u, v = net.edges[e]
            haskey(parent, u) || (parent[u] = u)
            haskey(parent, v) || (parent[v] = v)
            ru = FrontVein._uf_find!(parent, u)
            rv = FrontVein._uf_find!(parent, v)
            ru != rv && (parent[ru] = rv)
        end
    end
    n_verts = length(parent)
    n_comp = 0
    for k in keys(parent)
        FrontVein._uf_find!(parent, k) == k && (n_comp += 1)
    end
    cycle_rank = n_veins == 0 ? 0 : (n_veins - n_verts + n_comp)
    return (n_veins = n_veins, cycle_rank = cycle_rank)
end

function relative_vein_snapshot(m::FVModel; rel::Float64 = THICK_REL)
    mask = thick_mask(m.D, m.active; rel = rel)
    gs = thick_graph_stats(m.net, mask)
    tr = trunk_reach(m.net, m.D, m.active, m.body, m.net.inoc_node; rel = rel)
    dmax = max_active_D(m.D, m.active)
    return (
        max_D           = dmax,
        n_veins_rel     = gs.n_veins,
        cycle_rank_rel  = gs.cycle_rank,
        trunk_gap_rel   = tr.gap,
        reaches_rim_rel = isfinite(tr.gap) && tr.gap <= RIM_TOL_CELLS,
        frontier_node   = tr.frontier_node,
        last_thick_node = tr.last_thick_node,
    )
end

# ── Geometry helpers for F3 and F9 ───────────────────────────────────────────

function nearest_active_reachable_node(m::FVModel, target::Tuple{Float64,Float64})::Int
    net = m.net
    n_nodes = length(net.xs)
    visited = falses(n_nodes)
    inoc = net.inoc_node
    visited[inoc] = true
    q = Int[inoc]
    head = 1
    @inbounds while head <= length(q)
        u = q[head]
        head += 1
        for (v, e) in net.adj[u]
            if m.active[e] && m.D[e] > 0.0 && !visited[v]
                visited[v] = true
                push!(q, v)
            end
        end
    end
    tx, ty = target
    best_u = inoc
    best_d2 = (net.xs[inoc] - tx)^2 + (net.ys[inoc] - ty)^2
    @inbounds for u in q
        d2 = (net.xs[u] - tx)^2 + (net.ys[u] - ty)^2
        if d2 < best_d2
            best_d2 = d2
            best_u = u
        end
    end
    return best_u
end

function ucorridor_lateral_offsets(net::FVNetwork, path_nodes::Vector{Int})
    left_signed  = Float64[]
    right_signed = Float64[]
    bend_signed  = Float64[]
    for u in path_nodes
        x, y = net.xs[u], net.ys[u]
        if y <= U_BEND_Y_HI
            # Positive = shifted upward toward the inner wall (corner cutting)
            push!(bend_signed, y - U_BEND_CY)
        elseif x <= U_LEFT_X_HI
            # Positive = shifted rightward toward the inner wall
            push!(left_signed, x - U_LEFT_CX)
        elseif x >= U_RIGHT_X_LO
            # Positive = shifted leftward toward the inner wall
            push!(right_signed, U_RIGHT_CX - x)
        end
    end
    return (
        left_signed  = isempty(left_signed)  ? NaN : mean(left_signed),
        left_abs     = isempty(left_signed)  ? NaN : mean(abs, left_signed),
        right_signed = isempty(right_signed) ? NaN : mean(right_signed),
        right_abs    = isempty(right_signed) ? NaN : mean(abs, right_signed),
        bend_signed  = isempty(bend_signed)  ? NaN : mean(bend_signed),
        bend_abs     = isempty(bend_signed)  ? NaN : mean(abs, bend_signed),
    )
end

function corner_trunk_points_to_target_fixed(
    net::FVNetwork,
    D::Vector{Float64},
    active::BitVector,
    body::BitMatrix,
    inoculum::Tuple{Float64,Float64};
    thr::Float64 = VEIN_THR,
    rim_tol::Float64 = RIM_TOL_CELLS,
    target_deg::Float64 = F9_TARGET_ANGLE_DEG,
    angle_tol_deg::Float64 = F9_ANGLE_TOL_DEG,
)::Bool
    rim = FrontVein._rim_cells(body)
    isempty(rim) && return false

    n_nodes = length(net.xs)
    inoc = net.inoc_node
    visited = falses(n_nodes)
    visited[inoc] = true
    q = Int[inoc]
    head = 1
    @inbounds while head <= length(q)
        u = q[head]
        head += 1
        for (v, e) in net.adj[u]
            if active[e] && D[e] > thr && !visited[v]
                visited[v] = true
                push!(q, v)
            end
        end
    end
    length(q) <= 1 && return false

    ix, iy = inoculum
    rim_tol2 = rim_tol * rim_tol
    @inbounds for idx in 2:length(q)
        u = q[idx]
        ux, uy = net.xs[u], net.ys[u]
        θ_deg = rad2deg(atan(uy - iy, ux - ix))
        abs(θ_deg - target_deg) <= angle_tol_deg || continue
        for (ri, rj) in rim
            dx = Float64(ri) - ux
            dy = Float64(rj) - uy
            if dx * dx + dy * dy <= rim_tol2
                return true
            end
        end
    end
    return false
end

function corner_trunk_reach_rel(
    m::FVModel;
    rel::Float64 = THICK_REL,
    rim_tol::Float64 = RIM_TOL_CELLS,
    target_deg::Float64 = F9_TARGET_ANGLE_DEG,
    angle_tol_deg::Float64 = F9_ANGLE_TOL_DEG,
)
    net = m.net
    ix, iy = m.layout.inoculum
    all_frontier = frontier_nodes(net, m.body, m.active)
    sector_frontier = Int[]
    @inbounds for f in all_frontier
        θ_deg = rad2deg(atan(net.ys[f] - iy, net.xs[f] - ix))
        if abs(θ_deg - target_deg) <= angle_tol_deg
            push!(sector_frontier, f)
        end
    end
    tr_sec = trunk_reach(net, m.D, m.active, m.body, sector_frontier, net.inoc_node; rel = rel)
    tr_all = trunk_reach(net, m.D, m.active, m.body, all_frontier, net.inoc_node; rel = rel)
    mask = thick_mask(m.D, m.active; rel = rel)
    gs = thick_graph_stats(net, mask)
    return (
        sector_gap      = tr_sec.gap,
        sector_reaches  = isfinite(tr_sec.gap) && tr_sec.gap <= rim_tol,
        any_gap         = tr_all.gap,
        any_reaches     = isfinite(tr_all.gap) && tr_all.gap <= rim_tol,
        n_veins_rel     = gs.n_veins,
        cycle_rank_rel  = gs.cycle_rank,
        max_D           = max_active_D(m.D, m.active),
    )
end

# ── Single-run driver with F6 monotonicity + multi-radius/time snapshots ─────

function run_single_case(
    case_name::String,
    p::FrontVeinParams,
    layout::FVLayout,
    v2_root::String;
    angle_range::Symbol = :full,
    r_star::Union{Nothing,Float64} = nothing,
    r_capture::Tuple = (),
    r_capture_rel::Tuple = (),
    t_capture::Tuple = (),
    check_corner::Bool = false,
    run_f3_settle::Bool = false,
)
    rec = FrontVein.Recorder(frame_every = FRAME_EVERY, angle_range = angle_range, vein_thr = VEIN_THR)
    prev_body = init_body(layout, p)
    fill_count = Int.(prev_body)
    shrunk = Ref(false)
    double_filled = Ref(false)
    n_prev_frames = Ref(0)

    r_targets = sort(unique(Float64[
        (r_star === nothing ? Float64[] : Float64[r_star])...,
        Float64[Float64(x) for x in r_capture]...,
        Float64[Float64(x) for x in r_capture_rel]...,
    ]))
    r_rel_set = Set(Float64[
        (r_star === nothing ? Float64[] : Float64[r_star])...,
        Float64[Float64(x) for x in r_capture_rel]...,
    ])
    t_targets = sort(unique(Float64[Float64(x) for x in t_capture]))

    r_snaps = Dict{Float64,Any}()
    t_snaps = Dict{Float64,Any}()
    corner_fixed = Ref(false)
    corner_rel = Ref{Any}(nothing)

    observer = function (m::FVModel)
        # F6: verify monotonicity and no double-filling on every step
        @inbounds for idx in eachindex(m.body)
            b_now = m.body[idx]
            b_old = prev_body[idx]
            if b_old && !b_now
                shrunk[] = true
            elseif !b_old && b_now
                fill_count[idx] += 1
                if fill_count[idx] > 1
                    double_filled[] = true
                end
            end
            prev_body[idx] = b_now
        end

        rec(m)

        # Matched-time snapshots (D1)
        for T in t_targets
            if !haskey(t_snaps, T) && m.t >= T - TIME_MATCH_EPS
                rel_snap = relative_vein_snapshot(m; rel = THICK_REL)
                fr_match = (!isempty(rec.frames) && abs(rec.frames[end].t - m.t) <= TIME_MATCH_EPS) ?
                    rec.frames[end] : nothing
                t_snaps[T] = (
                    t      = m.t,
                    area   = count(m.body),
                    r_mean = fr_match === nothing ? NaN : fr_match.r_mean,
                    r_std  = fr_match === nothing ? NaN : fr_match.r_std,
                    rel    = rel_snap,
                )
            end
        end

        # Matched-radius snapshots (F1, F2, F4, F5, F5b, F9, D1) on recorded frames
        if length(rec.frames) > n_prev_frames[]
            fr = rec.frames[end]
            rel_cached = nothing
            for R in r_targets
                if !haskey(r_snaps, R) && fr.r_mean >= R
                    rel_val = nothing
                    if R in r_rel_set
                        if rel_cached === nothing
                            rel_cached = relative_vein_snapshot(m; rel = THICK_REL)
                        end
                        rel_val = rel_cached
                    end
                    r_snaps[R] = (frame = fr, rel = rel_val)
                    if check_corner && r_star !== nothing && R == r_star
                        corner_fixed[] = corner_trunk_points_to_target_fixed(
                            m.net, m.D, m.active, m.body, layout.inoculum,
                        )
                        corner_rel[] = corner_trunk_reach_rel(m; rel = THICK_REL)
                    end
                end
            end
        end
        n_prev_frames[] = length(rec.frames)
    end

    run_dir = joinpath(v2_root, case_name, "seed_$(p.seed)")
    t0 = time()
    model = nothing
    reason = :error
    err_msg = ""
    try
        model, reason = run_frontvein(p, layout; observer = observer)
        FrontVein.write_outputs(rec, model, run_dir; reason = reason)
    catch e
        reason = :stall_or_error
        err_msg = sprint(showerror, e)
    end
    elapsed = time() - t0

    # Final r_mean / r_std for diagnostics (e.g. F4 wall-contact context)
    final_r_mean = NaN
    final_r_std  = NaN
    if model !== nothing
        prof_end = front_radius_profile(model.body, layout.inoculum; angle_range = angle_range)
        final_r_mean = prof_end.mean
        final_r_std  = prof_end.std
    end

    # F7: isotropic baseline (10 <= r_mean <= 20) and first 2x crossing
    base_ratios = Float64[]
    for fr in rec.frames
        if F7_BASE_R_LO <= fr.r_mean <= F7_BASE_R_HI && fr.r_mean > 0.0
            push!(base_ratios, fr.r_std / fr.r_mean)
        end
    end
    iso_base = isempty(base_ratios) ? NaN : mean(base_ratios)
    f7_t = NaN
    f7_r = NaN
    if isfinite(iso_base)
        thresh = F7_MULT_THRESHOLD * iso_base
        for fr in rec.frames
            if fr.r_mean > F7_BASE_R_HI && (fr.r_std / fr.r_mean) > thresh
                f7_t = fr.t
                f7_r = fr.r_mean
                break
            end
        end
    end

    # F8: front speed over middle half of run (0.25*final_t .. 0.75*final_t)
    final_t = model === nothing ? (isempty(rec.frames) ? 0.0 : rec.frames[end].t) : model.t
    mid_ts = Float64[]
    mid_rs = Float64[]
    for fr in rec.frames
        if F8_MID_LO_FRAC * final_t <= fr.t <= F8_MID_HI_FRAC * final_t
            push!(mid_ts, fr.t)
            push!(mid_rs, fr.r_mean)
        end
    end
    speed_cells = ols_slope(mid_ts, mid_rs)

    # F3: arrival metrics + optional 20-tu settle phase (body fixed, target node as only sink)
    f3_info = nothing
    if layout.name == "ucorridor" && model !== nothing && layout.target !== nothing
        to_node = nearest_active_reachable_node(model, layout.target)
        rem = hypot(model.net.xs[to_node] - layout.target[1],
                    model.net.ys[to_node] - layout.target[2])
        sp_dijk = shortest_path_length(layout)
        sp_eucl = U_EUCL_GEODESIC
        cl = centre_line_length(layout)

        lr = least_resistance_path(model.net, model.D, model.active, model.net.inoc_node, to_node)
        mv = main_vein_path(model.net, model.D, model.active, model.net.inoc_node, to_node)
        lr_comp = lr.length + rem
        mv_comp = mv.length + rem
        lat_lr = ucorridor_lateral_offsets(model.net, lr.nodes)
        lat_mv = ucorridor_lateral_offsets(model.net, mv.nodes)
        arr_mask = thick_mask(model.D, model.active; rel = THICK_REL)
        arr_gs = thick_graph_stats(model.net, arr_mask)
        arr_n_fixed = count(e -> model.active[e] && model.D[e] > VEIN_THR, eachindex(model.D))
        arr_max_D = max_active_D(model.D, model.active)

        settle_info = nothing
        if run_f3_settle
            settle_steps = round(Int, F3_SETTLE_DURATION / model.params.dt)
            settle_frontier = Int[to_node]
            settle_ok = true
            settle_steps_done = 0
            for s in 1:settle_steps
                _, st_s = solve_flow!(
                    model.q, model.p_node, model.net, model.D, model.active,
                    settle_frontier, :flux, model.params.Q0,
                )
                if st_s != :ok
                    settle_ok = false
                    break
                end
                adapt!(model.D, model.q, model.active, model.params)
                settle_steps_done = s
            end
            lr_s = least_resistance_path(model.net, model.D, model.active, model.net.inoc_node, to_node)
            mv_s = main_vein_path(model.net, model.D, model.active, model.net.inoc_node, to_node)
            lr_s_comp = lr_s.length + rem
            mv_s_comp = mv_s.length + rem
            lat_lr_s = ucorridor_lateral_offsets(model.net, lr_s.nodes)
            s_mask = thick_mask(model.D, model.active; rel = THICK_REL)
            s_gs = thick_graph_stats(model.net, s_mask)
            s_n_fixed = count(e -> model.active[e] && model.D[e] > VEIN_THR, eachindex(model.D))
            s_max_D = max_active_D(model.D, model.active)
            settle_info = (
                ok                  = settle_ok,
                steps_done          = settle_steps_done,
                lr_length           = lr_s.length,
                lr_completed_length = lr_s_comp,
                lr_resistance       = lr_s.resistance,
                lr_ratio_eucl       = lr_s_comp / sp_eucl,
                lr_ratio_dijk       = lr_s_comp / sp_dijk,
                mv_length           = mv_s.length,
                mv_completed_length = mv_s_comp,
                mv_ratio_eucl       = mv_s_comp / sp_eucl,
                offsets_lr          = lat_lr_s,
                n_veins_rel         = s_gs.n_veins,
                cycle_rank_rel      = s_gs.cycle_rank,
                n_veins_fixed       = s_n_fixed,
                max_D               = s_max_D,
            )
        end

        f3_info = (
            to_node             = to_node,
            to_dist             = rem,
            lr_length           = lr.length,
            lr_completed_length = lr_comp,
            lr_resistance       = lr.resistance,
            lr_ratio_eucl       = lr_comp / sp_eucl,
            lr_ratio_dijk       = lr_comp / sp_dijk,
            lr_raw_ratio_eucl   = lr.length / sp_eucl,
            mv_length           = mv.length,
            mv_completed_length = mv_comp,
            mv_bottleneck       = mv.bottleneck,
            mv_ratio_eucl       = mv_comp / sp_eucl,
            mv_raw_ratio_eucl   = mv.length / sp_eucl,
            cl_ratio_dijk       = cl / sp_dijk,
            cl_ratio_eucl       = cl / sp_eucl,
            offsets_lr          = lat_lr,
            offsets_mv          = lat_mv,
            n_veins_rel         = arr_gs.n_veins,
            cycle_rank_rel      = arr_gs.cycle_rank,
            n_veins_fixed       = arr_n_fixed,
            max_D               = arr_max_D,
            settle              = settle_info,
        )
    end

    rstar_snap = r_star === nothing ? nothing : get(r_snaps, Float64(r_star), nothing)

    return (
        case_name           = case_name,
        seed                = p.seed,
        reason              = reason,
        err_msg             = err_msg,
        elapsed             = elapsed,
        final_t             = final_t,
        final_area          = model === nothing ? 0 : count(model.body),
        final_r_mean        = final_r_mean,
        final_r_std         = final_r_std,
        arrival_time        = rec.arrival_time,
        shrunk              = shrunk[],
        double_filled       = double_filled[],
        rstar_frame         = rstar_snap === nothing ? nothing : rstar_snap.frame,
        rstar_rel           = rstar_snap === nothing ? nothing : rstar_snap.rel,
        r_snaps             = r_snaps,
        t_snaps             = t_snaps,
        corner_fixed        = corner_fixed[],
        corner_rel          = corner_rel[],
        iso_base            = iso_base,
        f7_t                = f7_t,
        f7_r                = f7_r,
        speed_cells         = speed_cells,
        f3_info             = f3_info,
    )
end

# ── Load v1 report.json (read-only) for "Changes from v1" section ────────────

function load_v1_report(out_root::String)
    path = joinpath(out_root, "report.json")
    isfile(path) || return nothing
    return JSON3.read(read(path, String))
end

# ── Main runner ──────────────────────────────────────────────────────────────

function main()
    cfg = parse_args(ARGS)
    n_seeds = cfg.n_seeds
    out_root = cfg.out_dir
    v2_root = joinpath(out_root, V2_SUBDIR)
    mkpath(out_root)
    mkpath(v2_root)

    t_start = time()
    println("FrontVein fidelity runner v2 (M15): seeds = 1:$n_seeds, out = $out_root")

    lay_centre = layout_centre()
    lay_u      = layout_ucorridor()
    lay_corner = layout_corner()

    centre_flux            = Any[]
    centre_uniform         = Any[]
    centre_flux_fast_front = Any[]
    centre_flux_fast_q0    = Any[]
    ucorridor_flux         = Any[]
    corner_flux            = Any[]
    corner_uniform         = Any[]

    for k in 1:n_seeds
        println("  Seed $k/$n_seeds: centre_flux ...")
        push!(centre_flux, run_single_case(
            "centre_flux",
            FrontVeinParams(seed = k, mode = :flux, stop = :wall),
            lay_centre, v2_root;
            angle_range = :full,
            r_star = R_STAR_CENTRE,
            r_capture = F4_RADII,
            r_capture_rel = D1_RADII,
            t_capture = D1_TIMES,
        ))

        println("  Seed $k/$n_seeds: centre_uniform ...")
        push!(centre_uniform, run_single_case(
            "centre_uniform",
            FrontVeinParams(seed = k, mode = :uniform, stop = :wall),
            lay_centre, v2_root;
            angle_range = :full,
            r_star = R_STAR_CENTRE,
            r_capture = F4_RADII,
            r_capture_rel = D1_RADII,
            t_capture = D1_TIMES,
        ))

        println("  Seed $k/$n_seeds: centre_flux_fast_front (F5: Q0=1.0, fill=616.0) ...")
        push!(centre_flux_fast_front, run_single_case(
            "centre_flux_fast_front",
            FrontVeinParams(seed = k, mode = :flux, stop = :wall,
                            Q0 = F5_FAST_FRONT_Q0, fill = F5_FAST_FRONT_FILL),
            lay_centre, v2_root;
            angle_range = :full,
            r_star = R_STAR_CENTRE,
        ))

        println("  Seed $k/$n_seeds: centre_flux_fast_q0 (F5b: Q0=2.0, fill=154.0) ...")
        push!(centre_flux_fast_q0, run_single_case(
            "centre_flux_fast_q0",
            FrontVeinParams(seed = k, mode = :flux, stop = :wall,
                            Q0 = F5B_FAST_Q0, fill = F5B_FAST_FILL),
            lay_centre, v2_root;
            angle_range = :full,
            r_star = R_STAR_CENTRE,
        ))

        println("  Seed $k/$n_seeds: ucorridor_flux (F3 + 20 tu settle) ...")
        push!(ucorridor_flux, run_single_case(
            "ucorridor_flux",
            FrontVeinParams(seed = k, mode = :flux, stop = :far),
            lay_u, v2_root;
            angle_range = :full,
            r_star = nothing,
            run_f3_settle = true,
        ))

        println("  Seed $k/$n_seeds: corner_flux (F9) ...")
        push!(corner_flux, run_single_case(
            "corner_flux",
            FrontVeinParams(seed = k, mode = :flux, stop = :far),
            lay_corner, v2_root;
            angle_range = :quadrant,
            r_star = R_STAR_CORNER,
            check_corner = true,
        ))

        println("  Seed $k/$n_seeds: corner_uniform (F9 control) ...")
        push!(corner_uniform, run_single_case(
            "corner_uniform",
            FrontVeinParams(seed = k, mode = :uniform, stop = :far),
            lay_corner, v2_root;
            angle_range = :quadrant,
            r_star = R_STAR_CORNER,
            check_corner = true,
        ))
    end

    all_runs = vcat(
        centre_flux, centre_uniform,
        centre_flux_fast_front, centre_flux_fast_q0,
        ucorridor_flux, corner_flux, corner_uniform,
    )
    total_wall_s = time() - t_start

    # ── Evaluate F1–F9, F5b, D1 ──────────────────────────────────────────────

    # F1: Contiguous sheet (centre, flux, at R*=100) — unchanged from v1
    f1_comps = [r.rstar_frame === nothing ? -1 : r.rstar_frame.n_components for r in centre_flux]
    f1_holes = [r.rstar_frame === nothing ? -1 : r.rstar_frame.n_holes      for r in centre_flux]
    f1_pass_vec = [r.rstar_frame !== nothing && r.rstar_frame.n_components == 1 && r.rstar_frame.n_holes <= F1_MAX_HOLES for r in centre_flux]
    f1_pass = all(f1_pass_vec)
    f1_holes_m, f1_holes_s = mean_sd([h for h in f1_holes if h >= 0])
    f1_measured = "$(count(f1_pass_vec))/$n_seeds pass; holes $(fmt_pm(f1_holes_m, f1_holes_s))"
    f1_status = f1_pass ? "PASS" : "FAIL"

    # F2: Thick veins (primary: relative D >= 0.1*max D + trunk_reach; secondary: fixed D > 1)
    f2_cr_rel    = [r.rstar_rel === nothing ? -1    : r.rstar_rel.cycle_rank_rel  for r in centre_flux]
    f2_reach_rel = [r.rstar_rel === nothing ? false : r.rstar_rel.reaches_rim_rel for r in centre_flux]
    f2_nv_rel    = [r.rstar_rel === nothing ? 0     : r.rstar_rel.n_veins_rel     for r in centre_flux]
    f2_gap_rel   = [r.rstar_rel === nothing ? NaN   : r.rstar_rel.trunk_gap_rel   for r in centre_flux]
    f2_dmax      = [r.rstar_rel === nothing ? NaN   : r.rstar_rel.max_D           for r in centre_flux]
    f2_pass_vec  = [r.rstar_rel !== nothing && r.rstar_rel.cycle_rank_rel <= F2_MAX_CYCLE_RANK && r.rstar_rel.reaches_rim_rel for r in centre_flux]
    f2_pass      = all(f2_pass_vec)
    f2_cr_rel_m,  f2_cr_rel_s  = mean_sd([c for c in f2_cr_rel if c >= 0])
    f2_nv_rel_m,  f2_nv_rel_s  = mean_sd(f2_nv_rel)
    f2_gap_rel_m, f2_gap_rel_s = mean_sd(f2_gap_rel)
    f2_dmax_m,    f2_dmax_s    = mean_sd(f2_dmax)

    # Secondary fixed D > 1.0
    f2_cr_fix    = [r.rstar_frame === nothing ? -1    : r.rstar_frame.cycle_rank  for r in centre_flux]
    f2_reach_fix = [r.rstar_frame === nothing ? false : r.rstar_frame.reaches_rim for r in centre_flux]
    f2_nv_fix    = [r.rstar_frame === nothing ? 0     : r.rstar_frame.n_veins     for r in centre_flux]
    f2_tip_fix   = [r.rstar_frame === nothing ? NaN   : r.rstar_frame.tip_to_rim  for r in centre_flux]
    f2_pass_fix_vec = [r.rstar_frame !== nothing && r.rstar_frame.cycle_rank <= F2_MAX_CYCLE_RANK && r.rstar_frame.reaches_rim for r in centre_flux]
    f2_cr_fix_m,  f2_cr_fix_s  = mean_sd([c for c in f2_cr_fix if c >= 0])
    f2_nv_fix_m,  f2_nv_fix_s  = mean_sd(f2_nv_fix)
    f2_tip_fix_m, f2_tip_fix_s = mean_sd(f2_tip_fix)

    f2_measured = "rel $(count(f2_pass_vec))/$n_seeds pass (cr $(fmt_pm(f2_cr_rel_m, f2_cr_rel_s)), gap $(fmt_pm(f2_gap_rel_m, f2_gap_rel_s)), rim $(count(f2_reach_rel))/$n_seeds); fixed D>1 $(count(f2_pass_fix_vec))/$n_seeds (tip $(fmt_pm(f2_tip_fix_m, f2_tip_fix_s)))"
    f2_status = f2_pass ? "PASS" : "FAIL"

    # F3: U corridor — least-resistance path completed to target / Euclidean geodesic, + settle phase
    u_sp_dijk = shortest_path_length(lay_u)
    u_sp_eucl = U_EUCL_GEODESIC
    u_cl = centre_line_length(lay_u)
    u_cl_ratio_dijk = u_cl / u_sp_dijk
    u_cl_ratio_eucl = u_cl / u_sp_eucl

    f3_lr_ratios     = [r.f3_info === nothing ? NaN : r.f3_info.lr_ratio_eucl       for r in ucorridor_flux]
    f3_lr_ratios_dk  = [r.f3_info === nothing ? NaN : r.f3_info.lr_ratio_dijk       for r in ucorridor_flux]
    f3_lr_raw_ratios = [r.f3_info === nothing ? NaN : r.f3_info.lr_raw_ratio_eucl   for r in ucorridor_flux]
    f3_lr_lens       = [r.f3_info === nothing ? NaN : r.f3_info.lr_completed_length for r in ucorridor_flux]
    f3_lr_raw_lens   = [r.f3_info === nothing ? NaN : r.f3_info.lr_length           for r in ucorridor_flux]
    f3_to_dists      = [r.f3_info === nothing ? NaN : r.f3_info.to_dist             for r in ucorridor_flux]
    f3_mv_ratios     = [r.f3_info === nothing ? NaN : r.f3_info.mv_ratio_eucl       for r in ucorridor_flux]
    f3_mv_raw_ratios = [r.f3_info === nothing ? NaN : r.f3_info.mv_raw_ratio_eucl   for r in ucorridor_flux]
    f3_arr_nv_rel    = [r.f3_info === nothing ? 0   : r.f3_info.n_veins_rel         for r in ucorridor_flux]

    f3_lr_m,     f3_lr_s     = mean_sd(f3_lr_ratios)
    f3_lr_dk_m,  f3_lr_dk_s  = mean_sd(f3_lr_ratios_dk)
    f3_lr_len_m, f3_lr_len_s = mean_sd(f3_lr_lens)
    f3_td_m,     f3_td_s     = mean_sd(f3_to_dists)
    f3_mv_m,     f3_mv_s     = mean_sd(f3_mv_ratios)
    f3_mv_raw_m, f3_mv_raw_s = mean_sd(f3_mv_raw_ratios)
    f3_arr_nv_m, f3_arr_nv_s = mean_sd(f3_arr_nv_rel)

    f3_left_s_m,  f3_left_s_sd  = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.left_signed  for r in ucorridor_flux])
    f3_right_s_m, f3_right_s_sd = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.right_signed for r in ucorridor_flux])
    f3_bend_s_m,  f3_bend_s_sd  = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.bend_signed  for r in ucorridor_flux])
    f3_left_a_m,  _             = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.left_abs     for r in ucorridor_flux])
    f3_right_a_m, _             = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.right_abs    for r in ucorridor_flux])
    f3_bend_a_m,  _             = mean_sd([r.f3_info === nothing ? NaN : r.f3_info.offsets_lr.bend_abs     for r in ucorridor_flux])

    # Settle phase
    f3_s_ok         = [r.f3_info !== nothing && r.f3_info.settle !== nothing && r.f3_info.settle.ok for r in ucorridor_flux]
    f3_s_lr_ratios  = [r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.lr_ratio_eucl for r in ucorridor_flux]
    f3_s_mv_ratios  = [r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.mv_ratio_eucl for r in ucorridor_flux]
    f3_s_nv_rel     = [r.f3_info === nothing || r.f3_info.settle === nothing ? 0   : r.f3_info.settle.n_veins_rel   for r in ucorridor_flux]
    f3_s_cr_rel     = [r.f3_info === nothing || r.f3_info.settle === nothing ? -1  : r.f3_info.settle.cycle_rank_rel for r in ucorridor_flux]
    f3_s_nv_fix     = [r.f3_info === nothing || r.f3_info.settle === nothing ? 0   : r.f3_info.settle.n_veins_fixed for r in ucorridor_flux]
    f3_s_dmax       = [r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.max_D         for r in ucorridor_flux]
    f3_s_lr_m,  f3_s_lr_s  = mean_sd(f3_s_lr_ratios)
    f3_s_mv_m,  f3_s_mv_s  = mean_sd(f3_s_mv_ratios)
    f3_s_nv_m,  f3_s_nv_s  = mean_sd(f3_s_nv_rel)
    f3_s_cr_m,  f3_s_cr_s  = mean_sd([c for c in f3_s_cr_rel if c >= 0])
    f3_s_nfx_m, f3_s_nfx_s = mean_sd(f3_s_nv_fix)
    f3_s_dm_m,  f3_s_dm_s  = mean_sd(f3_s_dmax)
    f3_s_left_s_m,  f3_s_left_s_sd  = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.left_signed  for r in ucorridor_flux])
    f3_s_right_s_m, f3_s_right_s_sd = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.right_signed for r in ucorridor_flux])
    f3_s_bend_s_m,  f3_s_bend_s_sd  = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.bend_signed  for r in ucorridor_flux])
    f3_s_left_a_m,  _               = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.left_abs     for r in ucorridor_flux])
    f3_s_right_a_m, _               = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.right_abs    for r in ucorridor_flux])
    f3_s_bend_a_m,  _               = mean_sd([r.f3_info === nothing || r.f3_info.settle === nothing ? NaN : r.f3_info.settle.offsets_lr.bend_abs     for r in ucorridor_flux])

    f3_pass = isfinite(f3_lr_m) && abs(f3_lr_m - F3_TARGET_RATIO) <= F3_RATIO_TOL && f3_lr_m < u_cl_ratio_eucl
    f3_nondisc = abs(u_cl_ratio_eucl - F3_TARGET_RATIO) < F3_RATIO_TOL
    f3_status = (f3_pass ? "PASS" : "FAIL") * (f3_nondisc ? " / NON-DISCRIMINATING" : "")
    f3_measured = "arrival LR $(fmt_pm(f3_lr_m, f3_lr_s; digits = 4)) (widest $(fmt_pm(f3_mv_m, f3_mv_s; digits = 4)), cl $(fmt_f(u_cl_ratio_eucl; digits = 3))); settle $(fmt_pm(f3_s_lr_m, f3_s_lr_s; digits = 4)) (veins $(fmt_pm(f3_s_nv_m, f3_s_nv_s; digits = 1)))"

    # F4: Coupling creates lobes at r̄ = 60, 80, 100, 120 (judged at 100 only)
    f4_by_r = Dict{Float64,Any}()
    for R in F4_RADII
        fx = Float64[haskey(r.r_snaps, R) ? r.r_snaps[R].frame.r_std : NaN for r in centre_flux]
        un = Float64[haskey(r.r_snaps, R) ? r.r_snaps[R].frame.r_std : NaN for r in centre_uniform]
        fm, fs = mean_sd(fx)
        um, us = mean_sd(un)
        rat = (isfinite(fm) && isfinite(um) && um > 0.0) ? fm / um : NaN
        pv = mann_whitney_p(fx, un; tail = :right)
        f4_by_r[R] = (
            R = R,
            flux_per_seed = fx, uniform_per_seed = un,
            flux_n = count(isfinite, fx), uniform_n = count(isfinite, un),
            flux_mean = fm, flux_sd = fs,
            uniform_mean = um, uniform_sd = us,
            ratio = rat, mw_p_right = pv,
        )
    end
    f4_100 = f4_by_r[R_STAR_CENTRE]
    f4_pass = isfinite(f4_100.ratio) && f4_100.ratio >= F4_MIN_RATIO &&
              isfinite(f4_100.mw_p_right) && f4_100.mw_p_right < F4_MAX_PVAL
    f4_status = f4_pass ? "PASS" : "FAIL"
    f4_60, f4_80, f4_120 = f4_by_r[60.0], f4_by_r[80.0], f4_by_r[120.0]
    f4_120_str = f4_120.flux_n > 0 ?
        "r̄=120 ratio $(fmt_f(f4_120.ratio; digits = 2)) ($(f4_120.flux_n)/$n_seeds)" :
        "r̄=120 flux 0/$n_seeds before wall"
    f4_measured = "r̄=100: flux $(fmt_pm(f4_100.flux_mean, f4_100.flux_sd)) vs unif $(fmt_pm(f4_100.uniform_mean, f4_100.uniform_sd)), ratio $(fmt_f(f4_100.ratio; digits = 2)), p=$(fmt_f(f4_100.mw_p_right; digits = 5)); r̄=60/80 ratios $(fmt_f(f4_60.ratio; digits = 2))/$(fmt_f(f4_80.ratio; digits = 2)); $f4_120_str"

    # F5 (redesigned): baseline (Q0=1, fill=308) vs fill×2 (Q0=1, fill=616), relative trunk gap at R*=100
    f5_base_rel = Float64[r.rstar_rel === nothing ? NaN : r.rstar_rel.trunk_gap_rel for r in centre_flux]
    f5_fast_rel = Float64[r.rstar_rel === nothing ? NaN : r.rstar_rel.trunk_gap_rel for r in centre_flux_fast_front]
    f5_bm, f5_bs = mean_sd(f5_base_rel)
    f5_fm, f5_fs = mean_sd(f5_fast_rel)
    f5_delta = f5_fm - f5_bm
    f5_dir = !isfinite(f5_delta) ? "undefined" : (f5_delta > 0 ? "increased" : (f5_delta < 0 ? "decreased" : "unchanged"))
    f5_p_gt  = mann_whitney_p(f5_fast_rel, f5_base_rel; tail = :right)
    f5_p_two = mann_whitney_p(f5_fast_rel, f5_base_rel; tail = :both)
    f5_pass = isfinite(f5_delta) && f5_delta > 0.0 && isfinite(f5_p_gt) && f5_p_gt < F5_MAX_PVAL
    f5_status = f5_pass ? "PASS" : "FAIL"
    # Secondary fixed D>1 tip_to_rim for F5
    f5_base_fix = Float64[r.rstar_frame === nothing ? NaN : r.rstar_frame.tip_to_rim for r in centre_flux]
    f5_fast_fix = Float64[r.rstar_frame === nothing ? NaN : r.rstar_frame.tip_to_rim for r in centre_flux_fast_front]
    f5_bfm, f5_bfs = mean_sd(f5_base_fix)
    f5_ffm, f5_ffs = mean_sd(f5_fast_fix)
    f5_measured = "base $(fmt_pm(f5_bm, f5_bs)) vs fill×2 $(fmt_pm(f5_fm, f5_fs)) (Δ=$(fmt_f(f5_delta; digits = 2)), $f5_dir, one-sided p=$(fmt_f(f5_p_gt; digits = 5)))"

    # F5b (REPORTED): v1 design (Q0=2, fill=154) with the new relative trunk gap metric
    f5b_fast_rel = Float64[r.rstar_rel === nothing ? NaN : r.rstar_rel.trunk_gap_rel for r in centre_flux_fast_q0]
    f5b_fm, f5b_fs = mean_sd(f5b_fast_rel)
    f5b_delta = f5b_fm - f5_bm
    f5b_dir = !isfinite(f5b_delta) ? "undefined" : (f5b_delta > 0 ? "increased" : (f5b_delta < 0 ? "decreased" : "unchanged"))
    f5b_p_gt  = mann_whitney_p(f5b_fast_rel, f5_base_rel; tail = :right)
    f5b_p_two = mann_whitney_p(f5b_fast_rel, f5_base_rel; tail = :both)
    f5b_fast_fix = Float64[r.rstar_frame === nothing ? NaN : r.rstar_frame.tip_to_rim for r in centre_flux_fast_q0]
    f5b_ffm, f5b_ffs = mean_sd(f5b_fast_fix)
    f5b_measured = "base $(fmt_pm(f5_bm, f5_bs)) vs Q0×2/fill÷2 $(fmt_pm(f5b_fm, f5b_fs)) (Δ=$(fmt_f(f5b_delta; digits = 2)), $f5b_dir, p_two=$(fmt_f(f5b_p_two; digits = 4)))"

    # F6: No re-invasion (never shrinks, no cell filled twice) across all runs
    f6_n_shrunk = count(r -> r.shrunk, all_runs)
    f6_n_double = count(r -> r.double_filled, all_runs)
    f6_pass = (f6_n_shrunk == 0 && f6_n_double == 0)
    f6_status = f6_pass ? "PASS" : "FAIL"
    f6_measured = "$f6_n_shrunk/$(length(all_runs)) shrunk, $f6_n_double/$(length(all_runs)) double-filled"

    # F7: Isotropic -> digitated transition (centre, flux) — REPORTED, unchanged from v1
    f7_bases = [r.iso_base for r in centre_flux]
    f7_ts = [r.f7_t for r in centre_flux]
    f7_rs = [r.f7_r for r in centre_flux]
    f7_bm, f7_bs = mean_sd(f7_bases)
    f7_tm, f7_ts_sd = mean_sd(f7_ts)
    f7_rm, f7_rs_sd = mean_sd(f7_rs)
    f7_n_cross = count(isfinite, f7_ts)
    f7_measured = "$f7_n_cross/$n_seeds crossed 2× baseline; t=$(fmt_pm(f7_tm, f7_ts_sd; digits = 1)), r̄=$(fmt_pm(f7_rm, f7_rs_sd; digits = 1))"

    # F8: Front speed calibration (centre, uniform & flux) — REPORTED, unchanged from v1
    f8_u_cells = [r.speed_cells for r in centre_uniform]
    f8_f_cells = [r.speed_cells for r in centre_flux]
    f8_um, f8_us = mean_sd(f8_u_cells)
    f8_fm, f8_fs = mean_sd(f8_f_cells)
    f8_u_mm_m, f8_u_mm_s = f8_um * CELL_SIZE_MM, f8_us * CELL_SIZE_MM
    f8_f_mm_m, f8_f_mm_s = f8_fm * CELL_SIZE_MM, f8_fs * CELL_SIZE_MM
    f8_measured = "unif $(fmt_pm(f8_um, f8_us)) ($(fmt_pm(f8_u_mm_m, f8_u_mm_s; digits = 3)) mm/tu); flux $(fmt_pm(f8_fm, f8_fs)) ($(fmt_pm(f8_f_mm_m, f8_f_mm_s; digits = 3)) mm/tu)"

    # F9: Corner layout at R*=150 — primary relative (0.1*max D + trunk_reach in 45°±22.5°), fixed D>1 alongside
    f9_f_rel_reach = [r.corner_rel !== nothing && r.corner_rel.sector_reaches for r in corner_flux]
    f9_u_rel_reach = [r.corner_rel !== nothing && r.corner_rel.sector_reaches for r in corner_uniform]
    f9_f_rel_gap   = [r.corner_rel === nothing ? NaN : r.corner_rel.sector_gap for r in corner_flux]
    f9_u_rel_gap   = [r.corner_rel === nothing ? NaN : r.corner_rel.sector_gap for r in corner_uniform]
    f9_f_any_gap   = [r.corner_rel === nothing ? NaN : r.corner_rel.any_gap    for r in corner_flux]
    f9_u_any_gap   = [r.corner_rel === nothing ? NaN : r.corner_rel.any_gap    for r in corner_uniform]
    f9_f_fix_reach = [r.corner_fixed for r in corner_flux]
    f9_u_fix_reach = [r.corner_fixed for r in corner_uniform]
    f9_f_arr = [r.arrival_time === nothing ? NaN : r.arrival_time for r in corner_flux]
    f9_u_arr = [r.arrival_time === nothing ? NaN : r.arrival_time for r in corner_uniform]
    f9_f_std = [r.rstar_frame === nothing ? NaN : r.rstar_frame.r_std for r in corner_flux]
    f9_u_std = [r.rstar_frame === nothing ? NaN : r.rstar_frame.r_std for r in corner_uniform]
    f9_fgm, f9_fgs = mean_sd(f9_f_rel_gap)
    f9_ugm, f9_ugs = mean_sd(f9_u_rel_gap)
    f9_fam, f9_fas = mean_sd(f9_f_arr)
    f9_uam, f9_uas = mean_sd(f9_u_arr)
    f9_fsm, f9_fss = mean_sd(f9_f_std)
    f9_usm, f9_uss = mean_sd(f9_u_std)
    f9_measured = "rel flux $(count(f9_f_rel_reach))/$n_seeds (gap $(fmt_pm(f9_fgm, f9_fgs))), unif $(count(f9_u_rel_reach))/$n_seeds (gap $(fmt_pm(f9_ugm, f9_ugs))); fixed D>1 $(count(f9_f_fix_reach))/$n_seeds; arr $(fmt_pm(f9_fam, f9_fas; digits = 1)) vs $(fmt_pm(f9_uam, f9_uas; digits = 1))"

    # D1 diagnostic (REPORTED): flux vs uniform at matched t = 40, 80, 120 and matched r̄ = 60, 100
    function summarize_d1_time(T::Float64)
        f_dm = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].rel.max_D         : NaN for r in centre_flux]
        u_dm = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].rel.max_D         : NaN for r in centre_uniform]
        f_nv = Float64[haskey(r.t_snaps, T) ? Float64(r.t_snaps[T].rel.n_veins_rel) : NaN for r in centre_flux]
        u_nv = Float64[haskey(r.t_snaps, T) ? Float64(r.t_snaps[T].rel.n_veins_rel) : NaN for r in centre_uniform]
        f_gp = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].rel.trunk_gap_rel : NaN for r in centre_flux]
        u_gp = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].rel.trunk_gap_rel : NaN for r in centre_uniform]
        f_rm = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].r_mean            : NaN for r in centre_flux]
        u_rm = Float64[haskey(r.t_snaps, T) ? r.t_snaps[T].r_mean            : NaN for r in centre_uniform]
        return (
            key = "t=$(Int(T))",
            flux_max_D = mean_sd(f_dm), unif_max_D = mean_sd(u_dm),
            flux_n_veins = mean_sd(f_nv), unif_n_veins = mean_sd(u_nv),
            flux_gap = mean_sd(f_gp), unif_gap = mean_sd(u_gp),
            flux_r_mean = mean_sd(f_rm), unif_r_mean = mean_sd(u_rm),
            flux_n = count(isfinite, f_dm), unif_n = count(isfinite, u_dm),
            per_seed = Dict(
                "flux_max_D" => f_dm, "unif_max_D" => u_dm,
                "flux_n_veins" => f_nv, "unif_n_veins" => u_nv,
                "flux_trunk_gap" => f_gp, "unif_trunk_gap" => u_gp,
                "flux_r_mean" => f_rm, "unif_r_mean" => u_rm,
            ),
        )
    end

    function summarize_d1_radius(R::Float64)
        f_dm = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? r.r_snaps[R].rel.max_D         : NaN for r in centre_flux]
        u_dm = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? r.r_snaps[R].rel.max_D         : NaN for r in centre_uniform]
        f_nv = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? Float64(r.r_snaps[R].rel.n_veins_rel) : NaN for r in centre_flux]
        u_nv = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? Float64(r.r_snaps[R].rel.n_veins_rel) : NaN for r in centre_uniform]
        f_gp = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? r.r_snaps[R].rel.trunk_gap_rel : NaN for r in centre_flux]
        u_gp = Float64[haskey(r.r_snaps, R) && r.r_snaps[R].rel !== nothing ? r.r_snaps[R].rel.trunk_gap_rel : NaN for r in centre_uniform]
        f_tm = Float64[haskey(r.r_snaps, R) ? r.r_snaps[R].frame.t : NaN for r in centre_flux]
        u_tm = Float64[haskey(r.r_snaps, R) ? r.r_snaps[R].frame.t : NaN for r in centre_uniform]
        return (
            key = "r=$(Int(R))",
            flux_max_D = mean_sd(f_dm), unif_max_D = mean_sd(u_dm),
            flux_n_veins = mean_sd(f_nv), unif_n_veins = mean_sd(u_nv),
            flux_gap = mean_sd(f_gp), unif_gap = mean_sd(u_gp),
            flux_t = mean_sd(f_tm), unif_t = mean_sd(u_tm),
            flux_n = count(isfinite, f_dm), unif_n = count(isfinite, u_dm),
            per_seed = Dict(
                "flux_max_D" => f_dm, "unif_max_D" => u_dm,
                "flux_n_veins" => f_nv, "unif_n_veins" => u_nv,
                "flux_trunk_gap" => f_gp, "unif_trunk_gap" => u_gp,
                "flux_t" => f_tm, "unif_t" => u_tm,
            ),
        )
    end

    d1_t = Dict(T => summarize_d1_time(T) for T in D1_TIMES)
    d1_r = Dict(R => summarize_d1_radius(R) for R in D1_RADII)
    d1_t120 = d1_t[120.0]
    d1_r100 = d1_r[100.0]
    d1_measured = "t=120 maxD $(fmt_pm(d1_t120.flux_max_D...)) vs $(fmt_pm(d1_t120.unif_max_D...)), veins $(fmt_pm(d1_t120.flux_n_veins...; digits=1)) vs $(fmt_pm(d1_t120.unif_n_veins...; digits=1)), gap $(fmt_pm(d1_t120.flux_gap...)) vs $(fmt_pm(d1_t120.unif_gap...)); r̄=100 maxD $(fmt_pm(d1_r100.flux_max_D...)) vs $(fmt_pm(d1_r100.unif_max_D...)), gap $(fmt_pm(d1_r100.flux_gap...)) vs $(fmt_pm(d1_r100.unif_gap...))"

    # Check for unexpected stops or stalls
    expected_stop = Dict(
        "centre_flux"            => :wall,
        "centre_uniform"         => :wall,
        "centre_flux_fast_front" => :wall,
        "centre_flux_fast_q0"    => :wall,
        "ucorridor_flux"         => :far,
        "corner_flux"            => :far,
        "corner_uniform"         => :far,
    )
    anomalies = Any[]
    for r in all_runs
        exp_r = expected_stop[r.case_name]
        if r.reason != exp_r
            push!(anomalies, Dict(
                "case"     => r.case_name,
                "seed"     => r.seed,
                "expected" => String(exp_r),
                "actual"   => String(r.reason),
                "final_t"  => r.final_t,
                "error"    => r.err_msg,
            ))
        end
    end

    # ── Load v1 for comparison ───────────────────────────────────────────────
    v1_rep = load_v1_report(out_root)
    function v1_str(chk::String)
        v1_rep === nothing && return "n/a (v1 report.json missing)"
        chks = v1_rep["checks"]
        haskey(chks, chk) || return "— (new in v2)"
        c = chks[chk]
        return "$(c["status"]): $(c["measured"])"
    end

    # ── Build report_v2.md ───────────────────────────────────────────────────
    rows = [
        ("F1",  f1_measured,  "1 component and holes ≤ 2 at R*=$(Int(R_STAR_CENTRE)) (all seeds)", f1_status),
        ("F2",  f2_measured,  "relative thick veins (D ≥ 0.1·max D): cycle rank ≤ 2 and trunk_reach gap ≤ 10 at R*=$(Int(R_STAR_CENTRE)) (all seeds)", f2_status),
        ("F3",  f3_measured,  "at-arrival least-resistance path completed to target / Euclidean geodesic = 1.06 ± 0.03, below centre-line ratio 1.230", f3_status),
        ("F4",  f4_measured,  "flux/unif r(θ) std ≥ 1.5 and one-sided MW p < 0.01 at r̄=100 (all four radii 60/80/100/120 reported)", f4_status),
        ("F5",  f5_measured,  "fill × 2 at fixed Q0=1 increases relative trunk gap at R*=$(Int(R_STAR_CENTRE)), one-sided MW p < 0.05", f5_status),
        ("F5b", f5b_measured, "REPORTED: v1 design (Q0=2, fill=154) with relative trunk gap at R*=$(Int(R_STAR_CENTRE))", "REPORTED"),
        ("F6",  f6_measured,  "body never shrinks, no cell filled twice", f6_status),
        ("F7",  f7_measured,  "REPORTED: first t, r̄ with r_std/r̄ > 2× isotropic baseline", "REPORTED"),
        ("F8",  f8_measured,  "REPORTED: middle-half front speed (1 cell = 0.2 mm)", "REPORTED"),
        ("F9",  f9_measured,  "REPORTED: corner relative trunk reach toward (235,235) ±$(F9_ANGLE_TOL_DEG)° at R*=$(Int(R_STAR_CORNER)), arrival t", "REPORTED"),
        ("D1",  d1_measured,  "REPORTED: flux vs uniform at matched t=40/80/120 and r̄=60/100 (max D, thick veins, trunk gap)", "REPORTED"),
    ]

    # Flux wall-contact summary for F4 r̄=120 note
    cf_end_rm_m, cf_end_rm_s = mean_sd([r.final_r_mean for r in centre_flux])
    cf_end_rs_m, cf_end_rs_s = mean_sd([r.final_r_std  for r in centre_flux])
    cf_end_t_m,  cf_end_t_s  = mean_sd([r.final_t      for r in centre_flux])
    cu_end_t_m,  cu_end_t_s  = mean_sd([r.final_t      for r in centre_uniform])

    md = IOBuffer()
    println(md, "# FrontVein Fidelity Report v2 (Milestone M15)")
    println(md)
    println(md, "- **M15 measurement changes over v1:** (1) main vein = hydraulic `least_resistance_path` (edge cost `L/D`), with widest path `main_vein_path` reported alongside; (2) F2 and F9 use relative thick-vein threshold `D ≥ 0.1·max D` (`thick_mask`, `trunk_reach`), with fixed `D > 1.0` reported alongside; (3) F3 completes the arrival path to the target by its straight-line remainder and adds a 20-tu post-arrival settle phase (body fixed, target node as only sink, REPORTED); (4) F4 reports `r(θ)` std at `r̄ = 60, 80, 100, 120` (pass rule at 100 only); (5) F5 redesigned to `fill × 2` (`616`) at fixed `Q0 = 1.0` (front twice as fast, same vein flux; Schenz Fig. 7 analogue) with one-sided MW `p < 0.05`, keeping v1's `Q0 × 2, fill ÷ 2` as `F5b` (REPORTED); (6) new `D1` diagnostic (REPORTED) comparing flux vs uniform at matched `t = 40, 80, 120` and matched `r̄ = 60, 100`. No model dynamics or parameters were modified.")
    println(md, "- **Model build:** Task 077a dynamics + Task 079 Observe v2 (`least_resistance_path`, `thick_mask`, `trunk_reach`).")
    println(md, "- **Seeds:** 1–$n_seeds (`$(length(all_runs))` total runs across 7 cases; per-run outputs under `v2/<case>/seed_<k>/`)")
    println(md, "- **Wall-clock time:** $(round(total_wall_s; digits = 1)) s")
    println(md, "- **R\\*:** $(Int(R_STAR_CENTRE)) cells (centre), $(Int(R_STAR_CORNER)) cells (corner)")
    println(md, "- **Unexpected stops / stalls:** $(length(anomalies))")
    println(md)
    println(md, "| Check | Measured | Criterion | Status |")
    println(md, "|---|---|---|---|")
    for (chk, meas, crit, st) in rows
        println(md, "| $chk | $meas | $crit | $st |")
    end
    println(md)
    println(md, "## Per-Check Notes")
    println(md)
    println(md, "- **F1 (Contiguous sheet):** Centre flux at R* = $(Int(R_STAR_CENTRE)): $(count(f1_pass_vec))/$n_seeds seeds passed (components = $(f1_comps), holes = $(f1_holes), mean $(fmt_pm(f1_holes_m, f1_holes_s))).")
    println(md, "- **F2 (Tree coarsening and trunks):** Centre flux at R* = $(Int(R_STAR_CENTRE)) with relative threshold `D ≥ 0.1·max D` (mean max D = $(fmt_pm(f2_dmax_m, f2_dmax_s))): $(count(f2_pass_vec))/$n_seeds passed; thick veins = $(fmt_pm(f2_nv_rel_m, f2_nv_rel_s)), cycle rank = $(fmt_pm(f2_cr_rel_m, f2_cr_rel_s)), `trunk_reach` gap = $(fmt_pm(f2_gap_rel_m, f2_gap_rel_s)) cells (within $(Int(RIM_TOL_CELLS)) cells of rim in $(count(f2_reach_rel))/$n_seeds seeds). Fixed `D > 1.0` alongside: $(count(f2_pass_fix_vec))/$n_seeds passed; thick veins = $(fmt_pm(f2_nv_fix_m, f2_nv_fix_s)), cycle rank = $(fmt_pm(f2_cr_fix_m, f2_cr_fix_s)), tip-to-rim = $(fmt_pm(f2_tip_fix_m, f2_tip_fix_s)) cells (rim $(count(f2_reach_fix))/$n_seeds).")
    println(md, "- **F3 (U-corridor centre-in-centre + settle):** At arrival (stop `:far` within 5 cells of target; endpoint remainder = $(fmt_pm(f3_td_m, f3_td_s; digits = 2)) cells), the completed `least_resistance_path` length is $(fmt_pm(f3_lr_len_m, f3_lr_len_s; digits = 2)) cells → ratio to exact Euclidean geodesic ($(fmt_f(u_sp_eucl; digits = 4))) = **$(fmt_pm(f3_lr_m, f3_lr_s; digits = 4))** (centre-line ratio = $(fmt_f(u_cl_ratio_eucl; digits = 3)); Dijkstra denominator ratio = $(fmt_pm(f3_lr_dk_m, f3_lr_dk_s; digits = 4))). Secondary `main_vein_path` (widest) completed ratio = $(fmt_pm(f3_mv_m, f3_mv_s; digits = 4)) (uncompleted raw = $(fmt_pm(f3_mv_raw_m, f3_mv_raw_s; digits = 4))). Arrival lateral offsets of LR path (signed + toward inner wall; mean |offset| in parentheses): left arm $(fmt_pm(f3_left_s_m, f3_left_s_sd)) ($(fmt_f(f3_left_a_m; digits = 2))), right arm $(fmt_pm(f3_right_s_m, f3_right_s_sd)) ($(fmt_f(f3_right_a_m; digits = 2))), bend $(fmt_pm(f3_bend_s_m, f3_bend_s_sd)) ($(fmt_f(f3_bend_a_m; digits = 2))) cells; arrival thick veins (rel 0.1) = $(fmt_pm(f3_arr_nv_m, f3_arr_nv_s; digits = 1)). " *
        (f3_nondisc ? "Marked **NON-DISCRIMINATING**. " : "") *
        "**Settle phase (REPORTED; $(Int(F3_SETTLE_DURATION)) tu = $(round(Int, F3_SETTLE_DURATION / 0.1)) steps, body fixed, target node as only sink; ok $(count(f3_s_ok))/$n_seeds):** completed LR ratio = **$(fmt_pm(f3_s_lr_m, f3_s_lr_s; digits = 4))** (widest = $(fmt_pm(f3_s_mv_m, f3_s_mv_s; digits = 4))); settled lateral offsets: left arm $(fmt_pm(f3_s_left_s_m, f3_s_left_s_sd)) ($(fmt_f(f3_s_left_a_m; digits = 2))), right arm $(fmt_pm(f3_s_right_s_m, f3_s_right_s_sd)) ($(fmt_f(f3_s_right_a_m; digits = 2))), bend $(fmt_pm(f3_s_bend_s_m, f3_s_bend_s_sd)) ($(fmt_f(f3_s_bend_a_m; digits = 2))) cells; thick veins after settling = $(fmt_pm(f3_s_nv_m, f3_s_nv_s; digits = 1)) (rel 0.1; cycle rank $(fmt_pm(f3_s_cr_m, f3_s_cr_s; digits = 2)), max D $(fmt_pm(f3_s_dm_m, f3_s_dm_s; digits = 2)), fixed D>1 = $(fmt_pm(f3_s_nfx_m, f3_s_nfx_s; digits = 1))).")
    f4_parts = String[]
    for R in F4_RADII
        d = f4_by_r[R]
        push!(f4_parts, "r̄=$(Int(R)): flux $(fmt_pm(d.flux_mean, d.flux_sd)) (n=$(d.flux_n)/$n_seeds) vs unif $(fmt_pm(d.uniform_mean, d.uniform_sd)) (n=$(d.uniform_n)/$n_seeds), ratio=$(fmt_f(d.ratio; digits = 3)), p=$(fmt_f(d.mw_p_right; digits = 6))")
    end
    println(md, "- **F4 (Coupling creates lobes):** Stage profile across radii — " * join(f4_parts, "; ") * ". Pass criterion evaluated at r̄ = 100 only. Note: centre-flux hits `:wall` at final r̄ = $(fmt_pm(cf_end_rm_m, cf_end_rm_s)) cells (t = $(fmt_pm(cf_end_t_m, cf_end_t_s; digits = 1)), final r_std = $(fmt_pm(cf_end_rs_m, cf_end_rs_s)) cells) before r̄ reaches 120, whereas uniform runs to t = $(fmt_pm(cu_end_t_m, cu_end_t_s; digits = 1)).")
    println(md, "- **F5 (Front speed vs vein lag — redesigned):** Baseline (`Q0 = 1.0, fill = 308.0`) vs fast front (`Q0 = $(F5_FAST_FRONT_Q0), fill = $(F5_FAST_FRONT_FILL)`, front twice as fast with vein flux fixed; Schenz Fig. 7 analogue). At R* = $(Int(R_STAR_CENTRE)), relative `trunk_reach` gap was $(fmt_pm(f5_bm, f5_bs)) cells (baseline) vs $(fmt_pm(f5_fm, f5_fs)) cells (fill×2): Δ = $(fmt_f(f5_delta; digits = 2)) cells ($f5_dir), one-sided MW (fast > base) p = $(fmt_f(f5_p_gt; digits = 6)) (two-sided p = $(fmt_f(f5_p_two; digits = 6))). Fixed D>1 tip-to-rim alongside: baseline $(fmt_pm(f5_bfm, f5_bfs)) vs fill×2 $(fmt_pm(f5_ffm, f5_ffs)) cells.")
    println(md, "- **F5b (v1 design with new metric — REPORTED):** Baseline (`Q0 = 1.0, fill = 308.0`) vs v1 design (`Q0 = $(F5B_FAST_Q0), fill = $(F5B_FAST_FILL)`, area rate fixed at 308 cells/tu, vein flux doubled). At R* = $(Int(R_STAR_CENTRE)), relative `trunk_reach` gap was $(fmt_pm(f5_bm, f5_bs)) cells (baseline) vs $(fmt_pm(f5b_fm, f5b_fs)) cells (Q0×2/fill÷2): Δ = $(fmt_f(f5b_delta; digits = 2)) cells ($f5b_dir), two-sided MW p = $(fmt_f(f5b_p_two; digits = 6)) (one-sided > p = $(fmt_f(f5b_p_gt; digits = 6))). Fixed D>1 tip-to-rim alongside: baseline $(fmt_pm(f5_bfm, f5_bfs)) vs Q0×2/fill÷2 $(fmt_pm(f5b_ffm, f5b_ffs)) cells.")
    println(md, "- **F6 (No re-invasion):** Checked every step across all $(length(all_runs)) runs (7 cases × $n_seeds seeds): $f6_n_shrunk runs shrank, $f6_n_double runs filled any cell twice.")
    println(md, "- **F7 (Isotropic → digitated):** Baseline defined as mean(r_std / r̄) over recorded frames with $(Int(F7_BASE_R_LO)) ≤ r̄ ≤ $(Int(F7_BASE_R_HI)) cells (baseline = $(fmt_pm(f7_bm, f7_bs; digits = 4))). $f7_n_cross/$n_seeds centre-flux seeds exceeded 2× baseline before hitting the wall, first at t = $(fmt_pm(f7_tm, f7_ts_sd; digits = 2)), r̄ = $(fmt_pm(f7_rm, f7_rs_sd; digits = 2)) cells.")
    println(md, "- **F8 (Front speed calibration):** Middle-half (25–75% of run time) OLS slope of r̄ vs t: uniform = $(fmt_pm(f8_um, f8_us; digits = 3)) cells/tu = $(fmt_pm(f8_u_mm_m, f8_u_mm_s; digits = 4)) mm/tu; flux = $(fmt_pm(f8_fm, f8_fs; digits = 3)) cells/tu = $(fmt_pm(f8_f_mm_m, f8_f_mm_s; digits = 4)) mm/tu (at 1 cell = $(CELL_SIZE_MM) mm).")
    println(md, "- **F9 (Corner layout — REPORTED):** At R* = $(Int(R_STAR_CORNER)) (0–90° quadrant profile), sector toward (235, 235) ±$(F9_ANGLE_TOL_DEG)°: relative threshold (`D ≥ 0.1·max D`, `trunk_reach` over sector frontier) reached within $(Int(RIM_TOL_CELLS)) cells of the rim in $(count(f9_f_rel_reach))/$n_seeds flux seeds (sector gap $(fmt_pm(f9_fgm, f9_fgs)) cells) vs $(count(f9_u_rel_reach))/$n_seeds uniform seeds (sector gap $(fmt_pm(f9_ugm, f9_ugs)) cells). Fixed `D > 1.0` alongside: flux $(count(f9_f_fix_reach))/$n_seeds vs uniform $(count(f9_u_fix_reach))/$n_seeds. Arrival time within 5 cells of (235, 235): flux $(fmt_pm(f9_fam, f9_fas; digits = 2)) vs uniform $(fmt_pm(f9_uam, f9_uas; digits = 2)). Quadrant r(θ) std at R*: flux $(fmt_pm(f9_fsm, f9_fss; digits = 2)) vs uniform $(fmt_pm(f9_usm, f9_uss; digits = 2)) cells.")
    println(md, "- **D1 (Matched-time & matched-radius flux vs uniform diagnostic — REPORTED):** Compares `max D`, relative thick-vein count (`D ≥ 0.1·max D`), and relative `trunk_reach` gap between `centre_flux` and `centre_uniform` to test whether uniform's thicker trunks in the demo were real or a runtime artefact (uniform runs to t ≈ $(fmt_f(cu_end_t_m; digits = 1)) vs flux t ≈ $(fmt_f(cf_end_t_m; digits = 1))).")
    println(md)
    println(md, "| Slice | Flux max D | Unif max D | Flux thick veins | Unif thick veins | Flux trunk gap | Unif trunk gap | Context |")
    println(md, "|---|---|---|---|---|---|---|---|")
    for T in D1_TIMES
        s = d1_t[T]
        println(md, "| t = $(Int(T)) | $(fmt_pm(s.flux_max_D...)) | $(fmt_pm(s.unif_max_D...)) | $(fmt_pm(s.flux_n_veins...; digits=1)) | $(fmt_pm(s.unif_n_veins...; digits=1)) | $(fmt_pm(s.flux_gap...)) | $(fmt_pm(s.unif_gap...)) | r̄ flux $(fmt_pm(s.flux_r_mean...; digits=1)) vs unif $(fmt_pm(s.unif_r_mean...; digits=1)) |")
    end
    for R in D1_RADII
        s = d1_r[R]
        println(md, "| r̄ = $(Int(R)) | $(fmt_pm(s.flux_max_D...)) | $(fmt_pm(s.unif_max_D...)) | $(fmt_pm(s.flux_n_veins...; digits=1)) | $(fmt_pm(s.unif_n_veins...; digits=1)) | $(fmt_pm(s.flux_gap...)) | $(fmt_pm(s.unif_gap...)) | t flux $(fmt_pm(s.flux_t...; digits=1)) vs unif $(fmt_pm(s.unif_t...; digits=1)) |")
    end

    if !isempty(anomalies)
        println(md)
        println(md, "## Unexpected Stops / Stalls")
        for a in anomalies
            println(md, "- `$(a["case"])` seed $(a["seed"]): expected `$(a["expected"])`, got `$(a["actual"])` at t=$(a["final_t"]) $(isempty(a["error"]) ? "" : "($(a["error"]))")")
        end
    end

    println(md)
    println(md, "## Changes from v1")
    println(md)
    println(md, "| Check | v1 (M14) | v2 (M15) |")
    println(md, "|---|---|---|")
    println(md, "| F1 | $(v1_str("F1")) | $f1_status: $f1_measured |")
    println(md, "| F2 | $(v1_str("F2")) | $f2_status: $f2_measured |")
    println(md, "| F3 | $(v1_str("F3")) | $f3_status: $f3_measured |")
    println(md, "| F4 | $(v1_str("F4")) | $f4_status: $f4_measured |")
    println(md, "| F5 | $(v1_str("F5")) | $f5_status: $f5_measured |")
    println(md, "| F5b | $(v1_str("F5")) (v1 F5 design, fixed D>1) | REPORTED: $f5b_measured |")
    println(md, "| F6 | $(v1_str("F6")) | $f6_status: $f6_measured |")
    println(md, "| F7 | $(v1_str("F7")) | REPORTED: $f7_measured |")
    println(md, "| F8 | $(v1_str("F8")) | REPORTED: $f8_measured |")
    println(md, "| F9 | $(v1_str("F9")) | REPORTED: $f9_measured |")
    println(md, "| D1 | — (new in v2) | REPORTED: $d1_measured |")

    open(joinpath(out_root, "report_v2.md"), "w") do io
        write(io, String(take!(md)))
    end

    # ── Write report_v2.json ─────────────────────────────────────────────────
    f4_json_radii = Dict{String,Any}()
    for R in F4_RADII
        d = f4_by_r[R]
        f4_json_radii[string(Int(R))] = Dict(
            "flux_n" => d.flux_n, "uniform_n" => d.uniform_n,
            "flux_mean" => d.flux_mean, "flux_sd" => d.flux_sd,
            "uniform_mean" => d.uniform_mean, "uniform_sd" => d.uniform_sd,
            "ratio" => d.ratio, "mw_p_right" => d.mw_p_right,
            "flux_per_seed" => d.flux_per_seed, "uniform_per_seed" => d.uniform_per_seed,
        )
    end

    d1_json_t = Dict{String,Any}()
    for T in D1_TIMES
        s = d1_t[T]
        d1_json_t[string(Int(T))] = Dict(
            "flux_n" => s.flux_n, "unif_n" => s.unif_n,
            "flux_max_D_mean" => s.flux_max_D[1], "flux_max_D_sd" => s.flux_max_D[2],
            "unif_max_D_mean" => s.unif_max_D[1], "unif_max_D_sd" => s.unif_max_D[2],
            "flux_n_veins_mean" => s.flux_n_veins[1], "flux_n_veins_sd" => s.flux_n_veins[2],
            "unif_n_veins_mean" => s.unif_n_veins[1], "unif_n_veins_sd" => s.unif_n_veins[2],
            "flux_trunk_gap_mean" => s.flux_gap[1], "flux_trunk_gap_sd" => s.flux_gap[2],
            "unif_trunk_gap_mean" => s.unif_gap[1], "unif_trunk_gap_sd" => s.unif_gap[2],
            "flux_r_mean" => s.flux_r_mean[1], "unif_r_mean" => s.unif_r_mean[1],
            "per_seed" => s.per_seed,
        )
    end
    d1_json_r = Dict{String,Any}()
    for R in D1_RADII
        s = d1_r[R]
        d1_json_r[string(Int(R))] = Dict(
            "flux_n" => s.flux_n, "unif_n" => s.unif_n,
            "flux_max_D_mean" => s.flux_max_D[1], "flux_max_D_sd" => s.flux_max_D[2],
            "unif_max_D_mean" => s.unif_max_D[1], "unif_max_D_sd" => s.unif_max_D[2],
            "flux_n_veins_mean" => s.flux_n_veins[1], "flux_n_veins_sd" => s.flux_n_veins[2],
            "unif_n_veins_mean" => s.unif_n_veins[1], "unif_n_veins_sd" => s.unif_n_veins[2],
            "flux_trunk_gap_mean" => s.flux_gap[1], "flux_trunk_gap_sd" => s.flux_gap[2],
            "unif_trunk_gap_mean" => s.unif_gap[1], "unif_trunk_gap_sd" => s.unif_gap[2],
            "flux_t_mean" => s.flux_t[1], "unif_t_mean" => s.unif_t[1],
            "per_seed" => s.per_seed,
        )
    end

    report_obj = Dict{String,Any}(
        "version"       => "v2 (M15)",
        "model_build"   => "Task 077a dynamics + Task 079 Observe v2 (least_resistance_path, thick_mask, trunk_reach)",
        "n_seeds"       => n_seeds,
        "total_runs"    => length(all_runs),
        "wall_time_s"   => total_wall_s,
        "r_star_centre" => R_STAR_CENTRE,
        "r_star_corner" => R_STAR_CORNER,
        "thick_rel"     => THICK_REL,
        "anomalies"     => anomalies,
        "checks"        => Dict{String,Any}(
            "F1" => Dict(
                "status" => f1_status, "measured" => f1_measured,
                "n_pass" => count(f1_pass_vec), "components" => f1_comps, "holes" => f1_holes,
            ),
            "F2" => Dict(
                "status" => f2_status, "measured" => f2_measured,
                "n_pass_rel" => count(f2_pass_vec),
                "cycle_rank_rel" => f2_cr_rel, "reaches_rim_rel" => f2_reach_rel,
                "n_veins_rel" => f2_nv_rel, "trunk_gap_rel" => f2_gap_rel, "max_D" => f2_dmax,
                "cycle_rank_rel_mean" => f2_cr_rel_m, "cycle_rank_rel_sd" => f2_cr_rel_s,
                "trunk_gap_rel_mean" => f2_gap_rel_m, "trunk_gap_rel_sd" => f2_gap_rel_s,
                "n_veins_rel_mean" => f2_nv_rel_m, "n_veins_rel_sd" => f2_nv_rel_s,
                "fixed_D1" => Dict(
                    "n_pass" => count(f2_pass_fix_vec),
                    "cycle_rank" => f2_cr_fix, "reaches_rim" => f2_reach_fix,
                    "n_veins" => f2_nv_fix, "tip_to_rim" => f2_tip_fix,
                    "tip_to_rim_mean" => f2_tip_fix_m, "tip_to_rim_sd" => f2_tip_fix_s,
                ),
            ),
            "F3" => Dict(
                "status" => f3_status, "measured" => f3_measured,
                "judged_on" => "arrival_least_resistance_completed_vs_euclidean_geodesic",
                "non_discriminating" => f3_nondisc,
                "centre_line_length" => u_cl,
                "shortest_path_dijkstra" => u_sp_dijk,
                "shortest_path_euclidean" => u_sp_eucl,
                "centre_line_ratio_dijkstra" => u_cl_ratio_dijk,
                "centre_line_ratio_euclidean" => u_cl_ratio_eucl,
                "arrival" => Dict(
                    "lr_ratio_eucl_mean" => f3_lr_m, "lr_ratio_eucl_sd" => f3_lr_s,
                    "lr_ratio_dijk_mean" => f3_lr_dk_m, "lr_ratio_dijk_sd" => f3_lr_dk_s,
                    "lr_completed_length_mean" => f3_lr_len_m, "lr_completed_length_sd" => f3_lr_len_s,
                    "end_to_target_mean" => f3_td_m, "end_to_target_sd" => f3_td_s,
                    "mv_ratio_eucl_mean" => f3_mv_m, "mv_ratio_eucl_sd" => f3_mv_s,
                    "mv_raw_ratio_eucl_mean" => f3_mv_raw_m, "mv_raw_ratio_eucl_sd" => f3_mv_raw_s,
                    "n_veins_rel_mean" => f3_arr_nv_m, "n_veins_rel_sd" => f3_arr_nv_s,
                    "per_seed_lr_ratio_eucl" => f3_lr_ratios,
                    "per_seed_lr_ratio_dijk" => f3_lr_ratios_dk,
                    "per_seed_lr_raw_ratio_eucl" => f3_lr_raw_ratios,
                    "per_seed_lr_completed_length" => f3_lr_lens,
                    "per_seed_lr_raw_length" => f3_lr_raw_lens,
                    "per_seed_end_to_target" => f3_to_dists,
                    "per_seed_mv_ratio_eucl" => f3_mv_ratios,
                    "per_seed_mv_raw_ratio_eucl" => f3_mv_raw_ratios,
                    "per_seed_n_veins_rel" => f3_arr_nv_rel,
                    "lateral_offsets_lr" => Dict(
                        "left_signed_mean" => f3_left_s_m, "left_abs_mean" => f3_left_a_m,
                        "right_signed_mean" => f3_right_s_m, "right_abs_mean" => f3_right_a_m,
                        "bend_signed_mean" => f3_bend_s_m, "bend_abs_mean" => f3_bend_a_m,
                    ),
                ),
                "settle" => Dict(
                    "duration_tu" => F3_SETTLE_DURATION,
                    "n_ok" => count(f3_s_ok),
                    "lr_ratio_eucl_mean" => f3_s_lr_m, "lr_ratio_eucl_sd" => f3_s_lr_s,
                    "mv_ratio_eucl_mean" => f3_s_mv_m, "mv_ratio_eucl_sd" => f3_s_mv_s,
                    "n_veins_rel_mean" => f3_s_nv_m, "n_veins_rel_sd" => f3_s_nv_s,
                    "cycle_rank_rel_mean" => f3_s_cr_m, "cycle_rank_rel_sd" => f3_s_cr_s,
                    "n_veins_fixed_mean" => f3_s_nfx_m, "n_veins_fixed_sd" => f3_s_nfx_s,
                    "max_D_mean" => f3_s_dm_m, "max_D_sd" => f3_s_dm_s,
                    "per_seed_ok" => f3_s_ok,
                    "per_seed_lr_ratio_eucl" => f3_s_lr_ratios,
                    "per_seed_mv_ratio_eucl" => f3_s_mv_ratios,
                    "per_seed_n_veins_rel" => f3_s_nv_rel,
                    "per_seed_cycle_rank_rel" => f3_s_cr_rel,
                    "per_seed_n_veins_fixed" => f3_s_nv_fix,
                    "per_seed_max_D" => f3_s_dmax,
                    "lateral_offsets_lr" => Dict(
                        "left_signed_mean" => f3_s_left_s_m, "left_abs_mean" => f3_s_left_a_m,
                        "right_signed_mean" => f3_s_right_s_m, "right_abs_mean" => f3_s_right_a_m,
                        "bend_signed_mean" => f3_s_bend_s_m, "bend_abs_mean" => f3_s_bend_a_m,
                    ),
                ),
            ),
            "F4" => Dict(
                "status" => f4_status, "measured" => f4_measured,
                "judged_radius" => R_STAR_CENTRE,
                "radii" => f4_json_radii,
                "flux_final_r_mean" => cf_end_rm_m, "flux_final_r_std" => cf_end_rs_m,
            ),
            "F5" => Dict(
                "status" => f5_status, "measured" => f5_measured,
                "design" => "fill doubled (616.0) at fixed Q0 = 1.0 (front twice as fast, same vein flux; Schenz Fig. 7 analogue)",
                "metric" => "trunk_reach relative (0.1*max D) gap at R*=100",
                "base_mean" => f5_bm, "base_sd" => f5_bs,
                "fast_mean" => f5_fm, "fast_sd" => f5_fs,
                "delta" => f5_delta, "direction" => f5_dir,
                "mw_p_right" => f5_p_gt, "mw_p_two" => f5_p_two,
                "base_per_seed" => f5_base_rel, "fast_per_seed" => f5_fast_rel,
                "fixed_D1_base_mean" => f5_bfm, "fixed_D1_fast_mean" => f5_ffm,
                "fixed_D1_base_per_seed" => f5_base_fix, "fixed_D1_fast_per_seed" => f5_fast_fix,
            ),
            "F5b" => Dict(
                "status" => "REPORTED", "measured" => f5b_measured,
                "design" => "v1 design: Q0 doubled (2.0) with fill halved (154.0), area rate unchanged at 308 cells/tu",
                "metric" => "trunk_reach relative (0.1*max D) gap at R*=100",
                "base_mean" => f5_bm, "base_sd" => f5_bs,
                "fast_mean" => f5b_fm, "fast_sd" => f5b_fs,
                "delta" => f5b_delta, "direction" => f5b_dir,
                "mw_p_right" => f5b_p_gt, "mw_p_two" => f5b_p_two,
                "base_per_seed" => f5_base_rel, "fast_per_seed" => f5b_fast_rel,
                "fixed_D1_base_mean" => f5_bfm, "fixed_D1_fast_mean" => f5b_ffm,
                "fixed_D1_fast_per_seed" => f5b_fast_fix,
            ),
            "F6" => Dict(
                "status" => f6_status, "measured" => f6_measured,
                "n_shrunk" => f6_n_shrunk, "n_double_filled" => f6_n_double,
            ),
            "F7" => Dict(
                "status" => "REPORTED", "measured" => f7_measured,
                "baseline_def" => "mean(r_std / r_mean) for 10 <= r_mean <= 20",
                "baseline_mean" => f7_bm, "baseline_sd" => f7_bs,
                "n_crossed" => f7_n_cross, "t_mean" => f7_tm, "t_sd" => f7_ts_sd,
                "r_mean" => f7_rm, "r_sd" => f7_rs_sd,
                "per_seed_t" => f7_ts, "per_seed_r" => f7_rs,
            ),
            "F8" => Dict(
                "status" => "REPORTED", "measured" => f8_measured,
                "cell_size_mm" => CELL_SIZE_MM,
                "uniform_cells_per_tu" => f8_u_cells, "flux_cells_per_tu" => f8_f_cells,
                "uniform_mean_cells" => f8_um, "uniform_sd_cells" => f8_us,
                "flux_mean_cells" => f8_fm, "flux_sd_cells" => f8_fs,
                "uniform_mean_mm" => f8_u_mm_m, "flux_mean_mm" => f8_f_mm_m,
            ),
            "F9" => Dict(
                "status" => "REPORTED", "measured" => f9_measured,
                "angle_tol_deg" => F9_ANGLE_TOL_DEG,
                "flux_rel_trunk_fraction" => count(f9_f_rel_reach) / n_seeds,
                "uniform_rel_trunk_fraction" => count(f9_u_rel_reach) / n_seeds,
                "flux_rel_sector_gap_mean" => f9_fgm, "flux_rel_sector_gap_sd" => f9_fgs,
                "uniform_rel_sector_gap_mean" => f9_ugm, "uniform_rel_sector_gap_sd" => f9_ugs,
                "flux_rel_trunk_per_seed" => f9_f_rel_reach,
                "uniform_rel_trunk_per_seed" => f9_u_rel_reach,
                "flux_rel_sector_gap_per_seed" => f9_f_rel_gap,
                "uniform_rel_sector_gap_per_seed" => f9_u_rel_gap,
                "flux_rel_any_gap_per_seed" => f9_f_any_gap,
                "uniform_rel_any_gap_per_seed" => f9_u_any_gap,
                "flux_fixed_trunk_fraction" => count(f9_f_fix_reach) / n_seeds,
                "uniform_fixed_trunk_fraction" => count(f9_u_fix_reach) / n_seeds,
                "flux_fixed_trunk_per_seed" => f9_f_fix_reach,
                "uniform_fixed_trunk_per_seed" => f9_u_fix_reach,
                "flux_arrival_mean" => f9_fam, "flux_arrival_sd" => f9_fas,
                "uniform_arrival_mean" => f9_uam, "uniform_arrival_sd" => f9_uas,
                "flux_rstd_mean" => f9_fsm, "uniform_rstd_mean" => f9_usm,
                "flux_arrival_per_seed" => f9_f_arr, "uniform_arrival_per_seed" => f9_u_arr,
            ),
            "D1" => Dict(
                "status" => "REPORTED", "measured" => d1_measured,
                "by_time" => d1_json_t,
                "by_radius" => d1_json_r,
                "flux_final_t_mean" => cf_end_t_m, "flux_final_t_sd" => cf_end_t_s,
                "unif_final_t_mean" => cu_end_t_m, "unif_final_t_sd" => cu_end_t_s,
            ),
        ),
    )

    open(joinpath(out_root, "report_v2.json"), "w") do io
        JSON3.pretty(io, _json_clean(report_obj))
    end

    # ── Console summary ──────────────────────────────────────────────────────
    println("\n=== FrontVein Fidelity v2 Summary (seeds 1:$n_seeds, $(round(total_wall_s; digits = 1)) s) ===")
    for (chk, meas, _, st) in rows
        println("  $chk [$st]: $meas")
    end
    println("Reports written to: $(joinpath(out_root, "report_v2.md")) and report_v2.json")
end

main()
