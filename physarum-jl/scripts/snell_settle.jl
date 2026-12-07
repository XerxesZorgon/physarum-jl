# scripts/snell_settle.jl
#
# Task 091 (ADR-013, Milestone M16): Long settle (200 tu) — does post-food
# vein remodelling straighten the path to x ≈ 150 or retain the search history?
#
# Paired design across search mode ∈ {:flux, :uniform} and side ∈ {:A, :B, :C}
# on snell_layout(k = 2.0, w = 4.0, side = S) with r = 0.15, followed by a
# 200-tu :flux settle phase (body fixed, target node sole sink).
#
# Writes settle.md, settle.json, 6 four-panel seed-1 PNGs, and xcross_vs_time.png
# into the output directory (default results/snell_settle/).
#
# Usage:
#   julia -t auto --project scripts/snell_settle.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS         = 20
const DEFAULT_FIRST_SEED      = 1
const DEFAULT_OUT_DIR         = joinpath("results", "snell_settle")

const SNELL_K                 = 2.0
const SNELL_W                 = 4.0
const SNELL_FILL1             = 308.0
const SNELL_R                 = FrontVeinParams().r  # 0.15
const SNELL_W_GRID            = 300
const SNELL_H_GRID            = 300
const SNELL_X0                = 80
const SNELL_DELTA             = 140
const SNELL_INOCULUM          = (80.0, 50.0)
const SNELL_TARGET            = (220.0, 250.0)
const SNELL_BOUNDARY_Y        = 150.0
const SNELL_STRAIGHT_X        = 150.0
const STRAIGHT_DIST           = hypot(SNELL_TARGET[1] - SNELL_INOCULUM[1],
                                      SNELL_TARGET[2] - SNELL_INOCULUM[2])  # 244.1311123...

const SNELL_MODES             = (:flux, :uniform)
const SNELL_SIDES             = (:A, :B, :C)
const X_F_NOMINAL             = Dict{Symbol,Float64}(
    :A => 118.1840984564,
    :B => 181.8159015436,
    :C => 150.0,
)

const T_MAX                   = 1500.0
const SNAPSHOT_EVERY          = 2.0
const SPEED_Y1_LO             = 100
const SPEED_Y1_HI             = 145
const SPEED_Y2_LO             = 155
const SPEED_Y2_HI             = 230

const ANGLE_WINDOW            = 30.0
const THIN_CROSSING_WINDOW    = 30.0
const THIN_CROSSING_REL       = THICK_REL  # 0.1

const SETTLE_LONG_DURATION    = 200.0
const CHECKPOINT_TIMES        = (0.0, 20.0, 50.0, 100.0, 200.0)
const TRAJ_EVERY              = 10.0
const TRAJ_TIMES              = Tuple(0.0:TRAJ_EVERY:SETTLE_LONG_DURATION)
const PNG_CHECKPOINT_TIMES    = (0.0, 20.0, 100.0, 200.0)

# Pre-registered criteria constants
const CI_LEVEL                = 0.95
const PRIMARY_CHECKPOINT      = 200.0
const SECONDARY_CHECKPOINT    = 100.0
const STRAIGHT_LO             = 140.0
const STRAIGHT_HI             = 160.0
const HISTORY_BAND_CELLS      = 10.0
const CONVERGED_MAX_MED_DIFF  = 2.0

# Plotting constants (seed-1 PNGs matching snell_pilot.jl + trajectory plot)
const DRAW_MIN_REL_D          = 1e-3
const FALLBACK_DREF           = 1.0
const VEIN_CMAP               = :inferno
const THIN_VEIN_LINEWIDTH     = 2.2
const THICK_VEIN_LINEWIDTH    = 3.8
const THICK_VEIN_MIN_WIDTH    = 1.4
const MAIN_VEIN_LINEWIDTH     = 2.4
const FERMAT_RAY_LINEWIDTH    = 1.8
const HAB_EMPTY_COLOR         = RGBf(0.15, 0.16, 0.20)
const BODY_COLOR              = RGBf(0.46, 0.48, 0.53)
const MAIN_VEIN_COLOR         = RGBf(0.05, 0.92, 0.98)
const BOUNDARY_COLOR          = RGBf(0.95, 0.95, 0.95)
const FERMAT_RAY_COLOR        = RGBAf(1.0, 0.85, 0.2, 0.80)
const INOC_COLOR              = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR            = RGBf(1.00, 0.84, 0.10)
const SETTLE_INOC_SIZE        = 8.0
const SETTLE_TARGET_SIZE      = 10.5
const SETTLE_SUPERTITLE_SIZE  = 16

const SIDE_COLORS             = Dict{Symbol,RGBf}(
    :A => RGBf(0.85, 0.25, 0.20),
    :B => RGBf(0.18, 0.48, 0.85),
    :C => RGBf(0.30, 0.30, 0.32),
)
const TRAJ_FIG_SIZE           = (1120, 480)
const TRAJ_SUPERTITLE_SIZE    = 15
const TRAJ_REF_COLOR          = RGBf(0.45, 0.45, 0.45)
const TRAJ_REF_LW             = 1.4
const TRAJ_BAND_ALPHA         = 0.18
const TRAJ_LINE_LW            = 2.4
const TRAJ_YLIMS              = (60.0, 270.0)

# ── Measurement helpers ──────────────────────────────────────────────────────

function measure_state(m::FVModel, target_node::Int, v1::Float64, v2::Float64, x_F_nom::Float64, t_settle::Float64)
    net = m.net
    lr = least_resistance_path(net, m.D, m.active, net.inoc_node, target_node)
    path_xy = path_coords(net, lr.nodes)

    x_cross = crossing_x(path_xy, SNELL_BOUNDARY_Y)
    θ1, θ2 = side_angles(path_xy, SNELL_BOUNDARY_Y; window = ANGLE_WINDOW)
    dx_F = x_cross - x_F_nom
    thin_crossing = check_thin_crossing(
        net, m.D, m.active, lr.nodes, SNELL_BOUNDARY_Y;
        window = THIN_CROSSING_WINDOW, rel = THIN_CROSSING_REL,
    )
    valid_v = isfinite(v1) && v1 > 0.0 && isfinite(v2) && v2 > 0.0

    return (
        t_sim = m.t, t_settle = t_settle, area = count(m.body),
        target_node = target_node, path_nodes = lr.nodes,
        path_length = lr.length, path_ratio = lr.length / STRAIGHT_DIST,
        path_res = lr.resistance, max_D = max_active_D(m.D, m.active),
        v1 = v1, v2 = v2, v_ratio = valid_v ? (v2 / v1) : NaN,
        θ1 = θ1, θ2 = θ2, x_cross = x_cross, x_F_nominal = x_F_nom,
        dx_F = dx_F, abs_dx_F = abs(dx_F), thin_crossing = thin_crossing,
    )
end

function quick_xcross(m::FVModel, target_node::Int)::Float64
    lr = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, target_node)
    length(lr.nodes) < 2 && return NaN
    return crossing_x(path_coords(m.net, lr.nodes), SNELL_BOUNDARY_Y)
end

# ── Plotting helpers ─────────────────────────────────────────────────────────

function draw_settle_panel!(ax::Axis, layout::FVLayout, net::FVNetwork, snap, d_ref::Float64, x_F_nom::Float64)
    draw_snell_vein_panel!(
        ax, layout, net, snap, d_ref, x_F_nom;
        boundary_y = SNELL_BOUNDARY_Y, inoc = SNELL_INOCULUM, target = SNELL_TARGET,
        empty_color = HAB_EMPTY_COLOR, body_color = BODY_COLOR,
        thin_lw = THIN_VEIN_LINEWIDTH, thick_lw = THICK_VEIN_LINEWIDTH,
        thick_min_lw = THICK_VEIN_MIN_WIDTH, main_lw = MAIN_VEIN_LINEWIDTH,
        cmap = VEIN_CMAP, boundary_color = BOUNDARY_COLOR,
        fermat_color = FERMAT_RAY_COLOR, fermat_lw = FERMAT_RAY_LINEWIDTH,
        main_color = MAIN_VEIN_COLOR, inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
        inoc_size = SETTLE_INOC_SIZE, target_size = SETTLE_TARGET_SIZE,
    )
end

function save_four_panel_png(
    out_path::AbstractString,
    seed::Int,
    mode::Symbol,
    side::Symbol,
    layout::FVLayout,
    net::FVNetwork,
    snaps::Dict{Float64,Any},
    cps::Dict{Float64,Any},
    x_F_nom::Float64,
)
    arr_m = get(cps, 0.0, nothing)
    t_arr_str = arr_m === nothing ? "NaN" : @sprintf("%.1f", arr_m.t_sim)
    supertitle = @sprintf(
        "Long settle — seed %d, search :%s, side :%s (arrival t=%s, nominal xF=%.2f)",
        seed, String(mode), String(side), t_arr_str, x_F_nom,
    )
    footer = "Cyan: least-resistance main vein | White dashed: y=150 | Gold dotted: nominal Fermat ray | Circle: inoculum | Star: target"
    title_fn = (t_cp, mm) -> mm !== nothing ?
        @sprintf("%s: xc=%.1f, ratio=%.3f, θ=(%.1f°, %.1f°)%s",
                 cp_label(t_cp), mm.x_cross, mm.path_ratio, mm.θ1, mm.θ2,
                 mm.thin_crossing ? " [thin]" : "") :
        "$(cp_label(t_cp)): unavailable"
    draw_fn = (ax, sn, d_ref) -> draw_settle_panel!(ax, layout, net, sn, d_ref, x_F_nom)

    return save_four_panel_grid_png(
        out_path, supertitle, SETTLE_SUPERTITLE_SIZE, footer,
        PNG_CHECKPOINT_TIMES, snaps, cps, FALLBACK_DREF, SNELL_W_GRID, SNELL_H_GRID,
        HAB_EMPTY_COLOR, VEIN_CMAP, title_fn, draw_fn,
    )
end

function _traj_ci_series(by_key, seeds::Vector{Int}, mode::Symbol, side::Symbol, n_ts::Int)
    means = Vector{Float64}(undef, n_ts)
    los   = Vector{Float64}(undef, n_ts)
    his   = Vector{Float64}(undef, n_ts)
    for ti in 1:n_ts
        vals = Float64[]
        for s in seeds
            r = by_key[(s, mode, side)]
            if r.arrived && r.traj_xcross !== nothing && isfinite(r.traj_xcross[ti])
                push!(vals, r.traj_xcross[ti])
            end
        end
        ci = mean_t_ci(vals; level = CI_LEVEL)
        means[ti], los[ti], his[ti] = ci.mean, ci.lo, ci.hi
    end
    return (means, los, his)
end

function save_trajectory_png(out_path::AbstractString, runs::Vector, seeds::Vector{Int})
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}((r.seed, r.mode, r.side) => r for r in runs)
    ts = collect(TRAJ_TIMES)
    fig = Figure(size = TRAJ_FIG_SIZE)
    Label(fig[0, 1:2], "Main-vein boundary crossing x_cross during 200-tu settle (mean ± 95% t-CI)";
          fontsize = TRAJ_SUPERTITLE_SIZE, font = :bold)

    legend_handles = Any[]; legend_labels = String[]
    for (col, M) in enumerate(SNELL_MODES)
        ax = Axis(fig[1, col];
                  title = "Search mode :$(M) (N = $(length(seeds)))",
                  xlabel = "Settle time (tu)",
                  ylabel = col == 1 ? "x_cross at y = 150 (cells)" : "")
        h_str = hlines!(ax, [SNELL_STRAIGHT_X]; color = TRAJ_REF_COLOR, linestyle = :dash, linewidth = TRAJ_REF_LW)
        h_fa  = hlines!(ax, [X_F_NOMINAL[:A]];  color = SIDE_COLORS[:A], linestyle = :dot, linewidth = TRAJ_REF_LW)
        h_fb  = hlines!(ax, [X_F_NOMINAL[:B]];  color = SIDE_COLORS[:B], linestyle = :dot, linewidth = TRAJ_REF_LW)

        for S in SNELL_SIDES
            means, los, his = _traj_ci_series(by_key, seeds, M, S, length(ts))
            col_s = SIDE_COLORS[S]
            if all(isfinite, los) && all(isfinite, his)
                band!(ax, ts, los, his; color = RGBAf(col_s.r, col_s.g, col_s.b, TRAJ_BAND_ALPHA))
            end
            ln = lines!(ax, ts, means; color = col_s, linewidth = TRAJ_LINE_LW)
            if col == 1
                push!(legend_handles, ln); push!(legend_labels, "Side :$(S)")
            end
        end
        if col == 1
            push!(legend_handles, h_str, h_fa, h_fb)
            push!(legend_labels, "Straight (150.0)", "Fermat :A (118.18)", "Fermat :B (181.82)")
        end
        xlims!(ax, 0.0, SETTLE_LONG_DURATION)
        ylims!(ax, TRAJ_YLIMS...)
    end
    Legend(fig[2, 1:2], legend_handles, legend_labels; orientation = :horizontal, framevisible = false, nbanks = 1)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function _run_settle_checkpoints!(
    m::FVModel,
    active_target::Int,
    v1::Float64,
    v2::Float64,
    x_F_nom::Float64,
    capture_png::Bool,
)
    dt = m.params.dt
    cp_step_to_time = build_step_map(CHECKPOINT_TIMES, dt)
    traj_step_to_idx = Dict{Int,Int}(round(Int, t_tr / dt) => ti for (ti, t_tr) in enumerate(TRAJ_TIMES) if t_tr > 0.0)

    checkpoints = Dict{Float64,Any}()
    png_snaps   = Dict{Float64,Any}()
    traj_xcross = fill(NaN, length(TRAJ_TIMES))

    m0 = measure_state(m, active_target, v1, v2, x_F_nom, 0.0)
    checkpoints[0.0] = m0
    traj_xcross[1] = m0.x_cross
    capture_png && (png_snaps[0.0] = extract_vein_snapshot(m, m0.path_nodes; min_rel_d = DRAW_MIN_REL_D))

    settle_ok, steps_done = run_settle_phase!(
        m, active_target;
        duration = SETTLE_LONG_DURATION,
        on_step = (ms, s) -> begin
            if haskey(cp_step_to_time, s)
                t_cp = cp_step_to_time[s]
                mc = measure_state(ms, active_target, v1, v2, x_F_nom, t_cp)
                checkpoints[t_cp] = mc
                haskey(traj_step_to_idx, s) && (traj_xcross[traj_step_to_idx[s]] = mc.x_cross)
                if capture_png && (t_cp in PNG_CHECKPOINT_TIMES)
                    png_snaps[t_cp] = extract_vein_snapshot(ms, mc.path_nodes; min_rel_d = DRAW_MIN_REL_D)
                end
            elseif haskey(traj_step_to_idx, s)
                traj_xcross[traj_step_to_idx[s]] = quick_xcross(ms, active_target)
            end
        end,
    )
    return (settle_ok = settle_ok, steps_done = steps_done, checkpoints = checkpoints, traj_xcross = traj_xcross, png_snaps = png_snaps)
end

function run_single_settle(
    seed::Int,
    mode::Symbol,
    side::Symbol,
    layout::FVLayout,
    fill_field::Matrix{Float64},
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
    gr = grow_with_speeds!(
        m, SNELL_TARGET, layout, region1, region2;
        tmax = T_MAX, snapshot_every = SNAPSHOT_EVERY,
        y1_lo = SPEED_Y1_LO, y1_hi = SPEED_Y1_HI,
        y2_lo = SPEED_Y2_LO, y2_hi = SPEED_Y2_HI,
    )

    if !gr.arrived
        return (
            seed = seed, mode = mode, side = side,
            arrived = false, no_arrival = true, settle_ok = false, settle_failed = false, settle_steps = 0,
            elapsed_s = time() - t_wall0, checkpoints = Dict{Float64,Any}(),
            traj_xcross = nothing, png_payload = nothing,
        )
    end

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    st = _run_settle_checkpoints!(m, active_target, gr.v1, gr.v2, x_F_nom, capture_png)
    png_payload = capture_png ? (layout = layout, net = m.net, snaps = st.png_snaps) : nothing
    return (
        seed = seed, mode = mode, side = side,
        arrived = true, no_arrival = false, settle_ok = st.settle_ok, settle_failed = !st.settle_ok,
        settle_steps = st.steps_done, elapsed_s = time() - t_wall0,
        checkpoints = st.checkpoints, traj_xcross = st.traj_xcross, png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function classify_straightening(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    (ci.lo >= STRAIGHT_LO && ci.hi <= STRAIGHT_HI) && return "SUPPORTED"
    (ci.hi < STRAIGHT_LO || ci.lo > STRAIGHT_HI) && return "REFUTED"
    return "INCONCLUSIVE"
end

function classify_history(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    ((ci.lo > 0.0 || ci.hi < 0.0) && abs(ci.mean) >= HISTORY_BAND_CELLS) && return "RETAINED"
    (ci.lo > -HISTORY_BAND_CELLS && ci.hi < HISTORY_BAND_CELLS) && return "NO DETECTABLE EFFECT"
    return "INCONCLUSIVE"
end

function evaluate_verdicts_at(by_key, seeds::Vector{Int}, t_cp::Float64)
    straightening = Dict{String,Any}()
    history       = Dict{String,Any}()
    for M in SNELL_MODES
        for S in SNELL_SIDES
            xs = Float64[]
            for s in seeds
                m = get(by_key[(s, M, S)].checkpoints, t_cp, nothing)
                m !== nothing && isfinite(m.x_cross) && push!(xs, m.x_cross)
            end
            ci = mean_t_ci(xs; level = CI_LEVEL)
            straightening["$(M)_$(S)"] = (mode = M, side = S, ci = ci, verdict = classify_straightening(ci))
        end
        for S in (:A, :B)
            diffs = Float64[]
            for s in seeds
                ms = get(by_key[(s, M, S)].checkpoints, t_cp, nothing)
                mc = get(by_key[(s, M, :C)].checkpoints, t_cp, nothing)
                if ms !== nothing && mc !== nothing && isfinite(ms.x_cross) && isfinite(mc.x_cross)
                    push!(diffs, ms.x_cross - mc.x_cross)
                end
            end
            ci = mean_t_ci(diffs; level = CI_LEVEL)
            history["$(M)_$(S)"] = (mode = M, side = S, ci = ci, verdict = classify_history(ci))
        end
    end
    return (t_cp = t_cp, straightening = straightening, history = history)
end

function _summarize_settle_condition(sub::Vector, mode::Symbol, side::Symbol)
    cp_stats = Dict{String,Any}()
    for t_cp in CHECKPOINT_TIMES
        ms = [m for m in (get(r.checkpoints, t_cp, nothing) for r in sub) if m !== nothing]
        cp_stats[cp_key(t_cp)] = (
            t_settle = t_cp, n_avail = length(ms), n_thin = count(m -> m.thin_crossing, ms),
            x_cross = summary_stats([m.x_cross for m in ms]),
            x_cross_ci = mean_t_ci([m.x_cross for m in ms]; level = CI_LEVEL),
            dx_F = summary_stats([m.dx_F for m in ms]),
            abs_dx_F = summary_stats([m.abs_dx_F for m in ms]),
            path_ratio = summary_stats([m.path_ratio for m in ms]),
            θ1 = summary_stats([m.θ1 for m in ms]),
            θ2 = summary_stats([m.θ2 for m in ms]),
        )
    end

    drifts = Float64[]; conv_diffs = Float64[]
    for r in sub
        m0   = get(r.checkpoints, 0.0, nothing)
        m100 = get(r.checkpoints, SECONDARY_CHECKPOINT, nothing)
        m200 = get(r.checkpoints, PRIMARY_CHECKPOINT, nothing)
        if m0 !== nothing && m200 !== nothing && isfinite(m0.x_cross) && isfinite(m200.x_cross)
            push!(drifts, m200.x_cross - m0.x_cross)
        end
        if m100 !== nothing && m200 !== nothing && isfinite(m100.x_cross) && isfinite(m200.x_cross)
            push!(conv_diffs, abs(m200.x_cross - m100.x_cross))
        end
    end
    conv_st = summary_stats(conv_diffs)
    is_conv = isfinite(conv_st.median) && conv_st.median <= CONVERGED_MAX_MED_DIFF

    return (
        cond = (
            mode = mode, side = side,
            n_total = length(sub), n_arrived = count(r -> r.arrived, sub),
            n_no_arrival = count(r -> r.no_arrival, sub),
            n_settle_failed = count(r -> r.settle_failed, sub),
            checkpoints = cp_stats,
        ),
        drift = (mode = mode, side = side, stats = summary_stats(drifts), ci = mean_t_ci(drifts; level = CI_LEVEL)),
        conv  = (mode = mode, side = side, abs_diff_stats = conv_st, converged = is_conv, verdict = is_conv ? "YES" : "NO"),
    )
end

function evaluate_all(runs::Vector, seeds::Vector{Int})
    by_key = Dict{Tuple{Int,Symbol,Symbol},Any}((r.seed, r.mode, r.side) => r for r in runs)
    conditions = Dict{String,Any}(); converged = Dict{String,Any}(); drift = Dict{String,Any}()
    for M in SNELL_MODES, S in SNELL_SIDES
        key = "$(M)_$(S)"
        res = _summarize_settle_condition([by_key[(s, M, S)] for s in seeds], M, S)
        conditions[key] = res.cond
        drift[key]      = res.drift
        converged[key]  = res.conv
    end
    return (
        conditions   = conditions,
        drift        = drift,
        converged    = converged,
        verdicts_200 = evaluate_verdicts_at(by_key, seeds, PRIMARY_CHECKPOINT),
        verdicts_100 = evaluate_verdicts_at(by_key, seeds, SECONDARY_CHECKPOINT),
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_verdicts_section!(io::IO, v_res, heading::AbstractString)
    println(io, "## $heading")
    println(io)
    println(io, "### 1. STRAIGHTENING (95% t-CI of mean x_cross vs [$(STRAIGHT_LO), $(STRAIGHT_HI)])")
    println(io)
    println(io, "| Mode | Side | mean x_cross [95% CI] (cells) | Verdict |")
    println(io, "|---|---|---|---|")
    for M in SNELL_MODES, S in SNELL_SIDES
        r = v_res.straightening["$(M)_$(S)"]
        println(io, "| :$(M) | :$(S) | $(fmt_ci(r.ci; digits = 2)) | **$(r.verdict)** |")
    end
    println(io)
    println(io, "### 2. HISTORY (paired Δ = x_cross(S) − x_cross(:C); band ±$(HISTORY_BAND_CELLS) cells)")
    println(io)
    println(io, "| Mode | Side | mean Δ(S − C) [95% CI] (cells) | Verdict |")
    println(io, "|---|---|---|---|")
    for M in SNELL_MODES, S in (:A, :B)
        r = v_res.history["$(M)_$(S)"]
        println(io, "| :$(M) | :$(S) | $(fmt_ci(r.ci; digits = 2)) | **$(r.verdict)** |")
    end
    println(io)
end

function write_checkpoint_table!(io::IO, heading::AbstractString, conditions, field::Symbol, digits::Int)
    println(io, "### $heading")
    println(io)
    println(io, "| Cond | arrival (0) | settle 20 | settle 50 | settle 100 | settle 200 |")
    println(io, "|---|---|---|---|---|---|")
    for M in SNELL_MODES, S in SNELL_SIDES
        c = conditions["$(M)_$(S)"]
        cols = [fmt_med_mean_sd(getfield(c.checkpoints[cp_key(t)], field); digits = digits) for t in CHECKPOINT_TIMES]
        println(io, "| :$(M), :$(S) | $(join(cols, " | ")) |")
    end
    println(io)
end

function write_settle_header_md!(io::IO, seeds::Vector{Int}, runs::Vector, eval_res, elapsed_total::Float64)
    n_total = length(runs)
    println(io, "# Snell Long-Settle Experiment (Task 091)")
    println(io)
    println(io, "## Declared constants and pre-registered criteria")
    println(io)
    println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 6 `(mode, side)` conditions; total runs = $n_total)")
    println(io, "- Search conditions: `mode ∈ $(SNELL_MODES)`, `side ∈ $(SNELL_SIDES)`, `r = $SNELL_R`, `T_MAX = $T_MAX` (no wall stop)")
    println(io, "- Layout: `snell_layout(k = $SNELL_K, w = $SNELL_W, side = S, x0 = $SNELL_X0, Δ = $SNELL_DELTA, fill1 = $SNELL_FILL1, W = $SNELL_W_GRID, H = $SNELL_H_GRID)`")
    println(io, "- Inoculum: `$(SNELL_INOCULUM)`, Target: `$(SNELL_TARGET)`, Boundary: `y = $(SNELL_BOUNDARY_Y)`, Straight distance: `$(round(STRAIGHT_DIST; digits = 7))`")
    println(io, "- Nominal Fermat crossings `x_F_nominal`: `:A => $(X_F_NOMINAL[:A])`, `:B => $(X_F_NOMINAL[:B])`, `:C => $(X_F_NOMINAL[:C])`")
    println(io, "- Settle phase: `run_settle_phase!` (`:flux`, body fixed, target sole sink) for `$(SETTLE_LONG_DURATION)` tu")
    println(io, "- Checkpoints: `$(CHECKPOINT_TIMES)` tu; 10-tu trajectory: `0:10:200` tu")
    println(io, "- Angles & flags: `ANGLE_WINDOW = $ANGLE_WINDOW`, `THIN_CROSSING_WINDOW = $THIN_CROSSING_WINDOW`, `THIN_CROSSING_REL = $THIN_CROSSING_REL`")
    println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`; primary at `$(PRIMARY_CHECKPOINT)` tu, secondary at `$(SECONDARY_CHECKPOINT)` tu; per search mode):")
    println(io, "  - **STRAIGHTENING** (A, B, C): `SUPPORTED` if 95% t-CI of mean `x_cross` lies inside `[$STRAIGHT_LO, $STRAIGHT_HI]`; `REFUTED` if CI does not overlap `[$STRAIGHT_LO, $STRAIGHT_HI]`; else `INCONCLUSIVE`.")
    println(io, "  - **HISTORY** (A, B; paired `Δ = x_cross(S) − x_cross(C)`): `RETAINED` if CI excludes 0 AND `|mean Δ| ≥ $(HISTORY_BAND_CELLS)`; `NO DETECTABLE EFFECT` if CI lies inside `(−$(HISTORY_BAND_CELLS), $(HISTORY_BAND_CELLS))`; else `INCONCLUSIVE`.")
    println(io, "  - **CONVERGED** (A, B, C): `YES` if median `|x_cross(200) − x_cross(100)| ≤ $(CONVERGED_MAX_MED_DIFF)` cells.")
    println(io)
    println(io, "## Run counts & runtime")
    println(io)
    println(io, "- Total runs: **$n_total** | Arrived: **$(count(r -> r.arrived, runs))** | `NO_ARRIVAL`: **$(count(r -> r.no_arrival, runs))** | `SETTLE_FAILED`: **$(count(r -> r.settle_failed, runs))**")
    println(io, "- Total wall-clock runtime: **$(round(elapsed_total; digits = 1)) s**")
    println(io)
    println(io, "| Cond | Arrived | NO_ARRIVAL | SETTLE_FAILED | THIN(0) | THIN(20) | THIN(50) | THIN(100) | THIN(200) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for M in SNELL_MODES, S in SNELL_SIDES
        c = eval_res.conditions["$(M)_$(S)"]
        thins = [c.checkpoints[cp_key(t)].n_thin for t in CHECKPOINT_TIMES]
        println(io, "| :$(M), :$(S) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_settle_failed) | $(join(thins, " | ")) |")
    end
    println(io)
end

function write_settle_markdown(
    out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, traj_png::String, elapsed_total::Float64,
)
    open(out_path, "w") do io
        write_settle_header_md!(io, seeds, runs, eval_res, elapsed_total)
        println(io, "## Per-condition checkpoint summaries — median (mean ± sd)")
        println(io)
        write_checkpoint_table!(io, "`x_cross` at y = 150 (cells)", eval_res.conditions, :x_cross, 2)
        write_checkpoint_table!(io, "`dx_F = x_cross − x_F_nominal` (cells)", eval_res.conditions, :dx_F, 2)
        write_checkpoint_table!(io, "`|dx_F|` (cells, record only)", eval_res.conditions, :abs_dx_F, 2)
        write_checkpoint_table!(io, "Path length ratio (`path_length / 244.131`)", eval_res.conditions, :path_ratio, 3)

        println(io, "## Drift and Convergence")
        println(io)
        println(io, "| Cond | drift = x_cross(200) − x_cross(0) median (mean ± sd) | drift mean [95% CI] | |x_cross(200) − x_cross(100)| median (mean ± sd) | CONVERGED (med ≤ 2) |")
        println(io, "|---|---|---|---|---|")
        for M in SNELL_MODES, S in SNELL_SIDES
            key = "$(M)_$(S)"
            dr, cv = eval_res.drift[key], eval_res.converged[key]
            println(io, "| :$(M), :$(S) | $(fmt_med_mean_sd(dr.stats; digits = 2)) | $(fmt_ci(dr.ci; digits = 2)) | $(fmt_med_mean_sd(cv.abs_diff_stats; digits = 2)) | **$(cv.verdict)** |")
        end
        println(io)

        write_verdicts_section!(io, eval_res.verdicts_200, "Primary Verdicts — Settle 200 tu")
        write_verdicts_section!(io, eval_res.verdicts_100, "Secondary Verdicts — Settle 100 tu")
        write_png_list_md!(io, "Diagnostic PNGs", png_files; lead_png = traj_png)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_settle_payload(
    seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, traj_png::String, elapsed_total::Float64,
)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "modes" => SNELL_MODES, "sides" => SNELL_SIDES,
            "k" => SNELL_K, "w" => SNELL_W, "fill1" => SNELL_FILL1, "r" => SNELL_R,
            "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "x0" => SNELL_X0, "delta" => SNELL_DELTA,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET,
            "boundary_y" => SNELL_BOUNDARY_Y, "straight_x" => SNELL_STRAIGHT_X,
            "straight_dist" => STRAIGHT_DIST, "x_F_nominal" => X_F_NOMINAL,
            "T_MAX" => T_MAX, "SNAPSHOT_EVERY" => SNAPSHOT_EVERY,
            "SPEED_Y1_LO" => SPEED_Y1_LO, "SPEED_Y1_HI" => SPEED_Y1_HI,
            "SPEED_Y2_LO" => SPEED_Y2_LO, "SPEED_Y2_HI" => SPEED_Y2_HI,
            "ANGLE_WINDOW" => ANGLE_WINDOW, "THIN_CROSSING_WINDOW" => THIN_CROSSING_WINDOW,
            "THIN_CROSSING_REL" => THIN_CROSSING_REL,
            "SETTLE_LONG_DURATION" => SETTLE_LONG_DURATION,
            "CHECKPOINT_TIMES" => CHECKPOINT_TIMES, "TRAJ_TIMES" => TRAJ_TIMES,
            "CI_LEVEL" => CI_LEVEL, "PRIMARY_CHECKPOINT" => PRIMARY_CHECKPOINT,
            "SECONDARY_CHECKPOINT" => SECONDARY_CHECKPOINT,
            "STRAIGHT_LO" => STRAIGHT_LO, "STRAIGHT_HI" => STRAIGHT_HI,
            "HISTORY_BAND_CELLS" => HISTORY_BAND_CELLS,
            "CONVERGED_MAX_MED_DIFF" => CONVERGED_MAX_MED_DIFF,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived" => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
            "settle_failed" => count(r -> r.settle_failed, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_res,
        "png_files" => vcat([basename(traj_png)], [basename(pf) for pf in png_files]),
        "runs" => [
            Dict{String,Any}(
                "seed" => r.seed, "mode" => r.mode, "side" => r.side,
                "arrived" => r.arrived, "no_arrival" => r.no_arrival,
                "settle_ok" => r.settle_ok, "settle_failed" => r.settle_failed,
                "settle_steps" => r.settle_steps, "elapsed_s" => r.elapsed_s,
                "traj_times" => TRAJ_TIMES, "traj_xcross" => r.traj_xcross,
                "checkpoints" => Dict{String,Any}(cp_key(t_cp) => omit_fields(m, (:path_nodes,)) for (t_cp, m) in r.checkpoints),
            )
            for r in runs
        ],
    )
end

function log_settle_progress(k_done::Int, total_runs::Int, res)
    if res.arrived
        xc(t) = haskey(res.checkpoints, t) ? res.checkpoints[t].x_cross : NaN
        tag = res.settle_failed ? " [SETTLE_FAILED]" : ""
        @printf(
            "[%3d/%3d] seed=%2d mode=:%-7s side=:%s | xc: 0=%.1f -> 20=%.1f -> 100=%.1f -> 200=%.1f%s (%.1fs)\n",
            k_done, total_runs, res.seed, String(res.mode), String(res.side),
            xc(0.0), xc(20.0), xc(100.0), xc(200.0), tag, res.elapsed_s,
        )
    else
        @printf("[%3d/%3d] seed=%2d mode=:%-7s side=:%s | NO_ARRIVAL (%.1fs)\n",
                k_done, total_runs, res.seed, String(res.mode), String(res.side), res.elapsed_s)
    end
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/snell_settle.jl",
        default_n_seeds = DEFAULT_N_SEEDS, default_first_seed = DEFAULT_FIRST_SEED,
        default_out_dir = DEFAULT_OUT_DIR, threads_flag = true,
    )
    mkpath(cfg.out_dir)

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)
    region1, region2 = build_speed_regions(SNELL_W_GRID, SNELL_H_GRID, SNELL_BOUNDARY_Y)

    side_data = Dict{Symbol,Any}()
    for S in SNELL_SIDES
        layout, fill_field = snell_layout(
            k = SNELL_K, w = SNELL_W, side = S,
            x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
            W = SNELL_W_GRID, H = SNELL_H_GRID,
        )
        side_data[S] = (layout = layout, fill_field = fill_field, x_F_nom = X_F_NOMINAL[S])
    end

    jobs = [(seed, M, S) for seed in seeds for M in SNELL_MODES for S in SNELL_SIDES]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, M, S = job
            sd = side_data[S]
            do_png = (seed == png_seed)
            res = run_single_settle(
                seed, M, S, sd.layout, sd.fill_field, sd.x_F_nom,
                region1, region2; capture_png = do_png,
            )
            png_rec = (do_png && res.arrived && res.png_payload !== nothing) ? (
                seed = seed, mode = M, side = S, x_F_nom = sd.x_F_nom,
                png_payload = res.png_payload, checkpoints = res.checkpoints,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, res)
        end,
        log_settle_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_path = joinpath(cfg.out_dir, @sprintf("seed%d_%s_%s.png", rec.seed, String(rec.mode), String(rec.side)))
        save_four_panel_png(
            png_path, rec.seed, rec.mode, rec.side,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.snaps, rec.checkpoints, rec.x_F_nom,
        )
        push!(png_files, png_path)
    end

    traj_png = joinpath(cfg.out_dir, "xcross_vs_time.png")
    save_trajectory_png(traj_png, par.runs, seeds)

    eval_res = evaluate_all(par.runs, seeds)
    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "settle.md")
    json_path = joinpath(cfg.out_dir, "settle.json")

    write_settle_markdown(md_path, seeds, par.runs, eval_res, png_files, traj_png, elapsed_total)
    save_json_pretty(json_path, build_settle_payload(seeds, par.runs, eval_res, png_files, traj_png, elapsed_total))

    @printf("\nDone in %.1fs. Outputs: %s, %s (%d seed-1 PNGs + xcross_vs_time.png)\n",
            elapsed_total, md_path, json_path, length(png_files))
end

main()
