# scripts/snell_pilot.jl
#
# Snell refraction pilot (ADR-013 §§5-7, Milestone M16, Task 089):
# Paired design across S ∈ {:A, :B, :C} and vein decay r ∈ {0.15, 0.075} in
# :flux mode on snell_layout(k = 2.0, w = 4.0, side = S).
#
# Writes pilot.md, pilot.json, and seed-1 diagnostic PNGs (one per (S, R))
# into the output directory (default results/snell_pilot/).
#
# Usage:
#   julia --project scripts/snell_pilot.jl [--seeds N] [--first-seed K] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, HypothesisTests, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Declared experiment constants and pre-registered criteria (pre-run) ──────

const DEFAULT_N_SEEDS       = 20
const DEFAULT_FIRST_SEED    = 1
const DEFAULT_OUT_DIR       = joinpath("results", "snell_pilot")

const SNELL_K               = 2.0
const SNELL_W               = 4.0
const SNELL_FILL1           = 308.0
const SNELL_W_GRID          = 300
const SNELL_H_GRID          = 300
const SNELL_X0              = 80
const SNELL_DELTA           = 140
const SNELL_INOCULUM        = (80.0, 50.0)
const SNELL_TARGET          = (220.0, 250.0)
const SNELL_BOUNDARY_Y      = 150.0
const SNELL_STRAIGHT_X      = 150.0
const SNELL_SIDES           = (:A, :B, :C)
const SNELL_DECAYS          = (0.15, 0.075)
const SNELL_MODE            = :flux

const T_MAX                 = 1500.0
const SNAPSHOT_EVERY        = 2.0
const SETTLE_TIME           = SETTLE_DURATION  # 20.0

const SPEED_Y1_LO           = 100
const SPEED_Y1_HI           = 145
const SPEED_Y2_LO           = 155
const SPEED_Y2_HI           = 230

const ANGLE_WINDOW          = 30.0
const THIN_CROSSING_WINDOW  = 30.0
const THIN_CROSSING_REL     = THICK_REL        # 0.1
const TRUNK_GAP_REL         = THICK_REL        # 0.1

const CI_LEVEL              = 0.95
const GATE_BAND_DEG         = 5.0
const SNELL_BAND_DEG        = 5.0

# Plotting constants (seed-1 PNGs)
const DRAW_MIN_REL_D        = 1e-3
const FALLBACK_DREF         = 1.0
const VEIN_CMAP             = :inferno
const THIN_VEIN_LINEWIDTH   = 2.2
const THICK_VEIN_LINEWIDTH  = 3.8
const THICK_VEIN_MIN_WIDTH  = 1.4
const MAIN_VEIN_LINEWIDTH   = 2.4
const FERMAT_RAY_LINEWIDTH  = 1.6
const HAB_EMPTY_COLOR       = RGBf(0.15, 0.16, 0.20)
const BODY_COLOR            = RGBf(0.46, 0.48, 0.53)
const MAIN_VEIN_COLOR       = RGBf(0.05, 0.92, 0.98)
const BOUNDARY_COLOR        = RGBf(0.95, 0.95, 0.95)
const FERMAT_RAY_COLOR      = RGBAf(1.0, 0.85, 0.2, 0.75)
const INOC_COLOR            = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR          = RGBf(1.00, 0.84, 0.10)
const PILOT_FIG_SIZE_2      = (1020, 520)
const PILOT_FIG_SIZE_1      = (560, 520)
const PILOT_SUPERTITLE_SIZE = 15
const PILOT_FOOTER_SIZE     = 11

# ── Measurement & plotting ───────────────────────────────────────────────────

function measure_state(m::FVModel, target_node::Int, v1::Float64, v2::Float64)
    net = m.net
    lr = least_resistance_path(net, m.D, m.active, net.inoc_node, target_node)
    path_xy = path_coords(net, lr.nodes)

    x_cross = crossing_x(path_xy, SNELL_BOUNDARY_Y)
    θ1, θ2 = side_angles(path_xy, SNELL_BOUNDARY_Y; window = ANGLE_WINDOW)
    valid_v = isfinite(v1) && v1 > 0.0 && isfinite(v2) && v2 > 0.0
    R = (isfinite(θ1) && isfinite(θ2) && valid_v) ? snell_residual(θ1, θ2, v1, v2) : NaN
    x_F = valid_v ? fermat_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, v1, v2) : NaN
    thin_crossing = check_thin_crossing(
        net, m.D, m.active, lr.nodes, SNELL_BOUNDARY_Y;
        window = THIN_CROSSING_WINDOW, rel = THIN_CROSSING_REL,
    )
    tr = trunk_reach(net, m.D, m.active, m.body, net.inoc_node; rel = TRUNK_GAP_REL)

    return (
        t = m.t, area = count(m.body), target_node = target_node,
        path_nodes = lr.nodes, path_length = lr.length, path_res = lr.resistance,
        max_D = max_active_D(m.D, m.active),
        v1 = v1, v2 = v2, v_ratio = valid_v ? (v2 / v1) : NaN,
        θ1 = θ1, θ2 = θ2, abs_dθ = abs(θ1 - θ2), R = R,
        x_cross = x_cross, x_F = x_F,
        x_cross_minus_xF = x_cross - x_F,
        x_cross_minus_straight = x_cross - SNELL_STRAIGHT_X,
        thin_crossing = thin_crossing, trunk_gap = tr.gap,
    )
end

function draw_snell_panel!(ax::Axis, layout::FVLayout, net::FVNetwork, snap, d_ref::Float64, x_F::Float64)
    draw_snell_vein_panel!(
        ax, layout, net, snap, d_ref, x_F;
        boundary_y = SNELL_BOUNDARY_Y, inoc = SNELL_INOCULUM, target = SNELL_TARGET,
        empty_color = HAB_EMPTY_COLOR, body_color = BODY_COLOR,
        thin_lw = THIN_VEIN_LINEWIDTH, thick_lw = THICK_VEIN_LINEWIDTH,
        thick_min_lw = THICK_VEIN_MIN_WIDTH, main_lw = MAIN_VEIN_LINEWIDTH,
        cmap = VEIN_CMAP, boundary_color = BOUNDARY_COLOR,
        fermat_color = FERMAT_RAY_COLOR, fermat_lw = FERMAT_RAY_LINEWIDTH,
        main_color = MAIN_VEIN_COLOR, inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
        inoc_size = DEFAULT_INOC_SIZE, target_size = DEFAULT_TARGET_SIZE,
    )
end

function save_condition_png(
    out_path::AbstractString,
    seed::Int,
    side::Symbol,
    r_val::Float64,
    layout::FVLayout,
    net::FVNetwork,
    arr_snap,
    arr_meas,
    set_snap,
    set_meas,
)
    d_ref = max(arr_snap.d_max, set_snap === nothing ? 0.0 : set_snap.d_max, FALLBACK_DREF)
    n_cols = set_snap === nothing ? 1 : 2
    fig = Figure(size = n_cols == 2 ? PILOT_FIG_SIZE_2 : PILOT_FIG_SIZE_1)

    supertitle = @sprintf(
        "Snell pilot — seed %d, side :%s, r = %.3f (v1=%.2f, v2=%.2f, v2/v1=%.2f)",
        seed, String(side), r_val, arr_meas.v1, arr_meas.v2, arr_meas.v_ratio,
    )
    Label(fig[0, 1:n_cols], supertitle; fontsize = PILOT_SUPERTITLE_SIZE, font = :bold)

    ax1 = Axis(fig[1, 1];
               title = @sprintf("Arrival (t=%.1f): θ1=%.1f°, θ2=%.1f°, R=%.1f°, xc=%.1f (xF=%.1f)",
                                arr_meas.t, arr_meas.θ1, arr_meas.θ2, arr_meas.R,
                                arr_meas.x_cross, arr_meas.x_F),
               aspect = DataAspect(), xlabel = "x (cells)", ylabel = "y (cells)",
               backgroundcolor = HAB_EMPTY_COLOR)
    draw_snell_panel!(ax1, layout, net, arr_snap, d_ref, arr_meas.x_F)

    if set_snap !== nothing && set_meas !== nothing
        ax2 = Axis(fig[1, 2];
                   title = @sprintf("After settle (t=%.1f): θ1=%.1f°, θ2=%.1f°, R=%.1f°, xc=%.1f",
                                    set_meas.t, set_meas.θ1, set_meas.θ2, set_meas.R, set_meas.x_cross),
                   aspect = DataAspect(), xlabel = "x (cells)", ylabel = "",
                   backgroundcolor = HAB_EMPTY_COLOR)
        draw_snell_panel!(ax2, layout, net, set_snap, d_ref, set_meas.x_F)
    end

    Colorbar(fig[1, n_cols + 1]; colormap = VEIN_CMAP, limits = (0.0, d_ref^VEIN_RAD_EXPONENT), label = "D^(1/4)")
    Label(fig[2, 1:n_cols],
          "Cyan: least-resistance main vein | White dashed: boundary y=150 | Gold dotted: Fermat ray | Circle: inoculum | Star: target";
          fontsize = PILOT_FOOTER_SIZE, color = :gray30)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function run_single_snell(
    seed::Int,
    side::Symbol,
    r_val::Float64,
    region1::BitMatrix,
    region2::BitMatrix;
    capture_png::Bool = false,
)
    t_wall0 = time()
    layout, fill_field = snell_layout(
        k = SNELL_K, w = SNELL_W, side = side,
        x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, mode = SNELL_MODE,
        fill = fill_field, r = r_val,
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
            seed = seed, side = side, r = r_val,
            arrived = false, no_arrival = true, settle_ok = false,
            elapsed_s = time() - t_wall0,
            arrival = nothing, settle = nothing, png_payload = nothing,
        )
    end

    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    arr_meas = measure_state(m, active_target, gr.v1, gr.v2)
    arr_snap = capture_png ? extract_vein_snapshot(m, arr_meas.path_nodes; min_rel_d = DRAW_MIN_REL_D) : nothing

    settle_ok, _ = run_settle_phase!(m, active_target; duration = SETTLE_TIME)
    set_meas = measure_state(m, active_target, gr.v1, gr.v2)
    set_snap = capture_png ? extract_vein_snapshot(m, set_meas.path_nodes; min_rel_d = DRAW_MIN_REL_D) : nothing

    png_payload = capture_png ? (layout = layout, net = m.net, arr_snap = arr_snap, set_snap = set_snap) : nothing
    return (
        seed = seed, side = side, r = r_val,
        arrived = true, no_arrival = false, settle_ok = settle_ok,
        elapsed_s = time() - t_wall0,
        arrival = arr_meas, settle = set_meas, png_payload = png_payload,
    )
end

# ── Pre-registered statistical evaluation ────────────────────────────────────

function classify_snell_ci(ci)::String
    (!isfinite(ci.lo) || !isfinite(ci.hi)) && return "INCONCLUSIVE"
    if ci.lo > -SNELL_BAND_DEG && ci.hi < SNELL_BAND_DEG
        return "SNELL-CONSISTENT"
    elseif ci.lo > SNELL_BAND_DEG || ci.hi < -SNELL_BAND_DEG
        return "SNELL-INCONSISTENT"
    else
        return "INCONCLUSIVE"
    end
end

function summarize_pilot_conditions(by_key, seeds::Vector{Int}, get_meas)
    cond_summaries = Dict{String,Any}()
    for S in SNELL_SIDES, R in SNELL_DECAYS
        sub = [by_key[(s, S, R)] for s in seeds]
        arr = [get_meas(x) for x in sub if get_meas(x) !== nothing]
        cond_summaries["$(S)_r$(R)"] = (
            side = S, r = R,
            n_total = length(sub), n_arrived = length(arr),
            n_no_arrival = length(sub) - length(arr),
            n_thin_crossing = count(m -> m.thin_crossing, arr),
            v1 = summary_stats([m.v1 for m in arr]),
            v2 = summary_stats([m.v2 for m in arr]),
            v_ratio = summary_stats([m.v_ratio for m in arr]),
            θ1 = summary_stats([m.θ1 for m in arr]),
            θ2 = summary_stats([m.θ2 for m in arr]),
            R = summary_stats([m.R for m in arr]),
            x_cross = summary_stats([m.x_cross for m in arr]),
            x_F = summary_stats([m.x_F for m in arr]),
            x_cross_minus_xF = summary_stats([m.x_cross_minus_xF for m in arr]),
            x_cross_minus_straight = summary_stats([m.x_cross_minus_straight for m in arr]),
            trunk_gap = summary_stats([m.trunk_gap for m in arr]),
        )
    end
    return cond_summaries
end

function evaluate_lag_gate(by_key, seeds::Vector{Int}, get_meas)
    r_hi, r_lo = SNELL_DECAYS
    gate_sides = Dict{String,Any}()
    pass_flags = Bool[]
    fail_flags = Bool[]
    for S in (:A, :B)
        diffs = Float64[]
        for s in seeds
            m_hi = get_meas(by_key[(s, S, r_hi)])
            m_lo = get_meas(by_key[(s, S, r_lo)])
            if m_hi !== nothing && m_lo !== nothing && isfinite(m_hi.R) && isfinite(m_lo.R)
                push!(diffs, m_lo.R - m_hi.R)
            end
        end
        ci = mean_t_ci(diffs; level = CI_LEVEL)
        side_pass = isfinite(ci.lo) && isfinite(ci.hi) && (ci.lo > -GATE_BAND_DEG && ci.hi < GATE_BAND_DEG)
        side_fail = isfinite(ci.lo) && isfinite(ci.hi) && (ci.lo > 0.0 || ci.hi < 0.0) && (abs(ci.mean) >= GATE_BAND_DEG)
        push!(pass_flags, side_pass)
        push!(fail_flags, side_fail)
        gate_sides[String(S)] = (diffs = diffs, ci = ci, side_pass = side_pass, side_fail = side_fail)
    end
    verdict = all(pass_flags) ? "GATE PASS" : (any(fail_flags) ? "GATE FAIL" : "GATE INCONCLUSIVE")
    return (sides = gate_sides, verdict = verdict)
end

function evaluate_snell_tests(by_key, seeds::Vector{Int}, get_meas)
    snell_primary   = Dict{String,Any}()
    snell_corrected = Dict{String,Any}()
    for S in (:A, :B), R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        raw_R = Float64[]
        corr_R = Float64[]
        for s in seeds
            m_s = get_meas(by_key[(s, S, R)])
            if m_s !== nothing && isfinite(m_s.R)
                push!(raw_R, m_s.R)
                m_c = get_meas(by_key[(s, :C, R)])
                if m_c !== nothing && isfinite(m_c.R)
                    push!(corr_R, m_s.R - m_c.R)
                end
            end
        end
        ci_raw  = mean_t_ci(raw_R; level = CI_LEVEL)
        ci_corr = mean_t_ci(corr_R; level = CI_LEVEL)
        snell_primary[key]   = (side = S, r = R, ci = ci_raw,  verdict = classify_snell_ci(ci_raw))
        snell_corrected[key] = (side = S, r = R, ci = ci_corr, verdict = classify_snell_ci(ci_corr))
    end
    return (primary = snell_primary, corrected = snell_corrected)
end

function evaluate_control_check(by_key, seeds::Vector{Int}, get_meas)
    control = Dict{String,Any}()
    all_abs_dθ = Float64[]
    all_dx_str = Float64[]
    all_R_c    = Float64[]
    for R in SNELL_DECAYS
        abs_dθ = Float64[]; dx_str = Float64[]; Rs_c = Float64[]
        for s in seeds
            m_c = get_meas(by_key[(s, :C, R)])
            m_c === nothing && continue
            isfinite(m_c.abs_dθ) && push!(abs_dθ, m_c.abs_dθ)
            isfinite(m_c.x_cross_minus_straight) && push!(dx_str, m_c.x_cross_minus_straight)
            isfinite(m_c.R) && push!(Rs_c, m_c.R)
        end
        append!(all_abs_dθ, abs_dθ); append!(all_dx_str, dx_str); append!(all_R_c, Rs_c)
        control["r$(R)"] = (
            r = R,
            abs_dθ_ci = mean_t_ci(abs_dθ; level = CI_LEVEL),
            x_cross_minus_150_ci = mean_t_ci(dx_str; level = CI_LEVEL),
            R_ci = mean_t_ci(Rs_c; level = CI_LEVEL),
        )
    end
    control["pooled"] = (
        abs_dθ_ci = mean_t_ci(all_abs_dθ; level = CI_LEVEL),
        x_cross_minus_150_ci = mean_t_ci(all_dx_str; level = CI_LEVEL),
        R_ci = mean_t_ci(all_R_c; level = CI_LEVEL),
    )
    return control
end

function evaluate_phase(runs::Vector, seeds::Vector{Int}, phase::Symbol)
    by_key = Dict{Tuple{Int,Symbol,Float64},Any}((r.seed, r.side, r.r) => r for r in runs)
    get_meas(run) = run.arrived ? getfield(run, phase) : nothing

    cond_summaries = summarize_pilot_conditions(by_key, seeds, get_meas)
    lag_gate = evaluate_lag_gate(by_key, seeds, get_meas)
    snell = evaluate_snell_tests(by_key, seeds, get_meas)
    control = evaluate_control_check(by_key, seeds, get_meas)

    return (
        phase = phase,
        conditions = cond_summaries,
        lag_gate = lag_gate,
        snell_primary = snell.primary,
        snell_corrected = snell.corrected,
        snell_interpreted = (lag_gate.verdict == "GATE PASS"),
        control = control,
    )
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_pilot_condition_table!(io::IO, conditions)
    println(io, "### Per-condition summary — median (mean ± sd)")
    println(io)
    println(io, "| Cond | Arrived | NO_ARRIVAL | THIN_CROSSING | v1 | v2 | v2/v1 | θ1 (°) | θ2 (°) | R (°) | x_cross | x_F | x_cross − x_F | x_cross − 150 | trunk gap |")
    println(io, "|---|---:|---:|---:|---|---|---|---|---|---|---|---|---|---|---|")
    for S in SNELL_SIDES, R in SNELL_DECAYS
        c = conditions["$(S)_r$(R)"]
        println(io,
            "| :$(S), r=$(R) | $(c.n_arrived)/$(c.n_total) | $(c.n_no_arrival) | $(c.n_thin_crossing) | " *
            "$(fmt_med_mean_sd(c.v1; digits = 3)) | $(fmt_med_mean_sd(c.v2; digits = 3)) | " *
            "$(fmt_med_mean_sd(c.v_ratio; digits = 3)) | $(fmt_med_mean_sd(c.θ1; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.θ2; digits = 2)) | $(fmt_med_mean_sd(c.R; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.x_cross; digits = 2)) | $(fmt_med_mean_sd(c.x_F; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.x_cross_minus_xF; digits = 2)) | $(fmt_med_mean_sd(c.x_cross_minus_straight; digits = 2)) | " *
            "$(fmt_med_mean_sd(c.trunk_gap; digits = 2)) |"
        )
    end
    println(io)
end

function write_phase_markdown!(io::IO, eval_res, heading::AbstractString)
    println(io, "## $heading")
    println(io)
    write_pilot_condition_table!(io, eval_res.conditions)

    lg = eval_res.lag_gate
    println(io, "### 1. LAG GATE — **$(lg.verdict)**")
    println(io)
    println(io, "Paired per-seed ΔR = R(r = 0.075) − R(r = 0.15); two-sided 95% t-interval compared against (−$(GATE_BAND_DEG)°, +$(GATE_BAND_DEG)°).")
    println(io)
    println(io, "| Side | n pairs | mean ΔR [95% CI] (°) | inside (−5°, +5°) | excludes 0 & |mean| ≥ 5° |")
    println(io, "|---|---:|---|---:|---:|")
    for S in ("A", "B")
        sd = lg.sides[S]
        println(io, "| :$S | $(sd.ci.n) | $(fmt_ci(sd.ci; digits = 3)) | $(sd.side_pass) | $(sd.side_fail) |")
    end
    println(io)

    interp_note = eval_res.snell_interpreted ?
        "LAG GATE PASSED — Snell test is interpreted." :
        "LAG GATE DID NOT PASS ($(lg.verdict)) — Snell test reported for record only, not interpreted as decisive."
    println(io, "### 2. SNELL TEST")
    println(io)
    println(io, interp_note)
    println(io)
    println(io, "| Condition | Primary mean R [95% CI] (°) | Primary verdict | Control-corrected mean (R − R_C) [95% CI] (°) | Secondary verdict |")
    println(io, "|---|---|---|---|---|")
    for S in (:A, :B), R in SNELL_DECAYS
        key = "$(S)_r$(R)"
        sp = eval_res.snell_primary[key]
        sc = eval_res.snell_corrected[key]
        println(io, "| :$(S), r=$(R) | $(fmt_ci(sp.ci; digits = 3)) | **$(sp.verdict)** | $(fmt_ci(sc.ci; digits = 3)) | $(sc.verdict) |")
    end
    println(io)

    println(io, "### 3. CONTROL CHECK (S = :C)")
    println(io)
    println(io, "| Subset | mean |θ1 − θ2| [95% CI] (°) | mean (x_cross − 150) [95% CI] (cells) | mean R [95% CI] (°) |")
    println(io, "|---|---|---|---|")
    for (label, k) in (("r = 0.15", "r0.15"), ("r = 0.075", "r0.075"), ("pooled", "pooled"))
        cc = eval_res.control[k]
        println(io, "| $label | $(fmt_ci(cc.abs_dθ_ci; digits = 3)) | $(fmt_ci(cc.x_cross_minus_150_ci; digits = 3)) | $(fmt_ci(cc.R_ci; digits = 3)) |")
    end
    println(io)
end

function write_pilot_header_md!(io::IO, seeds::Vector{Int}, runs::Vector)
    n_total = length(runs)
    n_arr   = count(r -> r.arrived, runs)
    println(io, "# Snell Refraction Pilot (ADR-013 §§5–7)")
    println(io)
    println(io, "## Declared constants and pre-registered criteria")
    println(io)
    println(io, "- Seeds: `$(first(seeds)):$(last(seeds))` (N = $(length(seeds)), paired across all 6 `(side, r)` conditions; total runs = $n_total)")
    println(io, "- Layout: `snell_layout(k = $SNELL_K, w = $SNELL_W, side = S, x0 = $SNELL_X0, Δ = $SNELL_DELTA, fill1 = $SNELL_FILL1, W = $SNELL_W_GRID, H = $SNELL_H_GRID)`")
    println(io, "- Inoculum: `$(SNELL_INOCULUM)`, Target: `$(SNELL_TARGET)`, Boundary: `y = $(SNELL_BOUNDARY_Y)`, Straight crossing: `x = $(SNELL_STRAIGHT_X)`")
    println(io, "- Conditions: `side ∈ $(SNELL_SIDES)`, `r ∈ $(SNELL_DECAYS)`, `mode = :$(SNELL_MODE)`")
    println(io, "- Run protocol: `T_MAX = $T_MAX`, `SNAPSHOT_EVERY = $SNAPSHOT_EVERY`, `SETTLE_TIME = $SETTLE_TIME`")
    println(io, "- Speed windows: `v1` on `y < 150` from `max_y ≥ $SPEED_Y1_LO` to `≥ $SPEED_Y1_HI`; `v2` on `y > 150` from `max_y ≥ $SPEED_Y2_LO` to `≥ $SPEED_Y2_HI`")
    println(io, "- Angles & flags: `ANGLE_WINDOW = $ANGLE_WINDOW`, `THIN_CROSSING_WINDOW = $THIN_CROSSING_WINDOW`, `THIN_CROSSING_REL = $THIN_CROSSING_REL`, `TRUNK_GAP_REL = $TRUNK_GAP_REL`")
    println(io, "- Pre-registered criteria (`CI_LEVEL = $CI_LEVEL`, `GATE_BAND_DEG = $(GATE_BAND_DEG)°`, `SNELL_BAND_DEG = $(SNELL_BAND_DEG)°`):")
    println(io, "  - **LAG GATE**: `GATE PASS` if 95% t-CI of paired `ΔR = R(0.075) − R(0.15)` lies inside `(−5°, +5°)` for both `:A` and `:B`; `GATE FAIL` if for `:A` or `:B` CI excludes 0 and `|mean ΔR| ≥ 5°`; else `GATE INCONCLUSIVE`.")
    println(io, "  - **SNELL TEST**: `SNELL-CONSISTENT` if 95% t-CI of mean `R` lies inside `(−5°, +5°)`; `SNELL-INCONSISTENT` if entirely outside `[−5°, +5°]`; else `INCONCLUSIVE`. Interpreted only if `GATE PASS`.")
    println(io, "  - **CONTROL CHECK**: for `:C`, mean `|θ1 − θ2|` and mean `x_cross − 150` with 95% CIs.")
    println(io)
    println(io, "## Overall run counts")
    println(io)
    println(io, "- Total runs: **$n_total**")
    println(io, "- Arrived: **$n_arr**")
    println(io, "- `NO_ARRIVAL`: **$(count(r -> r.no_arrival, runs))**")
    println(io, "- `THIN_CROSSING` at arrival: **$(count(r -> r.arrived && r.arrival.thin_crossing, runs))** / $n_arr (not excluded)")
    println(io, "- `THIN_CROSSING` after settle: **$(count(r -> r.arrived && r.settle.thin_crossing, runs))** / $n_arr (not excluded)")
    println(io)
end

function write_pilot_markdown(out_path::AbstractString, seeds::Vector{Int}, runs::Vector, arr_eval, set_eval, png_files::Vector{String})
    open(out_path, "w") do io
        write_pilot_header_md!(io, seeds, runs)
        write_phase_markdown!(io, arr_eval, "Primary results — At arrival")
        write_phase_markdown!(io, set_eval, "Secondary results — After settle (+$(SETTLE_TIME) tu)")
        write_png_list_md!(io, "Diagnostic PNGs", png_files)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_pilot_payload(seeds::Vector{Int}, runs::Vector, arr_eval, set_eval, png_files::Vector{String}, elapsed_total::Float64)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "k" => SNELL_K, "w" => SNELL_W, "fill1" => SNELL_FILL1,
            "W" => SNELL_W_GRID, "H" => SNELL_H_GRID, "x0" => SNELL_X0, "delta" => SNELL_DELTA,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET,
            "boundary_y" => SNELL_BOUNDARY_Y, "straight_x" => SNELL_STRAIGHT_X,
            "sides" => SNELL_SIDES, "decays" => SNELL_DECAYS, "mode" => SNELL_MODE,
            "T_MAX" => T_MAX, "SNAPSHOT_EVERY" => SNAPSHOT_EVERY, "SETTLE_TIME" => SETTLE_TIME,
            "SPEED_Y1_LO" => SPEED_Y1_LO, "SPEED_Y1_HI" => SPEED_Y1_HI,
            "SPEED_Y2_LO" => SPEED_Y2_LO, "SPEED_Y2_HI" => SPEED_Y2_HI,
            "ANGLE_WINDOW" => ANGLE_WINDOW, "THIN_CROSSING_WINDOW" => THIN_CROSSING_WINDOW,
            "THIN_CROSSING_REL" => THIN_CROSSING_REL, "TRUNK_GAP_REL" => TRUNK_GAP_REL,
            "CI_LEVEL" => CI_LEVEL, "GATE_BAND_DEG" => GATE_BAND_DEG, "SNELL_BAND_DEG" => SNELL_BAND_DEG,
        ),
        "counts" => Dict{String,Any}(
            "total_runs" => length(runs),
            "arrived" => count(r -> r.arrived, runs),
            "no_arrival" => count(r -> r.no_arrival, runs),
            "thin_crossing_arrival" => count(r -> r.arrived && r.arrival.thin_crossing, runs),
            "thin_crossing_settle" => count(r -> r.arrived && r.settle.thin_crossing, runs),
        ),
        "elapsed_total_s" => elapsed_total,
        "arrival_eval" => arr_eval,
        "settle_eval" => set_eval,
        "png_files" => [basename(pf) for pf in png_files],
        "runs" => [
            Dict{String,Any}(
                "seed" => r.seed, "side" => r.side, "r" => r.r,
                "arrived" => r.arrived, "no_arrival" => r.no_arrival,
                "settle_ok" => r.settle_ok, "elapsed_s" => r.elapsed_s,
                "arrival" => omit_fields(r.arrival, (:path_nodes,)),
                "settle" => omit_fields(r.settle, (:path_nodes,)),
            )
            for r in runs
        ],
    )
end

function log_pilot_progress(k_done::Int, total_runs::Int, res)
    if res.arrived
        @printf(
            "[%3d/%3d] seed=%2d side=:%s r=%.3f | t=%.1f v1=%.2f v2=%.2f θ1=%.1f° θ2=%.1f° R=%.1f° xc=%.1f xF=%.1f thin=%s (%.1fs)\n",
            k_done, total_runs, res.seed, String(res.side), res.r,
            res.arrival.t, res.arrival.v1, res.arrival.v2,
            res.arrival.θ1, res.arrival.θ2, res.arrival.R,
            res.arrival.x_cross, res.arrival.x_F,
            res.arrival.thin_crossing ? "Y" : "N", res.elapsed_s,
        )
    else
        @printf("[%3d/%3d] seed=%2d side=:%s r=%.3f | NO_ARRIVAL (%.1fs)\n",
                k_done, total_runs, res.seed, String(res.side), res.r, res.elapsed_s)
    end
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/snell_pilot.jl",
        default_n_seeds = DEFAULT_N_SEEDS, default_first_seed = DEFAULT_FIRST_SEED,
        default_out_dir = DEFAULT_OUT_DIR, threads_flag = false,
    )
    mkpath(cfg.out_dir)

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)
    region1, region2 = build_speed_regions(SNELL_W_GRID, SNELL_H_GRID, SNELL_BOUNDARY_Y)

    jobs = [(seed, S, R) for seed in seeds for S in SNELL_SIDES for R in SNELL_DECAYS]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, S, R = job
            do_png = (seed == png_seed)
            res = run_single_snell(seed, S, R, region1, region2; capture_png = do_png)
            png_rec = (do_png && res.arrived && res.png_payload !== nothing) ? (
                seed = seed, side = S, r = R, png_payload = res.png_payload,
                arrival = res.arrival, settle = res.settle,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, res)
        end,
        log_pilot_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_path = joinpath(cfg.out_dir, @sprintf("seed%d_%s_r%g.png", rec.seed, String(rec.side), rec.r))
        save_condition_png(
            png_path, rec.seed, rec.side, rec.r,
            rec.png_payload.layout, rec.png_payload.net,
            rec.png_payload.arr_snap, rec.arrival, rec.png_payload.set_snap, rec.settle,
        )
        push!(png_files, png_path)
    end

    arr_eval = evaluate_phase(par.runs, seeds, :arrival)
    set_eval = evaluate_phase(par.runs, seeds, :settle)
    md_path   = joinpath(cfg.out_dir, "pilot.md")
    json_path = joinpath(cfg.out_dir, "pilot.json")

    write_pilot_markdown(md_path, seeds, par.runs, arr_eval, set_eval, png_files)
    save_json_pretty(json_path, build_pilot_payload(seeds, par.runs, arr_eval, set_eval, png_files, time() - t_all0))

    @printf(
        "\nDone in %.1fs. Arrival LAG GATE: %s | Settle LAG GATE: %s\nOutputs: %s, %s (%d PNGs)\n",
        time() - t_all0, arr_eval.lag_gate.verdict, set_eval.lag_gate.verdict,
        md_path, json_path, length(png_files),
    )
end

main()
