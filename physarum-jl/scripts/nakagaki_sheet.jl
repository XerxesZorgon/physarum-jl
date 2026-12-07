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
include(joinpath(@__DIR__, "snell_common.jl"))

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
const BOUNDARY_LINEWIDTH     = 1.5
const XSTAR_TICK_LINEWIDTH   = 2.6
const HAB_DARK_COLOR         = RGBf(0.14, 0.15, 0.19)
const LIT_TINT_COLOR         = RGBAf(1.00, 0.92, 0.55, 0.16)
const MAIN_VEIN_COLOR        = RGBf(0.05, 0.92, 0.98)
const OPT_PATH_COLOR         = RGBf(0.28, 0.96, 0.38)
const BOUNDARY_COLOR         = RGBf(0.95, 0.95, 0.95)
const XSTAR_TICK_COLOR       = RGBf(1.00, 0.84, 0.10)
const XSTAR_TICK_HALF_H      = 9.0
const INOC_COLOR             = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR           = RGBf(1.00, 0.84, 0.10)
const SHEET_FIG_SIZE         = (680, 620)
const SHEET_TITLE_SIZE       = 12
const SHEET_FOOTER_SIZE      = 10.5

# ── Plotting for seed 1 (primary arm) ────────────────────────────────────────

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

    fig = Figure(size = SHEET_FIG_SIZE)
    title_str = @sprintf(
        "N1 sheet (μ=1.0) — seed %d, side :%s, ρ=%.1f | xc=%.1f, xopt=%.1f, x*=%.1f, t=%.1f, thick=%d",
        seed, String(side), ρ, meas.x_cross, meas.x_opt, meas.x_star, meas.t_end, meas.n_thick_cross,
    )
    ax = Axis(fig[1, 1];
              title = title_str, titlesize = SHEET_TITLE_SIZE, aspect = DataAspect(),
              xlabel = "x (cells)", ylabel = "y (cells)", backgroundcolor = HAB_DARK_COLOR)

    ρ != 1.0 && draw_lit_tint!(ax, W, H, SNELL_BOUNDARY_Y, side, LIT_TINT_COLOR)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = THIN_VEIN_LINEWIDTH, thick_lw = THICK_VEIN_LINEWIDTH,
                      thick_min_lw = THICK_VEIN_MIN_WIDTH, cmap = VEIN_CMAP)
    draw_boundary_and_tick!(ax, SNELL_BOUNDARY_Y, meas.x_star, BOUNDARY_COLOR, XSTAR_TICK_COLOR, XSTAR_TICK_HALF_H;
                            boundary_lw = BOUNDARY_LINEWIDTH, tick_lw = XSTAR_TICK_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.tube_nodes; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    draw_polyline_nodes!(ax, net, snap.opt_nodes; color = OPT_PATH_COLOR, linewidth = OPT_PATH_LINEWIDTH, linestyle = :dash)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET; inoc_color = INOC_COLOR, target_color = TARGET_COLOR)

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
    Colorbar(fig[1, 2]; colormap = VEIN_CMAP, limits = (0.0, d_ref^VEIN_RAD_EXPONENT), label = "D^(1/4)")
    Label(fig[2, 1:2],
          "Cyan: final tube | Green dashed: risk-optimal path | Gold tick: x* | White dashed: y=150 | Shaded: lit half";
          fontsize = SHEET_FOOTER_SIZE, color = :gray30)
    save(out_path, fig)
    return out_path
end

# ── Single-run driver ────────────────────────────────────────────────────────

function _init_sheet_network!(m::FVModel, layout::FVLayout, p::FrontVeinParams, seed::Int)
    m.body .= layout.habitat
    activate_edges!(m.active, m.D, m.net, m.body, p)
    rng_init = Xoshiro(seed + INIT_NOISE_SEED_OFFSET)
    @inbounds for e in eachindex(m.D)
        if m.active[e]
            u = (2.0 * rand(rng_init) - 1.0) * INIT_NOISE_AMP
            m.D[e] *= (1.0 + u)
        end
    end
end

function _evolve_sheet_to_steady!(m::FVModel, sink::Int)
    p = m.params
    settle_frontier = Int[sink]
    n_max_steps = round(Int, T_MAX / p.dt)
    D_prev = similar(m.D)
    solve_failed = false
    not_steady   = true
    last_rel_rate = NaN

    for _ in 1:n_max_steps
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
            last_rel_rate = max_rel_D_rate(m.D, D_prev, m.active, p.dt; zero_val = Inf)
            if last_rel_rate < STEADY_REL_RATE_TOL
                not_steady = false
                break
            end
        end
    end
    return (solve_failed = solve_failed, not_steady = not_steady, last_rel_rate = last_rel_rate)
end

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
        seed = seed, r = r_field, μ = arm.μ, a_d = arm.a_d,
        mode = :flux, stop = :tmax, tmax = T_MAX,
    )
    m = init_model(p, layout)
    _init_sheet_network!(m, layout, p, seed)

    source = m.net.inoc_node
    sink   = nearest_network_node(m.net, SNELL_TARGET)
    ev = _evolve_sheet_to_steady!(m, sink)

    net = m.net
    tube = least_resistance_path(net, m.D, m.active, source, sink)
    opt  = risk_optimal_path(net, m.r_edge, m.active, source, sink)

    x_cross = crossing_x(path_coords(net, tube.nodes), SNELL_BOUNDARY_Y)
    x_opt   = crossing_x(path_coords(net, opt.nodes), SNELL_BOUNDARY_Y)
    n_thick = count_thick_boundary_crossings(net, m.D, m.active, SNELL_BOUNDARY_Y; rel = THICK_CROSS_REL)
    err_opt = abs(x_cross - x_opt)

    meas = (
        t_end = m.t, steps = m.step, last_rel_rate = ev.last_rel_rate,
        solve_failed = ev.solve_failed, not_steady = ev.not_steady,
        x_cross = x_cross, x_opt = x_opt, x_star = x_star,
        abs_err_opt = err_opt, xcross_minus_xopt = x_cross - x_opt,
        xcross_minus_xstar = x_cross - x_star, xopt_minus_xstar = x_opt - x_star,
        n_thick_cross = n_thick,
        same_path = (!isempty(tube.nodes) && tube.nodes == opt.nodes),
        within_tol = (!ev.solve_failed && isfinite(err_opt) && err_opt <= PASS_TOL_CELLS),
        max_D = max_active_D(m.D, m.active),
    )
    png_payload = capture_png ? (
        net = net,
        snap = extract_vein_snapshot(m, tube.nodes, opt.nodes; include_body = false, min_rel_d = DRAW_MIN_REL_D),
    ) : nothing

    return (
        seed = seed, arm = arm.name, μ = arm.μ, a_d = arm.a_d, side = side, ρ = ρ,
        elapsed_s = time() - t_wall0, meas = meas, png_payload = png_payload,
    )
end

# ── Pre-registered evaluation ────────────────────────────────────────────────

function _summarize_sheet_cell(sub::Vector, arm, S::Symbol, ρ::Float64, req_pass::Int)
    ms = [x.meas for x in sub]
    ok_ms = [m for m in ms if !m.solve_failed]
    n_pass = count(m -> m.within_tol, ms)
    cell_pass = (n_pass >= req_pass)
    return (
        cell_pass = cell_pass,
        summary = (
            side = S, ρ = ρ, n_total = length(ms), n_pass = n_pass, req_pass = req_pass,
            verdict = arm.is_primary ? (cell_pass ? "PASS" : "FAIL") : "RECORD_ONLY",
            n_same_path = count(m -> m.same_path, ms),
            n_not_steady = count(m -> m.not_steady, ms),
            n_solve_failed = count(m -> m.solve_failed, ms),
            x_cross = summary_stats([m.x_cross for m in ok_ms]),
            x_opt = summary_stats([m.x_opt for m in ok_ms]),
            x_star = summary_stats([m.x_star for m in ok_ms]),
            abs_err_opt = summary_stats([m.abs_err_opt for m in ok_ms]),
            xcross_minus_xstar = summary_stats([m.xcross_minus_xstar for m in ok_ms]),
            xopt_minus_xstar = summary_stats([m.xopt_minus_xstar for m in ok_ms]),
            t_end = summary_stats([m.t_end for m in ok_ms]),
            n_thick_cross = summary_stats([m.n_thick_cross for m in ok_ms]),
        ),
    )
end

function evaluate_sheet(runs::Vector, seeds::Vector{Int})
    req_pass = ceil(Int, PASS_MIN_FRAC * length(seeds))
    by_cell = Dict{Tuple{Symbol,Symbol,Float64},Vector{Any}}(
        (arm.name, S, ρ) => Any[] for arm in ARMS for S in SIDES for ρ in RHOS
    )
    for r in runs
        push!(by_cell[(r.arm, r.side, r.ρ)], r)
    end

    arm_summaries = Dict{String,Any}()
    primary_all_pass = true
    for arm in ARMS
        cells = Dict{String,Any}()
        for S in SIDES, ρ in RHOS
            cs = _summarize_sheet_cell(by_cell[(arm.name, S, ρ)], arm, S, ρ, req_pass)
            arm.is_primary && !cs.cell_pass && (primary_all_pass = false)
            cells["$(S)_rho$(ρ)"] = cs.summary
        end
        arm_summaries[String(arm.name)] = (
            arm_name = arm.name, label = arm.label, μ = arm.μ, a_d = arm.a_d,
            is_primary = arm.is_primary, cells = cells,
        )
    end
    return (req_pass = req_pass, n1_verdict = primary_all_pass ? "N1 PASS" : "N1 FAIL", arms = arm_summaries)
end

# ── Markdown report writer ───────────────────────────────────────────────────

function write_sheet_header_md!(io::IO, seeds::Vector{Int}, runs::Vector, eval_res, elapsed_total::Float64)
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
end

function write_sheet_arm_table!(io::IO, arm, as)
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

function write_sheet_markdown(
    out_path::AbstractString, seeds::Vector{Int}, runs::Vector, eval_res,
    png_files::Vector{String}, elapsed_total::Float64,
)
    open(out_path, "w") do io
        write_sheet_header_md!(io, seeds, runs, eval_res, elapsed_total)
        for arm in ARMS
            write_sheet_arm_table!(io, arm, eval_res.arms[String(arm.name)])
        end
        write_png_list_md!(io, "Seed-1 Diagnostic PNGs (primary arm μ = 1.0, a_d = 0.0)", png_files)
    end
    return out_path
end

# ── Payload & Main ───────────────────────────────────────────────────────────

function build_sheet_payload(seeds::Vector{Int}, runs::Vector, eval_res, png_files::Vector{String}, elapsed_total::Float64)
    return Dict{String,Any}(
        "constants" => Dict{String,Any}(
            "seeds" => seeds, "W" => SNELL_W_GRID, "H" => SNELL_H_GRID,
            "inoculum" => SNELL_INOCULUM, "target" => SNELL_TARGET, "boundary_y" => SNELL_BOUNDARY_Y,
            "light_w" => LIGHT_W, "r_dark" => R_DARK, "sides" => SIDES, "rhos" => RHOS, "arms" => ARMS,
            "init_noise_amp" => INIT_NOISE_AMP, "init_noise_seed_offset" => INIT_NOISE_SEED_OFFSET,
            "t_min_steady" => T_MIN_STEADY, "steady_rel_rate_tol" => STEADY_REL_RATE_TOL,
            "t_max" => T_MAX, "thick_cross_rel" => THICK_CROSS_REL,
            "pass_tol_cells" => PASS_TOL_CELLS, "pass_min_frac" => PASS_MIN_FRAC,
        ),
        "elapsed_total_s" => elapsed_total,
        "evaluation" => eval_res,
        "png_files" => [basename(pf) for pf in png_files],
        "runs" => runs,
    )
end

function log_sheet_progress(k_done::Int, total_runs::Int, res)
    m = res.meas
    flags = String[]
    m.same_path && push!(flags, "SAME")
    m.not_steady && push!(flags, "NOT_STEADY")
    m.solve_failed && push!(flags, "SOLVE_FAILED")
    fstr = isempty(flags) ? "" : " [" * join(flags, ",") * "]"
    @printf(
        "[%3d/%3d] seed=%2d %-4s :%s ρ=%.1f | t=%5.1f xc=%6.2f xopt=%6.2f x*=%6.2f |Δ|=%5.2f thick=%d%s (%.1fs)\n",
        k_done, total_runs, res.seed, String(res.arm), String(res.side), res.ρ,
        m.t_end, m.x_cross, m.x_opt, m.x_star, m.abs_err_opt, m.n_thick_cross, fstr, res.elapsed_s,
    )
end

function main()
    cfg = parse_snell_args(
        ARGS; script_path = "scripts/nakagaki_sheet.jl",
        default_n_seeds = DEFAULT_N_SEEDS, default_first_seed = DEFAULT_FIRST_SEED,
        default_out_dir = DEFAULT_OUT_DIR, threads_flag = true, seeds_desc = "Number of seeds",
    )
    mkpath(cfg.out_dir)

    seeds = collect(cfg.first_seed:(cfg.first_seed + cfg.n_seeds - 1))
    png_seed = (1 in seeds) ? 1 : first(seeds)

    layout, _ = snell_layout(
        k = 1.0, side = :C, x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )
    cond_data = precompute_light_conditions(
        SIDES, RHOS, SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, LIGHT_W, R_DARK, SNELL_W_GRID, SNELL_H_GRID,
    )

    jobs = [(seed, arm_idx, S, ρ) for arm_idx in eachindex(ARMS) for S in SIDES for ρ in RHOS for seed in seeds]
    t_all0 = time()

    par = run_parallel_jobs(
        jobs,
        job -> begin
            seed, arm_idx, S, ρ = job
            arm = ARMS[arm_idx]
            cd = cond_data[(S, ρ)]
            do_png = (seed == png_seed && arm.is_primary)
            res = run_single_sheet(seed, S, ρ, arm, layout, cd.r_field, cd.x_star; capture_png = do_png)
            png_rec = (do_png && res.png_payload !== nothing) ? (
                seed = seed, side = S, ρ = ρ, png_payload = res.png_payload, meas = res.meas,
            ) : nothing
            return (omit_fields(res, (:png_payload,)), png_rec, res)
        end,
        log_sheet_progress,
    )

    png_files = String[]
    for rec in par.png_records
        rec === nothing && continue
        png_path = joinpath(cfg.out_dir, @sprintf("seed%d_%s_rho%.1f.png", rec.seed, String(rec.side), rec.ρ))
        save_sheet_png(png_path, rec.seed, rec.side, rec.ρ, rec.png_payload.net, rec.png_payload.snap, rec.meas)
        push!(png_files, png_path)
    end

    eval_res = evaluate_sheet(par.runs, seeds)
    elapsed_total = time() - t_all0
    md_path   = joinpath(cfg.out_dir, "sheet.md")
    json_path = joinpath(cfg.out_dir, "sheet.json")

    write_sheet_markdown(md_path, seeds, par.runs, eval_res, png_files, elapsed_total)
    save_json_pretty(json_path, build_sheet_payload(seeds, par.runs, eval_res, png_files, elapsed_total))

    @printf("\nDone in %.1fs. N1 VERDICT = %s\nOutputs: %s, %s (%d PNGs)\n",
            elapsed_total, eval_res.n1_verdict, md_path, json_path, length(png_files))
end

main()
