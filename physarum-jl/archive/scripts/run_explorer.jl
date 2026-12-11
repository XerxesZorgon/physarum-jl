# scripts/run_explorer.jl
#
# Batch runner for the Jones Explorer model.
# Usage:
#   julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--steps N] [--out DIR]

using JSON3

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer
include(joinpath(@__DIR__, "cli_common.jl"))

const CORNER_BOUNDARY_Y     = 150.0
const NAKAGAKI_LIT_FRACTION = 0.5
const SHRINKAGE_PCT_POP     = 50.0
const SMOKE_MAX_STEPS       = 50
const SMOKE_SNAPSHOT_EVERY  = 25

const CORNER_RUNS = (
    (label = "control",          arm_kind = :control, s = 1.0,  w = 1.0, λ = 1.0, boundary = :zeroflux),
    (label = "light_w0.20",      arm_kind = :light,   s = 1.0,  w = 0.2, λ = 1.0, boundary = :zeroflux),
    (label = "both_s0.50_w0.20", arm_kind = :both,    s = 0.5,  w = 0.2, λ = 1.0, boundary = :zeroflux),
    (label = "speed_s0.75",      arm_kind = :speed,   s = 0.75, w = 1.0, λ = 1.0, boundary = :zeroflux),
    (label = "speed_s0.50",      arm_kind = :speed,   s = 0.5,  w = 1.0, λ = 1.0, boundary = :zeroflux),
    (label = "speed_s0.33",      arm_kind = :speed,   s = 1/3,  w = 1.0, λ = 1.0, boundary = :zeroflux),
    (label = "decay_l1.33",      arm_kind = :decay,   s = 1.0,  w = 1.0, λ = 4/3, boundary = :zeroflux),
    (label = "decay_l2.00",      arm_kind = :decay,   s = 1.0,  w = 1.0, λ = 2.0, boundary = :zeroflux),
    (label = "decay_l3.00",      arm_kind = :decay,   s = 1.0,  w = 1.0, λ = 3.0, boundary = :zeroflux),
    (label = "control",          arm_kind = :control, s = 1.0,  w = 1.0, λ = 1.0, boundary = :absorbing),
    (label = "speed_s0.50",      arm_kind = :speed,   s = 0.5,  w = 1.0, λ = 1.0, boundary = :absorbing),
)

function print_usage()
    println("Usage: julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--steps N] [--out DIR]")
    println("  --smoke      Run short smoke matrix (max_steps=50, snapshot_every=25, seed=1, out=results/explorer_smoke)")
    println("  --seeds N    Number of seeds 1:N to run (default: 1; fixed to [1] with --smoke)")
    println("  --steps N    Override max_steps for non-smoke runs (ignored with --smoke)")
    println("  --out DIR    Override output root directory (relative to project root unless absolute)")
end

function parse_args(args::Vector{String})
    smoke = false
    n_seeds = 1
    steps_override = nothing
    out_override = nothing

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--smoke"
            smoke = true
            i += 1
        elseif arg == "--seeds"
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", print_usage), "--seeds", print_usage)
            i += 2
        elseif arg == "--steps"
            steps_override = parse_pos_int(require_flag_val(args, i, "--steps", print_usage), "--steps", print_usage)
            i += 2
        elseif arg == "--out"
            out_override = require_flag_val(args, i, "--out", print_usage)
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    defaults = ExplorerParams()
    rel_root = out_override !== nothing ? out_override :
        (smoke ? joinpath("results", "explorer_smoke") : joinpath("results", "explorer"))
    max_steps = smoke ? SMOKE_MAX_STEPS :
        (steps_override !== nothing ? steps_override : defaults.max_steps)
    return (
        max_steps      = max_steps,
        snapshot_every = smoke ? SMOKE_SNAPSHOT_EVERY : defaults.snapshot_every,
        seeds          = smoke ? [1] : collect(1:n_seeds),
        out_root       = resolve_project_path(rel_root),
    )
end

function build_matrix(cfg)
    specs = NamedTuple[]
    for seed in cfg.seeds
        for run in CORNER_RUNS
            layout = corner_layout(arm_kind = run.arm_kind, s = run.s, w = run.w, λ = run.λ)
            params = ExplorerParams(
                W = 300, H = 300,
                init_mode = :inoculum, pop_mode = :adaptive,
                field_boundary = run.boundary,
                max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
            )
            f_goal = only(filter(f -> f.cy > CORNER_BOUNDARY_Y, layout.foods))
            push!(specs, (
                experiment = "corner",
                label      = run.label,
                arm_kind   = run.arm_kind,
                s          = Float64(run.s),
                w          = Float64(run.w),
                λ          = Float64(run.λ),
                boundary   = run.boundary,
                boundary_y = CORNER_BOUNDARY_Y,
                start      = layout.inoculum,
                food       = (f_goal.cx, f_goal.cy),
                seed       = seed,
                layout     = layout,
                params     = params,
            ))
        end

        for a in EXPLORER_ARMS
            layout = nakagaki_layout(arm_kind = a)
            params = ExplorerParams(
                W = layout.W, H = layout.H,
                init_mode = :shrinkage, pop_mode = :shrinkage, pct_pop = SHRINKAGE_PCT_POP,
                field_boundary = :zeroflux,
                max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
            )
            by = layout.H * (1.0 - NAKAGAKI_LIT_FRACTION)
            f_below = only(filter(f -> f.cy < by, layout.foods))
            f_above = only(filter(f -> f.cy > by, layout.foods))
            s_eff, w_eff, λ_eff = isempty(layout.regions) ? (1.0, 1.0, 1.0) :
                (only(layout.regions).s, only(layout.regions).w, only(layout.regions).λ)
            push!(specs, (
                experiment = "nakagaki",
                label      = String(a),
                arm_kind   = a,
                s          = s_eff,
                w          = w_eff,
                λ          = λ_eff,
                boundary   = :zeroflux,
                boundary_y = by,
                start      = (f_below.cx, f_below.cy),
                food       = (f_above.cx, f_above.cy),
                seed       = seed,
                layout     = layout,
                params     = params,
            ))
        end
    end
    return specs
end

function write_prediction(sp, dir::AbstractString)
    ltc = (sp.arm_kind == :speed || sp.arm_kind == :both) ?
        least_time_crossing(sp.start, sp.food, sp.boundary_y, 1.0, sp.s) : nothing
    matched_s = sp.arm_kind == :decay ? 1.0 / sp.λ : nothing
    pred = (
        experiment          = sp.experiment,
        label               = sp.label,
        arm_kind            = String(sp.arm_kind),
        s                   = sp.s,
        w                   = sp.w,
        λ                   = sp.λ,
        boundary            = String(sp.boundary),
        boundary_y          = sp.boundary_y,
        start               = [sp.start[1], sp.start[2]],
        food                = [sp.food[1], sp.food[2]],
        least_time_crossing = ltc,
        matched_s           = matched_s,
    )
    open(joinpath(dir, "prediction.json"), "w") do io
        JSON3.pretty(io, pred)
    end
end

function execute_run(sp, out_root::AbstractString)
    dir = joinpath(out_root, sp.experiment, sp.label, String(sp.boundary), "seed_$(sp.seed)")
    run_label = "$(sp.experiment)/$(sp.label)/$(sp.boundary)/seed_$(sp.seed)"
    t0 = time()
    ok = true
    try
        m = init_model(sp.params, sp.layout; seed = sp.seed)
        r = Recorder(m)
        for _ in 1:sp.params.max_steps
            explorer_step!(m)
            r(m)
        end
        write_outputs(r, m, dir; seed = sp.seed)
        write_prediction(sp, dir)
    catch err
        ok = false
        println(stderr, "FAILED $run_label:")
        showerror(stderr, err, catch_backtrace())
        println(stderr)
    end
    return (label = run_label, dir = dir, elapsed = time() - t0, ok = ok)
end

function main()
    cfg = parse_args(ARGS)
    specs = build_matrix(cfg)
    total_runs = length(specs)
    println("Explorer batch runner: $total_runs runs (max_steps=$(cfg.max_steps), snapshot_every=$(cfg.snapshot_every), out=$(cfg.out_root))")
    flush(stdout)

    wall_start = time()
    records = NamedTuple{(:label, :dir, :elapsed, :ok),Tuple{String,String,Float64,Bool}}[]
    for (idx, sp) in enumerate(specs)
        rec = execute_run(sp, cfg.out_root)
        push!(records, rec)
        println("[$idx/$total_runs] $(rec.label) ($(round(rec.elapsed; digits = 2))s) $(rec.ok ? "OK" : "FAILED")")
        flush(stdout)
    end

    total_wall = time() - wall_start
    n_failed = count(r -> !r.ok, records)
    n_summaries = count(r -> isfile(joinpath(r.dir, "summary.json")), records)
    n_predictions = count(r -> isfile(joinpath(r.dir, "prediction.json")), records)
    slowest = sort(records; by = r -> r.elapsed, rev = true)[1:min(3, length(records))]

    println("\n=== Batch Summary ===")
    println("Total runs:        $total_runs")
    println("Summaries found:   $n_summaries / $total_runs")
    println("Predictions found: $n_predictions / $total_runs")
    println("Failed runs:       $n_failed")
    println("Total wall time:   $(round(total_wall; digits = 2))s")
    println("Slowest 3 runs:")
    for (rank, rec) in enumerate(slowest)
        println("  $rank. $(rec.label) — $(round(rec.elapsed; digits = 2))s")
    end

    (n_failed > 0 || n_summaries != total_runs || n_predictions != total_runs) && exit(1)
end

main()
