# scripts/run_explorer.jl
#
# Batch runner for the Jones Explorer model.
# Usage:
#   julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--out DIR]

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

# ── PROVISIONAL layout and experiment defaults ───────────────────────────────
# All constants below are provisional defaults for initial exploration runs.
const OPEN_W                = 200
const OPEN_H                = 200
const BOUNDARY_SHAPE        = RegionHalfPlane((0.0, 100.0), (0.0, 1.0))
const FOOD_RING_R           = 60.0
const FOOD_RING_CENTRE      = (100.0, 100.0)
const FOOD_RADIUS           = 5.0
const FOOD_NS               = (1, 2, 3, 5)
const CONDENSATION_PCT_POP  = 5.0
const SHRINKAGE_PCT_POP     = 50.0
const INOCULUM_POS          = (100.0, 30.0)
const INOCULUM_R            = 5.0
const ARMS                  = (:control, :speed, :light, :both, :decay)
const ARM_S                 = 0.5
const ARM_W                 = 0.2
const ARM_LAMBDA            = 2.0
const SMOKE_MAX_STEPS       = 50
const SMOKE_SNAPSHOT_EVERY  = 25
const PROJECT_ROOT          = normpath(joinpath(@__DIR__, ".."))

function print_usage()
    println("Usage: julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--out DIR]")
    println("  --smoke      Run short smoke matrix (max_steps=50, snapshot_every=25, seed=1, out=results/explorer_smoke)")
    println("  --seeds N    Number of seeds 1:N to run (default: 1; ignored/fixed to [1] with --smoke unless overridden)")
    println("  --out DIR    Override output root directory (relative to project root unless absolute)")
end

function parse_args(args::Vector{String})
    smoke = false
    n_seeds = 1
    out_override = nothing

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--smoke"
            smoke = true
            i += 1
        elseif arg == "--seeds"
            if i == length(args)
                println(stderr, "Error: --seeds requires an integer argument.")
                print_usage()
                exit(2)
            end
            parsed = tryparse(Int, args[i + 1])
            if parsed === nothing || parsed < 1
                println(stderr, "Error: --seeds must be a positive integer; got $(args[i + 1]).")
                print_usage()
                exit(2)
            end
            n_seeds = parsed
            i += 2
        elseif arg == "--out"
            if i == length(args)
                println(stderr, "Error: --out requires a directory argument.")
                print_usage()
                exit(2)
            end
            out_override = args[i + 1]
            i += 2
        else
            println(stderr, "Error: unknown argument '$arg'.")
            print_usage()
            exit(2)
        end
    end

    defaults = ExplorerParams()
    max_steps = smoke ? SMOKE_MAX_STEPS : defaults.max_steps
    snapshot_every = smoke ? SMOKE_SNAPSHOT_EVERY : defaults.snapshot_every
    seeds = smoke ? [1] : collect(1:n_seeds)

    rel_root = out_override !== nothing ? out_override : (smoke ? joinpath("results", "explorer_smoke") : joinpath("results", "explorer"))
    out_root = isabspath(rel_root) ? rel_root : joinpath(PROJECT_ROOT, rel_root)

    return (
        smoke = smoke,
        max_steps = max_steps,
        snapshot_every = snapshot_every,
        seeds = seeds,
        out_root = out_root,
    )
end

function build_matrix(cfg)
    specs = NamedTuple[]

    for seed in cfg.seeds
        # Open-arena layouts: condensation, shrinkage, inoculum × N ∈ {1, 2, 3, 5} × 5 arms
        for N in FOOD_NS
            foods = foods_polygon(N, FOOD_RING_R, FOOD_RING_CENTRE; radius = FOOD_RADIUS)
            for a in ARMS
                regions = arm(a; shape = BOUNDARY_SHAPE, s = ARM_S, w = ARM_W, λ = ARM_LAMBDA)

                # condensation
                push!(specs, (
                    layout_name = "condensation",
                    N = N,
                    arm = a,
                    seed = seed,
                    layout = open_layout(OPEN_W, OPEN_H; foods = foods, regions = regions),
                    params = ExplorerParams(
                        W = OPEN_W, H = OPEN_H,
                        init_mode = :condensation, pop_mode = :fixed,
                        pct_pop = CONDENSATION_PCT_POP,
                        max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
                    ),
                ))

                # shrinkage
                push!(specs, (
                    layout_name = "shrinkage",
                    N = N,
                    arm = a,
                    seed = seed,
                    layout = open_layout(OPEN_W, OPEN_H; foods = foods, regions = regions),
                    params = ExplorerParams(
                        W = OPEN_W, H = OPEN_H,
                        init_mode = :shrinkage, pop_mode = :shrinkage,
                        pct_pop = SHRINKAGE_PCT_POP,
                        max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
                    ),
                ))

                # inoculum
                push!(specs, (
                    layout_name = "inoculum",
                    N = N,
                    arm = a,
                    seed = seed,
                    layout = open_layout(
                        OPEN_W, OPEN_H;
                        foods = foods, regions = regions,
                        inoculum = INOCULUM_POS, inoculum_r = INOCULUM_R,
                    ),
                    params = ExplorerParams(
                        W = OPEN_W, H = OPEN_H,
                        init_mode = :inoculum, pop_mode = :adaptive,
                        max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
                    ),
                ))
            end
        end

        # nakagaki layout × 5 arms (N fixed at 2)
        for a in ARMS
            layout = nakagaki_layout(arm_kind = a)
            push!(specs, (
                layout_name = "nakagaki",
                N = 2,
                arm = a,
                seed = seed,
                layout = layout,
                params = ExplorerParams(
                    W = layout.W, H = layout.H,
                    init_mode = :shrinkage, pop_mode = :shrinkage,
                    pct_pop = SHRINKAGE_PCT_POP,
                    max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
                ),
            ))
        end
    end

    return specs
end

function main()
    cfg = parse_args(ARGS)
    specs = build_matrix(cfg)
    total_runs = length(specs)

    println("Explorer batch runner: $total_runs runs (max_steps=$(cfg.max_steps), snapshot_every=$(cfg.snapshot_every), out=$(cfg.out_root))")
    flush(stdout)

    wall_start = time()
    records = NamedTuple{(:label, :dir, :elapsed, :ok),Tuple{String,String,Float64,Bool}}[]
    n_failed = 0

    for (idx, sp) in enumerate(specs)
        dir = joinpath(cfg.out_root, sp.layout_name, string(sp.N), string(sp.arm), "seed_$(sp.seed)")
        label = "$(sp.layout_name)/$(sp.N)/$(sp.arm)/seed_$(sp.seed)"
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
        catch err
            ok = false
            n_failed += 1
            println(stderr, "FAILED [$idx/$total_runs] $label:")
            showerror(stderr, err, catch_backtrace())
            println(stderr)
        end
        elapsed = time() - t0
        push!(records, (label = label, dir = dir, elapsed = elapsed, ok = ok))
        println("[$idx/$total_runs] $label ($(round(elapsed; digits = 2))s) $(ok ? "OK" : "FAILED")")
        flush(stdout)
    end

    total_wall = time() - wall_start
    n_summaries = count(rec -> isfile(joinpath(rec.dir, "summary.json")), records)
    slowest = sort(records; by = rec -> rec.elapsed, rev = true)[1:min(3, length(records))]

    println()
    println("=== Batch Summary ===")
    println("Total runs:      $total_runs")
    println("Summaries found: $n_summaries / $total_runs")
    println("Failed runs:     $n_failed")
    println("Total wall time: $(round(total_wall; digits = 2))s")
    println("Slowest 3 runs:")
    for (rank, rec) in enumerate(slowest)
        println("  $rank. $(rec.label) — $(round(rec.elapsed; digits = 2))s")
    end

    if n_failed > 0 || n_summaries != total_runs
        exit(1)
    end
end

main()
