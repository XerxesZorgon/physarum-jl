# scripts/run_explorer.jl
#
# Batch runner for the Jones Explorer model.
# Usage:
#   julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--out DIR]

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer
include(joinpath(@__DIR__, "cli_common.jl"))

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
const ARM_S                 = 0.5
const ARM_W                 = 0.2
const ARM_LAMBDA            = 2.0
const SMOKE_MAX_STEPS       = 50
const SMOKE_SNAPSHOT_EVERY  = 25
const OPEN_MODES = (
    (name = "condensation", init = :condensation, pop = :fixed,     pct = CONDENSATION_PCT_POP, inoc = false),
    (name = "shrinkage",    init = :shrinkage,    pop = :shrinkage, pct = SHRINKAGE_PCT_POP,    inoc = false),
    (name = "inoculum",     init = :inoculum,     pop = :adaptive,  pct = CONDENSATION_PCT_POP, inoc = true),
)

function print_usage()
    println("Usage: julia --project scripts/run_explorer.jl [--smoke] [--seeds N] [--out DIR]")
    println("  --smoke      Run short smoke matrix (max_steps=50, snapshot_every=25, seed=1, out=results/explorer_smoke)")
    println("  --seeds N    Number of seeds 1:N to run (default: 1; fixed to [1] with --smoke)")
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
            n_seeds = parse_pos_int(require_flag_val(args, i, "--seeds", print_usage), "--seeds", print_usage)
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
    return (
        max_steps      = smoke ? SMOKE_MAX_STEPS : defaults.max_steps,
        snapshot_every = smoke ? SMOKE_SNAPSHOT_EVERY : defaults.snapshot_every,
        seeds          = smoke ? [1] : collect(1:n_seeds),
        out_root       = resolve_project_path(rel_root),
    )
end

function build_matrix(cfg)
    specs = NamedTuple[]
    for seed in cfg.seeds
        for N in FOOD_NS
            foods = foods_polygon(N, FOOD_RING_R, FOOD_RING_CENTRE; radius = FOOD_RADIUS)
            for a in EXPLORER_ARMS
                regions = arm(a; shape = BOUNDARY_SHAPE, s = ARM_S, w = ARM_W, λ = ARM_LAMBDA)
                for mode in OPEN_MODES
                    layout = open_layout(
                        OPEN_W, OPEN_H;
                        foods = foods, regions = regions,
                        inoculum = mode.inoc ? INOCULUM_POS : nothing,
                        inoculum_r = INOCULUM_R,
                    )
                    params = ExplorerParams(
                        W = OPEN_W, H = OPEN_H,
                        init_mode = mode.init, pop_mode = mode.pop, pct_pop = mode.pct,
                        max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
                    )
                    push!(specs, (layout_name = mode.name, N = N, arm = a, seed = seed, layout = layout, params = params))
                end
            end
        end
        for a in EXPLORER_ARMS
            layout = nakagaki_layout(arm_kind = a)
            params = ExplorerParams(
                W = layout.W, H = layout.H,
                init_mode = :shrinkage, pop_mode = :shrinkage, pct_pop = SHRINKAGE_PCT_POP,
                max_steps = cfg.max_steps, snapshot_every = cfg.snapshot_every,
            )
            push!(specs, (layout_name = "nakagaki", N = 2, arm = a, seed = seed, layout = layout, params = params))
        end
    end
    return specs
end

function execute_run(sp, out_root::AbstractString)
    dir = joinpath(out_root, sp.layout_name, string(sp.N), string(sp.arm), "seed_$(sp.seed)")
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
        println(stderr, "FAILED $label:")
        showerror(stderr, err, catch_backtrace())
        println(stderr)
    end
    return (label = label, dir = dir, elapsed = time() - t0, ok = ok)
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
    slowest = sort(records; by = r -> r.elapsed, rev = true)[1:min(3, length(records))]

    println("\n=== Batch Summary ===")
    println("Total runs:      $total_runs")
    println("Summaries found: $n_summaries / $total_runs")
    println("Failed runs:     $n_failed")
    println("Total wall time: $(round(total_wall; digits = 2))s")
    println("Slowest 3 runs:")
    for (rank, rec) in enumerate(slowest)
        println("  $rank. $(rec.label) — $(round(rec.elapsed; digits = 2))s")
    end

    (n_failed > 0 || n_summaries != total_runs) && exit(1)
end

main()
