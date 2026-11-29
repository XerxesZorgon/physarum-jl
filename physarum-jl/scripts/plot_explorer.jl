# scripts/plot_explorer.jl
#
# Generate observation figures for the Jones Explorer batch outputs.
# Usage:
#   julia --project scripts/plot_explorer.jl [--root DIR] [--seed K] [--out DIR]

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer
using CairoMakie, CSV, JSON3

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))
const ARMS = ("control", "speed", "light", "both", "decay")
const TARGETS = (
    (group = "nakagaki/2", prefix = "nakagaki"),
    (group = "inoculum/2", prefix = "inoculum_N2"),
)

function print_usage()
    println("Usage: julia --project scripts/plot_explorer.jl [--root DIR] [--seed K] [--out DIR]")
    println("  --root DIR   Input results root (default: results/explorer, relative to project root)")
    println("  --seed K     Seed index to plot (default: 1)")
    println("  --out DIR    Output figures directory (default: figures/explorer, relative to project root)")
end

function parse_args(args::Vector{String})
    root_arg = joinpath("results", "explorer")
    seed = 1
    out_arg = joinpath("figures", "explorer")

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--root"
            if i == length(args)
                println(stderr, "Error: --root requires a directory argument.")
                print_usage()
                exit(2)
            end
            root_arg = args[i + 1]
            i += 2
        elseif arg == "--seed"
            if i == length(args)
                println(stderr, "Error: --seed requires an integer argument.")
                print_usage()
                exit(2)
            end
            parsed = tryparse(Int, args[i + 1])
            if parsed === nothing || parsed < 1
                println(stderr, "Error: --seed must be a positive integer; got $(args[i + 1]).")
                print_usage()
                exit(2)
            end
            seed = parsed
            i += 2
        elseif arg == "--out"
            if i == length(args)
                println(stderr, "Error: --out requires a directory argument.")
                print_usage()
                exit(2)
            end
            out_arg = args[i + 1]
            i += 2
        else
            println(stderr, "Error: unknown argument '$arg'.")
            print_usage()
            exit(2)
        end
    end

    root_dir = isabspath(root_arg) ? root_arg : joinpath(PROJECT_ROOT, root_arg)
    out_dir = isabspath(out_arg) ? out_arg : joinpath(PROJECT_ROOT, out_arg)
    return (root_dir = root_dir, seed = seed, out_dir = out_dir)
end

function load_run(run_dir::AbstractString, arm_name::AbstractString)
    summary = JSON3.read(read(joinpath(run_dir, "summary.json"), String))
    W, H, K = Int(summary.snapshot_shape[1]), Int(summary.snapshot_shape[2]), Int(summary.snapshot_shape[3])

    trail_vec = Vector{Float32}(undef, W * H * K)
    open(joinpath(run_dir, "snapshots_trail.bin"), "r") do io
        read!(io, trail_vec)
    end
    trail = reshape(trail_vec, W, H, K)

    occ_vec = Vector{UInt8}(undef, W * H * K)
    open(joinpath(run_dir, "snapshots_occ.bin"), "r") do io
        read!(io, occ_vec)
    end
    occ = reshape(occ_vec, W, H, K)

    return (
        arm = String(arm_name),
        W = W,
        H = H,
        K = K,
        trail = trail,
        occ = occ,
        snap_steps = Int[Int(s) for s in summary.snapshot_steps],
        first_contact = Int[Int(fc) for fc in summary.first_contact],
        foods = summary.foods,
        regions = summary.regions,
    )
end

function reference_boundary(runs)
    for run in runs
        if !isempty(run.regions)
            reg = run.regions[1]
            pt = (Float64(reg.point[1]), Float64(reg.point[2]))
            nrm = (Float64(reg.normal[1]), Float64(reg.normal[2]))
            return RegionHalfPlane(pt, nrm)
        end
    end
    error("No non-empty regions list found in any arm to define the reference boundary.")
end

function draw_boundary!(ax, shape::RegionHalfPlane, W::Int, H::Int)
    nx, ny = shape.normal
    px, py = shape.point
    if abs(nx) < 1e-12
        hlines!(ax, [py]; color = :white, linestyle = :dash, linewidth = 1.5)
    elseif abs(ny) < 1e-12
        vlines!(ax, [px]; color = :white, linestyle = :dash, linewidth = 1.5)
    else
        n_len = hypot(nx, ny)
        tx, ty = ny / n_len, -nx / n_len
        L = hypot(Float64(W), Float64(H))
        lines!(ax, [px - L * tx, px + L * tx], [py - L * ty, py + L * ty];
               color = :white, linestyle = :dash, linewidth = 1.5)
    end
end

function plot_arms_panel(runs, ref_shape::RegionHalfPlane, out_path::AbstractString)
    W, H = runs[1].W, runs[1].H
    n_arms = length(runs)

    # Shared colour scale across all five panels
    vmax = 0.0
    for run in runs
        last_log = log1p.(max.(0.0f0, run.trail[:, :, end]))
        m = Float64(maximum(last_log))
        if m > vmax
            vmax = m
        end
    end
    vmax = vmax > 0.0 ? vmax : 1.0

    fig_w = n_arms * 300 + 90
    fig_h = max(300, round(Int, 300 * (H / W)) + 100)
    fig = Figure(size = (fig_w, fig_h))

    xs = (1:W) .- 0.5
    ys = (1:H) .- 0.5
    θs = range(0, 2π; length = 65)

    last_hm = nothing
    for (idx, run) in enumerate(runs)
        last_step = isempty(run.snap_steps) ? 0 : run.snap_steps[end]
        ax = Axis(
            fig[1, idx];
            title = "$(run.arm) (step $(last_step))",
            aspect = DataAspect(),
            xlabel = "x",
            ylabel = idx == 1 ? "y" : "",
        )
        z = log1p.(max.(0.0f0, run.trail[:, :, end]))
        last_hm = heatmap!(ax, xs, ys, z; colormap = :viridis, colorrange = (0.0, vmax))
        draw_boundary!(ax, ref_shape, W, H)
        for f in run.foods
            cx, cy, r = Float64(f.cx), Float64(f.cy), Float64(f.r)
            lines!(ax, cx .+ r .* cos.(θs), cy .+ r .* sin.(θs); color = :cyan, linewidth = 1.5)
        end
        xlims!(ax, 0.0, Float64(W))
        ylims!(ax, 0.0, Float64(H))
    end

    Colorbar(fig[1, n_arms + 1], last_hm; label = "log(1 + trail)")
    save(out_path, fig)
    return out_path
end

function plot_crossing_time(runs, ref_shape::RegionHalfPlane, prefix::AbstractString, out_path::AbstractString)
    W, H = runs[1].W, runs[1].H
    habitat = trues(W, H)

    fig = Figure(size = (900, 450))
    ax = Axis(
        fig[1, 1];
        title = "$(prefix): boundary crossing vs time",
        xlabel = "step",
        ylabel = "position along boundary (cells)",
    )

    colors = Makie.wong_colors()
    any_finite_y = false

    for (idx, run) in enumerate(runs)
        K = run.K
        tw_means = Vector{Float64}(undef, K)
        occ_means = Vector{Float64}(undef, K)
        for q in 1:K
            bc = Explorer.boundary_crossing(
                Float64.(run.trail[:, :, q]),
                Int32.(run.occ[:, :, q]),
                habitat,
                ref_shape,
            )
            tw_means[q] = bc.tw_mean
            occ_means[q] = bc.occ_mean
        end

        any_finite_y |= any(isfinite, tw_means) || any(isfinite, occ_means)

        col = colors[mod1(idx, length(colors))]
        scatterlines!(ax, run.snap_steps, tw_means;
                      color = col, linewidth = 2, markersize = 7, label = run.arm)
        lines!(ax, run.snap_steps, occ_means;
               color = col, linestyle = :dash, linewidth = 1.5)

        valid_fc = filter(>=(0), run.first_contact)
        if !isempty(valid_fc)
            vlines!(ax, [minimum(valid_fc)]; color = (:grey50, 0.7), linestyle = :dot, linewidth = 1.5)
        end
    end

    if !any_finite_y
        ylims!(ax, 0.0, Float64(W))
    end

    Legend(fig[1, 2], ax)
    save(out_path, fig)
    return out_path
end

function main()
    cfg = parse_args(ARGS)

    # Validate all expected input run directories exist before plotting
    missing_dirs = String[]
    for target in TARGETS
        for arm_name in ARMS
            run_dir = joinpath(cfg.root_dir, target.group, arm_name, "seed_$(cfg.seed)")
            if !isdir(run_dir)
                push!(missing_dirs, run_dir)
            end
        end
    end
    if !isempty(missing_dirs)
        println(stderr, "Error: missing expected input run directory(s):")
        for d in missing_dirs
            println(stderr, "  $d")
        end
        exit(1)
    end

    mkpath(cfg.out_dir)

    written = String[]
    for target in TARGETS
        runs = [
            load_run(joinpath(cfg.root_dir, target.group, arm_name, "seed_$(cfg.seed)"), arm_name)
            for arm_name in ARMS
        ]
        ref_shape = reference_boundary(runs)

        arms_path = joinpath(cfg.out_dir, "$(target.prefix)_arms.png")
        cross_path = joinpath(cfg.out_dir, "$(target.prefix)_crossing_time.png")

        plot_arms_panel(runs, ref_shape, arms_path)
        plot_crossing_time(runs, ref_shape, target.prefix, cross_path)

        push!(written, arms_path, cross_path)
    end

    for p in written
        println("$p ($(filesize(p)) bytes)")
    end
end

main()
