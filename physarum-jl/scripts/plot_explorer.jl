# scripts/plot_explorer.jl
#
# Generate observation figures and angle table for the Jones Explorer batch outputs.
# Usage:
#   julia --project scripts/plot_explorer.jl [--root DIR] [--seed K] [--out DIR]

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer
include(joinpath(@__DIR__, "cli_common.jl"))
using CairoMakie, CSV, JSON3, Statistics

const CORNER_ZEROFLUX_LABELS = (
    "control", "light_w0.20", "both_s0.50_w0.20",
    "speed_s0.75", "speed_s0.50", "speed_s0.33",
    "decay_l1.33", "decay_l2.00", "decay_l3.00",
)
const CORNER_ABSORBING_LABELS = ("control", "speed_s0.50")
const NAKAGAKI_LABELS         = Tuple(string.(EXPLORER_ARMS))

const PANEL_WIDTH       = 300
const COLORBAR_PAD      = 90
const PANEL_MIN_HEIGHT  = 300
const PANEL_VERT_PAD    = 100
const CROSSING_FIG_SIZE = (960, 480)
const CIRCLE_POINTS     = 65

const PALETTE = (
    Makie.wong_colors()...,
    RGBf(0.55, 0.34, 0.29),
    RGBf(0.45, 0.45, 0.45),
    RGBf(0.58, 0.40, 0.74),
)

function print_usage()
    println("Usage: julia --project scripts/plot_explorer.jl [--root DIR] [--seed K] [--out DIR]")
    println("  --root DIR   Input results root (default: results/explorer, relative to project root)")
    println("  --seed K     Seed index to draw map panels for (default: 1)")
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
            root_arg = require_flag_val(args, i, "--root", print_usage)
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    return (
        root_dir = resolve_project_path(root_arg),
        seed     = seed,
        out_dir  = resolve_project_path(out_arg),
    )
end

function read_snapshot_bin(path::AbstractString, ::Type{T}, W::Int, H::Int, K::Int) where {T}
    buf = Vector{T}(undef, W * H * K)
    open(path, "r") do io; read!(io, buf); end
    return reshape(buf, W, H, K)
end

function discover_seeds(run_folder::AbstractString)::Vector{Tuple{Int,String}}
    isdir(run_folder) || return Tuple{Int,String}[]
    found = Tuple{Int,String}[]
    for entry in readdir(run_folder)
        m = match(r"^seed_(\d+)$", entry)
        m === nothing && continue
        seed_dir = joinpath(run_folder, entry)
        if isdir(seed_dir) &&
           isfile(joinpath(seed_dir, "summary.json")) &&
           isfile(joinpath(seed_dir, "prediction.json"))
            push!(found, (parse(Int, m.captures[1]), seed_dir))
        end
    end
    sort!(found; by = first)
    return found
end

function load_run(seed_dir::AbstractString, seed::Int)
    summary = JSON3.read(read(joinpath(seed_dir, "summary.json"), String))
    pred    = JSON3.read(read(joinpath(seed_dir, "prediction.json"), String))
    W, H, K = Int(summary.snapshot_shape[1]), Int(summary.snapshot_shape[2]), Int(summary.snapshot_shape[3])
    trail   = read_snapshot_bin(joinpath(seed_dir, "snapshots_trail.bin"), Float32, W, H, K)
    occ     = read_snapshot_bin(joinpath(seed_dir, "snapshots_occ.bin"), UInt8, W, H, K)

    boundary_y = Float64(pred.boundary_y)
    ref_shape  = RegionHalfPlane((0.0, boundary_y), (0.0, 1.0))
    habitat    = trues(W, H)
    crossings  = [
        boundary_crossing(Float64.(trail[:, :, q]), Int32.(occ[:, :, q]), habitat, ref_shape)
        for q in 1:K
    ]

    ltc = pred.least_time_crossing === nothing ? NaN : Float64(pred.least_time_crossing)
    ms  = pred.matched_s === nothing ? NaN : Float64(pred.matched_s)

    return (
        experiment          = String(pred.experiment),
        label               = String(pred.label),
        arm_kind            = String(pred.arm_kind),
        s                   = Float64(pred.s),
        w                   = Float64(pred.w),
        λ                   = Float64(pred.λ),
        boundary            = String(pred.boundary),
        boundary_y          = boundary_y,
        start               = (Float64(pred.start[1]), Float64(pred.start[2])),
        food                = (Float64(pred.food[1]), Float64(pred.food[2])),
        least_time_crossing = ltc,
        matched_s           = ms,
        seed                = seed,
        W                   = W,
        H                   = H,
        K                   = K,
        trail               = trail,
        occ                 = occ,
        snap_steps          = Int[Int(s) for s in summary.snapshot_steps],
        first_contact       = Int[Int(fc) for fc in summary.first_contact],
        foods               = summary.foods,
        tw_means            = Float64[c.tw_mean for c in crossings],
        occ_means           = Float64[c.occ_mean for c in crossings],
    )
end

function load_group(root_dir::AbstractString, experiment::AbstractString, label::AbstractString, boundary::AbstractString)
    folder = joinpath(root_dir, experiment, label, boundary)
    seed_entries = discover_seeds(folder)
    if isempty(seed_entries)
        println(stderr, "Warning: missing or empty run folder, skipping: $folder")
        return NamedTuple[]
    end
    return NamedTuple[load_run(seed_dir, seed) for (seed, seed_dir) in seed_entries]
end

function find_seed_run(runs::Vector{NamedTuple}, target_seed::Int)
    idx = findfirst(r -> r.seed == target_seed, runs)
    return idx === nothing ? nothing : runs[idx]
end

function mean_series(runs::Vector{NamedTuple}, field::Symbol)
    steps = sort(unique(vcat([r.snap_steps for r in runs]...)))
    vals = Float64[]
    for st in steps
        acc = Float64[]
        for r in runs
            q = findfirst(==(st), r.snap_steps)
            q === nothing && continue
            v = getfield(r, field)[q]
            isfinite(v) && push!(acc, v)
        end
        push!(vals, isempty(acc) ? NaN : mean(acc))
    end
    return (steps, vals)
end

# ── Corner figures ───────────────────────────────────────────────────────────

function plot_corner_arms(corner_zf::Dict{String,Vector{NamedTuple}}, target_seed::Int, out_path::AbstractString)
    selected = NamedTuple[]
    for lbl in CORNER_ZEROFLUX_LABELS
        runs = get(corner_zf, lbl, NamedTuple[])
        r = find_seed_run(runs, target_seed)
        if r !== nothing
            push!(selected, r)
        elseif !isempty(runs)
            println(stderr, "Warning: seed $target_seed not found for corner/$lbl/zeroflux; skipping panel.")
        end
    end
    isempty(selected) && return nothing

    W, H = selected[1].W, selected[1].H
    vmax = maximum(r -> Float64(maximum(log1p.(max.(0.0f0, r.trail[:, :, end])))), selected)
    vmax = vmax > 0.0 ? vmax : 1.0

    fig = Figure(size = (3 * PANEL_WIDTH + COLORBAR_PAD, 3 * PANEL_WIDTH + 60))
    xs, ys = (1:W) .- 0.5, (1:H) .- 0.5

    last_hm = nothing
    for (idx, lbl) in enumerate(CORNER_ZEROFLUX_LABELS)
        row = div(idx - 1, 3) + 1
        col = mod1(idx, 3)
        runs = get(corner_zf, lbl, NamedTuple[])
        r = find_seed_run(runs, target_seed)
        r === nothing && continue

        ax = Axis(fig[row, col]; title = r.label, aspect = DataAspect(),
                  xlabel = row == 3 ? "x" : "", ylabel = col == 1 ? "y" : "")
        z = log1p.(max.(0.0f0, r.trail[:, :, end]))
        last_hm = heatmap!(ax, xs, ys, z; colormap = :viridis, colorrange = (0.0, vmax))

        hlines!(ax, [r.boundary_y]; color = (:white, 0.75), linestyle = :dash, linewidth = 1.2)
        lines!(ax, [r.start[1], r.food[1]], [r.start[2], r.food[2]];
               color = (:yellow, 0.8), linestyle = :dash, linewidth = 1.3)
        if isfinite(r.least_time_crossing)
            lines!(ax, [r.start[1], r.least_time_crossing, r.food[1]],
                   [r.start[2], r.boundary_y, r.food[2]];
                   color = :white, linestyle = :solid, linewidth = 2.0)
        end
        scatter!(ax, [r.start[1]], [r.start[2]];
                 color = :lime, marker = :circle, markersize = 9, strokecolor = :black, strokewidth = 1)
        scatter!(ax, [r.food[1]], [r.food[2]];
                 color = :cyan, marker = :star5, markersize = 12, strokecolor = :black, strokewidth = 1)

        xlims!(ax, 0.0, Float64(W))
        ylims!(ax, 0.0, Float64(H))
    end

    last_hm !== nothing && Colorbar(fig[1:3, 4], last_hm; label = "log(1 + trail)")
    save(out_path, fig)
    return out_path
end

function far_food_first_contact(r)::Int
    fx, fy = r.food
    for (k, f) in enumerate(r.foods)
        if hypot(Float64(f.cx) - fx, Float64(f.cy) - fy) < 1e-6 && k <= length(r.first_contact)
            return r.first_contact[k]
        end
    end
    return -1
end

function plot_corner_crossing_time(corner_zf::Dict{String,Vector{NamedTuple}}, out_path::AbstractString)
    fig = Figure(size = CROSSING_FIG_SIZE)
    ax = Axis(fig[1, 1]; title = "corner (zeroflux): trail-weighted crossing vs time",
              xlabel = "step", ylabel = "crossing x (cells)")

    any_finite_y = false
    max_step = 0
    for (idx, lbl) in enumerate(CORNER_ZEROFLUX_LABELS)
        runs = get(corner_zf, lbl, NamedTuple[])
        isempty(runs) && continue
        col = PALETTE[mod1(idx, length(PALETTE))]

        steps, mean_tw = mean_series(runs, :tw_means)
        isempty(steps) || (max_step = max(max_step, maximum(steps)))
        any_finite_y |= any(isfinite, mean_tw)
        scatterlines!(ax, steps, mean_tw; color = col, linewidth = 2, markersize = 6, label = lbl)

        if startswith(lbl, "speed_") && isfinite(runs[1].least_time_crossing)
            hlines!(ax, [runs[1].least_time_crossing]; color = col, linestyle = :dot, linewidth = 1.6)
        end

        valid_fc = filter(>=(0), Int[far_food_first_contact(r) for r in runs])
        isempty(valid_fc) || vlines!(ax, [minimum(valid_fc)]; color = (:grey50, 0.7), linestyle = :dot, linewidth = 1.5)
    end

    hlines!(ax, [150.0]; color = :grey50, linestyle = :dash, linewidth = 1.5, label = "straight (x = 150)")
    if !any_finite_y
        max_step > 0 && xlims!(ax, 0.0, Float64(max_step))
        ylims!(ax, 50.0, 250.0)
    end
    Legend(fig[1, 2], ax)
    save(out_path, fig)
    return out_path
end

function collect_corner_angles(
    corner_zf::Dict{String,Vector{NamedTuple}},
    corner_abs::Dict{String,Vector{NamedTuple}},
)
    rows = NamedTuple[]
    for (lbl_list, dict) in ((CORNER_ZEROFLUX_LABELS, corner_zf), (CORNER_ABSORBING_LABELS, corner_abs))
        for lbl in lbl_list
            for r in get(dict, lbl, NamedTuple[])
                pa = path_angles(Float64.(r.trail[:, :, end]), r.boundary_y;
                                 exclude = [(r.start, 20.0), (r.food, 20.0)])
                step = isempty(r.snap_steps) ? 0 : r.snap_steps[end]
                θb_deg = pa.ok ? rad2deg(pa.θ_below) : NaN
                θa_deg = pa.ok ? rad2deg(pa.θ_above) : NaN
                sratio = pa.ok ? sin(pa.θ_below) / sin(pa.θ_above) : NaN
                push!(rows, (
                    label           = r.label,
                    boundary        = r.boundary,
                    seed            = r.seed,
                    step            = step,
                    theta_below_deg = θb_deg,
                    theta_above_deg = θa_deg,
                    sine_ratio      = sratio,
                    x_cross         = pa.x_cross,
                    predicted_x     = r.least_time_crossing,
                    ok              = pa.ok,
                    n_levels_below  = pa.n_levels_below,
                    n_levels_above  = pa.n_levels_above,
                    reason          = pa.reason,
                    arm_kind        = r.arm_kind,
                    s               = r.s,
                    λ               = r.λ,
                ))
            end
        end
    end
    return rows
end

function write_corner_angles_csv(rows::Vector{NamedTuple}, out_path::AbstractString)
    CSV.write(out_path, (
        label           = String[r.label for r in rows],
        boundary        = String[r.boundary for r in rows],
        seed            = Int[r.seed for r in rows],
        step            = Int[r.step for r in rows],
        theta_below_deg = Float64[r.theta_below_deg for r in rows],
        theta_above_deg = Float64[r.theta_above_deg for r in rows],
        sine_ratio      = Float64[r.sine_ratio for r in rows],
        x_cross         = Float64[r.x_cross for r in rows],
        predicted_x     = Float64[r.predicted_x for r in rows],
        ok              = Bool[r.ok for r in rows],
        n_levels_below  = Int[r.n_levels_below for r in rows],
        n_levels_above  = Int[r.n_levels_above for r in rows],
        reason          = String[r.reason for r in rows],
    ))
    return out_path
end

function plot_corner_sine_law(angle_rows::Vector{NamedTuple}, out_path::AbstractString)
    fig = Figure(size = (760, 520))
    ax = Axis(fig[1, 1]; title = "corner (zeroflux): Snell sine-law test",
              xlabel = "1/s (speed) or λ (decay)", ylabel = "sin(θ_below) / sin(θ_above)")

    lines!(ax, [0.8, 3.2], [0.8, 3.2]; color = :black, linestyle = :dash, linewidth = 1.5,
           label = "least-time (Snell)")

    zf_valid = filter(r -> r.boundary == "zeroflux" && r.ok && isfinite(r.sine_ratio), angle_rows)

    function series_stats(pred_fn, x_fn)
        xs_out, ys_out, sds_out = Float64[], Float64[], Float64[]
        for lbl in CORNER_ZEROFLUX_LABELS
            sub = filter(r -> r.label == lbl && pred_fn(r), zf_valid)
            isempty(sub) && continue
            vals = Float64[r.sine_ratio for r in sub]
            push!(xs_out, x_fn(sub[1]))
            push!(ys_out, mean(vals))
            push!(sds_out, length(vals) > 1 ? std(vals) : 0.0)
        end
        return (xs_out, ys_out, sds_out)
    end

    sx, sy, ssd = series_stats(r -> r.arm_kind == "speed", r -> 1.0 / r.s)
    dx, dy, dsd = series_stats(r -> r.arm_kind == "decay", r -> r.λ)
    cx, cy, csd = series_stats(r -> r.arm_kind == "control", _ -> 1.0)

    n_points = length(sx) + length(dx) + length(cx)
    if n_points == 0
        xlims!(ax, 0.8, 3.2)
        ylims!(ax, 0.0, 3.5)
        text!(ax, 0.5, 0.5;
              text = "no valid path_angles (paths have not crossed the boundary)",
              space = :relative, align = (:center, :center), fontsize = 14)
    else
        if !isempty(sx)
            errorbars!(ax, sx, sy, ssd; color = PALETTE[1], whiskerwidth = 8)
            scatter!(ax, sx, sy; color = PALETTE[1], marker = :circle, markersize = 11, label = "speed (1/s)")
        end
        if !isempty(dx)
            errorbars!(ax, dx, dy, dsd; color = PALETTE[2], whiskerwidth = 8)
            scatter!(ax, dx, dy; color = PALETTE[2], marker = :utriangle, markersize = 11, label = "decay (λ)")
        end
        if !isempty(cx)
            errorbars!(ax, cx, cy, csd; color = PALETTE[3], whiskerwidth = 8)
            scatter!(ax, cx, cy; color = PALETTE[3], marker = :rect, markersize = 11, label = "control (x = 1)")
        end
    end

    Legend(fig[1, 2], ax)
    save(out_path, fig)
    return out_path
end

function plot_corner_boundary_sensitivity(
    corner_zf::Dict{String,Vector{NamedTuple}},
    corner_abs::Dict{String,Vector{NamedTuple}},
    out_path::AbstractString,
)
    fig = Figure(size = (760, 480))
    ax = Axis(fig[1, 1]; title = "corner: boundary-condition sensitivity (last snapshot)",
              xlabel = "condition", ylabel = "trail-weighted crossing x (cells)",
              xticks = ([1, 2, 3, 4], [
                  "control\nzeroflux", "control\nabsorbing",
                  "speed_s0.50\nzeroflux", "speed_s0.50\nabsorbing",
              ]))

    groups = (
        (x = 1.0, runs = get(corner_zf,  "control",     NamedTuple[]), boundary = "zeroflux"),
        (x = 2.0, runs = get(corner_abs, "control",     NamedTuple[]), boundary = "absorbing"),
        (x = 3.0, runs = get(corner_zf,  "speed_s0.50", NamedTuple[]), boundary = "zeroflux"),
        (x = 4.0, runs = get(corner_abs, "speed_s0.50", NamedTuple[]), boundary = "absorbing"),
    )

    pred_speed = 195.75246075407534
    for g in (groups[3], groups[4])
        if !isempty(g.runs) && isfinite(g.runs[1].least_time_crossing)
            pred_speed = g.runs[1].least_time_crossing
            break
        end
    end

    hlines!(ax, [150.0]; color = :grey50, linestyle = :dash, linewidth = 1.5, label = "predicted control (150.0)")
    hlines!(ax, [pred_speed]; color = PALETTE[4], linestyle = :dot, linewidth = 1.8,
            label = "predicted speed_s0.50 ($(round(pred_speed; digits = 2)))")

    any_finite = false
    labeled = Dict("zeroflux" => false, "absorbing" => false)
    bcolor  = Dict("zeroflux" => PALETTE[1], "absorbing" => PALETTE[2])
    bmarker = Dict("zeroflux" => :circle,    "absorbing" => :diamond)

    for g in groups
        vals = Float64[r.tw_means[end] for r in g.runs if !isempty(r.tw_means) && isfinite(r.tw_means[end])]
        isempty(vals) && continue
        any_finite = true
        n = length(vals)
        offsets = n == 1 ? [0.0] : collect(range(-0.12, 0.12; length = n))
        lbl = labeled[g.boundary] ? nothing : g.boundary
        labeled[g.boundary] = true
        if lbl === nothing
            scatter!(ax, g.x .+ offsets, vals; color = bcolor[g.boundary], marker = bmarker[g.boundary], markersize = 10)
        else
            scatter!(ax, g.x .+ offsets, vals; color = bcolor[g.boundary], marker = bmarker[g.boundary], markersize = 10, label = lbl)
        end
    end

    xlims!(ax, 0.4, 4.6)
    any_finite || ylims!(ax, 100.0, 240.0)
    Legend(fig[1, 2], ax)
    save(out_path, fig)
    return out_path
end

# ── Nakagaki figures ─────────────────────────────────────────────────────────

function plot_nakagaki_arms(nakagaki_zf::Dict{String,Vector{NamedTuple}}, target_seed::Int, out_path::AbstractString)
    runs = NamedTuple[]
    for lbl in NAKAGAKI_LABELS
        grp = get(nakagaki_zf, lbl, NamedTuple[])
        r = find_seed_run(grp, target_seed)
        if r !== nothing
            push!(runs, r)
        elseif !isempty(grp)
            println(stderr, "Warning: seed $target_seed not found for nakagaki/$lbl/zeroflux; skipping panel.")
        end
    end
    isempty(runs) && return nothing

    W, H = runs[1].W, runs[1].H
    n_arms = length(runs)
    vmax = maximum(r -> Float64(maximum(log1p.(max.(0.0f0, r.trail[:, :, end])))), runs)
    vmax = vmax > 0.0 ? vmax : 1.0

    fig = Figure(size = (n_arms * PANEL_WIDTH + COLORBAR_PAD,
                         max(PANEL_MIN_HEIGHT, round(Int, PANEL_WIDTH * (H / W)) + PANEL_VERT_PAD)))
    xs, ys = (1:W) .- 0.5, (1:H) .- 0.5
    θs = range(0, 2π; length = CIRCLE_POINTS)

    last_hm = nothing
    for (idx, run) in enumerate(runs)
        last_step = isempty(run.snap_steps) ? 0 : run.snap_steps[end]
        ax = Axis(fig[1, idx]; title = "$(run.label) (step $(last_step))",
                  aspect = DataAspect(), xlabel = "x", ylabel = idx == 1 ? "y" : "")
        z = log1p.(max.(0.0f0, run.trail[:, :, end]))
        last_hm = heatmap!(ax, xs, ys, z; colormap = :viridis, colorrange = (0.0, vmax))
        hlines!(ax, [run.boundary_y]; color = :white, linestyle = :dash, linewidth = 1.5)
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

function plot_nakagaki_crossing_time(nakagaki_zf::Dict{String,Vector{NamedTuple}}, out_path::AbstractString)
    fig = Figure(size = CROSSING_FIG_SIZE)
    ax = Axis(fig[1, 1]; title = "nakagaki: boundary crossing vs time",
              xlabel = "step", ylabel = "position along boundary (cells)")

    any_finite_y = false
    W_ref = 200.0
    for (idx, lbl) in enumerate(NAKAGAKI_LABELS)
        runs = get(nakagaki_zf, lbl, NamedTuple[])
        isempty(runs) && continue
        W_ref = Float64(runs[1].W)

        steps, tw_mean  = mean_series(runs, :tw_means)
        _,     occ_mean = mean_series(runs, :occ_means)
        any_finite_y |= any(isfinite, tw_mean) || any(isfinite, occ_mean)

        col = PALETTE[mod1(idx, length(PALETTE))]
        scatterlines!(ax, steps, tw_mean; color = col, linewidth = 2, markersize = 7, label = lbl)
        lines!(ax, steps, occ_mean; color = col, linestyle = :dash, linewidth = 1.5)

        valid_fc = filter(>=(0), vcat([r.first_contact for r in runs]...))
        isempty(valid_fc) || vlines!(ax, [minimum(valid_fc)]; color = (:grey50, 0.7), linestyle = :dot, linewidth = 1.5)
    end

    any_finite_y || ylims!(ax, 0.0, W_ref)
    Legend(fig[1, 2], ax)
    save(out_path, fig)
    return out_path
end

# ── Entry point ──────────────────────────────────────────────────────────────

function main()
    cfg = parse_args(ARGS)

    corner_zf   = Dict{String,Vector{NamedTuple}}()
    corner_abs  = Dict{String,Vector{NamedTuple}}()
    nakagaki_zf = Dict{String,Vector{NamedTuple}}()

    for lbl in CORNER_ZEROFLUX_LABELS
        runs = load_group(cfg.root_dir, "corner", lbl, "zeroflux")
        isempty(runs) || (corner_zf[lbl] = runs)
    end
    for lbl in CORNER_ABSORBING_LABELS
        runs = load_group(cfg.root_dir, "corner", lbl, "absorbing")
        isempty(runs) || (corner_abs[lbl] = runs)
    end
    for lbl in NAKAGAKI_LABELS
        runs = load_group(cfg.root_dir, "nakagaki", lbl, "zeroflux")
        isempty(runs) || (nakagaki_zf[lbl] = runs)
    end

    total_loaded = sum(length, values(corner_zf); init = 0) +
                   sum(length, values(corner_abs); init = 0) +
                   sum(length, values(nakagaki_zf); init = 0)
    if total_loaded == 0
        println(stderr, "Error: no run folders found under $(cfg.root_dir).")
        exit(1)
    end

    mkpath(cfg.out_dir)
    written = String[]

    if !isempty(corner_zf) || !isempty(corner_abs)
        if !isempty(corner_zf)
            p = plot_corner_arms(corner_zf, cfg.seed, joinpath(cfg.out_dir, "corner_arms.png"))
            p !== nothing && push!(written, p)
            push!(written, plot_corner_crossing_time(corner_zf, joinpath(cfg.out_dir, "corner_crossing_time.png")))
        end
        angle_rows = collect_corner_angles(corner_zf, corner_abs)
        push!(written, plot_corner_sine_law(angle_rows, joinpath(cfg.out_dir, "corner_sine_law.png")))
        push!(written, plot_corner_boundary_sensitivity(corner_zf, corner_abs,
                                                        joinpath(cfg.out_dir, "corner_boundary_sensitivity.png")))
        push!(written, write_corner_angles_csv(angle_rows, joinpath(cfg.out_dir, "corner_angles.csv")))
    end

    if !isempty(nakagaki_zf)
        p = plot_nakagaki_arms(nakagaki_zf, cfg.seed, joinpath(cfg.out_dir, "nakagaki_arms.png"))
        p !== nothing && push!(written, p)
        push!(written, plot_nakagaki_crossing_time(nakagaki_zf, joinpath(cfg.out_dir, "nakagaki_crossing_time.png")))
    end

    for p in written
        println("$p ($(filesize(p)) bytes)")
    end
end

main()
