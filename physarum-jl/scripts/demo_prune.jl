# scripts/demo_prune.jl
#
# Demo script: three-phase growth, settling, and shrinkage pruning on the corner layout.
# Usage:
#   julia --project scripts/demo_prune.jl [--arm control|speed] [--s FLOAT] [--seed N]
#       [--settle N] [--grow-cap N] [--total-cap N] [--pop-floor N]
#       [--frame-every N] [--search-frame-every N] [--out DIR]

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer
include(joinpath(@__DIR__, "cli_common.jl"))
using CairoMakie, CSV

const DEFAULT_ARM                = :control
const DEFAULT_SPEED              = 0.5
const DEFAULT_SEED               = 1
const DEFAULT_SETTLE             = 500
const DEFAULT_GROW_CAP           = 8000
const DEFAULT_TOTAL_CAP          = 40000
const DEFAULT_POP_FLOOR          = 300
const DEFAULT_FRAME_EVERY        = 100
const DEFAULT_SEARCH_FRAME_EVERY = 20
const DEFAULT_OUT_DIR            = joinpath("figures", "demo_prune")

const ALLOWED_DEMO_ARMS   = (:control, :speed)
const CONTROL_SPEED       = 1.0
const ARENA_W             = 300
const ARENA_H             = 300
const CORNER_BOUNDARY_Y   = 150.0
const FAR_FOOD_INDEX      = 2

const PHASE_SEARCH        = "search"
const PHASE_SETTLE        = "settle"
const PHASE_PRUNE         = "prune"

const VIDEO_FPS                = 20
const VIDEO_FIG_SIZE           = (640, 560)
const KEYFRAME_ROWS            = 2
const KEYFRAME_COLS            = 3
const KEYFRAME_PANEL_W         = 320
const KEYFRAME_PANEL_H         = 320
const KEYFRAME_COLORBAR_PAD    = 90
const KEYFRAME_TITLE_PAD       = 70
const KEYFRAME_SUPERTITLE_SIZE = 18
const NOT_REACHED_FONTSIZE     = 16
const KEYFRAME_FRACS           = (0.50, 0.25, 0.10)
const SEARCH_KEYFRAME_FRACS    = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
const CIRCLE_POINTS            = 65
const BOUNDARY_LINEWIDTH       = 1.5
const FOOD_LINEWIDTH           = 1.8
const HEATMAP_CMAP             = :viridis
const FALLBACK_VMAX            = 1.0

struct DemoFrame
    step::Int
    phase::String
    pop::Int
    z::Matrix{Float64}
end

function fmt_two_decimals(x::Real)::String
    scaled = round(Int, Float64(x) * 100)
    sign_str = scaled < 0 ? "-" : ""
    whole, frac = divrem(abs(scaled), 100)
    return "$(sign_str)$(whole).$(lpad(frac, 2, '0'))"
end

function make_arm_label(arm::Symbol, s::Float64)::String
    return arm == :control ? "control" : "speed_s$(fmt_two_decimals(s))"
end

function print_usage()
    println("Usage: julia --project scripts/demo_prune.jl [options]")
    println("  --arm control|speed       Experimental arm (default: control)")
    println("  --s FLOAT                 Region speed when --arm speed, in (0, 1] (default: $DEFAULT_SPEED)")
    println("  --seed N                  RNG seed (default: $DEFAULT_SEED)")
    println("  --settle N                Adaptive settle steps after contact (default: $DEFAULT_SETTLE)")
    println("  --grow-cap N              Max steps for search phase (default: $DEFAULT_GROW_CAP)")
    println("  --total-cap N             Max total steps across all phases (default: $DEFAULT_TOTAL_CAP)")
    println("  --pop-floor N             Stop pruning when population <= N (default: $DEFAULT_POP_FLOOR)")
    println("  --frame-every N           Record a frame every N steps after search (default: $DEFAULT_FRAME_EVERY)")
    println("  --search-frame-every N    Record a frame every N steps during search (default: $DEFAULT_SEARCH_FRAME_EVERY)")
    println("  --out DIR                 Output root directory (default: $DEFAULT_OUT_DIR)")
end

function parse_nonneg_int(raw::AbstractString, flag::AbstractString)::Int
    val = tryparse(Int, raw)
    (val === nothing || val < 0) && cli_error("$flag must be a non-negative integer; got $raw.", print_usage)
    return val
end

function parse_speed(raw::AbstractString)::Float64
    val = tryparse(Float64, raw)
    (val === nothing || !(0.0 < val <= 1.0)) &&
        cli_error("--s must be a float in (0, 1]; got $raw.", print_usage)
    return val
end

function parse_args(args::Vector{String})
    arm                = DEFAULT_ARM
    s                  = DEFAULT_SPEED
    seed               = DEFAULT_SEED
    settle             = DEFAULT_SETTLE
    grow_cap           = DEFAULT_GROW_CAP
    total_cap          = DEFAULT_TOTAL_CAP
    pop_floor          = DEFAULT_POP_FLOOR
    frame_every        = DEFAULT_FRAME_EVERY
    search_frame_every = DEFAULT_SEARCH_FRAME_EVERY
    out_arg            = DEFAULT_OUT_DIR

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--arm"
            raw = require_flag_val(args, i, "--arm", print_usage)
            sym = Symbol(raw)
            sym in ALLOWED_DEMO_ARMS || cli_error("--arm must be control or speed; got '$raw'.", print_usage)
            arm = sym
            i += 2
        elseif arg == "--s"
            s = parse_speed(require_flag_val(args, i, "--s", print_usage))
            i += 2
        elseif arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
            i += 2
        elseif arg == "--settle"
            settle = parse_nonneg_int(require_flag_val(args, i, "--settle", print_usage), "--settle")
            i += 2
        elseif arg == "--grow-cap"
            grow_cap = parse_pos_int(require_flag_val(args, i, "--grow-cap", print_usage), "--grow-cap", print_usage)
            i += 2
        elseif arg == "--total-cap"
            total_cap = parse_pos_int(require_flag_val(args, i, "--total-cap", print_usage), "--total-cap", print_usage)
            i += 2
        elseif arg == "--pop-floor"
            pop_floor = parse_nonneg_int(require_flag_val(args, i, "--pop-floor", print_usage), "--pop-floor")
            i += 2
        elseif arg == "--frame-every"
            frame_every = parse_pos_int(require_flag_val(args, i, "--frame-every", print_usage), "--frame-every", print_usage)
            i += 2
        elseif arg == "--search-frame-every"
            search_frame_every = parse_pos_int(
                require_flag_val(args, i, "--search-frame-every", print_usage),
                "--search-frame-every",
                print_usage,
            )
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    return (
        arm                = arm,
        s                  = s,
        seed               = seed,
        settle             = settle,
        grow_cap           = grow_cap,
        total_cap          = total_cap,
        pop_floor          = pop_floor,
        frame_every        = frame_every,
        search_frame_every = search_frame_every,
        out_root           = resolve_project_path(out_arg),
    )
end

function has_far_food_contact(m::ExplorerModel)::Bool
    @inbounds for c in m.cells[FAR_FOOD_INDEX]
        m.owner[c] != Int32(0) && return true
    end
    return false
end

function run_simulation(cfg)
    s_eff  = cfg.arm == :control ? CONTROL_SPEED : cfg.s
    layout = corner_layout(arm_kind = cfg.arm, s = s_eff)
    params = ExplorerParams(
        W = ARENA_W, H = ARENA_H,
        init_mode = :inoculum, pop_mode = :adaptive,
        field_boundary = :zeroflux,
    )
    m = init_model(params, layout; seed = cfg.seed)

    phase                 = PHASE_SEARCH
    contact_step          = -1
    prune_start_step      = -1
    prune_start_pop       = -1
    settle_remaining      = cfg.settle
    contact_frame_idx     = nothing
    search_end_frame_idx  = nothing
    prune_start_frame_idx = nothing

    frames   = DemoFrame[]
    tl_step  = Int[]
    tl_phase = String[]
    tl_pop   = Int[]

    function record_state!(step::Int, ph::String, pop::Int)
        push!(frames, DemoFrame(step, ph, pop, log1p.(max.(0.0, m.trail))))
        push!(tl_step, step)
        push!(tl_phase, ph)
        push!(tl_pop, pop)
        return length(frames)
    end

    record_state!(m.step, phase, length(m.agents))

    while m.step < cfg.total_cap
        explorer_step!(m)
        pop = length(m.agents)
        phase_changed    = false
        just_contacted   = false
        just_left_search = false
        just_pruned      = false

        if phase == PHASE_SEARCH
            if has_far_food_contact(m)
                contact_step     = m.step
                just_contacted   = true
                just_left_search = true
                phase_changed    = true
                if cfg.settle > 0
                    phase            = PHASE_SETTLE
                    settle_remaining = cfg.settle
                else
                    phase            = PHASE_PRUNE
                    prune_start_step = m.step
                    prune_start_pop  = pop
                    m.p              = ExplorerParams(m.p; pop_mode = :shrinkage)
                    just_pruned      = true
                end
            elseif m.step >= cfg.grow_cap
                println(stderr, "Warning: far food not contacted by grow-cap=$(cfg.grow_cap); continuing.")
                just_left_search = true
                phase_changed    = true
                if cfg.settle > 0
                    phase            = PHASE_SETTLE
                    settle_remaining = cfg.settle
                else
                    phase            = PHASE_PRUNE
                    prune_start_step = m.step
                    prune_start_pop  = pop
                    m.p              = ExplorerParams(m.p; pop_mode = :shrinkage)
                    just_pruned      = true
                end
            end
        elseif phase == PHASE_SETTLE
            settle_remaining -= 1
            if settle_remaining <= 0
                phase            = PHASE_PRUNE
                prune_start_step = m.step
                prune_start_pop  = pop
                m.p              = ExplorerParams(m.p; pop_mode = :shrinkage)
                phase_changed    = true
                just_pruned      = true
            end
        end

        done    = (phase == PHASE_PRUNE && pop <= cfg.pop_floor) || (m.step >= cfg.total_cap)
        cadence = phase == PHASE_SEARCH ? cfg.search_frame_every : cfg.frame_every

        if (m.step % cadence == 0) || phase_changed || done
            idx = record_state!(m.step, phase, pop)
            just_contacted   && (contact_frame_idx = idx)
            just_left_search && (search_end_frame_idx = idx)
            just_pruned      && (prune_start_frame_idx = idx)
        end

        done && break
    end

    return (
        layout                = layout,
        frames                = frames,
        tl_step               = tl_step,
        tl_phase              = tl_phase,
        tl_pop                = tl_pop,
        contact_step          = contact_step,
        prune_start_step      = prune_start_step,
        prune_start_pop       = prune_start_pop,
        contact_frame_idx     = contact_frame_idx,
        search_end_frame_idx  = search_end_frame_idx,
        prune_start_frame_idx = prune_start_frame_idx,
    )
end

function frame_title(arm_label::AbstractString, fr::DemoFrame)::String
    return "$(arm_label) — $(fr.phase) — step $(fr.step) — pop $(fr.pop)"
end

function draw_overlays!(ax::Axis, layout::Layout, boundary_y::Float64)
    hlines!(ax, [boundary_y]; color = (:white, 0.8), linestyle = :dash, linewidth = BOUNDARY_LINEWIDTH)
    θs = range(0, 2π; length = CIRCLE_POINTS)
    for f in layout.foods
        lines!(ax, f.cx .+ f.r .* cos.(θs), f.cy .+ f.r .* sin.(θs);
               color = :cyan, linewidth = FOOD_LINEWIDTH)
    end
end

function compute_vmax(frames::Vector{DemoFrame})::Float64
    vmax = maximum(fr -> maximum(fr.z), frames)
    return vmax > 0.0 ? vmax : FALLBACK_VMAX
end

function write_demo_mp4(
    frames::Vector{DemoFrame},
    layout::Layout,
    arm_label::AbstractString,
    vmax::Float64,
    out_path::AbstractString,
)
    W, H = layout.W, layout.H
    xs, ys = (1:W) .- 0.5, (1:H) .- 0.5
    z_obs     = Observable(frames[1].z)
    title_obs = Observable(frame_title(arm_label, frames[1]))

    fig = Figure(size = VIDEO_FIG_SIZE)
    ax = Axis(fig[1, 1]; title = title_obs, aspect = DataAspect(), xlabel = "x", ylabel = "y")
    hm = heatmap!(ax, xs, ys, z_obs; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax))
    draw_overlays!(ax, layout, CORNER_BOUNDARY_Y)
    xlims!(ax, 0.0, Float64(W))
    ylims!(ax, 0.0, Float64(H))
    Colorbar(fig[1, 2], hm; label = "log(1 + trail)")

    record(fig, out_path, eachindex(frames); framerate = VIDEO_FPS) do idx
        fr = frames[idx]
        z_obs[]     = fr.z
        title_obs[] = frame_title(arm_label, fr)
    end
    return out_path
end

function find_prune_fraction_frame(
    frames::Vector{DemoFrame},
    prune_start_idx::Union{Nothing,Int},
    prune_start_pop::Int,
    frac::Float64,
)::Union{Nothing,DemoFrame}
    (prune_start_idx === nothing || prune_start_pop <= 0) && return nothing
    threshold = frac * prune_start_pop
    for idx in (prune_start_idx + 1):length(frames)
        if frames[idx].pop <= threshold
            return frames[idx]
        end
    end
    return nothing
end

function write_keyframes_png(
    sim,
    arm_label::AbstractString,
    vmax::Float64,
    out_path::AbstractString,
)
    frames = sim.frames
    layout = sim.layout
    W, H   = layout.W, layout.H
    xs, ys = (1:W) .- 0.5, (1:H) .- 0.5

    contact_fr = sim.contact_frame_idx === nothing ? nothing : frames[sim.contact_frame_idx]
    prune_fr   = sim.prune_start_frame_idx === nothing ? nothing : frames[sim.prune_start_frame_idx]

    panels = Tuple{String,Union{Nothing,DemoFrame}}[
        ("far-food contact", contact_fr),
        ("prune start",      prune_fr),
    ]
    for frac in KEYFRAME_FRACS
        pct = round(Int, 100 * frac)
        fr  = find_prune_fraction_frame(frames, sim.prune_start_frame_idx, sim.prune_start_pop, frac)
        push!(panels, ("pop ≤ $(pct)%", fr))
    end
    push!(panels, ("final", frames[end]))

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    Label(fig[0, 1:KEYFRAME_COLS], "$(arm_label) — keyframes"; fontsize = KEYFRAME_SUPERTITLE_SIZE, font = :bold)

    last_hm = nothing
    for (k, (lbl, fr)) in enumerate(panels)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x" : ""
        ylabel = col == 1 ? "y" : ""

        if fr === nothing
            ax = Axis(fig[row, col]; title = "$(lbl)\nnot reached",
                      aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
            xlims!(ax, 0.0, Float64(W))
            ylims!(ax, 0.0, Float64(H))
            text!(ax, 0.5, 0.5; text = "not reached", space = :relative,
                  align = (:center, :center), fontsize = NOT_REACHED_FONTSIZE, color = :grey50)
        else
            ax = Axis(fig[row, col]; title = "$(lbl)\nstep $(fr.step) — pop $(fr.pop)",
                      aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
            last_hm = heatmap!(ax, xs, ys, fr.z; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax))
            draw_overlays!(ax, layout, CORNER_BOUNDARY_Y)
            xlims!(ax, 0.0, Float64(W))
            ylims!(ax, 0.0, Float64(H))
        end
    end

    last_hm !== nothing && Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1], last_hm; label = "log(1 + trail)")
    save(out_path, fig)
    return out_path
end

function select_search_keyframes(sim)::Tuple{Vector{DemoFrame},Bool}
    frames      = sim.frames
    has_contact = sim.contact_frame_idx !== nothing
    end_idx     = if has_contact
        sim.contact_frame_idx
    elseif sim.search_end_frame_idx !== nothing
        sim.search_end_frame_idx
    else
        length(frames)
    end
    search_frames = frames[1:end_idx]
    end_step      = frames[end_idx].step

    selected = DemoFrame[]
    for frac in SEARCH_KEYFRAME_FRACS
        target = frac * end_step
        push!(selected, argmin(fr -> abs(fr.step - target), search_frames))
    end
    return (selected, has_contact)
end

function write_search_keyframes_png(
    sim,
    arm_label::AbstractString,
    vmax::Float64,
    out_path::AbstractString,
)
    selected, has_contact = select_search_keyframes(sim)
    layout = sim.layout
    W, H   = layout.W, layout.H
    xs, ys = (1:W) .- 0.5, (1:H) .- 0.5

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    fig_title = has_contact ? "$(arm_label) — search phase" : "$(arm_label) — search phase (no contact)"
    Label(fig[0, 1:KEYFRAME_COLS], fig_title; fontsize = KEYFRAME_SUPERTITLE_SIZE, font = :bold)

    last_hm = nothing
    for (k, fr) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x" : ""
        ylabel = col == 1 ? "y" : ""

        ax = Axis(fig[row, col]; title = "step $(fr.step) — pop $(fr.pop)",
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
        last_hm = heatmap!(ax, xs, ys, fr.z; colormap = HEATMAP_CMAP, colorrange = (0.0, vmax))
        draw_overlays!(ax, layout, CORNER_BOUNDARY_Y)
        xlims!(ax, 0.0, Float64(W))
        ylims!(ax, 0.0, Float64(H))
    end

    last_hm !== nothing && Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1], last_hm; label = "log(1 + trail)")
    save(out_path, fig)
    return out_path
end

function write_timeline_csv(sim, out_path::AbstractString)
    CSV.write(out_path, (
        step       = sim.tl_step,
        phase      = sim.tl_phase,
        population = sim.tl_pop,
    ))
    return out_path
end

function main()
    wall_t0   = time()
    cfg       = parse_args(ARGS)
    arm_label = make_arm_label(cfg.arm, cfg.s)
    out_dir   = joinpath(cfg.out_root, arm_label)
    mkpath(out_dir)

    sim  = run_simulation(cfg)
    vmax = compute_vmax(sim.frames)

    write_demo_mp4(sim.frames, sim.layout, arm_label, vmax, joinpath(out_dir, "demo.mp4"))
    write_keyframes_png(sim, arm_label, vmax, joinpath(out_dir, "keyframes.png"))
    write_search_keyframes_png(sim, arm_label, vmax, joinpath(out_dir, "search_keyframes.png"))
    write_timeline_csv(sim, joinpath(out_dir, "timeline.csv"))

    final_fr = sim.frames[end]
    wall_s   = time() - wall_t0
    println("$(arm_label) | contact_step=$(sim.contact_step) | prune_start_step=$(sim.prune_start_step) | prune_start_pop=$(sim.prune_start_pop) | final_step=$(final_fr.step) | final_pop=$(final_fr.pop) | wall_s=$(fmt_two_decimals(wall_s))")
end

main()
