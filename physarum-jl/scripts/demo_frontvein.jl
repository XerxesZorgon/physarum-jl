# scripts/demo_frontvein.jl
#
# FrontVein demonstration script v2 (Milestone M15, Task 081):
# Runs four seed-1 default-parameter cases (centre_flux, centre_uniform,
# corner_flux, ucorridor_flux) and writes:
#   - figures/frontvein_demo/<case>/demo.mp4 and keyframes.png (all 4 cases)
#   - figures/frontvein_demo/centre_flux/keyframes_t120.png
#   - figures/frontvein_demo/centre_uniform/keyframes_t120.png
# Highlights the hydraulic least-resistance path in cyan, draws relative thick
# veins (D >= 0.1 * max D) on top slightly wider, includes the 20-tu post-arrival
# settle phase for ucorridor_flux, and renders matched t <= 120 comparison
# keyframes for centre_flux vs centre_uniform on a shared colour scale.
#
# Usage:
#   julia --project scripts/demo_frontvein.jl [--seed N] [--frame-every FLOAT] [--out DIR]

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, Printf

const DEFAULT_SEED           = 1
const DEFAULT_FRAME_EVERY    = 1.0
const DEFAULT_OUT_DIR        = joinpath("figures", "frontvein_demo")

const DRAW_MIN_REL_D         = 1e-3
const THICK_REL              = 0.1
const FALLBACK_DREF          = 1.0
const TIME_EPS               = 1e-9
const SETTLE_DURATION        = 20.0
const T120_MAX               = 120.0
const T120_TIMES             = (0.0, 24.0, 48.0, 72.0, 96.0, 120.0)

const VIDEO_FPS              = 15
const VIDEO_FIG_SIZE         = (700, 650)
const KEYFRAME_ROWS          = 2
const KEYFRAME_COLS          = 3
const KEYFRAME_PANEL_W       = 330
const KEYFRAME_PANEL_H       = 330
const KEYFRAME_COLORBAR_PAD  = 95
const KEYFRAME_TITLE_PAD     = 105
const KEYFRAME_SUPERTITLE_SZ = 17
const CAPTION_FONT_SZ        = 12
const KEYFRAME_FRACS         = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)

const VEIN_CMAP              = :inferno
const THIN_VEIN_LINEWIDTH    = 3.0
const THICK_VEIN_LINEWIDTH   = 4.6
const THICK_VEIN_MIN_WIDTH   = 1.6
const MAIN_VEIN_LINEWIDTH    = 2.4
const HAB_OUTLINE_LINEWIDTH  = 1.4
const FRONTIER_MS_VIDEO      = 3.5
const FRONTIER_MS_KEYFRAME   = 2.4
const MARKER_MS_VIDEO        = 9.0
const MARKER_MS_KEYFRAME     = 7.0

const NONHAB_COLOR           = RGBf(0.06, 0.06, 0.09)
const HAB_EMPTY_COLOR        = RGBf(0.15, 0.16, 0.20)
const BODY_COLOR             = RGBf(0.46, 0.48, 0.53)
const HAB_OUTLINE_COLOR      = RGBf(0.82, 0.84, 0.88)
const FRONTIER_COLOR         = RGBf(0.35, 0.95, 0.45)
const MAIN_VEIN_COLOR        = RGBf(0.05, 0.92, 0.98)
const INOC_COLOR             = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR           = RGBf(1.00, 0.84, 0.10)

# Exact U-corridor Euclidean geodesic from Task 077a layout constants (204.0481)
const U_W                    = FrontVein.U_DEFAULT_WIDTH
const U_GAP                  = FrontVein.U_ARM_GAP
const U_OUTER_H              = FrontVein.U_OUTER_HEIGHT
const U_OUTER_W              = 2 * U_W + U_GAP
const U_X_LEFT_0             = div(FrontVein.DEFAULT_W - U_OUTER_W, 2) + 1
const U_X_LEFT_1             = U_X_LEFT_0 + U_W - 1
const U_X_RIGHT_0            = U_X_LEFT_1 + U_GAP + 1
const U_Y_BOT_0              = div(FrontVein.DEFAULT_H - U_OUTER_H, 2) + 1
const U_Y_BOT_1              = U_Y_BOT_0 + U_W - 1
const U_Y_TOP_1              = U_Y_BOT_0 + U_OUTER_H - 1
const U_LEFT_X_HI            = U_X_LEFT_1 + 0.5
const U_RIGHT_X_LO           = U_X_RIGHT_0 - 0.5
const U_BEND_Y_HI            = U_Y_BOT_1 + 0.5
const U_LEFT_CX              = U_X_LEFT_0 + (U_W - 1) / 2.0
const U_TOP_CY               = U_Y_TOP_1 - (U_W - 1) / 2.0
const U_EUCL_GEODESIC        = 2.0 * hypot(U_LEFT_X_HI - U_LEFT_CX, U_TOP_CY - U_BEND_Y_HI) + (U_RIGHT_X_LO - U_LEFT_X_HI)

struct DemoFrame
    t::Float64
    step::Int
    area::Int
    body::BitMatrix
    thin_edges::Vector{Int}
    thin_D::Vector{Float32}
    thick_edges::Vector{Int}
    thick_D::Vector{Float32}
    D_max::Float64
    frontier::Vector{Int}
    main_path::Vector{Int}
    is_settle::Bool
end

function print_usage()
    println("Usage: julia --project scripts/demo_frontvein.jl [options]")
    println("  --seed N             RNG seed (default: $DEFAULT_SEED)")
    println("  --frame-every FLOAT  Frame recording interval in model time units (default: $DEFAULT_FRAME_EVERY)")
    println("  --out DIR            Output root directory (default: $DEFAULT_OUT_DIR)")
end

function parse_pos_float(raw::AbstractString, flag::AbstractString)::Float64
    val = tryparse(Float64, raw)
    (val === nothing || !isfinite(val) || val <= 0.0) &&
        cli_error("$flag must be a positive finite number; got $raw.", print_usage)
    return val
end

function parse_args(args::Vector{String})
    seed        = DEFAULT_SEED
    frame_every = DEFAULT_FRAME_EVERY
    out_arg     = DEFAULT_OUT_DIR

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seed"
            seed = parse_pos_int(require_flag_val(args, i, "--seed", print_usage), "--seed", print_usage)
            i += 2
        elseif arg == "--frame-every"
            frame_every = parse_pos_float(require_flag_val(args, i, "--frame-every", print_usage), "--frame-every")
            i += 2
        elseif arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        elseif arg == "-h" || arg == "--help"
            print_usage()
            exit(0)
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end

    return (
        seed        = seed,
        frame_every = frame_every,
        out_root    = resolve_project_path(out_arg),
    )
end

# ── Geometry & least-resistance path helpers (M15) ───────────────────────────

function build_habitat_outline(hab::BitMatrix)::Vector{Point2f}
    W, H = size(hab)
    segs = Point2f[]
    @inbounds for j in 1:H, i in 1:W
        hab[i, j] || continue
        x0 = Float32(i - 0.5)
        x1 = Float32(i + 0.5)
        y0 = Float32(j - 0.5)
        y1 = Float32(j + 0.5)
        if i == 1 || !hab[i - 1, j]
            push!(segs, Point2f(x0, y0), Point2f(x0, y1))
        end
        if i == W || !hab[i + 1, j]
            push!(segs, Point2f(x1, y0), Point2f(x1, y1))
        end
        if j == 1 || !hab[i, j - 1]
            push!(segs, Point2f(x0, y0), Point2f(x1, y0))
        end
        if j == H || !hab[i, j + 1]
            push!(segs, Point2f(x0, y1), Point2f(x1, y1))
        end
    end
    return segs
end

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

function select_main_vein_path(
    m::FVModel;
    fixed_target_node::Union{Nothing,Int} = nothing,
)::Vector{Int}
    net = m.net
    inoc = net.inoc_node

    if fixed_target_node !== nothing
        fixed_target_node == inoc && return Int[]
        lr = least_resistance_path(net, m.D, m.active, inoc, fixed_target_node)
        return lr.nodes
    elseif m.layout.target !== nothing
        to_node = nearest_active_reachable_node(m, m.layout.target)
        to_node == inoc && return Int[]
        lr = least_resistance_path(net, m.D, m.active, inoc, to_node)
        return lr.nodes
    else
        tr = trunk_reach(net, m.D, m.active, m.body, inoc; rel = THICK_REL)
        return tr.path
    end
end

function path_caption(layout::FVLayout)::String
    if layout.target !== nothing
        return "Cyan: least-resistance path (inoc → active node nearest target); thick veins (D ≥ 0.1·max D) drawn on top"
    else
        return "Cyan: least-resistance path (inoc → trunk_reach frontier node); thick veins (D ≥ 0.1·max D) drawn on top"
    end
end

function capture_frame(
    m::FVModel;
    is_settle::Bool = false,
    fixed_target_node::Union{Nothing,Int} = nothing,
)::DemoFrame
    d_max = 0.0
    @inbounds for e in eachindex(m.active)
        if m.active[e] && m.D[e] > d_max
            d_max = m.D[e]
        end
    end
    is_thick = thick_mask(m.D, m.active; rel = THICK_REL)
    d_cut = DRAW_MIN_REL_D * d_max
    thin_edges  = Int[]
    thin_D      = Float32[]
    thick_edges = Int[]
    thick_D     = Float32[]
    if d_max > 0.0
        @inbounds for e in eachindex(m.active)
            if m.active[e]
                if is_thick[e]
                    push!(thick_edges, e)
                    push!(thick_D, Float32(m.D[e]))
                elseif m.D[e] > d_cut
                    push!(thin_edges, e)
                    push!(thin_D, Float32(m.D[e]))
                end
            end
        end
    end
    return DemoFrame(
        m.t,
        m.step,
        count(m.body),
        copy(m.body),
        thin_edges,
        thin_D,
        thick_edges,
        thick_D,
        d_max,
        copy(m.frontier),
        select_main_vein_path(m; fixed_target_node = fixed_target_node),
        is_settle,
    )
end

# ── Rendering helpers ────────────────────────────────────────────────────────

function build_vein_segments(
    net::FVNetwork,
    edges::Vector{Int},
    Ds::Vector{Float32},
    d_ref::Float64,
    max_lw::Float64;
    min_lw::Float64 = 0.0,
)
    n = length(edges)
    segs   = Vector{Point2f}(undef, 2 * n)
    widths = Vector{Float32}(undef, 2 * n)
    colors = Vector{Float32}(undef, 2 * n)
    inv_ref_q = Float32(1.0 / (d_ref^0.25))
    min_lw_f = Float32(min_lw)
    max_lw_f = Float32(max_lw)

    @inbounds for k in 1:n
        e = edges[k]
        u, v = net.edges[e]
        segs[2k - 1] = Point2f(net.xs[u], net.ys[u])
        segs[2k]     = Point2f(net.xs[v], net.ys[v])
        dq = Ds[k]^0.25f0
        rel = clamp(dq * inv_ref_q, 0.0f0, 1.0f0)
        w = max(min_lw_f, max_lw_f * rel)
        widths[2k - 1] = w
        widths[2k]     = w
        colors[2k - 1] = rel
        colors[2k]     = rel
    end
    return (segs, widths, colors)
end

function build_background_state(hab::BitMatrix, body::BitMatrix)::Matrix{Float32}
    W, H = size(hab)
    z = Matrix{Float32}(undef, W, H)
    @inbounds for j in 1:H, i in 1:W
        z[i, j] = body[i, j] ? 2.0f0 : (hab[i, j] ? 1.0f0 : 0.0f0)
    end
    return z
end

function draw_panel!(
    ax::Axis,
    layout::FVLayout,
    net::FVNetwork,
    outline::Vector{Point2f},
    fr::DemoFrame,
    d_ref::Float64,
    xs::Vector{Float64},
    ys::Vector{Float64};
    frontier_ms::Float64 = FRONTIER_MS_VIDEO,
    marker_ms::Float64 = MARKER_MS_VIDEO,
)
    W, H = size(layout.habitat)
    z = build_background_state(layout.habitat, fr.body)
    heatmap!(ax, xs, ys, z;
             colormap = [NONHAB_COLOR, HAB_EMPTY_COLOR, BODY_COLOR],
             colorrange = (0.0f0, 2.0f0))

    if !isempty(outline)
        linesegments!(ax, outline; color = HAB_OUTLINE_COLOR, linewidth = HAB_OUTLINE_LINEWIDTH)
    end

    # Draw thin (non-thick) veins underneath
    thin_segs, thin_w, thin_c = build_vein_segments(
        net, fr.thin_edges, fr.thin_D, d_ref, THIN_VEIN_LINEWIDTH,
    )
    if !isempty(thin_segs)
        linesegments!(ax, thin_segs; linewidth = thin_w, color = thin_c,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end

    # Draw relative thick veins (D >= 0.1 * max D) on top, slightly wider
    thick_segs, thick_w, thick_c = build_vein_segments(
        net, fr.thick_edges, fr.thick_D, d_ref, THICK_VEIN_LINEWIDTH;
        min_lw = THICK_VEIN_MIN_WIDTH,
    )
    if !isempty(thick_segs)
        linesegments!(ax, thick_segs; linewidth = thick_w, color = thick_c,
                      colormap = VEIN_CMAP, colorrange = (0.0f0, 1.0f0))
    end

    if length(fr.main_path) >= 2
        mxs = Float32[net.xs[u] for u in fr.main_path]
        mys = Float32[net.ys[u] for u in fr.main_path]
        lines!(ax, mxs, mys; color = MAIN_VEIN_COLOR, linewidth = MAIN_VEIN_LINEWIDTH)
    end

    if !isempty(fr.frontier)
        fxs = Float32[net.xs[u] for u in fr.frontier]
        fys = Float32[net.ys[u] for u in fr.frontier]
        scatter!(ax, fxs, fys; color = FRONTIER_COLOR, markersize = frontier_ms)
    end

    ix, iy = layout.inoculum
    scatter!(ax, [Float32(ix)], [Float32(iy)];
             marker = :circle, color = INOC_COLOR,
             strokecolor = :black, strokewidth = 1.4, markersize = marker_ms)

    if layout.target !== nothing
        tx, ty = layout.target
        scatter!(ax, [Float32(tx)], [Float32(ty)];
                 marker = :star5, color = TARGET_COLOR,
                 strokecolor = :black, strokewidth = 1.1, markersize = marker_ms + 2.5)
    end

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function write_demo_mp4(
    case_name::AbstractString,
    layout::FVLayout,
    net::FVNetwork,
    outline::Vector{Point2f},
    frames::Vector{DemoFrame},
    d_ref::Float64,
    out_path::AbstractString,
)
    W, H = size(layout.habitat)
    xs = collect(1.0:W)
    ys = collect(1.0:H)

    fig = Figure(size = VIDEO_FIG_SIZE)
    ax = Axis(fig[1, 1];
              title = "",
              aspect = DataAspect(),
              xlabel = "x (cells)", ylabel = "y (cells)",
              backgroundcolor = NONHAB_COLOR)
    Colorbar(fig[1, 2]; colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[2, 1:2], path_caption(layout); fontsize = CAPTION_FONT_SZ, color = :gray30)

    record(fig, out_path, eachindex(frames); framerate = VIDEO_FPS) do idx
        fr = frames[idx]
        empty!(ax)
        tag = fr.is_settle ? " [settle]" : ""
        ax.title = @sprintf("%s — t = %.1f%s — area = %d", case_name, fr.t, tag, fr.area)
        draw_panel!(ax, layout, net, outline, fr, d_ref, xs, ys;
                    frontier_ms = FRONTIER_MS_VIDEO, marker_ms = MARKER_MS_VIDEO)
    end
    return out_path
end

function write_keyframes_png(
    case_name::AbstractString,
    supertitle::AbstractString,
    layout::FVLayout,
    net::FVNetwork,
    outline::Vector{Point2f},
    selected::Vector{Tuple{String,DemoFrame}},
    d_ref::Float64,
    out_path::AbstractString,
)
    W, H = size(layout.habitat)
    xs = collect(1.0:W)
    ys = collect(1.0:H)

    fig = Figure(size = (
        KEYFRAME_COLS * KEYFRAME_PANEL_W + KEYFRAME_COLORBAR_PAD,
        KEYFRAME_ROWS * KEYFRAME_PANEL_H + KEYFRAME_TITLE_PAD,
    ))
    Label(fig[0, 1:KEYFRAME_COLS], supertitle;
          fontsize = KEYFRAME_SUPERTITLE_SZ, font = :bold)

    for (k, (panel_title, fr)) in enumerate(selected)
        row = div(k - 1, KEYFRAME_COLS) + 1
        col = mod1(k, KEYFRAME_COLS)
        xlabel = row == KEYFRAME_ROWS ? "x (cells)" : ""
        ylabel = col == 1 ? "y (cells)" : ""

        ax = Axis(fig[row, col];
                  title = panel_title,
                  aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel,
                  backgroundcolor = NONHAB_COLOR)
        draw_panel!(ax, layout, net, outline, fr, d_ref, xs, ys;
                    frontier_ms = FRONTIER_MS_KEYFRAME, marker_ms = MARKER_MS_KEYFRAME)
    end

    Colorbar(fig[1:KEYFRAME_ROWS, KEYFRAME_COLS + 1];
             colormap = VEIN_CMAP, limits = (0.0, d_ref^0.25), label = "D^(1/4)")
    Label(fig[KEYFRAME_ROWS + 1, 1:KEYFRAME_COLS], path_caption(layout);
          fontsize = CAPTION_FONT_SZ, color = :gray30)
    save(out_path, fig)
    return out_path
end

function select_fractional_keyframes(frames::Vector{DemoFrame})::Vector{Tuple{String,DemoFrame}}
    t_final = frames[end].t
    selected = Tuple{String,DemoFrame}[]
    for frac in KEYFRAME_FRACS
        pct = round(Int, 100 * frac)
        fr = argmin(f -> abs(f.t - frac * t_final), frames)
        tag = fr.is_settle ? " [settle]" : ""
        title = @sprintf("%d%% — t = %.1f%s (area %d)", pct, fr.t, tag, fr.area)
        push!(selected, (title, fr))
    end
    return selected
end

function select_fixed_time_keyframes(
    frames::Vector{DemoFrame},
    target_times::Tuple,
)::Vector{Tuple{String,DemoFrame}}
    t_max_avail = frames[end].t
    selected = Tuple{String,DemoFrame}[]
    for T in target_times
        fr = argmin(f -> abs(f.t - T), frames)
        if T > t_max_avail + TIME_EPS
            title = @sprintf("t = %.0f (wall at %.1f, area %d)", T, fr.t, fr.area)
        else
            title = @sprintf("t = %.1f (area %d)", fr.t, fr.area)
        end
        push!(selected, (title, fr))
    end
    return selected
end

# ── Case driver ──────────────────────────────────────────────────────────────

function run_demo_case(
    case_name::String,
    p::FrontVeinParams,
    layout::FVLayout,
    angle_range::Symbol,
    frame_every::Float64,
    out_root::String;
    extra_times::Tuple = (),
    run_settle::Bool = false,
)
    t0 = time()
    out_dir = joinpath(out_root, case_name)
    mkpath(out_dir)

    rec = FrontVein.Recorder(frame_every = frame_every, angle_range = angle_range)
    frames = DemoFrame[]
    extra_set = Set(Float64[Float64(x) for x in extra_times])
    extra_done = Set{Float64}()

    # Capture initial t = 0.0 frame before stepping
    m0 = init_model(p, layout)
    push!(frames, capture_frame(m0))
    last_cap_t = Ref(0.0)
    0.0 in extra_set && push!(extra_done, 0.0)

    observer = function (m::FVModel)
        rec(m)
        need_extra = false
        for T in extra_set
            if !(T in extra_done) && m.t >= T - TIME_EPS
                push!(extra_done, T)
                need_extra = true
            end
        end
        if need_extra || (m.t - last_cap_t[] >= frame_every - TIME_EPS)
            push!(frames, capture_frame(m))
            last_cap_t[] = m.t
        end
    end

    m, reason = run_frontvein(p, layout; observer = observer)
    if isempty(frames) || abs(frames[end].t - m.t) > TIME_EPS
        push!(frames, capture_frame(m))
        last_cap_t[] = m.t
    end

    arrival_t = m.t
    settle_end_t = nothing
    u_metrics = nothing

    if run_settle && layout.target !== nothing
        target_node = nearest_active_reachable_node(m, layout.target)
        rem = hypot(m.net.xs[target_node] - layout.target[1],
                    m.net.ys[target_node] - layout.target[2])
        lr_arr = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, target_node)
        arr_ratio = (lr_arr.length + rem) / U_EUCL_GEODESIC
        arr_thick = count(thick_mask(m.D, m.active; rel = THICK_REL))

        # Body held fixed; 20 tu (200 steps at dt 0.1) with target_node as only sink
        settle_steps = round(Int, SETTLE_DURATION / p.dt)
        settle_frontier = Int[target_node]
        settle_ok = true
        for _ in 1:settle_steps
            _, st_s = solve_flow!(
                m.q, m.p_node, m.net, m.D, m.active,
                settle_frontier, :flux, p.Q0,
            )
            if st_s != :ok
                settle_ok = false
                break
            end
            adapt!(m.D, m.q, m.active, p)
            m.step += 1
            m.t = m.step * p.dt
            m.frontier = settle_frontier
            if m.t - last_cap_t[] >= frame_every - TIME_EPS
                push!(frames, capture_frame(m; is_settle = true, fixed_target_node = target_node))
                last_cap_t[] = m.t
            end
        end
        if abs(frames[end].t - m.t) > TIME_EPS
            push!(frames, capture_frame(m; is_settle = true, fixed_target_node = target_node))
        end
        settle_end_t = m.t

        lr_set = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, target_node)
        set_ratio = (lr_set.length + rem) / U_EUCL_GEODESIC
        set_thick = count(thick_mask(m.D, m.active; rel = THICK_REL))
        u_metrics = (
            arrival_t    = arrival_t,
            settle_end_t = settle_end_t,
            settle_ok    = settle_ok,
            rem          = rem,
            arr_lr_len   = lr_arr.length,
            arr_ratio    = arr_ratio,
            arr_thick    = arr_thick,
            set_lr_len   = lr_set.length,
            set_ratio    = set_ratio,
            set_thick    = set_thick,
        )
    end

    d_ref = maximum(fr -> fr.D_max, frames)
    d_ref = d_ref > 0.0 ? d_ref : FALLBACK_DREF
    outline = build_habitat_outline(layout.habitat)

    mp4_path = joinpath(out_dir, "demo.mp4")
    png_path = joinpath(out_dir, "keyframes.png")
    write_demo_mp4(case_name, layout, m.net, outline, frames, d_ref, mp4_path)

    supertitle = if settle_end_t !== nothing
        @sprintf("%s — keyframes (arrival t = %.1f, settle to t = %.1f)",
                 case_name, arrival_t, settle_end_t)
    else
        @sprintf("%s — keyframes (stop: %s, final t = %.1f)",
                 case_name, String(reason), frames[end].t)
    end
    selected = select_fractional_keyframes(frames)
    write_keyframes_png(case_name, supertitle, layout, m.net, outline, selected, d_ref, png_path)

    elapsed = time() - t0
    mp4_bytes = filesize(mp4_path)
    png_bytes = filesize(png_path)
    @printf("  %-15s | stop=%-4s | final_t=%5.1f | frames=%3d | d_ref^(1/4)=%.3f | wall=%5.1fs | mp4=%s (%d B, %.1f KB) | png=%s (%d B, %.1f KB)\n",
            case_name, String(reason), frames[end].t, length(frames), d_ref^0.25, elapsed,
            mp4_path, mp4_bytes, mp4_bytes / 1024, png_path, png_bytes, png_bytes / 1024)
    if u_metrics !== nothing
        @printf("    ucorridor_flux metrics: arrival_t=%.1f, settle_end_t=%.1f (ok=%s), rem=%.2f | LR ratio arrival=%.4f (len=%.2f, thick=%d) -> settle=%.4f (len=%.2f, thick=%d)\n",
                u_metrics.arrival_t, u_metrics.settle_end_t, string(u_metrics.settle_ok),
                u_metrics.rem, u_metrics.arr_ratio, u_metrics.arr_lr_len, u_metrics.arr_thick,
                u_metrics.set_ratio, u_metrics.set_lr_len, u_metrics.set_thick)
    end
    flush(stdout)

    return (
        case_name    = case_name,
        reason       = reason,
        final_t      = frames[end].t,
        arrival_t    = arrival_t,
        settle_end_t = settle_end_t,
        n_frames     = length(frames),
        elapsed      = elapsed,
        layout       = layout,
        net          = m.net,
        outline      = outline,
        frames       = frames,
        mp4_path     = mp4_path,
        png_path     = png_path,
        u_metrics    = u_metrics,
    )
end

function write_t120_comparison(
    res_flux,
    res_unif,
    out_root::String,
)
    flux_le = [fr for fr in res_flux.frames if fr.t <= T120_MAX + TIME_EPS]
    unif_le = [fr for fr in res_unif.frames if fr.t <= T120_MAX + TIME_EPS]

    d_ref_flux = isempty(flux_le) ? FALLBACK_DREF : maximum(fr -> fr.D_max, flux_le)
    d_ref_unif = isempty(unif_le) ? FALLBACK_DREF : maximum(fr -> fr.D_max, unif_le)
    d_ref_shared = max(d_ref_flux, d_ref_unif)
    d_ref_shared = d_ref_shared > 0.0 ? d_ref_shared : FALLBACK_DREF

    flux_reached = res_flux.final_t >= T120_MAX - TIME_EPS
    unif_reached = res_unif.final_t >= T120_MAX - TIME_EPS

    flux_status = flux_reached ?
        @sprintf("reached t = %.0f before wall (wall at %.1f)", T120_MAX, res_flux.final_t) :
        @sprintf("stopped at wall at t = %.1f (< %.0f)", res_flux.final_t, T120_MAX)
    unif_status = unif_reached ?
        @sprintf("reached t = %.0f before wall (wall at %.1f)", T120_MAX, res_unif.final_t) :
        @sprintf("stopped at wall at t = %.1f (< %.0f)", res_unif.final_t, T120_MAX)

    flux_path = joinpath(out_root, "centre_flux", "keyframes_t120.png")
    unif_path = joinpath(out_root, "centre_uniform", "keyframes_t120.png")

    flux_title = @sprintf("centre_flux — matched t ≤ %.0f (%s; shared D^(1/4) ≤ %.3f)",
                          T120_MAX, flux_status, d_ref_shared^0.25)
    unif_title = @sprintf("centre_uniform — matched t ≤ %.0f (%s; shared D^(1/4) ≤ %.3f)",
                          T120_MAX, unif_status, d_ref_shared^0.25)

    write_keyframes_png(
        "centre_flux", flux_title, res_flux.layout, res_flux.net, res_flux.outline,
        select_fixed_time_keyframes(flux_le, T120_TIMES), d_ref_shared, flux_path,
    )
    write_keyframes_png(
        "centre_uniform", unif_title, res_unif.layout, res_unif.net, res_unif.outline,
        select_fixed_time_keyframes(unif_le, T120_TIMES), d_ref_shared, unif_path,
    )

    fb = filesize(flux_path)
    ub = filesize(unif_path)
    @printf("  t<=120 shared   | d_ref=%.3f (d_ref^(1/4)=%.3f) | centre_flux_reached_t120=%s (wall=%.1f)\n",
            d_ref_shared, d_ref_shared^0.25, string(flux_reached), res_flux.final_t)
    @printf("    %s (%d B, %.1f KB)\n", flux_path, fb, fb / 1024)
    @printf("    %s (%d B, %.1f KB)\n", unif_path, ub, ub / 1024)
    flush(stdout)
    return (flux_path = flux_path, unif_path = unif_path, d_ref_shared = d_ref_shared,
            flux_reached = flux_reached, unif_reached = unif_reached)
end

function main()
    cfg = parse_args(ARGS)
    t_all = time()
    println("FrontVein demo runner v2 (M15): seed=$(cfg.seed), frame_every=$(cfg.frame_every) tu, out=$(cfg.out_root)")

    res_cf = run_demo_case(
        "centre_flux",
        FrontVeinParams(seed = cfg.seed, mode = :flux, stop = :wall),
        layout_centre(), :full, cfg.frame_every, cfg.out_root;
        extra_times = T120_TIMES,
    )
    res_cu = run_demo_case(
        "centre_uniform",
        FrontVeinParams(seed = cfg.seed, mode = :uniform, stop = :wall),
        layout_centre(), :full, cfg.frame_every, cfg.out_root;
        extra_times = T120_TIMES,
    )
    res_co = run_demo_case(
        "corner_flux",
        FrontVeinParams(seed = cfg.seed, mode = :flux, stop = :far),
        layout_corner(), :quadrant, cfg.frame_every, cfg.out_root,
    )
    res_uc = run_demo_case(
        "ucorridor_flux",
        FrontVeinParams(seed = cfg.seed, mode = :flux, stop = :far),
        layout_ucorridor(), :full, cfg.frame_every, cfg.out_root;
        run_settle = true,
    )

    write_t120_comparison(res_cf, res_cu, cfg.out_root)

    @printf("Demo v2 complete: 4 cases (10 files) written in %.1f s.\n", time() - t_all)
end

main()
