# scripts/article_figures_2.jl
#
# Task 108: Publication-ready article figures 1 and 2 matching scripts/article_figures.jl:
#   1. fig_arena.{png,svg} — risk-experiment geometry schematic (side A, side B),
#      gold ticks at x* for ρ ∈ {1.5, 2, 3}, minimum-risk path + θ₁/θ₂ angle arcs for ρ = 2.
#   2. fig_speed_lobes.{png,svg} — Task 090 speed experiment (side A, seed 1, k = 2, r = 0.15,
#      no settle): 4 panels in one row (:flux at ~1/3, ~2/3, and arrival; :uniform at arrival).
#   3. Appends two lines to results/article_figures/README.md.
#
# Usage:
#   julia -t auto --project scripts/article_figures_2.jl

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein
using CairoMakie, JSON3, LinearAlgebra, Printf, Statistics

include(joinpath(@__DIR__, "frontvein_common.jl"))
include(joinpath(@__DIR__, "snell_common.jl"))

# ── Paths & shared constants (matching article_figures.jl & snell_front.jl) ──

const OUT_DIR               = resolve_project_path(joinpath("results", "article_figures"))
const README_PATH           = joinpath(OUT_DIR, "README.md")
const SNELL_FRONT_JSON_PATH = resolve_project_path(joinpath("results", "snell_front", "front.json"))

const SNELL_W_GRID          = 300
const SNELL_H_GRID          = 300
const SNELL_X0              = 80
const SNELL_DELTA           = 140
const SNELL_FILL1           = 308.0
const SNELL_INOCULUM        = (80.0, 50.0)
const SNELL_TARGET          = (220.0, 250.0)
const SNELL_BOUNDARY_Y      = 150.0

# Task 090 speed experiment constants (verbatim from snell_front.jl)
const SNELL_K               = 2.0
const SNELL_W               = 4.0
const SNELL_R               = FrontVeinParams().r  # 0.15
const SNELL_T_MAX           = 1500.0
const SNAPSHOT_INTERVAL     = 10.0

const TEST_RHOS             = (1.5, 2.0, 3.0)
const EXPECTED_XSTAR        = Dict{Tuple{Symbol,Float64},Float64}(
    (:A, 1.5) => 129.87,
    (:A, 2.0) => 118.18,
    (:A, 3.0) => 105.90,
    (:B, 1.5) => 170.13,
    (:B, 2.0) => 181.82,
    (:B, 3.0) => 194.10,
)
const XSTAR_ASSERT_TOL      = 0.01
const REPRO_TOL             = 1e-6

# ── Publication style constants (matching article_figures.jl, CVD-safe) ──────

const ARENA_TICKS           = [50, 100, 150, 200, 250]
const DRAW_MIN_REL_D        = 1e-3
const FALLBACK_DREF         = 1.0
const VEIN_CMAP             = :inferno
const THIN_VEIN_LINEWIDTH   = 1.8
const THICK_VEIN_LINEWIDTH  = 3.4
const THICK_VEIN_MIN_WIDTH  = 1.2
const TUBE_HALO_LINEWIDTH   = 6.4
const TUBE_HALO_COLOR       = RGBAf(0.337, 0.706, 0.914, 0.92)  # Okabe-Ito sky blue
const XCROSS_COLOR          = RGBf(0.337, 0.706, 0.914)          # Okabe-Ito sky blue
const BOUNDARY_LINEWIDTH    = 1.6
const BOUNDARY_COLOR_DARK   = RGBf(0.95, 0.95, 0.95)
const BOUNDARY_COLOR_LIGHT  = RGBf(0.25, 0.25, 0.25)
const XSTAR_TICK_COLOR      = RGBf(0.98, 0.82, 0.12)             # Gold
const XSTAR_TICK_HALF_H     = 10.0
const XSTAR_TICK_LINEWIDTH  = 3.0
const HAB_EMPTY_COLOR       = RGBf(0.13, 0.15, 0.19)
const BODY_COLOR            = RGBf(0.47, 0.50, 0.55)
const SLOW_TINT_COLOR       = RGBAf(0.38, 0.72, 0.98, 0.18)      # Subtle cool tint for slow half
const INOC_COLOR            = RGBf(1.00, 1.00, 1.00)
const TARGET_COLOR          = RGBf(0.98, 0.82, 0.12)
const INOC_MARKER_SIZE      = 9.5
const TARGET_MARKER_SIZE    = 13.5
const XCROSS_MARKER_SIZE    = 9.5

# Schematic-specific colors (light background, Okabe-Ito)
const SCHEM_DARK_BG         = RGBf(0.95, 0.96, 0.97)
const SCHEM_LIT_TINT        = RGBAf(0.98, 0.86, 0.40, 0.36)
const SCHEM_STRAIGHT_COLOR  = RGBf(0.45, 0.45, 0.45)
const SCHEM_PATH_COLOR      = RGBf(0.000, 0.447, 0.698)          # Okabe-Ito blue
const SCHEM_NORMAL_COLOR    = RGBf(0.35, 0.35, 0.35)
const SCHEM_ARC_COLOR       = RGBf(0.835, 0.369, 0.000)          # Okabe-Ito vermilion
const SCHEM_LEADER_COLOR    = RGBf(0.35, 0.35, 0.35)

# ── Deliverable 1: fig_arena ─────────────────────────────────────────────────

function draw_angle_arc!(
    ax::Axis, cx::Float64, cy::Float64, r::Float64,
    ang1::Float64, ang2::Float64;
    color = SCHEM_ARC_COLOR, linewidth::Float64 = 1.8, npts::Int = 48,
)
    ts = range(ang1, ang2; length = npts)
    xs = Float32[cx + r * cos(t) for t in ts]
    ys = Float32[cy + r * sin(t) for t in ts]
    lines!(ax, xs, ys; color = color, linewidth = linewidth)
end

function fmt_rho_label(ρ::Float64)::String
    return ρ == round(ρ) ? @sprintf("ρ = %d", round(Int, ρ)) : @sprintf("ρ = %.1f", ρ)
end

function draw_arena_schematic_panel!(ax::Axis, side::Symbol, xstars::Dict{Tuple{Symbol,Float64},Float64})
    W = Float64(SNELL_W_GRID)
    H = Float64(SNELL_H_GRID)
    yb = SNELL_BOUNDARY_Y
    ix, iy = SNELL_INOCULUM
    tx, ty = SNELL_TARGET

    # Arena background (dark half = pale cool gray; lit half = warm gold tint)
    poly!(ax, Rect2f(0.5f0, 0.5f0, Float32(W), Float32(H)); color = SCHEM_DARK_BG, strokewidth = 0)
    draw_lit_tint!(ax, SNELL_W_GRID, SNELL_H_GRID, yb, side, SCHEM_LIT_TINT)

    # Boundary y = 150 (dashed)
    hlines!(ax, [yb]; color = BOUNDARY_COLOR_LIGHT, linestyle = :dash, linewidth = BOUNDARY_LINEWIDTH)

    # Straight inoculum–food line (thin grey dotted)
    lines!(ax, Float32[ix, tx], Float32[iy, ty];
           color = SCHEM_STRAIGHT_COLOR, linestyle = :dot, linewidth = 1.6)

    # Minimum-risk path for ρ = 2 (solid blue) + boundary normal + θ₁, θ₂ arcs
    x2 = xstars[(side, 2.0)]
    normal_half = 56.0
    lines!(ax, Float32[x2, x2], Float32[yb - normal_half, yb + normal_half];
           color = SCHEM_NORMAL_COLOR, linestyle = :dashdot, linewidth = 1.2)
    lines!(ax, Float32[ix, x2, tx], Float32[iy, yb, ty];
           color = SCHEM_PATH_COLOR, linewidth = 2.6)

    # Angles to boundary normal at (x2, yb):
    # Lower segment goes toward inoculum (ix - x2 < 0, iy - yb = -100 < 0)
    # Upper segment goes toward food     (tx - x2 > 0, ty - yb = +100 > 0)
    θ1 = atan(x2 - ix, yb - iy)  # angle west of downward normal (-π/2)
    θ2 = atan(tx - x2, ty - yb)  # angle east of upward normal (+π/2)

    r1 = θ1 < 0.5 ? 30.0 : 32.0
    r2 = θ2 < 0.5 ? 30.0 : 32.0
    draw_angle_arc!(ax, x2, yb, r1, -0.5 * π - θ1, -0.5 * π)
    draw_angle_arc!(ax, x2, yb, r2,  0.5 * π - θ2,  0.5 * π)

    # Angle labels outside each arc along its bisector
    a1_mid = -0.5 * π - 0.5 * θ1
    a2_mid =  0.5 * π - 0.5 * θ2
    lbl_r1 = θ1 < 0.5 ? 41.0 : 45.0
    lbl_r2 = θ2 < 0.5 ? 41.0 : 45.0
    text!(ax, Float32(x2 + lbl_r1 * cos(a1_mid)), Float32(yb + lbl_r1 * sin(a1_mid));
          text = "θ₁", color = SCHEM_ARC_COLOR, fontsize = 13, font = :bold, align = (:center, :center))
    text!(ax, Float32(x2 + lbl_r2 * cos(a2_mid)), Float32(yb + lbl_r2 * sin(a2_mid));
          text = "θ₂", color = SCHEM_ARC_COLOR, fontsize = 13, font = :bold, align = (:center, :center))

    # Gold ticks at x* for ρ ∈ {1.5, 2, 3} (with dark outline for crisp contrast on light bg)
    for ρ in TEST_RHOS
        xs_val = xstars[(side, ρ)]
        lines!(ax, Float32[xs_val, xs_val], Float32[yb - XSTAR_TICK_HALF_H, yb + XSTAR_TICK_HALF_H];
               color = :black, linewidth = XSTAR_TICK_LINEWIDTH + 2.0)
        lines!(ax, Float32[xs_val, xs_val], Float32[yb - XSTAR_TICK_HALF_H, yb + XSTAR_TICK_HALF_H];
               color = XSTAR_TICK_COLOR, linewidth = XSTAR_TICK_LINEWIDTH)
    end

    # Non-overlapping labels with short leader lines for ρ = 1.5, 2, 3
    if side == :A
        label_specs = (
            (3.0, (66.0, 174.0),  (:right, :bottom), yb + XSTAR_TICK_HALF_H + 1.0),
            (2.0, (86.0, 210.0),  (:right, :bottom), yb + XSTAR_TICK_HALF_H + 1.0),
            (1.5, (172.0, 122.0), (:left,  :top),    yb - XSTAR_TICK_HALF_H - 1.0),
        )
    else
        label_specs = (
            (3.0, (234.0, 126.0), (:left,  :top),    yb - XSTAR_TICK_HALF_H - 1.0),
            (2.0, (214.0,  90.0), (:left,  :top),    yb - XSTAR_TICK_HALF_H - 1.0),
            (1.5, (128.0, 178.0), (:right, :bottom), yb + XSTAR_TICK_HALF_H + 1.0),
        )
    end
    for (ρ, pos, al, tip_y) in label_specs
        xs_val = xstars[(side, ρ)]
        lines!(ax, Float32[pos[1], xs_val], Float32[pos[2], tip_y];
               color = SCHEM_LEADER_COLOR, linewidth = 1.0)
        dx_pad = al[1] == :right ? -2.0 : 2.0
        text!(ax, Float32(pos[1] + dx_pad), Float32(pos[2]);
              text = fmt_rho_label(ρ), color = :black, fontsize = 12, font = :regular, align = al)
    end

    # Inoculum (circle) and food (star)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = INOC_MARKER_SIZE, target_size = TARGET_MARKER_SIZE)

    # Lit / Dark half labels in clear corners
    lit_y   = side == :A ? 14.0f0  : 286.0f0
    dark_y  = side == :A ? 286.0f0 : 14.0f0
    lit_va  = side == :A ? :bottom : :top
    dark_va = side == :A ? :top    : :bottom
    text!(ax, 12.0f0, lit_y;  text = "Lit",
          color = RGBf(0.45, 0.34, 0.05), fontsize = 13, font = :bold, align = (:left, lit_va))
    text!(ax, 12.0f0, dark_y; text = "Dark",
          color = RGBf(0.28, 0.32, 0.38), fontsize = 13, font = :bold, align = (:left, dark_va))

    xlims!(ax, 0.5, W + 0.5)
    ylims!(ax, 0.5, H + 0.5)
end

function generate_fig_arena()
    println("── [1/2] Building fig_arena schematic ──")
    xstars = Dict{Tuple{Symbol,Float64},Float64}()
    for S in (:A, :B), ρ in TEST_RHOS
        n1, n2 = (S == :A) ? (ρ, 1.0) : (1.0, ρ)
        xv = risk_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, n1, n2)
        exp_v = EXPECTED_XSTAR[(S, ρ)]
        err = abs(xv - exp_v)
        @printf("  x*(:%s, ρ=%.1f) = %.6f (expected %.2f, |diff| = %.4f)\n", String(S), ρ, xv, exp_v, err)
        @assert err <= XSTAR_ASSERT_TOL "x*(:$S, ρ=$ρ) = $xv differs from expected $exp_v by $err > $XSTAR_ASSERT_TOL"
        xstars[(S, ρ)] = xv
    end

    fig = Figure(size = (1020, 560), backgroundcolor = :white, fontsize = 13)

    ax1 = Axis(fig[1, 1];
               title = "Side A: lower half lit",
               titlesize = 14,
               xlabel = "x (cells)", ylabel = "y (cells)",
               xlabelsize = 13, ylabelsize = 13,
               xticklabelsize = 12, yticklabelsize = 12,
               xticks = ARENA_TICKS, yticks = ARENA_TICKS,
               aspect = DataAspect())
    draw_arena_schematic_panel!(ax1, :A, xstars)

    ax2 = Axis(fig[1, 2];
               title = "Side B: upper half lit",
               titlesize = 14,
               xlabel = "x (cells)", ylabel = "",
               xlabelsize = 13, ylabelsize = 13,
               xticklabelsize = 12, yticklabelsize = 12,
               yticklabelsvisible = false,
               xticks = ARENA_TICKS, yticks = ARENA_TICKS,
               aspect = DataAspect())
    draw_arena_schematic_panel!(ax2, :B, xstars)

    leg_handles = Any[
        MarkerElement(marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 10),
        MarkerElement(marker = :star5,  color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 13),
        LineElement(color = BOUNDARY_COLOR_LIGHT, linestyle = :dash, linewidth = 1.8),
        LineElement(color = SCHEM_STRAIGHT_COLOR, linestyle = :dot, linewidth = 1.8),
        LineElement(color = SCHEM_PATH_COLOR, linewidth = 2.6),
        LineElement(color = XSTAR_TICK_COLOR, linewidth = 3.2),
        PolyElement(color = SCHEM_LIT_TINT, strokecolor = :gray50, strokewidth = 0.8),
        PolyElement(color = SCHEM_DARK_BG, strokecolor = :gray50, strokewidth = 0.8),
    ]
    leg_labels = String[
        "Inoculum (80, 50)",
        "Food (220, 250)",
        "Boundary y = 150",
        "Straight line",
        "Min-risk path (ρ = 2)",
        "x* (min-risk crossing)",
        "Lit half",
        "Dark half",
    ]
    Legend(fig[2, 1:2], leg_handles, leg_labels;
           orientation = :horizontal, nbanks = 2, framevisible = false,
           labelsize = 12, colgap = 18, rowgap = 4, patchsize = (20, 12))

    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 10)

    png_path = joinpath(OUT_DIR, "fig_arena.png")
    svg_path = joinpath(OUT_DIR, "fig_arena.svg")
    save(png_path, fig; px_per_unit = 3)
    save(svg_path, fig)
    println("  Saved $(basename(png_path)) and $(basename(svg_path))")

    return xstars
end

# ── Deliverable 2: fig_speed_lobes ───────────────────────────────────────────

function find_stored_front_run(json_obj, seed::Int, mode::AbstractString, side::AbstractString)
    haskey(json_obj, "runs") || return nothing
    for r in json_obj["runs"]
        if Int(r["seed"]) == seed &&
           String(r["mode"]) == mode &&
           String(r["side"]) == side
            return r
        end
    end
    return nothing
end

function run_speed_front_with_snapshots(
    seed::Int, mode::Symbol, layout::FVLayout, fill_field::Matrix{Float64};
    capture_intermediate::Bool = false,
)
    t_wall0 = time()
    p = FrontVeinParams(
        W = SNELL_W_GRID, H = SNELL_H_GRID,
        seed = seed, mode = mode, fill = fill_field, r = SNELL_R,
        stop = :tmax, tmax = SNELL_T_MAX,
    )
    m = init_model(p, layout)

    inter_snaps = NamedTuple[]
    next_snap_t = Ref(SNAPSHOT_INTERVAL)

    gr = grow_to_target!(
        m, SNELL_TARGET;
        tmax = SNELL_T_MAX,
        on_step = ms -> begin
            if capture_intermediate && ms.t >= next_snap_t[] - TIME_MATCH_EPS
                push!(inter_snaps, (
                    t = ms.t,
                    snap = extract_vein_snapshot(ms, Int[]; min_rel_d = DRAW_MIN_REL_D),
                ))
                next_snap_t[] += SNAPSHOT_INTERVAL
            end
        end,
    )
    gr.arrived || error("Speed front run did not arrive (seed=$seed, mode=$mode)")

    t_arr = m.t
    active_target = nearest_active_reachable_node(m, SNELL_TARGET)
    lr = least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, active_target)
    vein_xy = path_coords(m.net, lr.nodes)
    x_cross = crossing_x(vein_xy, SNELL_BOUNDARY_Y)
    arr_snap = extract_vein_snapshot(m, lr.nodes; min_rel_d = DRAW_MIN_REL_D)

    return (
        t_arr = t_arr,
        x_cross = x_cross,
        net = m.net,
        arr_snap = arr_snap,
        inter_snaps = inter_snaps,
        elapsed_s = time() - t_wall0,
    )
end

function pick_closest_snapshot(inter_snaps::Vector{NamedTuple}, target_t::Float64)
    best = first(inter_snaps)
    best_d = abs(best.t - target_t)
    for s in inter_snaps
        d = abs(s.t - target_t)
        if d < best_d
            best = s
            best_d = d
        end
    end
    return best
end

function draw_speed_panel!(
    ax::Axis, layout::FVLayout, net::FVNetwork, snap, d_ref::Float64, x_F::Float64;
    is_arrival::Bool = false,
    x_cross::Float64 = NaN,
)
    W, H = size(layout.habitat)
    z = Float32[snap.body[i, j] ? 1.0f0 : 0.0f0 for i in 1:W, j in 1:H]
    image!(ax, (0.5, Float64(W) + 0.5), (0.5, Float64(H) + 0.5), z;
           colormap = [HAB_EMPTY_COLOR, BODY_COLOR],
           colorrange = (0.0f0, 1.0f0), interpolate = false)

    # Tint slow lower half (side A: y < 150)
    draw_lit_tint!(ax, W, H, SNELL_BOUNDARY_Y, :A, SLOW_TINT_COLOR)

    # Highlight inoculum -> food tube on arrival panels (halo under veins)
    if is_arrival && length(snap.path_nodes) >= 2
        draw_polyline_nodes!(ax, net, snap.path_nodes;
                             color = TUBE_HALO_COLOR, linewidth = TUBE_HALO_LINEWIDTH)
    end

    # Veins with width and colour proportional to D^(1/4)
    draw_vein_layers!(ax, net, snap, d_ref;
                      thin_lw = THIN_VEIN_LINEWIDTH,
                      thick_lw = THICK_VEIN_LINEWIDTH,
                      thick_min_lw = THICK_VEIN_MIN_WIDTH,
                      cmap = VEIN_CMAP)

    # Boundary y = 150 (dashed) and Fermat crossing x_F (gold tick with dark outline)
    hlines!(ax, [SNELL_BOUNDARY_Y]; color = BOUNDARY_COLOR_DARK, linestyle = :dash, linewidth = BOUNDARY_LINEWIDTH)
    lines!(ax, Float32[x_F, x_F],
           Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
           color = :black, linewidth = XSTAR_TICK_LINEWIDTH + 2.2)
    lines!(ax, Float32[x_F, x_F],
           Float32[SNELL_BOUNDARY_Y - XSTAR_TICK_HALF_H, SNELL_BOUNDARY_Y + XSTAR_TICK_HALF_H];
           color = XSTAR_TICK_COLOR, linewidth = XSTAR_TICK_LINEWIDTH)

    # Mark x_cross with a diamond on arrival panels
    if is_arrival && isfinite(x_cross)
        scatter!(ax, [Float32(x_cross)], [Float32(SNELL_BOUNDARY_Y)];
                 marker = :diamond, color = XCROSS_COLOR, strokecolor = :black,
                 strokewidth = 1.4, markersize = XCROSS_MARKER_SIZE)
    end

    # Inoculum (circle) and food (star)
    draw_endpoints!(ax, SNELL_INOCULUM, SNELL_TARGET;
                    inoc_color = INOC_COLOR, target_color = TARGET_COLOR,
                    inoc_size = INOC_MARKER_SIZE, target_size = TARGET_MARKER_SIZE)

    # Label slow lower half
    text!(ax, 10.0f0, 12.0f0; text = "Slow (½ speed)",
          color = RGBAf(0.88, 0.96, 1.00, 0.95), fontsize = 12, font = :bold, align = (:left, :bottom))

    xlims!(ax, 0.5, Float64(W) + 0.5)
    ylims!(ax, 0.5, Float64(H) + 0.5)
end

function generate_fig_speed_lobes()
    println("── [2/2] Running fig_speed_lobes simulations (Task 090, side A, seed 1, k=2, r=0.15) ──")
    seed = 1
    side = :A

    layout, fill_field = snell_layout(
        k = SNELL_K, w = SNELL_W, side = side,
        x0 = SNELL_X0, Δ = SNELL_DELTA, fill1 = SNELL_FILL1,
        W = SNELL_W_GRID, H = SNELL_H_GRID,
    )
    x_F = fermat_crossing(SNELL_INOCULUM, SNELL_TARGET, SNELL_BOUNDARY_Y, 0.5, 1.0)
    @printf("  Fermat crossing x_F (side A, v1=0.5, v2=1.0) = %.6f\n", x_F)
    @assert abs(x_F - 118.18) <= 0.01 "x_F = $x_F expected ~118.18"

    res_flux = run_speed_front_with_snapshots(seed, :flux, layout, fill_field; capture_intermediate = true)
    res_unif = run_speed_front_with_snapshots(seed, :uniform, layout, fill_field; capture_intermediate = false)

    # Reproduction check against results/snell_front/front.json
    front_json = JSON3.read(read(SNELL_FRONT_JSON_PATH, String))
    stored_flux = find_stored_front_run(front_json, seed, "flux", "A")
    stored_unif = find_stored_front_run(front_json, seed, "uniform", "A")
    @assert stored_flux !== nothing && stored_unif !== nothing "Expected seed-1 side-A runs in front.json"

    xc_flux_stored = Float64(stored_flux["meas"]["x_cross"])
    xc_unif_stored = Float64(stored_unif["meas"]["x_cross"])
    diff_flux = abs(res_flux.x_cross - xc_flux_stored)
    diff_unif = abs(res_unif.x_cross - xc_unif_stored)

    @printf("  Reproduction check (:flux, side A, seed 1, arrival t=%.1f):    stored = %.10f, rerun = %.10f, |diff| = %.3e\n",
            res_flux.t_arr, xc_flux_stored, res_flux.x_cross, diff_flux)
    @printf("  Reproduction check (:uniform, side A, seed 1, arrival t=%.1f): stored = %.10f, rerun = %.10f, |diff| = %.3e\n",
            res_unif.t_arr, xc_unif_stored, res_unif.x_cross, diff_unif)
    @assert diff_flux <= REPRO_TOL "Flux reproduction check failed: |diff| = $diff_flux > $REPRO_TOL"
    @assert diff_unif <= REPRO_TOL "Uniform reproduction check failed: |diff| = $diff_unif > $REPRO_TOL"

    # Select ~1/3 and ~2/3 snapshots for :flux
    s_third    = pick_closest_snapshot(res_flux.inter_snaps, res_flux.t_arr / 3.0)
    s_twothird = pick_closest_snapshot(res_flux.inter_snaps, 2.0 * res_flux.t_arr / 3.0)
    @printf("  Panel times: flux 1/3 = %.1f tu, flux 2/3 = %.1f tu, flux arrival = %.1f tu, uniform arrival = %.1f tu\n",
            s_third.t, s_twothird.t, res_flux.t_arr, res_unif.t_arr)

    # Shared D^(1/4) scale across all four panels
    d_ref = max(FALLBACK_DREF, s_third.snap.d_max, s_twothird.snap.d_max,
                res_flux.arr_snap.d_max, res_unif.arr_snap.d_max)

    panel_specs = (
        (title = @sprintf("Flux-driven front, t = %d", round(Int, s_third.t)),
         net = res_flux.net, snap = s_third.snap, is_arrival = false, x_cross = NaN),
        (title = @sprintf("Flux-driven front, t = %d", round(Int, s_twothird.t)),
         net = res_flux.net, snap = s_twothird.snap, is_arrival = false, x_cross = NaN),
        (title = @sprintf("Flux-driven front, arrival (t = %d)", round(Int, res_flux.t_arr)),
         net = res_flux.net, snap = res_flux.arr_snap, is_arrival = true, x_cross = res_flux.x_cross),
        (title = @sprintf("Uniform front, arrival (t = %d)", round(Int, res_unif.t_arr)),
         net = res_unif.net, snap = res_unif.arr_snap, is_arrival = true, x_cross = res_unif.x_cross),
    )

    fig = Figure(size = (1520, 470), backgroundcolor = :white, fontsize = 13)

    for (col, ps) in enumerate(panel_specs)
        ax = Axis(fig[1, col];
                  title = ps.title,
                  titlesize = 13,
                  xlabel = "x (cells)",
                  ylabel = col == 1 ? "y (cells)" : "",
                  xlabelsize = 13, ylabelsize = 13,
                  xticklabelsize = 12, yticklabelsize = 12,
                  yticklabelsvisible = (col == 1),
                  xticks = ARENA_TICKS, yticks = ARENA_TICKS,
                  aspect = DataAspect(),
                  backgroundcolor = HAB_EMPTY_COLOR)
        draw_speed_panel!(ax, layout, ps.net, ps.snap, d_ref, x_F;
                          is_arrival = ps.is_arrival, x_cross = ps.x_cross)
    end

    Colorbar(fig[1, 5];
             colormap = VEIN_CMAP,
             limits = (0.0, d_ref^VEIN_RAD_EXPONENT),
             label = "Vein scale D^(1/4)",
             labelsize = 13, ticklabelsize = 12, width = 18)

    leg_handles = Any[
        MarkerElement(marker = :circle, color = INOC_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 10),
        MarkerElement(marker = :star5,  color = TARGET_COLOR, strokecolor = :black, strokewidth = 1.0, markersize = 13),
        LineElement(color = RGBf(0.35, 0.35, 0.35), linestyle = :dash, linewidth = 1.8),
        LineElement(color = XSTAR_TICK_COLOR, linewidth = 3.2),
        MarkerElement(marker = :diamond, color = XCROSS_COLOR, strokecolor = :black, strokewidth = 1.2, markersize = 10),
        LineElement(color = TUBE_HALO_COLOR, linewidth = 5.0),
        PolyElement(color = BODY_COLOR, strokecolor = :gray40, strokewidth = 0.8),
        PolyElement(color = RGBf(0.28, 0.42, 0.56), strokecolor = :gray40, strokewidth = 0.8),
    ]
    leg_labels = String[
        "Inoculum",
        "Food",
        "Boundary y = 150",
        "x_F = 118.2 (Fermat)",
        "x_cross (tube)",
        "Main tube (arrival)",
        "Active body",
        "Slow half (½ speed)",
    ]
    Legend(fig[2, 1:5], leg_handles, leg_labels;
           orientation = :horizontal, nbanks = 1, framevisible = false,
           labelsize = 12, colgap = 16, patchsize = (18, 12))

    colgap!(fig.layout, 12)
    rowgap!(fig.layout, 10)

    png_path = joinpath(OUT_DIR, "fig_speed_lobes.png")
    svg_path = joinpath(OUT_DIR, "fig_speed_lobes.svg")
    save(png_path, fig; px_per_unit = 3)
    save(svg_path, fig)
    println("  Saved $(basename(png_path)) and $(basename(svg_path))")

    return (
        x_F = x_F,
        times = (flux_1_3 = s_third.t, flux_2_3 = s_twothird.t,
                 flux_arr = res_flux.t_arr, unif_arr = res_unif.t_arr),
        flux = (stored = xc_flux_stored, rerun = res_flux.x_cross, diff = diff_flux),
        unif = (stored = xc_unif_stored, rerun = res_unif.x_cross, diff = diff_unif),
    )
end

# ── Append two lines to results/article_figures/README.md ────────────────────

function append_readme_lines()
    line1 = "- `fig_arena.{png,svg}`: Risk-experiment geometry schematic (no simulation); sides A & B; ρ ∈ {1.5, 2.0, 3.0}; minimum-risk path and angles θ₁, θ₂ shown for ρ = 2.0; computed via `FrontVein.risk_crossing` (300 dpi PNG `px_per_unit = 3` and SVG)."
    line2 = "- `fig_speed_lobes.{png,svg}`: Task 090 speed-experiment lobes (`:flux` at t = 120, 240, arrival 361 tu; `:uniform` at arrival 361 tu); seed 1; side A (slow lower half, k = 2); r = 0.15; no settle; source `results/snell_front/front.json` (300 dpi PNG `px_per_unit = 3` and SVG)."

    existing = isfile(README_PATH) ? read(README_PATH, String) : ""
    to_add = String[]
    occursin("`fig_arena.{png,svg}`", existing) || push!(to_add, line1)
    occursin("`fig_speed_lobes.{png,svg}`", existing) || push!(to_add, line2)
    if !isempty(to_add)
        open(README_PATH, "a") do io
            !isempty(existing) && !endswith(existing, "\n") && println(io)
            for ln in to_add
                println(io, ln)
            end
        end
        println("  Appended $(length(to_add)) lines to README.md")
    else
        println("  README.md already contains fig_arena and fig_speed_lobes entries")
    end
end

# ── Main ─────────────────────────────────────────────────────────────────────

function main()
    t0 = time()
    mkpath(OUT_DIR)

    xstars = generate_fig_arena()
    lobes  = generate_fig_speed_lobes()
    append_readme_lines()

    elapsed = time() - t0
    println("\n══ Summary Report (Task 108) ══")
    @printf("Runtime: %.2f s\n", elapsed)
    println("Six x* values:")
    for S in (:A, :B), ρ in TEST_RHOS
        @printf("  side :%s, ρ = %.1f -> x* = %.6f\n", String(S), ρ, xstars[(S, ρ)])
    end
    @printf("Panel times: flux ~1/3 = %.1f tu (t=%d), flux ~2/3 = %.1f tu (t=%d), flux arrival = %.1f tu (t=%d), uniform arrival = %.1f tu (t=%d)\n",
            lobes.times.flux_1_3, round(Int, lobes.times.flux_1_3),
            lobes.times.flux_2_3, round(Int, lobes.times.flux_2_3),
            lobes.times.flux_arr, round(Int, lobes.times.flux_arr),
            lobes.times.unif_arr, round(Int, lobes.times.unif_arr))
    @printf("Repro :flux    (side A, seed 1, arrival): stored = %.10f  rerun = %.10f  |diff| = %.3e\n",
            lobes.flux.stored, lobes.flux.rerun, lobes.flux.diff)
    @printf("Repro :uniform (side A, seed 1, arrival): stored = %.10f  rerun = %.10f  |diff| = %.3e\n",
            lobes.unif.stored, lobes.unif.rerun, lobes.unif.diff)
end

main()
