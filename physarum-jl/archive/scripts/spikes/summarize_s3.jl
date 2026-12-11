# scripts/spikes/summarize_s3.jl
#
# Aggregate Spike S3b seed-sweep results from figures/spikes/S3b/<mode>_<inoc>/seed_<k>/summary.json
# and tile rstar.png frames into 2x4 grid PNGs.
#
# Usage:
#   julia --project scripts/spikes/summarize_s3.jl [--out DIR]

include(joinpath(@__DIR__, "..", "cli_common.jl"))
using CairoMakie, CSV, JSON3, Statistics

const DEFAULT_S3B_DIR = joinpath("figures", "spikes", "S3b")
const MODES           = ("flux", "uniform")
const INOCS           = ("centre", "corner")
const SEEDS           = 1:8
const GRID_ROWS       = 2
const GRID_COLS       = 4
const PANEL_W         = 420
const PANEL_H         = 440
const TITLE_PAD       = 60
const SUPERTITLE_SZ   = 22

function print_usage()
    println("Usage: julia --project scripts/spikes/summarize_s3.jl [--out DIR]")
    println("  --out DIR  Root directory of S3b outputs (default: $DEFAULT_S3B_DIR)")
end

function parse_args(args::Vector{String})
    out_arg = DEFAULT_S3B_DIR
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--out"
            out_arg = require_flag_val(args, i, "--out", print_usage)
            i += 2
        else
            cli_error("unknown argument '$arg'.", print_usage)
        end
    end
    return (out_root = resolve_project_path(out_arg),)
end

to_float(x)::Float64 = x === nothing ? NaN : Float64(x)
to_int_or_missing(x)::Union{Int,Missing} = x === nothing ? missing : Int(x)

function fmt_fixed(x::Real, digits::Int)::String
    isfinite(x) || return "NaN"
    scale = 10^digits
    scaled = round(Int, Float64(x) * scale)
    sign_str = scaled < 0 ? "-" : ""
    whole, frac = divrem(abs(scaled), scale)
    digits == 0 && return "$(sign_str)$(whole)"
    return "$(sign_str)$(whole).$(lpad(frac, digits, '0'))"
end

function mean_sd_str(vals::Vector{Float64}, digits::Int)::String
    good = filter(isfinite, vals)
    isempty(good) && return "NaN ± NaN"
    m = mean(good)
    s = length(good) > 1 ? std(good; corrected = true) : 0.0
    return "$(fmt_fixed(m, digits)) ± $(fmt_fixed(s, digits))"
end

function tile_rstar_grid(root::AbstractString, mode::AbstractString, inoc::AbstractString, r_star::Float64)
    fig = Figure(size = (GRID_COLS * PANEL_W, GRID_ROWS * PANEL_H + TITLE_PAD))
    Label(
        fig[0, 1:GRID_COLS],
        "S3b $(mode) / $(inoc) — R* = $(fmt_fixed(r_star, 0)) cells (seeds 1–8)";
        fontsize = SUPERTITLE_SZ, font = :bold,
    )

    for (idx, seed) in enumerate(SEEDS)
        row = div(idx - 1, GRID_COLS) + 1
        col = mod1(idx, GRID_COLS)
        img_path = joinpath(root, "$(mode)_$(inoc)", "seed_$(seed)", "rstar.png")
        isfile(img_path) || error("Missing rstar.png: $img_path")
        fileio = isdefined(CairoMakie, :FileIO) ? CairoMakie.FileIO : CairoMakie.Makie.FileIO
        img = fileio.load(img_path)
        ax = Axis(fig[row, col]; aspect = DataAspect())
        hidedecorations!(ax)
        hidespines!(ax)
        image!(ax, rotr90(img))
    end

    colgap!(fig.layout, 4)
    rowgap!(fig.layout, 4)
    out_path = joinpath(root, "grid_$(mode)_$(inoc).png")
    save(out_path, fig)
    return out_path
end

function main()
    cfg = parse_args(ARGS)
    root = cfg.out_root

    rows = NamedTuple[]
    for mode in MODES, inoc in INOCS, seed in SEEDS
        json_path = joinpath(root, "$(mode)_$(inoc)", "seed_$(seed)", "summary.json")
        isfile(json_path) || error("Missing summary.json: $json_path")
        d = JSON3.read(read(json_path, String))
        push!(rows, (
            mode                = String(d.mode),
            inoc                = String(d.inoc),
            seed                = Int(d.seed),
            stop_mode           = String(d.stop_mode),
            stop_reason         = String(d.stop_reason),
            final_t             = to_float(d.final_t),
            final_area          = Int(d.final_area),
            final_r_mean        = to_float(d.final_r_mean),
            r_star              = to_float(d.r_star),
            r_star_reached      = Bool(d.r_star_reached),
            r_star_t            = to_float(d.r_star_t),
            r_star_area         = to_int_or_missing(d.r_star_area),
            r_star_r_mean       = to_float(d.r_star_r_mean),
            r_star_r_std        = to_float(d.r_star_r_std),
            r_star_lobe_count   = to_float(d.r_star_lobe_count),
            r_star_top_mode_n   = to_int_or_missing(d.r_star_top_mode_n),
            r_star_top_mode_amp = to_float(d.r_star_top_mode_amp),
            r_star_flux_conc    = to_float(d.r_star_flux_conc),
            r_star_n_veins      = to_float(d.r_star_n_veins),
            r_star_cycle_rank   = to_float(d.r_star_cycle_rank),
            r_star_holes        = to_float(d.r_star_holes),
            fallbacks           = Int(d.fallbacks),
            max_mb_err          = to_float(d.max_mb_err),
            max_res             = to_float(d.max_res),
            wall_s              = to_float(d.wall_s),
        ))
    end

    csv_path = joinpath(root, "summary.csv")
    cols = (
        mode                = String[r.mode for r in rows],
        inoc                = String[r.inoc for r in rows],
        seed                = Int[r.seed for r in rows],
        stop_mode           = String[r.stop_mode for r in rows],
        stop_reason         = String[r.stop_reason for r in rows],
        final_t             = Float64[r.final_t for r in rows],
        final_area          = Int[r.final_area for r in rows],
        final_r_mean        = Float64[r.final_r_mean for r in rows],
        r_star              = Float64[r.r_star for r in rows],
        r_star_reached      = Bool[r.r_star_reached for r in rows],
        r_star_t            = Float64[r.r_star_t for r in rows],
        r_star_area         = Union{Int,Missing}[r.r_star_area for r in rows],
        r_star_r_mean       = Float64[r.r_star_r_mean for r in rows],
        r_star_r_std        = Float64[r.r_star_r_std for r in rows],
        r_star_lobe_count   = Float64[r.r_star_lobe_count for r in rows],
        r_star_top_mode_n   = Union{Int,Missing}[r.r_star_top_mode_n for r in rows],
        r_star_top_mode_amp = Float64[r.r_star_top_mode_amp for r in rows],
        r_star_flux_conc    = Float64[r.r_star_flux_conc for r in rows],
        r_star_n_veins      = Float64[r.r_star_n_veins for r in rows],
        r_star_cycle_rank   = Float64[r.r_star_cycle_rank for r in rows],
        r_star_holes        = Float64[r.r_star_holes for r in rows],
        fallbacks           = Int[r.fallbacks for r in rows],
        max_mb_err          = Float64[r.max_mb_err for r in rows],
        max_res             = Float64[r.max_res for r in rows],
        wall_s              = Float64[r.wall_s for r in rows],
    )
    CSV.write(csv_path, cols)

    table_lines = String[]
    push!(table_lines, "Spike S3b summary at R* (mean ± sd across seeds 1..8)")
    push!(table_lines, "R* = 100 cells (centre), 150 cells (corner)")
    push!(table_lines, "=" ^ 112)
    push!(table_lines, rpad("group", 18) * rpad("reached", 9) * rpad("r_std", 17) * rpad("lobe_count", 16) * rpad("flux_conc", 17) * rpad("n_veins(D>1)", 17) * "final_t")
    push!(table_lines, "-" ^ 112)

    for mode in MODES, inoc in INOCS
        grp = filter(r -> r.mode == mode && r.inoc == inoc, rows)
        n_ok = count(r -> r.r_star_reached, grp)
        r_star = grp[1].r_star
        line = rpad("$(mode)_$(inoc)", 18) *
               rpad("$(n_ok)/$(length(grp))", 9) *
               rpad(mean_sd_str(Float64[r.r_star_r_std for r in grp], 2), 17) *
               rpad(mean_sd_str(Float64[r.r_star_lobe_count for r in grp], 2), 16) *
               rpad(mean_sd_str(Float64[r.r_star_flux_conc for r in grp], 4), 17) *
               rpad(mean_sd_str(Float64[r.r_star_n_veins for r in grp], 2), 17) *
               mean_sd_str(Float64[r.final_t for r in grp], 1)
        push!(table_lines, line)
        tile_rstar_grid(root, mode, inoc, r_star)
    end
    push!(table_lines, "=" ^ 112)

    table_path = joinpath(root, "summary_table.txt")
    open(table_path, "w") do io
        for ln in table_lines
            println(io, ln)
        end
    end

    for ln in table_lines
        println(ln)
    end
    println("Wrote: $csv_path, $table_path, and 4 grid PNGs.")
end

main()
