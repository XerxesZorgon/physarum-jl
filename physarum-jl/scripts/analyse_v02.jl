using PhysarumSim, CSV, DataFrames, Statistics, Agents

println("=" ^ 60)
println("physarum-jl v0.2.0 — Analysis and Visualisation")
println("PWD: ", pwd())
println("=" ^ 60)

# ── Load tuned parameters ─────────────────────────────────────────────────────
println("\nLoading parameters...")
params = load_params("results/tuned_params.json")

function load_results_from_csv_v02(dir, cond, mode, density)
    path = joinpath(dir, "runs_$(lowercase(string(cond))).csv")
    if !isfile(path)
        return RunResult[]
    end
    df = CSV.read(path, DataFrame)
    map(eachrow(df)) do row
        # Reconstruct params from CSV row, overriding mode/density
        p = PhysarumParams(params;
            condition      = Symbol(row.condition),
            v1             = row.v1,
            v2             = row.v2,
            decay_rate     = row.decay_rate,
            deposit_amount = row.deposit_amount,
            food_chemo     = row.food_chemo,
            n_agents       = row.n_agents,
            init_mode      = mode,
            agent_density  = density)
        
        RunResult(
            row.run_id, Symbol(row.condition), row.seed, p,
            row.first_contact_tick,
            row.x_cross_final,
            row.x_cross_at_first_contact,
            row.x_cross_early,
            row.q_prune,
            row.total_ticks,
            Tuple{Int,Float64}[]
        )
    end |> collect
end

function analyse_mode(dir, mode_name, mode, density)
    println("\nProcessing $mode_name in $dir...")
    results = Dict(cond => load_results_from_csv_v02(dir, cond, mode, density)
                   for cond in [:A, :B, :C])
    
    n_a = length(results[:A])
    n_b = length(results[:B])
    n_c = length(results[:C])
    println("  Loaded: A=$n_a B=$n_b C=$n_c replicates")

    if n_a + n_b + n_c == 0
        println("  No data found. Skipping.")
        return
    end

    # Report
    report = run_statistics(results, params)
    report_path = joinpath(dir, "stats_report.txt")
    save_report(report, report_path)
    println("  Saved report: $report_path")

    # Figures
    fig_dir = joinpath("figures", "v02", mode_name)
    mkpath(fig_dir)
    
    # Define local params for plotting functions (to get correct mode in title)
    mode_params = PhysarumParams(params; init_mode=mode, agent_density=density)

    # For :forward_only, plot_xcross_distribution should use x_cross_at_first_contact
    if mode == :forward_only
        results_to_plot = Dict(cond => [
            RunResult(r.run_id, r.condition, r.seed, r.params, r.first_contact_tick,
                      r.x_cross_at_first_contact, r.x_cross_at_first_contact, 
                      r.x_cross_early, r.q_prune, r.total_ticks, r.x_cross_history)
            for r in results[cond]
        ] for cond in [:A, :B, :C])
        metric_name = "x_cross_at_first_contact"
    else
        results_to_plot = results
        metric_name = "x_cross_final (centroid)"
    end

    dist_path = joinpath(fig_dir, "xcross_distribution.png")
    plot_xcross_distribution(results_to_plot, mode_params, dist_path)
    println("  Saved: $dist_path (Metric: $metric_name)")

    comp_path = joinpath(fig_dir, "snells_law_comparison.png")
    plot_snells_comparison(results_to_plot, mode_params, comp_path)
    println("  Saved: $comp_path")
end

# 1. Forward Only
analyse_mode("results/forward_only", "forward_only", :forward_only, 0.10)

# 2. Uniform Sweeps
analyse_mode("results/uniform_5pct",  "uniform_05pct", :uniform, 0.05)
analyse_mode("results/uniform_10pct", "uniform_10pct", :uniform, 0.10)
analyse_mode("results/uniform_15pct", "uniform_15pct", :uniform, 0.15)

println("\n" * "=" ^ 60)
println("Analysis complete.")
println("=" ^ 60)
