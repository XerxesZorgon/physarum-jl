using PhysarumSim, Statistics

println("=" ^ 60)
println("physarum-jl v0.2.0 — Monte Carlo: :forward_only")
println("=" ^ 60)

# Load v0.1.0 tuned params, override for :forward_only
base = load_params("results/tuned_params.json")
params = PhysarumParams(base;
    init_mode = :forward_only,
    n_agents  = 2000,          # pilot showed 400 insufficient for stable wavefront
    max_ticks = 5000)

n_reps    = 50
base_seed = 100

println("\nParams:")
println("  init_mode:      $(params.init_mode)")
println("  n_agents:       $(params.n_agents)")
println("  decay_rate:     $(round(params.decay_rate, digits=4))")
println("  deposit_amount: $(round(params.deposit_amount, digits=4))")
println("  food_chemo:     $(round(params.food_chemo, digits=2))")

println("\nRunning $n_reps replicates × 3 conditions...")
t0 = time()
results_fo = monte_carlo(params, n_reps, base_seed)
println("Completed in $(round(time()-t0, digits=1))s")

# Save to subdirectory — do NOT overwrite results/runs_*.csv (v0.1.0 output)
mkpath("results/forward_only")
save_runs(results_fo, "results/forward_only")

# Primary metric: x_cross_at_first_contact
println("\n:forward_only results (primary: x_cross_at_first_contact):")
for cond in [:A, :B, :C]
    rs = results_fo[cond]
    valid = filter(r -> r.x_cross_at_first_contact != -9999.0, rs)
    vals = [r.x_cross_at_first_contact for r in valid]
    m  = isempty(vals) ? NaN : mean(vals)
    sd = isempty(vals) ? NaN : std(vals)
    println("  Cond $cond: n=$(length(valid))/$n_reps valid, " *
            "mean=$(round(m,digits=2)), sd=$(round(sd,digits=2))")
end

# Success criteria
valid_a = filter(r -> r.x_cross_at_first_contact != -9999.0, results_fo[:A])
valid_b = filter(r -> r.x_cross_at_first_contact != -9999.0, results_fo[:B])
valid_c = filter(r -> r.x_cross_at_first_contact != -9999.0, results_fo[:C])

mean_a = isempty(valid_a) ? NaN : mean(r.x_cross_at_first_contact for r in valid_a)
mean_b = isempty(valid_b) ? NaN : mean(r.x_cross_at_first_contact for r in valid_b)
mean_c = isempty(valid_c) ? NaN : mean(r.x_cross_at_first_contact for r in valid_c)

println("\nSuccess criteria (:forward_only):")
sc_fo1 = !isnan(mean_a) && !isnan(mean_b) && !isnan(mean_c) && (mean_a > mean_c > mean_b)
println("  SC-FO-1 ordering (A > C > B): $(sc_fo1 ? "PASS" : "FAIL")")
println("    mean_A=$(round(mean_a,digits=2))  mean_C=$(round(mean_c,digits=2))  mean_B=$(round(mean_b,digits=2))")
sc_fo2 = !isnan(mean_a) && !isnan(mean_b) && (abs(mean_a - 40.37) < 15.0 && abs(mean_b + 40.37) < 15.0)
println("  SC-FO-2 Snell agreement (<15): $(sc_fo2 ? "PASS" : "FAIL")")
println("    |mean_A - 40.37| = $(round(abs(mean_a-40.37),digits=2))")
println("    |mean_B + 40.37| = $(round(abs(mean_b+40.37),digits=2))")
sc_fo3 = !isnan(mean_a) && !isnan(mean_b) && (abs(mean_a + mean_b) < 10.0)
println("  SC-FO-3 symmetry (|A+B| < 10): $(sc_fo3 ? "PASS" : "FAIL")")
println("    |mean_A + mean_B| = $(round(abs(mean_a+mean_b),digits=2))")

println("\nSaved to results/forward_only/")

println("\n" * "=" ^ 60)
println("physarum-jl v0.2.0 — Monte Carlo: :uniform")
println("=" ^ 60)

# Density sweep: run at three densities, report all, use 0.10 for SC check
for density in [0.05, 0.10, 0.15]
    params_uni = PhysarumParams(base;
        init_mode     = :uniform,
        agent_density = density,
        max_ticks     = 5000)

    println("\n--- agent_density = $density ---")
    t0 = time()
    results_uni = monte_carlo(params_uni, n_reps, base_seed)
    println("Completed in $(round(time()-t0, digits=1))s")

    # Save each density to its own subdirectory
    dir = "results/uniform_$(round(Int, density*100))pct"
    mkpath(dir)
    save_runs(results_uni, dir)

    # Primary metric: x_cross_final (flux-weighted centroid)
    println(":uniform (density=$density) results (primary: x_cross_final):")
    for cond in [:A, :B, :C]
        rs = results_uni[cond]
        valid = filter(r -> r.x_cross_final != -9999.0, rs)
        vals = [r.x_cross_final for r in valid]
        m  = isempty(vals) ? NaN : mean(vals)
        sd = isempty(vals) ? NaN : std(vals)
        println("  Cond $cond: n=$(length(valid))/$n_reps valid, " *
                "mean=$(round(m,digits=2)), sd=$(round(sd,digits=2))")
    end
end

# Evaluate SC-U-* on density=0.10 results (canonical)
println("\nSuccess criteria (:uniform, density=0.10):")
canonical_dir = "results/uniform_10pct"

using CSV, DataFrames
function load_xcross_final(dir, cond)
    path = "$dir/runs_$(lowercase(string(cond))).csv"
    !isfile(path) && return Float64[]
    df = CSV.read(path, DataFrame)
    filter(x -> x != -9999.0, df.x_cross_final)
end

vals_a = load_xcross_final(canonical_dir, :A)
vals_b = load_xcross_final(canonical_dir, :B)
vals_c = load_xcross_final(canonical_dir, :C)
mean_ua = isempty(vals_a) ? NaN : mean(vals_a)
mean_ub = isempty(vals_b) ? NaN : mean(vals_b)
mean_uc = isempty(vals_c) ? NaN : mean(vals_c)

println("\nFinal results for SC evaluation:")
println("  mean_A = $(round(mean_ua, digits=2))")
println("  mean_B = $(round(mean_ub, digits=2))")
println("  mean_C = $(round(mean_uc, digits=2))")

sc_u1 = !isnan(mean_ua) && !isnan(mean_ub) && !isnan(mean_uc) && (mean_ua > mean_uc > mean_ub)
println("  SC-U-1 ordering (A > C > B): $(sc_u1 ? "PASS" : "FAIL")")
sc_u2 = !isnan(mean_ua) && !isnan(mean_ub) && (abs(mean_ua - 40.37) < 15.0 && abs(mean_ub + 40.37) < 15.0)
println("  SC-U-2 Snell agreement (<15): $(sc_u2 ? "PASS" : "FAIL")")
sc_u3 = !isnan(mean_ua) && !isnan(mean_ub) && (abs(mean_ua + mean_ub) < 10.0)
println("  SC-U-3 symmetry (|A+B| < 10): $(sc_u3 ? "PASS" : "FAIL")")

println("\nSaved to results/uniform_05pct/, uniform_10pct/, uniform_15pct/")
