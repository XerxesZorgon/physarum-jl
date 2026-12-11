using PhysarumSim, CSV, DataFrames, Statistics, Printf

println("=" ^ 60)
println("Targeted run: :forward_only, Cond B, n=218")
println("Question: does Snell signal strengthen vs n=2000?")
println("=" ^ 60)

# Load tuned params, override for this run
base  = load_params("results/tuned_params.json")
params = PhysarumParams(base;
    init_mode   = :forward_only,
    condition   = :B,
    n_agents    = 218,
    max_ticks   = 5000)

v1_eff, v2_eff = PhysarumSim.effective_speeds(params)
println("\nParams:")
println("  n_agents:       $(params.n_agents)")
println("  condition:      $(params.condition)")
println("  v1_eff/v2_eff:  $v1_eff / $v2_eff  (Zone1/Zone2 actual speeds)")
println("  decay_rate:     $(round(params.decay_rate, digits=4))")
println("  deposit_amount: $(round(params.deposit_amount, digits=4))")
println("  food_chemo:     $(round(params.food_chemo, digits=2))")

n_reps    = 50
base_seed = 100

println("\nRunning $n_reps replicates...")
t0 = time()
results = run_condition(params, collect(base_seed : base_seed + n_reps - 1))
println("Completed in $(round(time()-t0, digits=1))s")

# Save results
mkpath("results/forward_only_n218")
save_runs(Dict(:B => results), "results/forward_only_n218")

# ── Key metrics ────────────────────────────────────────────────────────────────
valid     = filter(r -> r.x_cross_early != -9999.0, results)
n_valid   = length(valid)
early_xs  = [r.x_cross_early for r in valid]
fc_ticks  = [r.first_contact_tick for r in valid]

println("\nResults (n=$n_valid/$n_reps valid):")
if n_valid > 0
    println("  mean first_contact_tick: $(round(mean(fc_ticks), digits=0))")
    println("  x_cross_early:")
    println("    mean   = $(round(mean(early_xs), digits=2))")
    println("    median = $(round(median(early_xs), digits=2))")
    pneg = count(x -> x < 0, early_xs) / n_valid
    println("    P(<0)  = $(round(pneg, digits=3))  (n=2000 baseline: 0.58, Snell target: >0.70)")
else
    println("  No valid results found.")
    pneg = 0.0
end

# ── Timecourse: P(B<0) at key ticks ───────────────────────────────────────────
println("\nTimecourse P(B<0) at key ticks:")
println("  (n=2000 baseline from prior run shown for comparison)")
println("  $(rpad("tick", 6))  $(rpad("mean", 8))  $(rpad("P(<0)", 7))  $(rpad("n",4))  n2000_P<0")
baselines = Dict(300=>0.39, 500=>0.55, 750=>0.58, 1000=>0.67,
                 1500=>0.57, 2000=>0.58, 3000=>0.46, 5000=>0.42)

all_tc = vcat([r.x_cross_history for r in results]...)

for target_tick in [300, 500, 750, 1000, 1500, 2000, 3000, 5000]
    xs = [x for (t,x) in all_tc
          if abs(t - target_tick) <= 75 && x != -9999.0]
    if !isempty(xs)
        m  = mean(xs)
        pn = count(x -> x < 0, xs) / length(xs)
        bl = get(baselines, target_tick, NaN)
        indicator = pn > bl + 0.05 ? " ↑" : pn < bl - 0.05 ? " ↓" : "  "
        @printf("  %-6d  %8.1f  %7.3f  %4d  %.2f%s\n",
                target_tick, m, pn, length(xs), bl, indicator)
    end
end

# ── Verdict ───────────────────────────────────────────────────────────────────
println("\nVerdict:")
if pneg >= 0.70
    println("  STRONGER SIGNAL: P(B<0)=$(round(pneg,digits=3)) ≥ 0.70")
    println("  Huygens wavefront mechanism confirmed in :forward_only at n=218")
elseif pneg >= 0.62
    println("  MARGINAL IMPROVEMENT: P(B<0)=$(round(pneg,digits=3)) (n=2000 was 0.58)")
    println("  Some improvement but not definitive; report as supporting evidence")
else
    println("  NO IMPROVEMENT: P(B<0)=$(round(pneg,digits=3)) ≈ n=2000 baseline")
    println("  :forward_only signal does not improve at n=218; v0.1.0 is the primary finding")
end
