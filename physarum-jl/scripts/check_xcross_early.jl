"""
check_xcross_early.jl
Reads existing forward_only Monte Carlo CSVs and evaluates whether
x_cross_early shows Snell's Law ordering (A > C > B), even if
x_cross_at_first_contact does not.

Run from physarum-jl project root:
  julia --startup-file=no --project=. scripts/check_xcross_early.jl
"""

using CSV, DataFrames, Statistics, Printf

dir   = "results/forward_only"
conds = [:A, :B, :C]
pred  = Dict(:A => +40.37, :B => -40.37, :C => 0.0)
files = Dict(c => joinpath(dir, "runs_$(lowercase(string(c))).csv") for c in conds)

# ── Load data ─────────────────────────────────────────────────────────────────
println("=" ^ 65)
println("Checking x_cross_early in :forward_only results")
println("=" ^ 65)

for (c, f) in files
    isfile(f) || error("Missing: $f")
end

dfs = Dict(c => CSV.read(files[c], DataFrame) for c in conds)

# Show column names once
println("\nColumns in runs_a.csv:")
println("  ", join(names(dfs[:A]), ", "))

# ── Which x_cross columns exist? ──────────────────────────────────────────────
cols_of_interest = [:x_cross_final, :x_cross_at_first_contact, :x_cross_early]
available = filter(c -> c ∈ Symbol.(names(dfs[:A])), cols_of_interest)
println("\nAvailable x_cross columns: ", available)

# ── Analysis per available metric ─────────────────────────────────────────────
for col in available
    println("\n$(repeat("─", 65))")
    println("Metric: $col")
    println(repeat("─", 65))

    means   = Dict{Symbol, Float64}()
    medians = Dict{Symbol, Float64}()
    n_valid = Dict{Symbol, Int}()
    pct_neg = Dict{Symbol, Float64}()
    pct_pos = Dict{Symbol, Float64}()

    for c in conds
        vals = filter(!isnan, filter(x -> x != -9999.0, dfs[c][!, col]))
        n    = length(vals)
        m    = isempty(vals) ? NaN : mean(vals)
        med  = isempty(vals) ? NaN : median(vals)
        pn   = isempty(vals) ? NaN : count(x -> x < 0.0, vals) / n
        pp   = isempty(vals) ? NaN : count(x -> x > 0.0, vals) / n

        means[c]   = m
        medians[c] = med
        n_valid[c] = n
        pct_neg[c] = pn
        pct_pos[c] = pp

        @printf("  Cond %s: n=%2d  mean=%7.2f  median=%7.2f  P(<0)=%.2f  P(>0)=%.2f  pred=%+.2f\n",
                string(c), n, m, med, pn, pp, pred[c])
    end

    # Revised success criteria (SC-FO-R1/R2 from Round 4)
    println()

    # SC-FO-R1: directional dominance
    sc_r1_b = pct_neg[:B] > 0.60
    sc_r1_a = pct_pos[:A] > 0.60
    println("  SC-FO-R1a P(x_A > 0) > 0.60: $(sc_r1_a ? "PASS ✓" : "FAIL ✗")  [$(round(pct_pos[:A], digits=2))]")
    println("  SC-FO-R1b P(x_B < 0) > 0.60: $(sc_r1_b ? "PASS ✓" : "FAIL ✗")  [$(round(pct_neg[:B], digits=2))]")

    # SC-FO-R2: median ordering
    sc_r2 = medians[:A] > medians[:C] > medians[:B]
    println("  SC-FO-R2  median A > C > B:   $(sc_r2 ? "PASS ✓" : "FAIL ✗")  " *
            "[A=$(round(medians[:A],digits=1)), C=$(round(medians[:C],digits=1)), B=$(round(medians[:B],digits=1))]")

    # Original SC-FO-1: mean ordering
    sc_fo1 = means[:A] > means[:C] > means[:B]
    println("  SC-FO-1   mean  A > C > B:    $(sc_fo1 ? "PASS ✓" : "FAIL ✗")  " *
            "[A=$(round(means[:A],digits=1)), C=$(round(means[:C],digits=1)), B=$(round(means[:B],digits=1))]")

    # Bias-corrected means (subtract mean_C)
    bias = means[:C]
    corr_a = means[:A] - bias
    corr_b = means[:B] - bias
    sc_corr = corr_a > 0.0 > corr_b
    @printf("  SC-FO-R3  corrected A>0>B (sub mean_C=%.1f): %s  [A_corr=%+.1f, B_corr=%+.1f]\n",
            bias, sc_corr ? "PASS ✓" : "FAIL ✗", corr_a, corr_b)
end

println("\n" * "=" ^ 65)
println("Interpretation guide:")
println("  If x_cross_early passes SC-FO-R2 but x_cross_at_first_contact fails:")
println("  → Snell Law signal exists; first-contact metric was too noisy.")
println("  If x_cross_early also fails R2:")
println("  → Re-run :forward_only with n=218 (tuned params, Checkpoint A).")
println("=" ^ 65)