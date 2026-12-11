using CSV, DataFrames, Statistics
df = CSV.read("results/forward_only/runs_a.csv", DataFrame)
vals = filter(x -> x != -9999.0, df.x_cross_at_first_contact)
println("Count: ", length(vals))
println("Mean: ", mean(vals))
println("Values: ", vals)
