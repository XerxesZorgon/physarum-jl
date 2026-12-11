using PhysarumSim, CairoMakie

for cond in [:A, :B, :C]
    tp  = TeroParams(; condition=cond, v1=1.0, v2=0.5, n_grid=201)
    sol, edges, lengths, _ = solve_tero(tp)
    xc    = tero_x_cross(sol, edges, tp)
    field = tero_conductance_field(sol, edges, tp)
    # … plot and save to figures/tero_$(cond)_n201.png
    println("Condition $cond: x_cross = $(round(xc, digits=1))")
end