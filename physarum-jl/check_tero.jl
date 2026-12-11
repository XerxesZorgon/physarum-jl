using PhysarumSim
using DifferentialEquations
p = TeroParams(condition=:A, v1=1.0, v2=0.1, n_grid=31, t_span=(0.0, 50.0))
sol, edges, _, _ = solve_tero(p)
xc = tero_x_cross(sol, edges, p)
println("Condition A (v2=0.1): xc = ", xc)

pC = TeroParams(condition=:C, n_grid=31, v1=1.0, v2=1.0, t_span=(0.0, 50.0))
solC, edgesC, _, _ = solve_tero(pC)
xcC = tero_x_cross(solC, edgesC, pC)
println("Condition C: xc = ", xcC)

pB = TeroParams(condition=:B, n_grid=31, v1=1.0, v2=0.5, t_span=(0.0, 50.0))
solB, edgesB, _, _ = solve_tero(pB)
xcB = tero_x_cross(solB, edgesB, pB)
println("Condition B: xc = ", xcB)
