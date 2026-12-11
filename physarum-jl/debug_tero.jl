using PhysarumSim
using OrdinaryDiffEq
try
    p = TeroParams(n_grid=11, t_span=(0.0, 1.0))
    sol, edges, lengths, n_nodes = solve_tero(p)
    println("Success")
catch e
    @error "Test failed" exception=(e, catch_backtrace())
end
