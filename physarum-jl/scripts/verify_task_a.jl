using PhysarumSim, Agents
p_b = PhysarumParams(condition=:B, v1=1.0, v2=0.5)
v1_eff, v2_eff = PhysarumSim.effective_speeds(p_b)
@assert v1_eff == 0.5  "effective v1 for Cond B should be 0.5"
@assert v2_eff == 1.0  "effective v2 for Cond B should be 1.0"
println("Bug fix OK")
