using Test, Agents, PhysarumSim

@testset "PhysarumSim" begin
    include("test_model.jl")
    include("test_step.jl")
    include("test_measure.jl")
    include("test_experiment.jl")
    include("test_integration.jl")
    include("test_v02.jl")
    include("explorer/test_params.jl")
    include("explorer/test_environment.jl")
    include("explorer/test_field.jl")
    include("explorer/test_rules.jl")
    include("explorer/test_population.jl")
    include("explorer/test_layouts.jl")
    include("explorer/test_explorer.jl")
    include("explorer/test_observe.jl")
    include("explorer/test_fingerprint.jl")
end
