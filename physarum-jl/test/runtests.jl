using Test

@testset "FrontVein" begin
    include("frontvein/test_params.jl")
    include("frontvein/test_layouts.jl")
    include("frontvein/test_network.jl")
    include("frontvein/test_flow.jl")
    include("frontvein/test_veins.jl")
    include("frontvein/test_body.jl")
    include("frontvein/test_step.jl")
    include("frontvein/test_observe.jl")
    include("frontvein/test_retract.jl")
end
