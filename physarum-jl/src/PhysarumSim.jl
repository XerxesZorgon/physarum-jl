module PhysarumSim

include("Model.jl")
include("Step.jl")
include("Measure.jl")
include("Experiment.jl")
include("Tune.jl")
include("Analysis.jl")
include("Visualise.jl")
include("TeroModel.jl")

export TeroParams, solve_tero, tero_x_cross, tero_conductance_field

end # module
