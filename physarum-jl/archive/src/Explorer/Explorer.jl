# src/Explorer/Explorer.jl

module Explorer

using Random, CSV, JSON3

include("Params.jl")
include("Environment.jl")
include("Field.jl")
include("Rules.jl")
include("Population.jl")
include("Layouts.jl")

export ExplorerModel, init_model, explorer_step!, run_explorer

mutable struct ExplorerModel
    p::ExplorerParams
    layout::Layout
    agents::Vector{ExplorerAgent}
    owner::Matrix{Int32}
    next_id::Base.RefValue{Int32}
    trail::Matrix{Float64}
    buf::Matrix{Float64}
    S::Matrix{Float64}
    Wt::Matrix{Float64}
    Λ::Matrix{Float64}
    cells::Vector{Vector{CartesianIndex{2}}}
    rng::Xoshiro
    step::Int
end

include("Observe.jl")

function init_model(p::ExplorerParams, layout::Layout; seed::Integer)::ExplorerModel
    rng = Xoshiro(seed)
    agents, owner, next_id = init_agents(p, layout, rng)
    S, Wt, Λ = factor_maps(layout.regions, layout.W, layout.H)
    trail = zeros(Float64, layout.W, layout.H)
    buf = zeros(Float64, layout.W, layout.H)
    cells = food_cells(layout.foods, layout.W, layout.H)
    return ExplorerModel(p, layout, agents, owner, next_id, trail, buf, S, Wt, Λ, cells, rng, 0)
end

function explorer_step!(m::ExplorerModel)::ExplorerModel
    m.step += 1
    motor_pass!(m.agents, m.owner, m.trail, m.layout.habitat, m.S, m.p, m.rng)
    sensory_pass!(m.agents, m.trail, m.layout.habitat, m.Wt, m.p, m.rng)
    mean_filter!(m.trail, m.buf, m.layout.habitat, m.p.field_boundary)
    decay!(m.trail, m.Λ, m.p.decayT)
    project_foods!(m.trail, m.layout.foods, m.cells, m.p.wProj)
    population_step!(m.agents, m.owner, m.layout.habitat, m.p, m.rng, m.step, m.next_id)
    return m
end

function run_explorer(p::ExplorerParams, layout::Layout; seed::Integer, observer = nothing)::ExplorerModel
    m = init_model(p, layout; seed = seed)
    for _ in 1:p.max_steps
        explorer_step!(m)
        observer === nothing || observer(m)
    end
    return m
end

end # module Explorer
