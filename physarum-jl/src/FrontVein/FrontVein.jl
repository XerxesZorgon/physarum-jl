# src/FrontVein/FrontVein.jl

module FrontVein

using Random, SparseArrays, Statistics, CSV, JSON3, DelaunayTriangulation

include("Params.jl")
include("Layouts.jl")
include("Network.jl")
include("Flow.jl")
include("Veins.jl")
include("Body.jl")

mutable struct FVModel
    params::FrontVeinParams
    layout::FVLayout
    net::FVNetwork
    D::Vector{Float64}
    active::BitVector
    q::Vector{Float64}
    p_node::Vector{Float64}
    J::Vector{Float64}
    frontier::Vector{Int}
    body::BitMatrix
    counter::Matrix{Float64}
    r_edge::Vector{Float64}
    step::Int
    t::Float64
    retracted::BitMatrix
    unsup_t::Matrix{Float64}
    protected::BitMatrix
    peel_d0::Matrix{Float64}
end

function FVModel(
    params::FrontVeinParams,
    layout::FVLayout,
    net::FVNetwork,
    D::Vector{Float64},
    active::BitVector,
    q::Vector{Float64},
    p_node::Vector{Float64},
    J::Vector{Float64},
    frontier::Vector{Int},
    body::BitMatrix,
    counter::Matrix{Float64},
    r_edge::Vector{Float64},
    step::Int,
    t::Float64,
    retracted::BitMatrix,
    unsup_t::Matrix{Float64},
    protected::BitMatrix,
)
    W, H = size(body)
    return FVModel(
        params, layout, net, D, active, q, p_node, J, frontier, body, counter, r_edge, step, t,
        retracted, unsup_t, protected, fill(NaN, W, H),
    )
end

function FVModel(
    params::FrontVeinParams,
    layout::FVLayout,
    net::FVNetwork,
    D::Vector{Float64},
    active::BitVector,
    q::Vector{Float64},
    p_node::Vector{Float64},
    J::Vector{Float64},
    frontier::Vector{Int},
    body::BitMatrix,
    counter::Matrix{Float64},
    r_edge::Vector{Float64},
    step::Int,
    t::Float64,
)
    W, H = size(body)
    return FVModel(
        params, layout, net, D, active, q, p_node, J, frontier, body, counter, r_edge, step, t,
        falses(W, H), zeros(Float64, W, H), copy(body), fill(NaN, W, H),
    )
end

"""
    init_model(p::FrontVeinParams, layout::FVLayout) -> FVModel

Construct a `FrontVein` model: build the Delaunay vein network and initial body mask,
allocate zeroed state arrays (`D`, `active`, `q`, `p_node`, `counter`, `retracted`, `unsup_t`),
record `protected` as a copy of the initial inoculum disc, activate the initial edges inside
the inoculum disc, and record the initial frontier.
"""
function init_model(p::FrontVeinParams, layout::FVLayout)::FVModel
    net = build_network(p, layout)
    body = init_body(layout, p)
    n_edges = length(net.edges)
    n_nodes = length(net.xs)
    D = zeros(Float64, n_edges)
    active = falses(n_edges)
    q = zeros(Float64, n_edges)
    p_node = zeros(Float64, n_nodes)
    counter = zeros(Float64, p.W, p.H)
    r_edge = edge_decay_rates(net, p)
    activate_edges!(active, D, net, body, p)
    frontier = frontier_nodes(net, body, active)
    retracted = falses(p.W, p.H)
    unsup_t = zeros(Float64, p.W, p.H)
    protected = copy(body)
    peel_d0 = fill(NaN, p.W, p.H)
    return FVModel(
        p, layout, net, D, active, q, p_node, Float64[], frontier, body, counter, r_edge, 0, 0.0,
        retracted, unsup_t, protected, peel_d0,
    )
end

include("Step.jl")
include("Retract.jl")
include("Observe.jl")

export FrontVeinParams, r_at,
       FVLayout,
       layout_centre, layout_corner, layout_ucorridor, layout_snake, snell_layout, light_field,
       shortest_path_length, centre_line_length,
       FVNetwork, build_network,
       solve_flow!,
       vein_gain, activate_edges!, edge_decay_rates, adapt!,
       init_body, frontier_nodes, deliver_and_fill!,
       FVModel, init_model, fv_step!, run_frontvein, retract_step!,
       count_components_8, count_holes_4,
       front_radius_profile, flux_concentration, vein_graph_metrics, main_vein_path,
       least_resistance_path, thick_mask, trunk_reach,
       region_front_speed, side_angles, crossing_x, fermat_crossing, snell_residual,
       risk_crossing, risk_optimal_path,
       Recorder, write_outputs

end # module FrontVein
