# src/Explorer/Params.jl

export ExplorerParams, explorer_preset

const ALLOWED_INIT_MODES       = (:condensation, :shrinkage, :inoculum)
const ALLOWED_POP_MODES        = (:fixed, :shrinkage, :adaptive)
const ALLOWED_FIELD_BOUNDARIES = (:zeroflux, :absorbing)

Base.@kwdef struct ExplorerParams
    W::Int                          = 200
    H::Int                          = 200
    pct_pop::Float64                = 5.0
    decayT::Float64                 = 0.1
    wProj::Float64                  = 0.05
    SA_deg::Float64                 = 22.5
    RA_deg::Float64                 = 45.0
    SO::Float64                     = 9.0
    SW::Int                         = 1
    SS::Float64                     = 1.0
    depT::Float64                   = 5.0
    pCD::Float64                    = 0.0
    sMin::Float64                   = 0.0
    init_mode::Symbol               = :condensation
    pop_mode::Symbol                = :fixed
    p_remove::Float64               = 0.00025
    pop_every::Int                  = 3
    grow_window::Int                = 9
    grow_min::Int                   = 1
    grow_max::Int                   = 10
    shrink_window::Int              = 5
    shrink_max::Int                 = 20
    deposit_speed_exponent::Float64 = 0.0
    max_steps::Int                  = 5000
    snapshot_every::Int             = 50
    node_radius::Float64            = 11.0
    node_inc::Float64               = 1.0
    field_boundary::Symbol          = :zeroflux

    function ExplorerParams(W, H, pct_pop, decayT, wProj, SA_deg, RA_deg, SO, SW, SS, depT, pCD, sMin,
                            init_mode, pop_mode, p_remove, pop_every, grow_window, grow_min, grow_max,
                            shrink_window, shrink_max, deposit_speed_exponent, max_steps, snapshot_every,
                            node_radius, node_inc, field_boundary)
        init_mode in ALLOWED_INIT_MODES             || throw(ArgumentError("init_mode must be one of $ALLOWED_INIT_MODES; got :$init_mode"))
        pop_mode in ALLOWED_POP_MODES               || throw(ArgumentError("pop_mode must be one of $ALLOWED_POP_MODES; got :$pop_mode"))
        field_boundary in ALLOWED_FIELD_BOUNDARIES  || throw(ArgumentError("field_boundary must be one of $ALLOWED_FIELD_BOUNDARIES; got :$field_boundary"))
        new(W, H, pct_pop, decayT, wProj, SA_deg, RA_deg, SO, SW, SS, depT, pCD, sMin,
            init_mode, pop_mode, p_remove, pop_every, grow_window, grow_min, grow_max,
            shrink_window, shrink_max, deposit_speed_exponent, max_steps, snapshot_every,
            node_radius, node_inc, field_boundary)
    end
end

ExplorerParams(p::ExplorerParams; kwargs...) =
    ExplorerParams(; (k => getfield(p, k) for k in fieldnames(ExplorerParams))..., kwargs...)

function explorer_preset(name::Symbol)::ExplorerParams
    if name == :jones_default
        ExplorerParams()
    elseif name == :minimising
        ExplorerParams(SA_deg = 45.0)
    elseif name == :steiner_fig19
        ExplorerParams(SA_deg = 45.0, pct_pop = 2.0, wProj = 0.01)
    else
        throw(ArgumentError("Unknown preset: $name. Allowed presets: :jones_default, :minimising, :steiner_fig19"))
    end
end
