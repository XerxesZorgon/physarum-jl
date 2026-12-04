# src/FrontVein/Params.jl

const ALLOWED_MODES = (:flux, :uniform)
const ALLOWED_STOPS = (:wall, :far, :tmax)

Base.@kwdef struct FrontVeinParams
    W::Int                    = 300
    H::Int                    = 300
    n_nodes::Int              = 10000
    seed::Int                 = 1
    μ::Float64                = 1.3
    D0::Float64               = 0.1
    r::Float64                = 0.15
    a_d::Float64              = 0.01
    dt::Float64               = 0.1
    Q0::Float64               = 1.0
    fill::Float64             = 308.0
    mode::Symbol              = :flux
    smooth::Float64           = 0.0
    tmax::Float64             = 300.0
    stop::Symbol              = :wall
    far_point::Tuple{Int,Int} = (235, 235)
    stall_window::Float64     = 20.0
    A::Float64                = 0.0

    function FrontVeinParams(W, H, n_nodes, seed, μ, D0, r, a_d, dt, Q0, fill,
                             mode, smooth, tmax, stop, far_point, stall_window, A)
        W > 0                 || throw(ArgumentError("W must be positive; got $W"))
        H > 0                 || throw(ArgumentError("H must be positive; got $H"))
        n_nodes > 0           || throw(ArgumentError("n_nodes must be positive; got $n_nodes"))
        μ > 0                 || throw(ArgumentError("μ must be positive; got $μ"))
        D0 >= 0               || throw(ArgumentError("D0 must be non-negative; got $D0"))
        r > 0                 || throw(ArgumentError("r must be positive; got $r"))
        dt > 0                || throw(ArgumentError("dt must be positive; got $dt"))
        Q0 > 0                || throw(ArgumentError("Q0 must be positive; got $Q0"))
        fill > 0              || throw(ArgumentError("fill must be positive; got $fill"))
        mode in ALLOWED_MODES || throw(ArgumentError("mode must be one of $ALLOWED_MODES; got :$mode"))
        smooth >= 0           || throw(ArgumentError("smooth must be non-negative; got $smooth"))
        tmax > 0              || throw(ArgumentError("tmax must be positive; got $tmax"))
        stop in ALLOWED_STOPS || throw(ArgumentError("stop must be one of $ALLOWED_STOPS; got :$stop"))
        stall_window > 0      || throw(ArgumentError("stall_window must be positive; got $stall_window"))
        A == 0                || throw(ArgumentError("oscillation not implemented: A must be 0; got $A"))
        new(W, H, n_nodes, seed, μ, D0, r, a_d, dt, Q0, fill,
            mode, smooth, tmax, stop, far_point, stall_window, A)
    end
end

FrontVeinParams(p::FrontVeinParams; kwargs...) =
    FrontVeinParams(; (k => getfield(p, k) for k in fieldnames(FrontVeinParams))..., kwargs...)
