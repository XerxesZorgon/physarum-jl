# src/FrontVein/Params.jl

const ALLOWED_MODES            = (:flux, :uniform)
const ALLOWED_STOPS            = (:wall, :far, :tmax)
const ALLOWED_RETRACTS         = (:none, :post, :all)
const ALLOWED_RETRACT_SUPPORTS   = (:flux, :D)
const ALLOWED_RETRACT_PEEL_MODES = (:layer, :distance)

Base.@kwdef struct FrontVeinParams
    W::Int                    = 300
    H::Int                    = 300
    n_nodes::Int              = 10000
    seed::Int                 = 1
    μ::Float64                = 1.3
    D0::Float64               = 0.1
    r::Union{Float64,Matrix{Float64}} = 0.15
    a_d::Float64              = 0.01
    dt::Float64               = 0.1
    Q0::Float64               = 1.0
    fill::Union{Float64,Matrix{Float64}} = 308.0
    mode::Symbol              = :flux
    smooth::Float64           = 0.0
    tmax::Float64             = 300.0
    stop::Symbol              = :wall
    far_point::Tuple{Int,Int} = (235, 235)
    stall_window::Float64     = 20.0
    A::Float64                = 0.0
    retract::Symbol           = :none
    retract_d::Float64        = 5.0
    retract_rel::Float64      = 0.1
    retract_tau::Float64      = 10.0
    retract_wf::Float64       = 20.0
    retract_support::Symbol   = :flux
    retract_guard::Bool       = true
    retract_peel::Bool        = true
    retract_peel_mode::Symbol = :distance

    function FrontVeinParams(W, H, n_nodes, seed, μ, D0, r, a_d, dt, Q0, fill,
                             mode, smooth, tmax, stop, far_point, stall_window, A,
                             retract, retract_d, retract_rel, retract_tau, retract_wf,
                             retract_support, retract_guard, retract_peel, retract_peel_mode)
        W > 0                 || throw(ArgumentError("W must be positive; got $W"))
        H > 0                 || throw(ArgumentError("H must be positive; got $H"))
        n_nodes > 0           || throw(ArgumentError("n_nodes must be positive; got $n_nodes"))
        μ > 0                 || throw(ArgumentError("μ must be positive; got $μ"))
        D0 >= 0               || throw(ArgumentError("D0 must be non-negative; got $D0"))
        r_val = if r isa Matrix{Float64}
            r
        elseif r isa AbstractMatrix
            Matrix{Float64}(r)
        else
            Float64(r)
        end
        if r_val isa Float64
            (isfinite(r_val) && r_val > 0.0) ||
                throw(ArgumentError("r must be finite and positive; got $r"))
        else
            size(r_val) == (W, H) ||
                throw(ArgumentError("r field size $(size(r_val)) must match (W, H) = ($W, $H)"))
            all(x -> isfinite(x) && x > 0.0, r_val) ||
                throw(ArgumentError("r field entries must all be finite and positive"))
        end
        dt > 0                || throw(ArgumentError("dt must be positive; got $dt"))
        Q0 > 0                || throw(ArgumentError("Q0 must be positive; got $Q0"))
        fill_val = if fill isa Matrix{Float64}
            fill
        elseif fill isa AbstractMatrix
            Matrix{Float64}(fill)
        else
            Float64(fill)
        end
        if fill_val isa Float64
            (isfinite(fill_val) && fill_val > 0.0) ||
                throw(ArgumentError("fill must be finite and positive; got $fill"))
        else
            size(fill_val) == (W, H) ||
                throw(ArgumentError("fill field size $(size(fill_val)) must match (W, H) = ($W, $H)"))
            all(x -> isfinite(x) && x > 0.0, fill_val) ||
                throw(ArgumentError("fill field entries must all be finite and positive"))
        end
        mode in ALLOWED_MODES || throw(ArgumentError("mode must be one of $ALLOWED_MODES; got :$mode"))
        smooth >= 0           || throw(ArgumentError("smooth must be non-negative; got $smooth"))
        tmax > 0              || throw(ArgumentError("tmax must be positive; got $tmax"))
        stop in ALLOWED_STOPS || throw(ArgumentError("stop must be one of $ALLOWED_STOPS; got :$stop"))
        stall_window > 0      || throw(ArgumentError("stall_window must be positive; got $stall_window"))
        A == 0                || throw(ArgumentError("oscillation not implemented: A must be 0; got $A"))
        retract in ALLOWED_RETRACTS ||
            throw(ArgumentError("retract must be one of $ALLOWED_RETRACTS; got :$retract"))
        (isfinite(retract_d) && retract_d > 0) ||
            throw(ArgumentError("retract_d must be finite and positive; got $retract_d"))
        (isfinite(retract_rel) && 0 < retract_rel <= 1) ||
            throw(ArgumentError("retract_rel must be in (0, 1]; got $retract_rel"))
        (isfinite(retract_tau) && retract_tau > 0) ||
            throw(ArgumentError("retract_tau must be finite and positive; got $retract_tau"))
        (isfinite(retract_wf) && retract_wf >= 0) ||
            throw(ArgumentError("retract_wf must be finite and non-negative; got $retract_wf"))
        retract_support in ALLOWED_RETRACT_SUPPORTS ||
            throw(ArgumentError("retract_support must be one of $ALLOWED_RETRACT_SUPPORTS; got :$retract_support"))
        retract_peel_mode in ALLOWED_RETRACT_PEEL_MODES ||
            throw(ArgumentError("retract_peel_mode must be one of $ALLOWED_RETRACT_PEEL_MODES; got :$retract_peel_mode"))
        new(W, H, n_nodes, seed, μ, D0, r_val, a_d, dt, Q0, fill_val,
            mode, smooth, tmax, stop, far_point, stall_window, A,
            retract, retract_d, retract_rel, retract_tau, retract_wf,
            retract_support, retract_guard, retract_peel, retract_peel_mode)
    end
end

@inline function fill_at(p::FrontVeinParams, i::Integer, j::Integer)::Float64
    f = p.fill
    return f isa Float64 ? f : @inbounds f[i, j]
end

@inline function r_at(p::FrontVeinParams, i::Integer, j::Integer)::Float64
    r = p.r
    return r isa Float64 ? r : @inbounds r[i, j]
end

FrontVeinParams(p::FrontVeinParams; kwargs...) =
    FrontVeinParams(; (k => getfield(p, k) for k in fieldnames(FrontVeinParams))..., kwargs...)
