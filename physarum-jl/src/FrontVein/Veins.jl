# src/FrontVein/Veins.jl

"""
    vein_gain(q::Real, μ::Real, a_d::Real) -> Float64
    vein_gain(q::Real, p::FrontVeinParams) -> Float64

Saturating vein-reinforcement gain function `f(q) = |q|^μ / (1 + a_d * |q|^μ)`.
"""
@inline function vein_gain(q::Real, μ::Real, a_d::Real)::Float64
    aq = abs(Float64(q))
    aq == 0.0 && return 0.0
    qpow = aq^Float64(μ)
    return qpow / (1.0 + Float64(a_d) * qpow)
end

@inline vein_gain(q::Real, p::FrontVeinParams)::Float64 = vein_gain(q, p.μ, p.a_d)

"""
    activate_edges!(active, D, net, body, p::FrontVeinParams) -> Int

Activate every currently inactive edge of `net` whose two end nodes both lie in occupied
cells of `body` (using the precomputed cell indices `net.cell_i`, `net.cell_j` from the
shared `Network`/`Layouts` convention). On first activation, `D[e]` is initialised to `p.D0`.
Already active edges are left untouched (never reset). Returns the number of newly activated
edges.
"""
function activate_edges!(
    active::AbstractVector{Bool},
    D::AbstractVector{Float64},
    net::FVNetwork,
    body::AbstractMatrix{Bool},
    p::FrontVeinParams,
)::Int
    n_edges = length(net.edges)
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))

    W, H = size(body)
    D0 = p.D0
    n_new = 0

    @inbounds for e in 1:n_edges
        active[e] && continue
        u, v = net.edges[e]
        iu, ju = net.cell_i[u], net.cell_j[u]
        iv, jv = net.cell_i[v], net.cell_j[v]
        if 1 <= iu <= W && 1 <= ju <= H && body[iu, ju] &&
           1 <= iv <= W && 1 <= jv <= H && body[iv, jv]
            active[e] = true
            D[e] = D0
            n_new += 1
        end
    end

    return n_new
end

"""
    edge_decay_rates(net::FVNetwork, p::FrontVeinParams) -> Vector{Float64}

Return the per-edge vein decay rate vector of length `length(net.edges)`.
For scalar `p.r`, returns `fill(p.r, n_edges)`. For a spatial `p.r` field,
samples `r_at(p, ci, cj)` at the grid cell `(ci, cj)` containing each edge's
midpoint using the shared `_coord_to_cell` convention from `Network.jl`.
"""
function edge_decay_rates(net::FVNetwork, p::FrontVeinParams)::Vector{Float64}
    n_edges = length(net.edges)
    r = p.r
    r isa Float64 && return fill(r, n_edges)

    W, H = size(r)
    rates = Vector{Float64}(undef, n_edges)
    xs = net.xs
    ys = net.ys
    edges = net.edges
    @inbounds for e in 1:n_edges
        u, v = edges[e]
        mx = 0.5 * (xs[u] + xs[v])
        my = 0.5 * (ys[u] + ys[v])
        ci = clamp(_coord_to_cell(mx), 1, W)
        cj = clamp(_coord_to_cell(my), 1, H)
        rates[e] = r_at(p, ci, cj)
    end
    return rates
end

"""
    adapt!(D, q, active, p::FrontVeinParams) -> D
    adapt!(D, q, active, p::FrontVeinParams, r_edge::AbstractVector{Float64}) -> D

Advance vein conductivities `D` by one explicit Euler step of
`dD/dt = vein_gain(|q|, p) - r * D` over active edges only, clamping `D[e] >= 0.0`.
Inactive edges are left unchanged.

The 4-argument form requires a scalar `p.r` and throws `ArgumentError` if `p.r` is a
spatial field (callers must pass `r_edge` from `edge_decay_rates(net, p)`).
"""
function adapt!(
    D::AbstractVector{Float64},
    q::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    p::FrontVeinParams,
)
    p.r isa Float64 ||
        throw(ArgumentError("p.r is a spatial field; pass per-edge decay rates r_edge to adapt!(D, q, active, p, r_edge)"))
    n = length(D)
    length(q) == n      || throw(ArgumentError("length(q)=$(length(q)) must match length(D)=$n"))
    length(active) == n || throw(ArgumentError("length(active)=$(length(active)) must match length(D)=$n"))

    μ = p.μ
    a_d = p.a_d
    dt = p.dt
    decay = 1.0 - p.r * dt

    @inbounds for e in 1:n
        active[e] || continue
        d_new = decay * D[e] + dt * vein_gain(q[e], μ, a_d)
        D[e] = d_new > 0.0 ? d_new : 0.0
    end

    return D
end

function adapt!(
    D::AbstractVector{Float64},
    q::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    p::FrontVeinParams,
    r_edge::AbstractVector{Float64},
)
    n = length(D)
    length(q) == n      || throw(ArgumentError("length(q)=$(length(q)) must match length(D)=$n"))
    length(active) == n || throw(ArgumentError("length(active)=$(length(active)) must match length(D)=$n"))
    length(r_edge) == n || throw(ArgumentError("length(r_edge)=$(length(r_edge)) must match length(D)=$n"))

    μ = p.μ
    a_d = p.a_d
    dt = p.dt

    @inbounds for e in 1:n
        active[e] || continue
        decay = 1.0 - r_edge[e] * dt
        d_new = decay * D[e] + dt * vein_gain(q[e], μ, a_d)
        D[e] = d_new > 0.0 ? d_new : 0.0
    end

    return D
end
