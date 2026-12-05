# src/FrontVein/Flow.jl

const CONDUCTANCE_REL_EPS = 1e-12

function _max_active_D(D::AbstractVector{<:Real}, active::AbstractVector{Bool})::Float64
    d_max = 0.0
    @inbounds for e in eachindex(D)
        if active[e]
            de = Float64(D[e])
            if isfinite(de) && de > d_max
                d_max = de
            end
        end
    end
    return d_max
end

function _flow_component_bfs(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    is_sink_candidate::BitVector,
    d_eps::Float64,
)
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    inoc = net.inoc_node

    visited      = falses(n_nodes)
    edge_seen    = falses(n_edges)
    queue        = Int[inoc]
    comp_edges   = Int[]
    conn_sinks   = Int[]
    is_conn_sink = falses(n_nodes)

    visited[inoc] = true
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        for (v, e) in net.adj[u]
            if active[e] && Float64(D[e]) > d_eps
                if !edge_seen[e]
                    edge_seen[e] = true
                    push!(comp_edges, e)
                end
                if !visited[v]
                    visited[v] = true
                    push!(queue, v)
                    if is_sink_candidate[v]
                        is_conn_sink[v] = true
                        push!(conn_sinks, v)
                    end
                end
            end
        end
    end
    return (queue, comp_edges, edge_seen, conn_sinks, is_conn_sink)
end

function _assemble_laplacian(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    comp_edges::Vector{Int},
    node_to_row::Vector{Int},
    n_unknowns::Int,
)
    n_ce = length(comp_edges)
    I_coo = sizehint!(Int[], 4 * n_ce)
    J_coo = sizehint!(Int[], 4 * n_ce)
    V_coo = sizehint!(Float64[], 4 * n_ce)

    @inbounds for e in comp_edges
        u, v = net.edges[e]
        c = Float64(D[e]) / net.L[e]
        ru, rv = node_to_row[u], node_to_row[v]
        if ru > 0 && rv > 0
            push!(I_coo, ru, rv, ru, rv)
            push!(J_coo, ru, rv, rv, ru)
            push!(V_coo, c, c, -c, -c)
        elseif ru > 0
            push!(I_coo, ru); push!(J_coo, ru); push!(V_coo, c)
        elseif rv > 0
            push!(I_coo, rv); push!(J_coo, rv); push!(V_coo, c)
        end
    end
    return sparse(I_coo, J_coo, V_coo, n_unknowns, n_unknowns)
end

function _compute_edge_fluxes!(
    q::Vector{Float64},
    net::FVNetwork,
    D::AbstractVector{<:Real},
    p::Vector{Float64},
    comp_edges::Vector{Int},
)
    @inbounds for e in comp_edges
        u, v = net.edges[e]
        q[e] = (Float64(D[e]) / net.L[e]) * (p[u] - p[v])
    end
end

"""
    solve_flow!(q, p, net, D, active, frontier, mode, Q0) -> (J::Vector{Float64}, status::Symbol)

Solve Kirchhoff's laws on the active edges of `net` with conductance `D[e] / net.L[e]`,
writing edge fluxes into `q` and node pressures into `p`.

Sign convention:
- For edge `e` with endpoints `(u, v) = net.edges[e]`, `q[e] = (D[e] / net.L[e]) * (p[u] - p[v])`,
  so `q[e] > 0` means flow from `edges[e][1]` to `edges[e][2]`.

Boundary conditions:
- `:flux` mode: connected frontier nodes are Dirichlet sinks held at `p = 0`; total inflow `Q0`
  is injected at `net.inoc_node`.
- `:uniform` mode: `Q0` is injected at `net.inoc_node` (grounded at `p = 0`), with equal
  outflow `Q0 / N_conn` at each of the `N_conn` connected frontier nodes.

Connected component & solver:
- Restricts to the connected component of conducting active edges (`active[e]` and
  `D[e] > CONDUCTANCE_REL_EPS * max_active_D`) containing `net.inoc_node`.
- Nodes outside that component receive `p = 0`, their edges receive `q = 0`, and frontier
  nodes outside it receive `J[k] = 0`.
- Uses SuiteSparse sparse direct solve (`A \\ rhs`) on the reduced Laplacian.

Inoculum-on-frontier handling:
- If `net.inoc_node` appears in `frontier`, it is excluded from the sinks (receiving `J[k] = 0`
  and remaining the source node in `:flux` mode, or grounded source in `:uniform` mode) so that
  `Q0` is not short-circuited at the inoculum. If no other frontier node is connected to the
  inoculum, `q`, `p`, and `J` are zeroed and status `:no_frontier` is returned without throwing.

Returns `(J, status)` where `J` has the same length and order as `frontier`, and `status` is
`:ok` or `:no_frontier`.
"""
function solve_flow!(
    q::Vector{Float64},
    p::Vector{Float64},
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    frontier::AbstractVector{<:Integer},
    mode::Symbol,
    Q0::Real,
)::Tuple{Vector{Float64},Symbol}
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    length(q) == n_edges      || throw(ArgumentError("length(q)=$(length(q)) must match n_edges=$n_edges"))
    length(p) == n_nodes      || throw(ArgumentError("length(p)=$(length(p)) must match n_nodes=$n_nodes"))
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))
    mode in ALLOWED_MODES     || throw(ArgumentError("mode must be one of $ALLOWED_MODES; got :$mode"))
    Q0_f = Float64(Q0)
    Q0_f >= 0.0               || throw(ArgumentError("Q0 must be non-negative; got $Q0"))

    fill!(q, 0.0)
    fill!(p, 0.0)
    J = zeros(Float64, length(frontier))
    isempty(frontier) && return (J, :no_frontier)

    inoc = net.inoc_node
    is_sink_candidate = falses(n_nodes)
    @inbounds for s in frontier
        (1 <= s <= n_nodes) || throw(ArgumentError("frontier node $s out of range 1:$n_nodes"))
        s != inoc && (is_sink_candidate[s] = true)
    end

    d_max = _max_active_D(D, active)
    d_max > 0.0 || return (J, :no_frontier)
    queue, comp_edges, edge_seen, conn_sinks, is_conn_sink =
        _flow_component_bfs(net, D, active, is_sink_candidate, CONDUCTANCE_REL_EPS * d_max)
    isempty(conn_sinks) && return (J, :no_frontier)

    # Assign row indices for unknown node pressures
    node_to_row = zeros(Int, n_nodes)
    n_unknowns = 0
    if mode == :uniform
        @inbounds for idx in 2:length(queue)
            n_unknowns += 1
            node_to_row[queue[idx]] = n_unknowns
        end
    else
        @inbounds for u in queue
            if !is_conn_sink[u]
                n_unknowns += 1
                node_to_row[u] = n_unknowns
            end
        end
    end

    A = _assemble_laplacian(net, D, comp_edges, node_to_row, n_unknowns)
    rhs = zeros(Float64, n_unknowns)

    if mode == :uniform
        q_sink = Q0_f / length(conn_sinks)
        @inbounds for s in conn_sinks
            rhs[node_to_row[s]] = -q_sink
        end
        p_red = A \ rhs
        @inbounds for idx in 2:length(queue)
            u = queue[idx]
            p[u] = p_red[node_to_row[u]]
        end
        _compute_edge_fluxes!(q, net, D, p, comp_edges)
        @inbounds for k in eachindex(frontier)
            is_conn_sink[frontier[k]] && (J[k] = q_sink)
        end
    else
        rhs[node_to_row[inoc]] = Q0_f
        p_red = A \ rhs
        @inbounds for u in queue
            ru = node_to_row[u]
            p[u] = ru > 0 ? p_red[ru] : 0.0
        end
        _compute_edge_fluxes!(q, net, D, p, comp_edges)
        @inbounds for k in eachindex(frontier)
            s = frontier[k]
            if is_conn_sink[s]
                js = 0.0
                for (w, e) in net.adj[s]
                    edge_seen[e] && (js += (Float64(D[e]) / net.L[e]) * (p[w] - p[s]))
                end
                J[k] = js
            end
        end
    end

    return (J, :ok)
end
