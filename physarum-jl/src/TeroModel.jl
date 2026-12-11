# src/TeroModel.jl
#
# Tero (2007) minimum-dissipation Physarum model implemented on a
# discrete 8-connected grid using DifferentialEquations.jl.
#
# Reference: Tero, A., Kobayashi, R., & Nakagaki, T. (2007). A mathematical
# model for adaptive transport network in path finding by true slime mould.
# Journal of Theoretical Biology, 244(4), 553-564.

using DifferentialEquations, SparseArrays, LinearAlgebra

export TeroParams, solve_tero, tero_x_cross,
       tero_conductance_field, tero_node_xy

# ── Parameters ────────────────────────────────────────────────────────────────

"""
Parameters for the Tero (2007) minimum-dissipation Physarum model.

Fields
------
- `n_grid`    : grid dimension (n×n nodes). Default 101.
- `v1`        : Zone 1 (lower half, j ≤ n÷2) movement speed.
- `v2`        : Zone 2 (upper half, j > n÷2) movement speed.
- `gamma`     : tube decay rate (γ in dD/dt = |Q|^μ − γD).
- `mu`        : flow-reinforcement exponent (μ). Tero (2007) used 1.8.
- `t_span`    : ODE integration window (t_start, t_end).
- `condition` : :A (fast→slow), :B (slow→fast), :C (equal speeds).

Grid coordinate system
-----------------------
Nodes are indexed (i, j) where i = column (x direction, 1 = left)
and j = row (y direction, 1 = bottom). Zone 1 occupies j ≤ n÷2;
Zone 2 occupies j > n÷2. The zone boundary runs horizontally between
rows n÷2 and n÷2+1.

Source and food placement
--------------------------
To avoid the corner-to-corner diagonal degeneracy (which produces a
straight path regardless of zone speeds), source and food are placed
at interior positions:
  source : left edge, midpoint of Zone 1  → (i=1,   j=n÷4)
  food   : right edge, midpoint of Zone 2 → (i=n,   j=3n÷4)
"""
@kwdef struct TeroParams
    n_grid::Int                        = 101
    v1::Float64                        = 1.0
    v2::Float64                        = 0.5
    gamma::Float64                     = 1.0
    mu::Float64                        = 1.8
    t_span::NTuple{2,Float64}          = (0.0, 100.0)
    condition::Symbol                  = :A
end

# ── Grid construction ─────────────────────────────────────────────────────────

"""
    tero_grid(params) → (edges, lengths, source_node, food_node)

Build the 8-connected grid graph for a TeroParams.

Returns
-------
- `edges`       : Vector{Tuple{Int,Int}} — (ni, nj) linear node indices.
- `lengths`     : Vector{Float64}        — physical length L_ij per edge.
- `source_node` : Int — linear index of the source node.
- `food_node`   : Int — linear index of the food node.

Edge length convention
-----------------------
Horizontal/vertical edges within a zone: L = 1 / v(zone).
Diagonal edges within a zone:            L = √2 / v(zone).
Edges crossing the zone boundary:        L = harmonic-mean length,
  i.e. L = √2 / (2 / (1/v1 + 1/v2))  for diagonals,
       L =  1 / (2 / (1/v1 + 1/v2))  for verticals.

Effective zone speeds respect the `condition` field:
  :A → v1_eff = v1 (Zone 1), v2_eff = v2 (Zone 2)
  :B → v1_eff = v2 (Zone 1), v2_eff = v1 (Zone 2)  [speeds swapped]
  :C → v1_eff = v2_eff = v1                          [equal speeds]
"""
function tero_grid(p::TeroParams)
    n = p.n_grid

    # Effective zone speeds (condition swaps v1/v2 for Zone 1 and Zone 2)
    v1_eff = p.condition == :B ? p.v2 : p.v1
    v2_eff = p.condition == :B ? p.v1 : p.v2
    if p.condition == :C
        v2_eff = v1_eff
    end

    half = n ÷ 2   # Zone 1: j ≤ half, Zone 2: j > half

    # Linear node index: node at (column i, row j) → scalar index
    node_idx(i, j) = (j - 1) * n + i

    # Zone speed at row j
    zone_v(j) = j <= half ? v1_eff : v2_eff

    # Harmonic-mean speed for cross-boundary edges
    v_boundary = 2.0 / (1.0 / v1_eff + 1.0 / v2_eff)

    edges   = Tuple{Int,Int}[]
    lengths = Float64[]

    for j in 1:n, i in 1:n
        ni = node_idx(i, j)
        vi = zone_v(j)

        # ── Horizontal edge (i → i+1, same row j) ────────────────────────
        if i < n
            nj = node_idx(i + 1, j)
            push!(edges, (ni, nj))
            push!(lengths, 1.0 / vi)
        end

        # ── Vertical edge (j → j+1, same column i) ───────────────────────
        if j < n
            nj = node_idx(i, j + 1)
            v_edge = (j == half) ? v_boundary : vi
            push!(edges, (ni, nj))
            push!(lengths, 1.0 / v_edge)
        end

        # ── Diagonal edge (i+1, j+1) — up-right ──────────────────────────
        if i < n && j < n
            nj = node_idx(i + 1, j + 1)
            v_edge = (j == half) ? v_boundary : vi
            push!(edges, (ni, nj))
            push!(lengths, sqrt(2.0) / v_edge)
        end

        # ── Diagonal edge (i-1, j+1) — up-left ───────────────────────────
        if i > 1 && j < n
            nj = node_idx(i - 1, j + 1)
            v_edge = (j == half) ? v_boundary : vi
            push!(edges, (ni, nj))
            push!(lengths, sqrt(2.0) / v_edge)
        end
    end

    # Source: left edge, midpoint of Zone 1
    # Food:   right edge, midpoint of Zone 2
    source_node = node_idx(1, n ÷ 4)
    food_node   = node_idx(n, 3 * (n ÷ 4))

    return edges, lengths, source_node, food_node
end

# ── Helper: NetLogo coordinates of source and food ────────────────────────────

"""
    tero_node_xy(params) → (src_x, src_y, food_x, food_y)

Return the NetLogo (x, y) patch coordinates of the source and food nodes
defined by `params`. Use these to place markers in the conductance field plot.

The grid spans x ∈ [-75, +75] and y ∈ [-75, +75] in NetLogo patches,
with n_grid nodes in each direction.
"""
function tero_node_xy(p::TeroParams)
    n = p.n_grid
    nl_x(i) = -75.0 + (i - 1) * 150.0 / (n - 1)
    nl_y(j) = -75.0 + (j - 1) * 150.0 / (n - 1)

    src_i,  src_j  = 1,   n ÷ 4
    food_i, food_j = n,   3 * (n ÷ 4)

    return nl_x(src_i), nl_y(src_j), nl_x(food_i), nl_y(food_j)
end

# ── Pressure solver ───────────────────────────────────────────────────────────

"""
    solve_pressure(D_vec, edges, lengths, n_nodes, source, food) → p

Solve the Kirchhoff pressure equation  L(D) p = b  where:
  L_ij = −D_ij / L_ij  (off-diagonal weighted Laplacian entry)
  b[source] = +1, b[food] = −1, b[elsewhere] = 0.

The source row is replaced by the identity row to pin the pressure
reference and avoid a rank-deficient system.

Returns the pressure vector p of length n_nodes.
"""
function solve_pressure(D_vec, edges, lengths, n_nodes, source, food)
    T = eltype(D_vec)
    I_sp  = Int[]
    J_sp  = Int[]
    V_sp  = T[]
    diag  = zeros(T, n_nodes)

    for (k, (ni, nj)) in enumerate(edges)
        w = D_vec[k] / lengths[k]
        # Off-diagonal entries (skip source row — it is pinned)
        if ni != source
            push!(I_sp, ni); push!(J_sp, nj); push!(V_sp, -w)
        end
        if nj != source
            push!(I_sp, nj); push!(J_sp, ni); push!(V_sp, -w)
        end
        diag[ni] += w
        diag[nj] += w
    end

    # Diagonal entries
    for i in 1:n_nodes
        push!(I_sp, i)
        push!(J_sp, i)
        push!(V_sp, i == source ? 1.0 : diag[i])
    end

    Lap = sparse(I_sp, J_sp, V_sp, n_nodes, n_nodes)

    b           = zeros(T, n_nodes)
    b[food]     = -one(T)
    b[source]   =  one(T)

    return Lap \ b
end

# ── ODE right-hand side ───────────────────────────────────────────────────────

"""
    tero_ode!(du, u, p_ode, t)

ODE RHS for the Tero (2007) tube adaptation rule:

    dD_ij/dt = |Q_ij|^μ − γ · D_ij

where Q_ij = (D_ij / L_ij) · (p_i − p_j) is the flow through edge (i,j).
A small floor (1e-6) is applied to D before the pressure solve to keep
the Laplacian non-degenerate.
"""
function tero_ode!(du, u, p_ode, t)
    edges, lengths, n_nodes, source, food, gamma, mu = p_ode
    D     = max.(u, 1e-6)
    p_vec = solve_pressure(D, edges, lengths, n_nodes, source, food)

    for (k, (ni, nj)) in enumerate(edges)
        Q      = (D[k] / lengths[k]) * (p_vec[ni] - p_vec[nj])
        du[k]  = abs(Q)^mu - gamma * D[k]
    end
end

# ── Solver ────────────────────────────────────────────────────────────────────

"""
    solve_tero(params; D0=nothing) → (sol, edges, lengths, n_nodes)

Integrate the Tero ODE model from `t_span[1]` to `t_span[2]`.

Arguments
---------
- `params` : TeroParams controlling the grid geometry and ODE parameters.
- `D0`     : Optional initial conductance vector. Defaults to ones(n_edges)
             (uniform conductance — all tubes equally strong at t=0).

Returns
-------
- `sol`     : DifferentialEquations solution object. `sol.u[end]` is the
              final conductance vector.
- `edges`   : edge list from `tero_grid`.
- `lengths` : edge lengths from `tero_grid`.
- `n_nodes` : total number of nodes (params.n_grid^2).

Solver choice: Tsit5 (explicit RK45). Switch to Rodas4() if the ODE
becomes stiff at extreme gamma/mu values.
"""
function solve_tero(params::TeroParams; D0=nothing)
    edges, lengths, source, food = tero_grid(params)
    n_nodes = params.n_grid^2
    n_edges = length(edges)

    u0    = isnothing(D0) ? ones(n_edges) : D0
    p_ode = (edges, lengths, n_nodes, source, food,
             params.gamma, params.mu)

    prob = ODEProblem(tero_ode!, u0, params.t_span, p_ode)
    sol = solve(prob, Tsit5();
            reltol=1e-4, abstol=1e-6,
            maxiters=100_000, save_everystep=true)

    return sol, edges, lengths, n_nodes
end

# ── Measurement ───────────────────────────────────────────────────────────────

"""
    tero_x_cross(sol, edges, params) → Float64

Extract the x-coordinate (NetLogo patches) of the dominant tube's crossing
of the zone boundary at the final simulation time.

Identifies the boundary edge (connecting a Zone-1 row to a Zone-2 row)
with the highest final conductance, and returns the midpoint x-position
of that edge in NetLogo patch coordinates.
"""
function tero_x_cross(sol, edges, params::TeroParams)
    n       = params.n_grid
    half    = n ÷ 2
    D_final = sol.u[end]

    node_i(idx) = (idx - 1) % n + 1   # column index (x direction)
    node_j(idx) = (idx - 1) ÷ n + 1   # row index    (y direction)

    best_D    = -Inf
    best_x    = 1.0

    for (k, (ni, nj)) in enumerate(edges)
        ji = node_j(ni);  jj = node_j(nj)
        ii = node_i(ni);  ij = node_i(nj)

        # Boundary edge: one endpoint in Zone 1 (j ≤ half), one in Zone 2
        crossing = (ji == half && jj == half + 1) ||
                   (ji == half + 1 && jj == half)

        if crossing && D_final[k] > best_D
            best_D = D_final[k]
            best_x = (ii + ij) / 2.0   # midpoint column (may be fractional for diagonals)
        end
    end

    # Convert grid column midpoint → NetLogo x coordinate
    return -75.0 + (best_x - 1.0) * 150.0 / (n - 1)
end

# ── Visualisation helper ──────────────────────────────────────────────────────

"""
    tero_conductance_field(sol, edges, params) → Matrix{Float64}

Return an (n_grid × n_grid) matrix of node conductance at the final time.
Entry [i, j] is the sum of conductances of all edges touching node (i, j),
where i is the column index (x direction) and j is the row index (y direction).

This convention matches the Jones model's `chemo[xi, yj]` storage: the first
index is x. Plot with `heatmap!(ax, xs, ys, field)` — no transpose needed.
"""
function tero_conductance_field(sol, edges, params::TeroParams)
    n       = params.n_grid
    D_final = sol.u[end]
    field   = zeros(n, n)

    node_i(idx) = (idx - 1) % n + 1
    node_j(idx) = (idx - 1) ÷ n + 1

    for (k, (ni, nj)) in enumerate(edges)
        ii = node_i(ni);  ji = node_j(ni)
        ij = node_i(nj);  jj = node_j(nj)
        d  = max(D_final[k], 0.0)   # clamp negatives from numerical noise
        field[ii, ji] += d
        field[ij, jj] += d
    end

    return field
end