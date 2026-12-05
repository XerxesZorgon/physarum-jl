# src/FrontVein/Network.jl

const INOC_NODE_ID          = 1
const GHOST_SEED_OFFSET     = 1_000_003
const GHOST_BORDER_SPACINGS = 4.0
const SEGMENT_SAMPLE_STEP   = 0.5

@inline _coord_to_cell(c::Float64)::Int = floor(Int, c + 0.5)

function _segment_in_habitat(
    hab::BitMatrix,
    W::Int,
    H::Int,
    x1::Float64,
    y1::Float64,
    x2::Float64,
    y2::Float64,
)::Bool
    dx, dy = x2 - x1, y2 - y1
    n_steps = max(1, ceil(Int, hypot(dx, dy) / SEGMENT_SAMPLE_STEP))
    inv_n = 1.0 / n_steps
    @inbounds for s in 0:n_steps
        sx = s == n_steps ? x2 : (x1 + (s * inv_n) * dx)
        sy = s == n_steps ? y2 : (y1 + (s * inv_n) * dy)
        si, sj = _coord_to_cell(sx), _coord_to_cell(sy)
        (_in_bounds(si, sj, W, H) && hab[si, sj]) || return false
    end
    return true
end

function _sample_habitat_nodes(
    hab_cells::Vector{CartesianIndex{2}},
    ix::Float64,
    iy::Float64,
    inoc_ci::Int,
    inoc_cj::Int,
    n_total::Int,
    rng::AbstractRNG,
)
    n_hab = length(hab_cells)
    xs     = Vector{Float64}(undef, n_total)
    ys     = Vector{Float64}(undef, n_total)
    cell_i = Vector{Int}(undef, n_total)
    cell_j = Vector{Int}(undef, n_total)

    xs[INOC_NODE_ID], ys[INOC_NODE_ID]         = ix, iy
    cell_i[INOC_NODE_ID], cell_j[INOC_NODE_ID] = inoc_ci, inoc_cj

    @inbounds for k in 2:n_total
        while true
            c = hab_cells[rand(rng, 1:n_hab)]
            x = c[1] - 0.5 + rand(rng)
            y = c[2] - 0.5 + rand(rng)
            if x != ix || y != iy
                xs[k], ys[k]         = x, y
                cell_i[k], cell_j[k] = c[1], c[2]
                break
            end
        end
    end
    return (xs, ys, cell_i, cell_j)
end

function _build_triangulation_points(
    xs::Vector{Float64},
    ys::Vector{Float64},
    hab::BitMatrix,
    density::Float64,
    seed::Int,
)::Vector{Tuple{Float64,Float64}}
    W, H = size(hab)
    n_total = length(xs)
    pad = max(1, ceil(Int, GHOST_BORDER_SPACINGS / sqrt(density)))
    H_pad = H + 2 * pad
    nonhab_cells = findall(!, hab)
    n_nonhab = length(nonhab_cells)

    a_nonhab = Float64(n_nonhab)
    a_side   = Float64(pad * H_pad)
    a_horiz  = Float64(W * pad)
    total_ghost_area = a_nonhab + 2.0 * a_side + 2.0 * a_horiz
    n_ghost = round(Int, density * total_ghost_area)

    all_pts = Vector{Tuple{Float64,Float64}}(undef, n_total + n_ghost)
    @inbounds for k in 1:n_total
        all_pts[k] = (xs[k], ys[k])
    end

    ghost_rng = Xoshiro(seed + GHOST_SEED_OFFSET)
    t1 = a_nonhab
    t2 = t1 + a_side
    t3 = t2 + a_side
    t4 = t3 + a_horiz
    pad_f, H_pad_f, W_f = Float64(pad), Float64(H_pad), Float64(W)
    @inbounds for g in 1:n_ghost
        u = rand(ghost_rng) * total_ghost_area
        if u < t1
            c = nonhab_cells[rand(ghost_rng, 1:n_nonhab)]
            gx = c[1] - 0.5 + rand(ghost_rng)
            gy = c[2] - 0.5 + rand(ghost_rng)
        elseif u < t2
            gx = (0.5 - pad_f) + rand(ghost_rng) * pad_f
            gy = (0.5 - pad_f) + rand(ghost_rng) * H_pad_f
        elseif u < t3
            gx = (W_f + 0.5) + rand(ghost_rng) * pad_f
            gy = (0.5 - pad_f) + rand(ghost_rng) * H_pad_f
        elseif u < t4
            gx = 0.5 + rand(ghost_rng) * W_f
            gy = (0.5 - pad_f) + rand(ghost_rng) * pad_f
        else
            gx = 0.5 + rand(ghost_rng) * W_f
            gy = (Float64(H) + 0.5) + rand(ghost_rng) * pad_f
        end
        all_pts[n_total + g] = (gx, gy)
    end
    return all_pts
end

function _extract_habitat_edges(tri, hab::BitMatrix, xs::Vector{Float64}, ys::Vector{Float64})
    W, H = size(hab)
    n_total = length(xs)
    edge_pairs = Tuple{Int,Int}[]
    @inbounds for (a, b) in each_solid_edge(tri)
        (a <= n_total && b <= n_total) || continue
        u, v = a < b ? (a, b) : (b, a)
        _segment_in_habitat(hab, W, H, xs[u], ys[u], xs[v], ys[v]) && push!(edge_pairs, (u, v))
    end
    sort!(edge_pairs)
    unique!(edge_pairs)

    n_edges = length(edge_pairs)
    L   = Vector{Float64}(undef, n_edges)
    adj = [Tuple{Int,Int}[] for _ in 1:n_total]
    @inbounds for e in 1:n_edges
        u, v = edge_pairs[e]
        L[e] = hypot(xs[v] - xs[u], ys[v] - ys[u])
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end
    return (edge_pairs, L, adj)
end

struct FVNetwork
    xs::Vector{Float64}
    ys::Vector{Float64}
    cell_i::Vector{Int}
    cell_j::Vector{Int}
    edges::Vector{Tuple{Int,Int}}
    L::Vector{Float64}
    adj::Vector{Vector{Tuple{Int,Int}}}
    inoc_node::Int
end

"""
    build_network(p::FrontVeinParams, layout::FVLayout) -> FVNetwork

Build a seeded random Delaunay vein network inside `layout.habitat`.

Conventions:
- Habitat RNG: `Xoshiro(p.seed)` generates the habitat nodes so node coordinates and
  indices (`1:n_total`, with `inoc_node == 1`) are independent of ghost points.
- Cell ↔ coordinate mapping (matching `Layouts.jl`): cell `(i, j)` (`i ∈ 1:W`, `j ∈ 1:H`)
  is centred at `(float(i), float(j))` and spans `[i - 0.5, i + 0.5) × [j - 0.5, j + 0.5)`.
  A coordinate `(x, y)` maps to cell `(floor(Int, x + 0.5), floor(Int, y + 0.5))`.
- Node count: draws `round(Int, p.n_nodes * count(layout.habitat) / (p.W * p.H))` uniform
  random nodes inside habitable cells, plus node `1` (`inoc_node`) placed exactly at
  `layout.inoculum`.
- Ghost-point Delaunay triangulation: before triangulating, temporary ghost points are
  drawn from a separate RNG (`Xoshiro(p.seed + GHOST_SEED_OFFSET)`) at the same density
  `p.n_nodes / (p.W * p.H)` across all non-habitat cells and an exterior border strip of
  width `ceil(Int, GHOST_BORDER_SPACINGS / sqrt(density))` cells around the grid. This
  prevents convex-hull wall chords along straight habitat boundaries without any
  edge-length cap.
- Edge filtering: drops every ghost node and every edge touching one, then keeps only
  edges whose sample points along the segment (spacing ≤ `SEGMENT_SAMPLE_STEP` = 0.5 cell,
  endpoints included) all map to habitable cells.
"""
function build_network(p::FrontVeinParams, layout::FVLayout)::FVNetwork
    hab = layout.habitat
    W, H = size(hab)
    (W == p.W && H == p.H) ||
        throw(ArgumentError("layout habitat size ($W, $H) does not match params ($(p.W), $(p.H))"))

    hab_cells = findall(hab)
    n_hab = length(hab_cells)
    n_hab > 0 || throw(ArgumentError("layout habitat contains no habitable cells"))

    ix, iy = layout.inoculum
    inoc_ci, inoc_cj = _coord_to_cell(ix), _coord_to_cell(iy)
    (_in_bounds(inoc_ci, inoc_cj, W, H) && hab[inoc_ci, inoc_cj]) ||
        throw(ArgumentError("inoculum ($ix, $iy) lies outside layout habitat"))

    density = p.n_nodes / (p.W * p.H)
    n_total = round(Int, p.n_nodes * n_hab / (p.W * p.H)) + 1
    n_total >= 3 || throw(ArgumentError("need at least 3 total nodes for Delaunay triangulation; got $n_total"))

    rng = Xoshiro(p.seed)
    xs, ys, cell_i, cell_j = _sample_habitat_nodes(hab_cells, ix, iy, inoc_ci, inoc_cj, n_total, rng)
    all_pts = _build_triangulation_points(xs, ys, hab, density, p.seed)
    tri = triangulate(all_pts; rng = rng)
    edge_pairs, L, adj = _extract_habitat_edges(tri, hab, xs, ys)
    return FVNetwork(xs, ys, cell_i, cell_j, edge_pairs, L, adj, INOC_NODE_ID)
end
