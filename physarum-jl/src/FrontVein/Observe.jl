# src/FrontVein/Observe.jl

const N_ANGLE_BINS_FULL     = 360
const N_ANGLE_BINS_QUADRANT = 90
const N_FOURIER_FULL        = 12
const N_FOURIER_QUADRANT    = 6
const RAY_STEP_CELLS        = 0.5
const RAY_DIR_EPS           = 1e-12
const FLUX_CONC_FRAC        = 0.5
const DEFAULT_VEIN_THR      = 1.0
const DEFAULT_THICK_REL     = 0.1
const RIM_TOLERANCE_CELLS   = 10.0
const DEFAULT_FRAME_EVERY   = 2.0
const ALLOWED_ANGLE_RANGES  = (:full, :quadrant)

# ── Topology helpers ─────────────────────────────────────────────────────────

"""
    count_components_8(mask::AbstractMatrix{Bool}) -> Int

Count the 8-connected components of `true` cells in `mask`.
"""
function count_components_8(mask::AbstractMatrix{Bool})::Int
    W, H = size(mask)
    visited = falses(W, H)
    queue = Tuple{Int,Int}[]
    n_comp = 0
    @inbounds for j in 1:H, i in 1:W
        if mask[i, j] && !visited[i, j]
            n_comp += 1
            visited[i, j] = true
            empty!(queue)
            push!(queue, (i, j))
            head = 1
            while head <= length(queue)
                ci, cj = queue[head]
                head += 1
                for dj in -1:1, di in -1:1
                    (di == 0 && dj == 0) && continue
                    ni, nj = ci + di, cj + dj
                    if 1 <= ni <= W && 1 <= nj <= H && mask[ni, nj] && !visited[ni, nj]
                        visited[ni, nj] = true
                        push!(queue, (ni, nj))
                    end
                end
            end
        end
    end
    return n_comp
end

function _flood_fill_false_4!(
    visited::BitMatrix,
    mask::AbstractMatrix{Bool},
    queue::Vector{Tuple{Int,Int}},
    si::Int,
    sj::Int,
)
    W, H = size(mask)
    visited[si, sj] = true
    empty!(queue)
    push!(queue, (si, sj))
    head = 1
    @inbounds while head <= length(queue)
        ci, cj = queue[head]
        head += 1
        if ci > 1 && !mask[ci - 1, cj] && !visited[ci - 1, cj]
            visited[ci - 1, cj] = true; push!(queue, (ci - 1, cj))
        end
        if ci < W && !mask[ci + 1, cj] && !visited[ci + 1, cj]
            visited[ci + 1, cj] = true; push!(queue, (ci + 1, cj))
        end
        if cj > 1 && !mask[ci, cj - 1] && !visited[ci, cj - 1]
            visited[ci, cj - 1] = true; push!(queue, (ci, cj - 1))
        end
        if cj < H && !mask[ci, cj + 1] && !visited[ci, cj + 1]
            visited[ci, cj + 1] = true; push!(queue, (ci, cj + 1))
        end
    end
end

function _exterior_background(mask::AbstractMatrix{Bool})::BitMatrix
    W, H = size(mask)
    ext = falses(W, H)
    queue = Tuple{Int,Int}[]
    @inbounds for i in 1:W
        (!mask[i, 1] && !ext[i, 1]) && _flood_fill_false_4!(ext, mask, queue, i, 1)
        (!mask[i, H] && !ext[i, H]) && _flood_fill_false_4!(ext, mask, queue, i, H)
    end
    @inbounds for j in 2:(H - 1)
        (!mask[1, j] && !ext[1, j]) && _flood_fill_false_4!(ext, mask, queue, 1, j)
        (!mask[W, j] && !ext[W, j]) && _flood_fill_false_4!(ext, mask, queue, W, j)
    end
    return ext
end

"""
    count_holes_4(mask::AbstractMatrix{Bool}) -> Int

Count the 4-connected interior holes (`false` regions not connected to the grid border).
"""
function count_holes_4(mask::AbstractMatrix{Bool})::Int
    W, H = size(mask)
    visited = _exterior_background(mask)
    queue = Tuple{Int,Int}[]
    n_holes = 0
    @inbounds for j in 2:(H - 1), i in 2:(W - 1)
        if !mask[i, j] && !visited[i, j]
            n_holes += 1
            _flood_fill_false_4!(visited, mask, queue, i, j)
        end
    end
    return n_holes
end

# ── Front radius profile and Fourier modes ───────────────────────────────────

"""
    front_radius_profile(body, centre; angle_range = :full)
        -> (r::Vector{Float64}, mean::Float64, std::Float64, fourier::Vector{Float64})

Measure the radial front profile `r(θ)` of `body` from `centre = (cx, cy)`.

- `angle_range = :full`: 360 angular bins over `[0, 2π)` (`θ_b = 2π(b - 1)/360`), returning
  Fourier modes `n = 1:12`.
- `angle_range = :quadrant`: 90 angular bins over `0–90°` (`θ_b = (π/2)(b - 0.5)/90`),
  returning Fourier modes `n = 1:6` of the 90-bin signal.
- Along each bin angle `θ_b`, `r[b]` is the largest distance (sampled at `RAY_STEP_CELLS = 0.5`
  cells, matching `spike_coupled.jl`) to an occupied body cell.
- Fourier amplitude normalisation:
  `a_n = (2/N) ∑ r[b] cos(2π n (b - 1)/N)`, `b_n = (2/N) ∑ r[b] sin(2π n (b - 1)/N)`,
  `A_n = hypot(a_n, b_n)`, so that `r(θ) = R + A cos(n θ)` has mode-`n` amplitude `A`.
"""
function front_radius_profile(
    body::AbstractMatrix{Bool},
    centre::NTuple{2,<:Real};
    angle_range::Symbol = :full,
)
    angle_range in ALLOWED_ANGLE_RANGES ||
        throw(ArgumentError("angle_range must be one of $ALLOWED_ANGLE_RANGES; got :$angle_range"))

    W, H = size(body)
    cx, cy = Float64(centre[1]), Float64(centre[2])
    is_quad = (angle_range == :quadrant)
    n_bins  = is_quad ? N_ANGLE_BINS_QUADRANT : N_ANGLE_BINS_FULL
    n_modes = is_quad ? N_FOURIER_QUADRANT    : N_FOURIER_FULL

    radii = zeros(Float64, n_bins)
    max_diag = hypot(Float64(W), Float64(H))

    @inbounds for b in 1:n_bins
        θ = is_quad ? (0.5 * π) * (b - 0.5) / n_bins : 2π * (b - 1) / n_bins
        ct, st = cos(θ), sin(θ)

        rmax = max_diag
        if ct > RAY_DIR_EPS
            rmax = min(rmax, (W - cx) / ct)
        elseif ct < -RAY_DIR_EPS
            rmax = min(rmax, (1.0 - cx) / ct)
        end
        if st > RAY_DIR_EPS
            rmax = min(rmax, (H - cy) / st)
        elseif st < -RAY_DIR_EPS
            rmax = min(rmax, (1.0 - cy) / st)
        end

        n_steps = max(0, floor(Int, rmax / RAY_STEP_CELLS))
        last_in = 0.0
        for s_idx in 0:n_steps
            r = s_idx * RAY_STEP_CELLS
            gi = clamp(_coord_to_cell(cx + r * ct), 1, W)
            gj = clamp(_coord_to_cell(cy + r * st), 1, H)
            if body[gi, gj]
                last_in = r
            end
        end
        radii[b] = last_in
    end

    amps = zeros(Float64, n_modes)
    @inbounds for n in 1:n_modes
        an = 0.0
        bn = 0.0
        for b in 1:n_bins
            φ = 2π * n * (b - 1) / n_bins
            rb = radii[b]
            an += rb * cos(φ)
            bn += rb * sin(φ)
        end
        amps[n] = hypot(2.0 * an / n_bins, 2.0 * bn / n_bins)
    end

    return (r = radii, mean = mean(radii), std = std(radii), fourier = amps)
end

# ── Flux concentration ───────────────────────────────────────────────────────

"""
    flux_concentration(J::AbstractVector{<:Real}) -> Float64

Smallest fraction of entries in `J` that together carry at least 50 % of `sum(J)`
(sorted descending). Returns `NaN` if `J` is empty or `sum(J) <= 0`.
"""
function flux_concentration(J::AbstractVector{<:Real})::Float64
    isempty(J) && return NaN
    total = sum(Float64, J)
    total <= 0.0 && return NaN
    sorted = sort(Float64.(J); rev = true)
    target = FLUX_CONC_FRAC * total
    acc = 0.0
    @inbounds for (k, v) in enumerate(sorted)
        acc += v
        if acc >= target
            return k / length(sorted)
        end
    end
    return 1.0
end

# ── Vein graph metrics & widest path ─────────────────────────────────────────

function _uf_find!(parent::Dict{Int,Int}, x::Int)::Int
    r = x
    while parent[r] != r
        r = parent[r]
    end
    while parent[x] != r
        nxt = parent[x]
        parent[x] = r
        x = nxt
    end
    return r
end

function _rim_cells(body::AbstractMatrix{Bool})::Vector{Tuple{Int,Int}}
    W, H = size(body)
    ext = _exterior_background(body)
    rim = Tuple{Int,Int}[]
    @inbounds for j in 1:H, i in 1:W
        body[i, j] || continue
        on_rim = (i == 1 || i == W || j == 1 || j == H) ||
                 ext[i - 1, j] || ext[i + 1, j] || ext[i, j - 1] || ext[i, j + 1]
        on_rim && push!(rim, (i, j))
    end
    return rim
end

function _thick_graph_stats(net::FVNetwork, is_thick::BitVector)
    parent = Dict{Int,Int}()
    n_veins = 0
    @inbounds for e in eachindex(is_thick)
        if is_thick[e]
            n_veins += 1
            u, v = net.edges[e]
            haskey(parent, u) || (parent[u] = u)
            haskey(parent, v) || (parent[v] = v)
            ru = _uf_find!(parent, u)
            rv = _uf_find!(parent, v)
            ru != rv && (parent[ru] = rv)
        end
    end
    n_verts = length(parent)
    n_comp = 0
    for k in keys(parent)
        _uf_find!(parent, k) == k && (n_comp += 1)
    end
    cycle_rank = n_veins == 0 ? 0 : (n_veins - n_verts + n_comp)
    return (n_veins = n_veins, cycle_rank = cycle_rank, has_inoc = haskey(parent, net.inoc_node))
end

function _thick_trunk_to_rim(net::FVNetwork, is_thick::BitVector, body::AbstractMatrix{Bool})
    inoc = net.inoc_node
    rim = _rim_cells(body)
    isempty(rim) && return (reaches_rim = false, trunk_length = 0.0, tip_to_rim = Inf)

    dist = fill(Inf, length(net.xs))
    dist[inoc] = 0.0
    heap_d = Float64[0.0]
    heap_u = Int[inoc]
    reached = Int[]

    @inbounds while !isempty(heap_d)
        d, u = _heap_pop!(heap_d, heap_u)
        d > dist[u] && continue
        u != inoc && push!(reached, u)
        for (v, e) in net.adj[u]
            is_thick[e] || continue
            nd = d + net.L[e]
            if nd < dist[v]
                dist[v] = nd
                _heap_push!(heap_d, heap_u, nd, v)
            end
        end
    end
    isempty(reached) && return (reaches_rim = false, trunk_length = 0.0, tip_to_rim = Inf)

    best_rim_d2 = Inf
    best_u = reached[1]
    @inbounds for u in reached
        ux, uy = net.xs[u], net.ys[u]
        d2_min = Inf
        for (ri, rj) in rim
            dx, dy = Float64(ri) - ux, Float64(rj) - uy
            d2 = dx * dx + dy * dy
            d2 < d2_min && (d2_min = d2)
        end
        if d2_min < best_rim_d2 || (d2_min == best_rim_d2 && dist[u] < dist[best_u])
            best_rim_d2 = d2_min
            best_u = u
        end
    end
    tip_to_rim = sqrt(best_rim_d2)
    return (reaches_rim = tip_to_rim <= RIM_TOLERANCE_CELLS, trunk_length = dist[best_u], tip_to_rim = tip_to_rim)
end

"""
    vein_graph_metrics(net, D, active; thr = 1.0, body = nothing)
        -> (n_veins, cycle_rank, reaches_rim, trunk_length, tip_to_rim)

Compute metrics on the thick-vein subgraph (`active[e] && D[e] > thr`):
- `n_veins`: number of thick-vein edges;
- `cycle_rank`: `E - V + components` over thick-vein edges and their incident vertices only;
- if `body !== nothing`: finds all nodes reachable from `net.inoc_node` along unbroken
  thick-vein paths (shortest geometric length along thick veins via Dijkstra) and measures
  the minimum Euclidean distance `tip_to_rim` to the exterior rim of `body`, setting
  `reaches_rim = (tip_to_rim <= RIM_TOLERANCE_CELLS)` (10 cells) and `trunk_length` to that
  path's geometric length (or `0.0` if no thick vein touches `inoc_node`). When `body === nothing`,
  `reaches_rim`, `trunk_length`, and `tip_to_rim` are `nothing`.
"""
function vein_graph_metrics(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool};
    thr::Real = DEFAULT_VEIN_THR,
    body::Union{Nothing,AbstractMatrix{Bool}} = nothing,
)
    n_edges = length(net.edges)
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))

    thr_f = Float64(thr)
    is_thick = BitVector(active[e] && Float64(D[e]) > thr_f for e in 1:n_edges)
    gs = _thick_graph_stats(net, is_thick)

    body === nothing && return (
        n_veins = gs.n_veins, cycle_rank = gs.cycle_rank,
        reaches_rim = nothing, trunk_length = nothing, tip_to_rim = nothing,
    )
    if gs.n_veins == 0 || !gs.has_inoc
        return (
            n_veins = gs.n_veins, cycle_rank = gs.cycle_rank,
            reaches_rim = false, trunk_length = 0.0, tip_to_rim = Inf,
        )
    end
    tr = _thick_trunk_to_rim(net, is_thick, body)
    return (
        n_veins = gs.n_veins, cycle_rank = gs.cycle_rank,
        reaches_rim = tr.reaches_rim, trunk_length = tr.trunk_length, tip_to_rim = tr.tip_to_rim,
    )
end

"""
    main_vein_path(net, D, active, from, to)
        -> (nodes::Vector{Int}, bottleneck::Float64, length::Float64)

Find the widest active path from node `from` to node `to` (maximising the minimum `D[e]`
along the path), breaking ties by shortest geometric length `sum(net.L[e])`.

Implemented in two exact passes:
1. Bottleneck Dijkstra to determine the maximum achievable minimum conductivity `W_opt`.
2. Standard shortest-path Dijkstra over active edges with `D[e] >= W_opt` to obtain the
   shortest-length path among all widest paths.

If `to` is unreachable from `from` along positive-`D` active edges, returns
`(nodes = Int[], bottleneck = 0.0, length = Inf)`.
"""
function main_vein_path(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    from::Integer,
    to::Integer,
)
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))
    s, t = Int(from), Int(to)
    (1 <= s <= n_nodes && 1 <= t <= n_nodes) ||
        throw(ArgumentError("from=$s and to=$t must lie in 1:$n_nodes"))
    s == t && return (nodes = [s], bottleneck = Inf, length = 0.0)

    # Pass 1: maximum bottleneck conductivity W_opt
    width = fill(0.0, n_nodes)
    width[s] = Inf
    mh_w = Float64[Inf]
    mh_u = Int[s]
    @inbounds while !isempty(mh_w)
        w, u = _heap_pop!(_max_key_less, mh_w, mh_u)
        w < width[u] && continue
        u == t && break
        for (v, e) in net.adj[u]
            active[e] || continue
            de = Float64(D[e])
            de > 0.0 || continue
            nw = min(w, de)
            if nw > width[v]
                width[v] = nw
                _heap_push!(_max_key_less, mh_w, mh_u, nw, v)
            end
        end
    end

    W_opt = width[t]
    W_opt > 0.0 || return (nodes = Int[], bottleneck = 0.0, length = Inf)

    # Pass 2: shortest geometric path using only active edges with D[e] >= W_opt
    dist = fill(Inf, n_nodes)
    prev = zeros(Int, n_nodes)
    dist[s] = 0.0
    heap_d = Float64[0.0]
    heap_u = Int[s]
    @inbounds while !isempty(heap_d)
        d, u = _heap_pop!(heap_d, heap_u)
        d > dist[u] && continue
        u == t && break
        for (v, e) in net.adj[u]
            (active[e] && Float64(D[e]) >= W_opt) || continue
            nd = d + net.L[e]
            if nd < dist[v]
                dist[v] = nd
                prev[v] = u
                _heap_push!(heap_d, heap_u, nd, v)
            end
        end
    end
    isfinite(dist[t]) || return (nodes = Int[], bottleneck = 0.0, length = Inf)

    path = Int[]
    cur = t
    while cur != 0
        push!(path, cur)
        cur == s && break
        cur = prev[cur]
    end
    reverse!(path)
    return (nodes = path, bottleneck = W_opt, length = dist[t])
end

# ── Hydraulic least-resistance path & relative thick-vein metrics (M15) ──────

function _least_resistance_dijkstra(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    s::Int;
    target::Int = 0,
)
    n_nodes   = length(net.xs)
    res       = fill(Inf, n_nodes)
    geo       = fill(Inf, n_nodes)
    prev_node = zeros(Int, n_nodes)
    prev_edge = zeros(Int, n_nodes)
    res[s]    = 0.0
    geo[s]    = 0.0
    heap_r    = Float64[0.0]
    heap_u    = Int[s]

    @inbounds while !isempty(heap_r)
        r, u = _heap_pop!(heap_r, heap_u)
        r > res[u] && continue
        u == target && break
        gu = geo[u]
        for (v, e) in net.adj[u]
            active[e] || continue
            de = Float64(D[e])
            (de > 0.0 && isfinite(de)) || continue
            le = net.L[e]
            nr = r + le / de
            ng = gu + le
            if nr < res[v] || (nr == res[v] && ng < geo[v])
                res[v]       = nr
                geo[v]       = ng
                prev_node[v] = u
                prev_edge[v] = e
                _heap_push!(heap_r, heap_u, nr, v)
            end
        end
    end
    return (res, geo, prev_node, prev_edge)
end

"""
    least_resistance_path(net, D, active, from, to)
        -> (nodes::Vector{Int}, resistance::Float64, length::Float64)

Find the minimum hydraulic resistance active path from node `from` to node `to` using
Dijkstra with edge cost `net.L[e] / D[e]`. Inactive edges and edges with `D[e] <= 0`
(or non-finite `D[e]`) are excluded. Ties in total resistance are broken by shorter
geometric length. If `to` is unreachable from `from`, returns
`(nodes = Int[], resistance = Inf, length = Inf)`.
"""
function least_resistance_path(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    from::Integer,
    to::Integer,
)
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))
    s, t = Int(from), Int(to)
    (1 <= s <= n_nodes && 1 <= t <= n_nodes) ||
        throw(ArgumentError("from=$s and to=$t must lie in 1:$n_nodes"))
    s == t && return (nodes = [s], resistance = 0.0, length = 0.0)

    res, geo, prev_node, _ = _least_resistance_dijkstra(net, D, active, s; target = t)
    isfinite(res[t]) || return (nodes = Int[], resistance = Inf, length = Inf)

    path = Int[]
    cur = t
    while cur != 0
        push!(path, cur)
        cur == s && break
        cur = prev_node[cur]
    end
    reverse!(path)
    return (nodes = path, resistance = res[t], length = geo[t])
end

"""
    thick_mask(D, active; rel = 0.1) -> BitVector

Return a `BitVector` selecting active edges with `D[e] >= rel * max(D over active edges)`.
If no active edge has positive `D`, returns an all-`false` `BitVector`.
"""
function thick_mask(
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool};
    rel::Real = DEFAULT_THICK_REL,
)::BitVector
    n_edges = length(D)
    length(active) == n_edges ||
        throw(ArgumentError("length(active)=$(length(active)) must match length(D)=$n_edges"))
    rel_f = Float64(rel)
    (isfinite(rel_f) && rel_f >= 0.0) ||
        throw(ArgumentError("rel must be finite and non-negative; got $rel"))

    d_max = _max_active_D(D, active)
    mask = falses(n_edges)
    d_max <= 0.0 && return mask

    thr = rel_f * d_max
    @inbounds for e in 1:n_edges
        if active[e]
            de = Float64(D[e])
            (isfinite(de) && de >= thr) && (mask[e] = true)
        end
    end
    return mask
end

"""
    trunk_reach(net, D, active, body, frontier, inoc; rel = 0.1)
        -> (gap::Float64, frontier_node::Int, path::Vector{Int}, last_thick_node::Int)

Measure how closely an unbroken thick trunk (`thick_mask(D, active; rel = rel)`) approaches
the frontier along hydraulic least-resistance paths from `inoc`.

For each reachable node `f` in `frontier` (`f != inoc`), takes the least-resistance path
from `inoc` to `f`, walks from `inoc` while edges remain thick, and computes the Euclidean
gap from the last thick node reached to `f`. Returns the minimum gap over `frontier`, its
frontier node, the full least-resistance path, and the last thick node along that path.
If no frontier node is reachable, returns `(gap = Inf, frontier_node = 0, path = Int[],
last_thick_node = 0)`.
"""
function trunk_reach(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    body::AbstractMatrix{Bool},
    frontier::AbstractVector{<:Integer},
    inoc::Integer;
    rel::Real = DEFAULT_THICK_REL,
)
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    length(D) == n_edges      || throw(ArgumentError("length(D)=$(length(D)) must match n_edges=$n_edges"))
    length(active) == n_edges || throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))
    s = Int(inoc)
    (1 <= s <= n_nodes) || throw(ArgumentError("inoc=$s must lie in 1:$n_nodes"))

    is_thick = thick_mask(D, active; rel = rel)
    isempty(frontier) && return (gap = Inf, frontier_node = 0, path = Int[], last_thick_node = 0)

    res, _, prev_node, prev_edge = _least_resistance_dijkstra(net, D, active, s)

    best_gap, best_res, best_f, best_tip = Inf, Inf, 0, 0
    best_path = Int[]
    p_nodes = Int[]
    p_edges = Int[]

    @inbounds for f_raw in frontier
        f = Int(f_raw)
        (1 <= f <= n_nodes && f != s && isfinite(res[f])) || continue

        empty!(p_nodes)
        empty!(p_edges)
        cur = f
        while cur != s && cur != 0
            push!(p_nodes, cur)
            push!(p_edges, prev_edge[cur])
            cur = prev_node[cur]
        end
        cur == s || continue
        push!(p_nodes, s)
        reverse!(p_nodes)
        reverse!(p_edges)

        last_thick = s
        for idx in eachindex(p_edges)
            if is_thick[p_edges[idx]]
                last_thick = p_nodes[idx + 1]
            else
                break
            end
        end

        gap = hypot(net.xs[f] - net.xs[last_thick], net.ys[f] - net.ys[last_thick])
        rf  = res[f]
        if gap < best_gap ||
           (gap == best_gap && (rf < best_res || (rf == best_res && f < best_f)))
            best_gap, best_res, best_f, best_tip = gap, rf, f, last_thick
            best_path = copy(p_nodes)
        end
    end

    return (gap = best_gap, frontier_node = best_f, path = best_path, last_thick_node = best_tip)
end

function trunk_reach(
    net::FVNetwork,
    D::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    body::AbstractMatrix{Bool},
    inoc::Integer;
    rel::Real = DEFAULT_THICK_REL,
)
    return trunk_reach(net, D, active, body, frontier_nodes(net, body, active), inoc; rel = rel)
end

# ── Recorder and output serialisation ────────────────────────────────────────

const FVFrameRow = NamedTuple{
    (
        :t, :step, :area, :n_components, :n_holes,
        :r_mean, :r_std, :top_mode_n, :top_mode_amp,
        :flux_conc, :n_veins, :cycle_rank, :reaches_rim, :trunk_length, :tip_to_rim,
    ),
    Tuple{
        Float64, Int, Int, Int, Int,
        Float64, Float64, Int, Float64,
        Float64, Int, Int, Bool, Float64, Float64,
    },
}

mutable struct Recorder
    frame_every::Float64
    angle_range::Symbol
    vein_thr::Float64
    arrival_time::Union{Nothing,Float64}
    last_frame_t::Float64
    frames::Vector{FVFrameRow}
end

"""
    Recorder(; frame_every = 2.0, angle_range = :full, vein_thr = 1.0)

Observer callable for `run_frontvein`. Records per-frame metrics every `frame_every` model
time units and tracks `arrival_time` (the first `t` at which any body cell is within
`FAR_MARGIN_CELLS` = 5 cells of `layout.target`, or `nothing` if never reached / no target).
"""
function Recorder(;
    frame_every::Real = DEFAULT_FRAME_EVERY,
    angle_range::Symbol = :full,
    vein_thr::Real = DEFAULT_VEIN_THR,
)::Recorder
    fe = Float64(frame_every)
    fe > 0.0 || throw(ArgumentError("frame_every must be positive; got $frame_every"))
    angle_range in ALLOWED_ANGLE_RANGES ||
        throw(ArgumentError("angle_range must be one of $ALLOWED_ANGLE_RANGES; got :$angle_range"))
    vt = Float64(vein_thr)
    vt >= 0.0 || throw(ArgumentError("vein_thr must be non-negative; got $vein_thr"))
    return Recorder(fe, angle_range, vt, nothing, 0.0, FVFrameRow[])
end

function _measure_frame(r::Recorder, m::FVModel)::FVFrameRow
    prof = front_radius_profile(m.body, m.layout.inoculum; angle_range = r.angle_range)
    top_idx = argmax(prof.fourier)
    vm = vein_graph_metrics(m.net, m.D, m.active; thr = r.vein_thr, body = m.body)
    return (
        t            = m.t,
        step         = m.step,
        area         = count(m.body),
        n_components = count_components_8(m.body),
        n_holes      = count_holes_4(m.body),
        r_mean       = prof.mean,
        r_std        = prof.std,
        top_mode_n   = top_idx,
        top_mode_amp = prof.fourier[top_idx],
        flux_conc    = flux_concentration(m.J),
        n_veins      = vm.n_veins,
        cycle_rank   = vm.cycle_rank,
        reaches_rim  = vm.reaches_rim,
        trunk_length = vm.trunk_length,
        tip_to_rim   = vm.tip_to_rim,
    )
end

function (r::Recorder)(m::FVModel)
    if r.arrival_time === nothing && m.layout.target !== nothing
        if _near_far_point(m.body, m.layout.target)
            r.arrival_time = m.t
        end
    end
    if m.t - r.last_frame_t >= r.frame_every - TIME_EPS_FRAC * m.params.dt
        push!(r.frames, _measure_frame(r, m))
        r.last_frame_t = m.t
    end
    return r
end

_json_safe(x::Float64) = isfinite(x) ? x : nothing
_json_safe(x) = x

"""
    write_outputs(rec::Recorder, m::FVModel, dir::AbstractString; reason = nothing) -> dir

Write `summary.json` and `metrics.csv` into `dir` (creating `dir` if needed).
Non-finite floats in `summary.json` are serialised as `null`.
"""
function write_outputs(
    rec::Recorder,
    m::FVModel,
    dir::AbstractString;
    reason::Union{Nothing,Symbol} = nothing,
)
    mkpath(dir)

    prof = front_radius_profile(m.body, m.layout.inoculum; angle_range = rec.angle_range)
    vm = vein_graph_metrics(m.net, m.D, m.active; thr = rec.vein_thr, body = m.body)
    summary = Dict{String,Any}(
        "layout"             => m.layout.name,
        "mode"               => String(m.params.mode),
        "seed"               => m.params.seed,
        "final_t"            => m.t,
        "final_step"         => m.step,
        "stop_reason"        => reason === nothing ? nothing : String(reason),
        "area"               => count(m.body),
        "n_components"       => count_components_8(m.body),
        "n_holes"            => count_holes_4(m.body),
        "r_mean"             => _json_safe(prof.mean),
        "r_std"              => _json_safe(prof.std),
        "fourier"            => [_json_safe(a) for a in prof.fourier],
        "flux_concentration" => _json_safe(flux_concentration(m.J)),
        "n_veins"            => vm.n_veins,
        "cycle_rank"         => vm.cycle_rank,
        "reaches_rim"        => vm.reaches_rim,
        "trunk_length"       => _json_safe(vm.trunk_length),
        "tip_to_rim"         => _json_safe(vm.tip_to_rim),
        "arrival_time"       => rec.arrival_time,
        "n_frames"           => length(rec.frames),
    )

    open(joinpath(dir, "summary.json"), "w") do io
        JSON3.pretty(io, summary)
    end

    fs = rec.frames
    CSV.write(joinpath(dir, "metrics.csv"), (
        t            = Float64[f.t for f in fs],
        step         = Int[f.step for f in fs],
        area         = Int[f.area for f in fs],
        n_components = Int[f.n_components for f in fs],
        n_holes      = Int[f.n_holes for f in fs],
        r_mean       = Float64[f.r_mean for f in fs],
        r_std        = Float64[f.r_std for f in fs],
        top_mode_n   = Int[f.top_mode_n for f in fs],
        top_mode_amp = Float64[f.top_mode_amp for f in fs],
        flux_conc    = Float64[f.flux_conc for f in fs],
        n_veins      = Int[f.n_veins for f in fs],
        cycle_rank   = Int[f.cycle_rank for f in fs],
        reaches_rim  = Bool[f.reaches_rim for f in fs],
        trunk_length = Float64[f.trunk_length for f in fs],
        tip_to_rim   = Float64[f.tip_to_rim for f in fs],
    ))

    return dir
end

# ── Snell refraction observables (ADR-013, M16) ──────────────────────────────

const SNELL_DEFAULT_WINDOW = 30.0
const FERMAT_X_TOL         = 1e-12
const FERMAT_MAX_ITER      = 100

function _region_frontier_length(
    body::AbstractMatrix{Bool},
    habitat::AbstractMatrix{Bool},
    region::AbstractMatrix{Bool},
)::Int
    W, H = size(body)
    n = 0
    @inbounds for j in 1:H, i in 1:W
        (region[i, j] && body[i, j]) || continue
        has_empty_nbr =
            (i > 1 && habitat[i - 1, j] && !body[i - 1, j]) ||
            (i < W && habitat[i + 1, j] && !body[i + 1, j]) ||
            (j > 1 && habitat[i, j - 1] && !body[i, j - 1]) ||
            (j < H && habitat[i, j + 1] && !body[i, j + 1])
        has_empty_nbr && (n += 1)
    end
    return n
end

"""
    region_front_speed(body1, body2, habitat, region, Δt) -> Float64

Mean front-advance speed inside `region` between two occupancy masks `body1` and `body2`
separated by `Δt > 0`, using grids indexed `[x, y]`:

- Frontier length `F(body)` is the number of cells in `region` that belong to `body` and
  have at least one 4-neighbour inside the grid that is in `habitat` but not in `body`.
- Returns `count(region .& body2 .& .!body1) / (Δt * mean(F(body1), F(body2)))`, or `NaN`
  if the mean frontier length is zero.
"""
function region_front_speed(
    body1::AbstractMatrix{Bool},
    body2::AbstractMatrix{Bool},
    habitat::AbstractMatrix{Bool},
    region::AbstractMatrix{Bool},
    Δt::Real,
)::Float64
    sz = size(body1)
    (size(body2) == sz && size(habitat) == sz && size(region) == sz) ||
        throw(ArgumentError(
            "body1, body2, habitat, and region must have matching sizes; got " *
            "$(size(body1)), $(size(body2)), $(size(habitat)), $(size(region))",
        ))
    dt = Float64(Δt)
    (isfinite(dt) && dt > 0.0) ||
        throw(ArgumentError("Δt must be finite and positive; got $Δt"))

    f1 = _region_frontier_length(body1, habitat, region)
    f2 = _region_frontier_length(body2, habitat, region)
    mean_f = 0.5 * (f1 + f2)
    mean_f == 0.0 && return NaN

    W, H = sz
    n_added = 0
    @inbounds for j in 1:H, i in 1:W
        (region[i, j] && body2[i, j] && !body1[i, j]) && (n_added += 1)
    end
    return Float64(n_added) / (dt * mean_f)
end

function _ols_angle_from_normal(xs::Vector{Float64}, ys::Vector{Float64})::Float64
    n = length(ys)
    n < 2 && return NaN
    mx = mean(xs)
    my = mean(ys)
    syy = 0.0
    syx = 0.0
    @inbounds for k in 1:n
        dy = ys[k] - my
        syy += dy * dy
        syx += dy * (xs[k] - mx)
    end
    syy == 0.0 && return NaN
    return atand(syx / syy)
end

"""
    side_angles(path, yb; window = 30.0) -> (θ1::Float64, θ2::Float64)

Fit `x = a + s * y` by ordinary least squares on each side of the horizontal boundary
`y = yb` from an ordered vector of `(x, y)` points, and return `(θ1, θ2)` in degrees
measured from the boundary normal (`+y`), positive toward `+x` (`θ = atand(s)`).

Side 1 uses points with `yb - window <= y < yb`; side 2 uses points with
`yb < y <= yb + window`. Returns `NaN` for any side with fewer than 2 points.
"""
function side_angles(
    path::AbstractVector{<:NTuple{2,<:Real}},
    yb::Real;
    window::Real = SNELL_DEFAULT_WINDOW,
)::Tuple{Float64,Float64}
    yb_f = Float64(yb)
    win_f = Float64(window)
    isfinite(yb_f) || throw(ArgumentError("yb must be finite; got $yb"))
    (isfinite(win_f) && win_f >= 0.0) ||
        throw(ArgumentError("window must be finite and non-negative; got $window"))

    x1 = Float64[]; y1 = Float64[]
    x2 = Float64[]; y2 = Float64[]
    lo = yb_f - win_f
    hi = yb_f + win_f
    for pt in path
        px, py = Float64(pt[1]), Float64(pt[2])
        if lo <= py < yb_f
            push!(x1, px); push!(y1, py)
        elseif yb_f < py <= hi
            push!(x2, px); push!(y2, py)
        end
    end
    return (_ols_angle_from_normal(x1, y1), _ols_angle_from_normal(x2, y2))
end

"""
    crossing_x(path, yb) -> Float64

Return the `x`-coordinate at which the first segment of `path` (an ordered vector of
`(x, y)` points) crosses or touches the horizontal line `y = yb`, computed by linear
interpolation. Returns `NaN` if no segment crosses or touches `y = yb`.
"""
function crossing_x(
    path::AbstractVector{<:NTuple{2,<:Real}},
    yb::Real,
)::Float64
    yb_f = Float64(yb)
    isfinite(yb_f) || throw(ArgumentError("yb must be finite; got $yb"))
    n = length(path)
    n < 2 && return NaN

    @inbounds for k in 1:(n - 1)
        x1, y1 = Float64(path[k][1]), Float64(path[k][2])
        x2, y2 = Float64(path[k + 1][1]), Float64(path[k + 1][2])
        d1 = y1 - yb_f
        d2 = y2 - yb_f
        if d1 == 0.0
            return x1
        elseif d2 == 0.0
            return x2
        elseif (d1 < 0.0 && d2 > 0.0) || (d1 > 0.0 && d2 < 0.0)
            t = -d1 / (d2 - d1)
            return x1 + t * (x2 - x1)
        end
    end
    return NaN
end

"""
    fermat_crossing(A, B, yb, v1, v2) -> Float64

Return the `x`-coordinate on the horizontal line `y = yb` that minimises the travel time
`|A - P| / v1 + |P - B| / v2` for `P = (x, yb)`, with `A` on side 1 (`A[2] != yb`), `B` on
side 2 (`B[2] != yb`), and positive speeds `v1, v2`. Solved by bisection on the monotone
derivative condition between `A[1]` and `B[1]` to `< 1e-10` in `x`.
"""
function fermat_crossing(
    A::NTuple{2,<:Real},
    B::NTuple{2,<:Real},
    yb::Real,
    v1::Real,
    v2::Real,
)::Float64
    ax, ay = Float64(A[1]), Float64(A[2])
    bx, by = Float64(B[1]), Float64(B[2])
    yb_f = Float64(yb)
    v1_f = Float64(v1)
    v2_f = Float64(v2)

    (isfinite(ax) && isfinite(ay) && isfinite(bx) && isfinite(by) && isfinite(yb_f)) ||
        throw(ArgumentError("A, B, and yb must be finite"))
    (isfinite(v1_f) && v1_f > 0.0) ||
        throw(ArgumentError("v1 must be finite and positive; got $v1"))
    (isfinite(v2_f) && v2_f > 0.0) ||
        throw(ArgumentError("v2 must be finite and positive; got $v2"))
    (ay != yb_f && by != yb_f) ||
        throw(ArgumentError("A and B must lie off the boundary y = $yb_f; got A=$A, B=$B"))

    ax == bx && return ax

    dy1 = abs(yb_f - ay)
    dy2 = abs(by - yb_f)
    lo, hi = ax < bx ? (ax, bx) : (bx, ax)

    for _ in 1:FERMAT_MAX_ITER
        mid = 0.5 * (lo + hi)
        (hi - lo <= FERMAT_X_TOL || mid == lo || mid == hi) && return mid
        d1 = mid - ax
        d2 = bx - mid
        df = d1 / (v1_f * hypot(d1, dy1)) - d2 / (v2_f * hypot(d2, dy2))
        if df == 0.0
            return mid
        elseif df < 0.0
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

"""
    snell_residual(θ1, θ2, v1, v2) -> Float64

Snell's law residual in degrees: `θ2 - asind((v2 / v1) * sind(θ1))`. Returns `NaN` if
`abs((v2 / v1) * sind(θ1)) > 1` (beyond the critical angle) or if either angle is `NaN`.
"""
function snell_residual(
    θ1::Real,
    θ2::Real,
    v1::Real,
    v2::Real,
)::Float64
    v1_f = Float64(v1)
    v2_f = Float64(v2)
    (isfinite(v1_f) && v1_f > 0.0) ||
        throw(ArgumentError("v1 must be finite and positive; got $v1"))
    (isfinite(v2_f) && v2_f > 0.0) ||
        throw(ArgumentError("v2 must be finite and positive; got $v2"))

    s = (v2_f / v1_f) * sind(Float64(θ1))
    (isnan(s) || abs(s) > 1.0) && return NaN
    return Float64(θ2) - asind(s)
end

# ── Risk-optimal crossing and path observables (ADR-014, M17) ────────────────

"""
    risk_crossing(P, T, yb, n1, n2) -> Float64

Return the `x`-coordinate on the horizontal boundary `y = yb` at which the path from `P`
(on the `n1` side) to `T` (on the `n2` side) minimises `n1 * |P - X| + n2 * |X - T|` for
`X = (x, yb)`. Equivalent to `fermat_crossing(P, T, yb, 1 / n1, 1 / n2)`.
"""
function risk_crossing(
    P::NTuple{2,<:Real},
    T::NTuple{2,<:Real},
    yb::Real,
    n1::Real,
    n2::Real,
)::Float64
    n1_f = Float64(n1)
    n2_f = Float64(n2)
    (isfinite(n1_f) && n1_f > 0.0) ||
        throw(ArgumentError("n1 must be finite and positive; got $n1"))
    (isfinite(n2_f) && n2_f > 0.0) ||
        throw(ArgumentError("n2 must be finite and positive; got $n2"))
    return fermat_crossing(P, T, yb, 1.0 / n1_f, 1.0 / n2_f)
end

"""
    risk_optimal_path(net, r_edge, active, src, dst)
        -> (nodes::Vector{Int}, resistance::Float64, length::Float64)

Find the active path from `src` to `dst` minimising the risk-weighted path cost
`Σ r_edge[e] * net.L[e]`. Implemented via `least_resistance_path(net, 1.0 ./ r_edge, active, src, dst)`
because `least_resistance_path` minimises `Σ net.L[e] / D[e]`, which equals `Σ r_edge[e] * net.L[e]`
when `D[e] = 1 / r_edge[e]`. All entries of `r_edge` must be finite and strictly positive so that
`D[e] = 1 / r_edge[e]` is always finite and positive.
"""
function risk_optimal_path(
    net::FVNetwork,
    r_edge::AbstractVector{<:Real},
    active::AbstractVector{Bool},
    src::Integer,
    dst::Integer,
)
    n_edges = length(net.edges)
    length(r_edge) == n_edges ||
        throw(ArgumentError("length(r_edge)=$(length(r_edge)) must match n_edges=$n_edges"))
    inv_r = Vector{Float64}(undef, n_edges)
    @inbounds for e in 1:n_edges
        re = Float64(r_edge[e])
        (isfinite(re) && re > 0.0) ||
            throw(ArgumentError("r_edge entries must all be finite and positive; got $re at edge $e"))
        inv_r[e] = 1.0 / re
    end
    return least_resistance_path(net, inv_r, active, src, dst)
end
