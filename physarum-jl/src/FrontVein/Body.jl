# src/FrontVein/Body.jl

const SMOOTH_AXIAL_WEIGHT = 1.0
const SMOOTH_DIAG_WEIGHT  = 0.5
const SMOOTH_MAX_WDEG     = 4.0 * SMOOTH_AXIAL_WEIGHT + 4.0 * SMOOTH_DIAG_WEIGHT
const SMOOTH_CFL_SAFETY   = 0.5

# Packed (n_axial, n_diag) step counters in UInt64 give bit-identical geodesic distances
# Float64(n_axial) + Float64(n_diag) * STEP_DIAG regardless of axial/diagonal step order.
const STEP_INC_AXIAL = UInt64(1) << 32
const STEP_INC_DIAG  = UInt64(1)
const STEP_DIAG_MASK = UInt64(0xffffffff)

@inline function _steps_to_dist(steps::UInt64)::Float64
    return Float64(steps >> 32) + Float64(steps & STEP_DIAG_MASK) * STEP_DIAG
end

@inline function _geod_heap_push!(
    kd::Vector{Float64},
    ku::Vector{Int},
    vi::Vector{Int},
    d::Float64,
    u::Int,
    idx::Int,
)
    push!(kd, d)
    push!(ku, u)
    push!(vi, idx)
    i = length(kd)
    @inbounds while i > 1
        p = i >> 1
        if kd[i] < kd[p] || (kd[i] == kd[p] && ku[i] < ku[p])
            kd[i], kd[p] = kd[p], kd[i]
            ku[i], ku[p] = ku[p], ku[i]
            vi[i], vi[p] = vi[p], vi[i]
            i = p
        else
            break
        end
    end
end

@inline function _geod_heap_pop!(
    kd::Vector{Float64},
    ku::Vector{Int},
    vi::Vector{Int},
)::Tuple{Float64,Int,Int}
    @inbounds begin
        rd, ru, ri = kd[1], ku[1], vi[1]
        ld, lu, li = pop!(kd), pop!(ku), pop!(vi)
        n = length(kd)
        if n > 0
            kd[1], ku[1], vi[1] = ld, lu, li
            i = 1
            while true
                l = i << 1
                l > n && break
                r = l + 1
                s = (r <= n && (kd[r] < kd[l] || (kd[r] == kd[l] && ku[r] < ku[l]))) ? r : l
                if kd[s] < kd[i] || (kd[s] == kd[i] && ku[s] < ku[i])
                    kd[i], kd[s] = kd[s], kd[i]
                    ku[i], ku[s] = ku[s], ku[i]
                    vi[i], vi[s] = vi[s], vi[i]
                    i = s
                else
                    break
                end
            end
        end
        return (rd, ru, ri)
    end
end

@inline function _fb_heap_push!(
    kd::Vector{Float64},
    vi::Vector{Int},
    d::Float64,
    idx::Int,
)
    push!(kd, d)
    push!(vi, idx)
    i = length(kd)
    @inbounds while i > 1
        p = i >> 1
        if kd[i] < kd[p] || (kd[i] == kd[p] && vi[i] < vi[p])
            kd[i], kd[p] = kd[p], kd[i]
            vi[i], vi[p] = vi[p], vi[i]
            i = p
        else
            break
        end
    end
end

@inline function _fb_heap_pop!(
    kd::Vector{Float64},
    vi::Vector{Int},
)::Tuple{Float64,Int}
    @inbounds begin
        rd, ri = kd[1], vi[1]
        ld, li = pop!(kd), pop!(vi)
        n = length(kd)
        if n > 0
            kd[1], vi[1] = ld, li
            i = 1
            while true
                l = i << 1
                l > n && break
                r = l + 1
                s = (r <= n && (kd[r] < kd[l] || (kd[r] == kd[l] && vi[r] < vi[l]))) ? r : l
                if kd[s] < kd[i] || (kd[s] == kd[i] && vi[s] < vi[i])
                    kd[i], kd[s] = kd[s], kd[i]
                    vi[i], vi[s] = vi[s], vi[i]
                    i = s
                else
                    break
                end
            end
        end
        return (rd, ri)
    end
end

function _nearest_boundary_geodesic(
    si::Int,
    sj::Int,
    hab::BitMatrix,
    is_bnd::BitMatrix,
    fb_dist::Vector{Float64},
    fb_steps::Vector{UInt64},
    fb_stamp::Vector{Int},
    stamp::Int,
    heap_d::Vector{Float64},
    heap_i::Vector{Int},
)::Tuple{Int,Int}
    W, H = size(hab)
    (1 <= si <= W && 1 <= sj <= H && hab[si, sj]) || return (0, 0)
    is_bnd[si, sj] && return (si, sj)

    empty!(heap_d)
    empty!(heap_i)

    src_idx = si + (sj - 1) * W
    @inbounds begin
        fb_stamp[src_idx] = stamp
        fb_dist[src_idx]  = 0.0
        fb_steps[src_idx] = UInt64(0)
    end
    _fb_heap_push!(heap_d, heap_i, 0.0, src_idx)

    @inbounds while !isempty(heap_d)
        d, idx = _fb_heap_pop!(heap_d, heap_i)
        d > fb_dist[idx] && continue

        x = mod1(idx, W)
        y = div(idx - 1, W) + 1
        is_bnd[x, y] && return (x, y)

        steps = fb_steps[idx]
        for (dx, dy, _) in OFFSETS_8
            nx = x + dx
            ny = y + dy
            (1 <= nx <= W && 1 <= ny <= H && hab[nx, ny]) || continue
            is_diag = (dx != 0 && dy != 0)
            if is_diag
                (hab[x + dx, y] && hab[x, y + dy]) || continue
            end
            n_steps = steps + (is_diag ? STEP_INC_DIAG : STEP_INC_AXIAL)
            nd = _steps_to_dist(n_steps)
            nidx = nx + (ny - 1) * W
            if fb_stamp[nidx] != stamp || nd < fb_dist[nidx]
                fb_stamp[nidx] = stamp
                fb_dist[nidx]  = nd
                fb_steps[nidx] = n_steps
                _fb_heap_push!(heap_d, heap_i, nd, nidx)
            end
        end
    end

    return (0, 0)
end

"""
    init_body(layout::FVLayout, p::FrontVeinParams) -> BitMatrix

Return the initial occupancy mask: a disc of radius `layout.inoc_radius` around
`layout.inoculum`, intersected with `layout.habitat`. Uses the shared cell-centre
convention (`cell (i, j)` has centre `(float(i), float(j))`).
"""
function init_body(layout::FVLayout, p::FrontVeinParams)::BitMatrix
    hab = layout.habitat
    W, H = size(hab)
    (W == p.W && H == p.H) ||
        throw(ArgumentError("layout habitat size ($W, $H) does not match params ($(p.W), $(p.H))"))

    body = falses(W, H)
    cx, cy = layout.inoculum
    r = layout.inoc_radius
    r2 = r * r
    i_lo = max(1, floor(Int, cx - r))
    i_hi = min(W, ceil(Int, cx + r))
    j_lo = max(1, floor(Int, cy - r))
    j_hi = min(H, ceil(Int, cy + r))

    @inbounds for j in j_lo:j_hi
        dy = Float64(j) - cy
        dy2 = dy * dy
        for i in i_lo:i_hi
            hab[i, j] || continue
            dx = Float64(i) - cx
            if dx * dx + dy2 <= r2
                body[i, j] = true
            end
        end
    end

    return body
end

"""
    frontier_nodes(net::FVNetwork, body::AbstractMatrix{Bool}, active::AbstractVector{Bool}) -> Vector{Int}

Return the sorted node indices that are endpoints of at least one active edge and have at
least one Delaunay neighbour in `net` (along any edge, active or inactive) whose cell lies
outside `body`.
"""
function frontier_nodes(
    net::FVNetwork,
    body::AbstractMatrix{Bool},
    active::AbstractVector{Bool},
)::Vector{Int}
    n_nodes = length(net.xs)
    n_edges = length(net.edges)
    length(active) == n_edges ||
        throw(ArgumentError("length(active)=$(length(active)) must match n_edges=$n_edges"))

    has_active_edge = falses(n_nodes)
    @inbounds for e in 1:n_edges
        if active[e]
            u, v = net.edges[e]
            has_active_edge[u] = true
            has_active_edge[v] = true
        end
    end

    W, H = size(body)
    frontier = Int[]
    @inbounds for u in 1:n_nodes
        has_active_edge[u] || continue
        for (v, _) in net.adj[u]
            iv, jv = net.cell_i[v], net.cell_j[v]
            if !(1 <= iv <= W && 1 <= jv <= H && body[iv, jv])
                push!(frontier, u)
                break
            end
        end
    end

    return frontier
end

function _empty_boundary!(
    is_bnd::BitMatrix,
    bnd::Vector{Tuple{Int,Int}},
    body::AbstractMatrix{Bool},
    habitat::AbstractMatrix{Bool},
)
    W, H = size(body)
    fill!(is_bnd, false)
    empty!(bnd)
    @inbounds for j in 1:H, i in 1:W
        (habitat[i, j] && !body[i, j]) || continue
        adj_body = false
        for dj in -1:1, di in -1:1
            (di == 0 && dj == 0) && continue
            ni, nj = i + di, j + dj
            if 1 <= ni <= W && 1 <= nj <= H && body[ni, nj]
                adj_body = true
                break
            end
        end
        if adj_body
            is_bnd[i, j] = true
            push!(bnd, (i, j))
        end
    end
end

function _smooth_boundary_counters!(
    counter::Matrix{Float64},
    is_bnd::BitMatrix,
    bnd::Vector{Tuple{Int,Int}},
    sigma::Float64,
    dt::Float64,
)
    (sigma <= 0.0 || isempty(bnd)) && return
    W, H = size(counter)
    dt_max = 1.0 / (SMOOTH_MAX_WDEG * sigma)
    n_sub = max(1, ceil(Int, dt * sigma * SMOOTH_MAX_WDEG / SMOOTH_CFL_SAFETY))
    dt_sub = dt / n_sub
    dt_sub <= dt_max ||
        error("Counter smoothing CFL violated: dt_sub=$dt_sub > dt_max=$dt_max")
    coef = sigma * dt_sub

    n_b = length(bnd)
    buf = Vector{Float64}(undef, n_b)
    for _ in 1:n_sub
        @inbounds for idx in 1:n_b
            i, j = bnd[idx]
            cc = counter[i, j]
            lap = 0.0
            for dj in -1:1, di in -1:1
                (di == 0 && dj == 0) && continue
                ni, nj = i + di, j + dj
                if 1 <= ni <= W && 1 <= nj <= H && is_bnd[ni, nj]
                    w = (di == 0 || dj == 0) ? SMOOTH_AXIAL_WEIGHT : SMOOTH_DIAG_WEIGHT
                    lap += w * (counter[ni, nj] - cc)
                end
            end
            buf[idx] = cc + coef * lap
        end
        @inbounds for idx in 1:n_b
            i, j = bnd[idx]
            counter[i, j] = buf[idx]
        end
    end
end

"""
    deliver_and_fill!(body, counter, net, frontier, J, layout, p) -> (delivered::Float64, n_fallback::Int)

Deliver frontier fluxes `J` over `p.dt` to empty habitat boundary cells (8-adjacent to `body`)
via geodesic Voronoi assignment, optionally diffuse boundary counters (`p.smooth`), and fill
cells whose counter reaches `1 / p.fill`.

Details:
- Geodesic assignment runs multi-source Dijkstra over `layout.habitat` seeded from the
  frontier nodes' cells (`8`-connected, axial cost `1`, diagonal cost `√2`, no corner
  cutting — diagonal steps require both adjacent axial cells in the habitat), breaking ties
  by lowest node index (`frontier[k]`). Each empty habitat boundary cell is assigned to its
  geodesically nearest frontier node.
- Each frontier node shares `J[k] * p.dt` equally among its assigned boundary cells. A node
  with nonzero `J[k] * p.dt` and no assigned cells delivers to its geodesically nearest empty
  habitat boundary cell (counted in `n_fallback`).
- If `p.smooth > 0`, explicit sub-stepped diffusion over the symmetric 8-connected boundary
  graph (stability-checked against `1 / (SMOOTH_MAX_WDEG * p.smooth)`) conserves `sum(counter)`.
- Filling repeats until no empty boundary cell has `counter >= 1 / p.fill`: each filled cell
  joins `body`, subtracts `1 / p.fill`, and carries its surplus equally to its empty habitat
  8-neighbours. If a filled cell has no empty 8-neighbour (e.g. a closed 1-cell hole), its
  surplus is carried to its geodesically nearest remaining empty habitat boundary cell; if
  no reachable empty boundary cell remains, the residual surplus stays in `counter[fi, fj]`
  so total mass `(area - init_area) / fill + sum(counter)` is conserved.
"""
function deliver_and_fill!(
    body::BitMatrix,
    counter::Matrix{Float64},
    net::FVNetwork,
    frontier::AbstractVector{<:Integer},
    J::AbstractVector{<:Real},
    layout::FVLayout,
    p::FrontVeinParams,
)::Tuple{Float64,Int}
    hab = layout.habitat
    W, H = size(hab)
    size(body) == (W, H)       || throw(ArgumentError("body size $(size(body)) does not match habitat ($W, $H)"))
    size(counter) == (W, H)    || throw(ArgumentError("counter size $(size(counter)) does not match habitat ($W, $H)"))
    length(frontier) == length(J) ||
        throw(ArgumentError("length(frontier)=$(length(frontier)) must match length(J)=$(length(J))"))

    is_bnd = falses(W, H)
    bnd = Tuple{Int,Int}[]
    _empty_boundary!(is_bnd, bnd, body, hab)

    n_f = length(frontier)
    n_b = length(bnd)
    (n_f == 0 || n_b == 0) && return (0.0, 0)

    # Multi-source geodesic Dijkstra over habitat cells from frontier nodes' cells
    n_cells = W * H
    dist       = fill(Inf, n_cells)
    owner_u    = fill(typemax(Int), n_cells)
    owner_k    = zeros(Int, n_cells)
    cell_steps = zeros(UInt64, n_cells)
    heap_d     = Float64[]
    heap_u     = Int[]
    heap_idx   = Int[]

    @inbounds for k in 1:n_f
        u_id = Int(frontier[k])
        ci = net.cell_i[u_id]
        cj = net.cell_j[u_id]
        (1 <= ci <= W && 1 <= cj <= H && hab[ci, cj]) || continue
        idx = ci + (cj - 1) * W
        if dist[idx] > 0.0 || u_id < owner_u[idx]
            dist[idx]       = 0.0
            owner_u[idx]    = u_id
            owner_k[idx]    = k
            cell_steps[idx] = UInt64(0)
            _geod_heap_push!(heap_d, heap_u, heap_idx, 0.0, u_id, idx)
        end
    end

    remaining_bnd = n_b
    @inbounds while !isempty(heap_d)
        d, u_id, idx = _geod_heap_pop!(heap_d, heap_u, heap_idx)
        (d > dist[idx] || u_id != owner_u[idx]) && continue

        x = mod1(idx, W)
        y = div(idx - 1, W) + 1
        if is_bnd[x, y]
            remaining_bnd -= 1
            remaining_bnd == 0 && break
        end

        k_cur = owner_k[idx]
        steps = cell_steps[idx]
        for (dx, dy, _) in OFFSETS_8
            nx = x + dx
            ny = y + dy
            (1 <= nx <= W && 1 <= ny <= H && hab[nx, ny]) || continue
            is_diag = (dx != 0 && dy != 0)
            if is_diag
                (hab[x + dx, y] && hab[x, y + dy]) || continue
            end
            n_steps = steps + (is_diag ? STEP_INC_DIAG : STEP_INC_AXIAL)
            nd = _steps_to_dist(n_steps)
            nidx = nx + (ny - 1) * W
            old_d = dist[nidx]
            if nd < old_d || (nd == old_d && u_id < owner_u[nidx])
                dist[nidx]       = nd
                owner_u[nidx]    = u_id
                owner_k[nidx]    = k_cur
                cell_steps[nidx] = n_steps
                _geod_heap_push!(heap_d, heap_u, heap_idx, nd, u_id, nidx)
            end
        end
    end

    assign = Vector{Int}(undef, n_b)
    counts = zeros(Int, n_f)
    @inbounds for b in 1:n_b
        ei, ej = bnd[b]
        k = owner_k[ei + (ej - 1) * W]
        assign[b] = k
        if k > 0
            counts[k] += 1
        end
    end

    dt = p.dt
    delivered = 0.0
    n_fallback = 0

    @inbounds for b in 1:n_b
        k = assign[b]
        k == 0 && continue
        f_dt = Float64(J[k]) * dt
        f_dt == 0.0 && continue
        share = f_dt / counts[k]
        ei, ej = bnd[b]
        counter[ei, ej] += share
        delivered += share
    end

    # Reuse dist & cell_steps arrays with a lazy stamp vector for geodesic fallbacks / holes
    fb_stamp = Int[]
    fb_heap_d = Float64[]
    fb_heap_i = Int[]
    stamp = 0

    @inbounds for k in 1:n_f
        counts[k] > 0 && continue
        f_dt = Float64(J[k]) * dt
        f_dt == 0.0 && continue
        if isempty(fb_stamp)
            fb_stamp = zeros(Int, n_cells)
        end
        stamp += 1
        u_id = Int(frontier[k])
        bi, bj = _nearest_boundary_geodesic(
            net.cell_i[u_id], net.cell_j[u_id], hab, is_bnd,
            dist, cell_steps, fb_stamp, stamp, fb_heap_d, fb_heap_i,
        )
        if bi > 0
            counter[bi, bj] += f_dt
            delivered += f_dt
            n_fallback += 1
        end
    end

    if p.smooth > 0.0
        _smooth_boundary_counters!(counter, is_bnd, bnd, p.smooth, dt)
    end

    fill_thresh = 1.0 / p.fill
    filled = Tuple{Int,Int,Float64}[]
    while true
        empty!(filled)
        @inbounds for (ei, ej) in bnd
            c = counter[ei, ej]
            if c >= fill_thresh
                body[ei, ej] = true
                surplus = c - fill_thresh
                counter[ei, ej] = 0.0
                push!(filled, (ei, ej, surplus))
            end
        end
        isempty(filled) && break

        _empty_boundary!(is_bnd, bnd, body, hab)

        @inbounds for (fi, fj, surplus) in filled
            surplus <= 0.0 && continue
            n_nbr = 0
            for dj in -1:1, di in -1:1
                (di == 0 && dj == 0) && continue
                ni, nj = fi + di, fj + dj
                if 1 <= ni <= W && 1 <= nj <= H && is_bnd[ni, nj]
                    n_nbr += 1
                end
            end
            if n_nbr > 0
                share = surplus / n_nbr
                for dj in -1:1, di in -1:1
                    (di == 0 && dj == 0) && continue
                    ni, nj = fi + di, fj + dj
                    if 1 <= ni <= W && 1 <= nj <= H && is_bnd[ni, nj]
                        counter[ni, nj] += share
                    end
                end
            elseif !isempty(bnd)
                if isempty(fb_stamp)
                    fb_stamp = zeros(Int, n_cells)
                end
                stamp += 1
                bi, bj = _nearest_boundary_geodesic(
                    fi, fj, hab, is_bnd,
                    dist, cell_steps, fb_stamp, stamp, fb_heap_d, fb_heap_i,
                )
                if bi > 0
                    counter[bi, bj] += surplus
                else
                    # No reachable empty boundary cell in this component: retain for mass conservation
                    counter[fi, fj] += surplus
                end
            else
                # Entire habitat is filled: retain unfillable residual in counter for mass conservation
                counter[fi, fj] += surplus
            end
        end
    end

    return (delivered, n_fallback)
end
