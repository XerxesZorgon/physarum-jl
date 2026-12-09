# src/FrontVein/Retract.jl

const RETRACT_TIME_EPS = 1e-9

@inline function _rasterise_segment!(
    supported::BitMatrix,
    body::BitMatrix,
    x1::Float64,
    y1::Float64,
    x2::Float64,
    y2::Float64,
    retract_d::Float64,
    d2_max::Float64,
)
    W, H = size(body)
    dx = x2 - x1
    dy = y2 - y1
    len2 = dx * dx + dy * dy

    i_lo = max(1, floor(Int, min(x1, x2) - retract_d))
    i_hi = min(W, ceil(Int, max(x1, x2) + retract_d))
    j_lo = max(1, floor(Int, min(y1, y2) - retract_d))
    j_hi = min(H, ceil(Int, max(y1, y2) + retract_d))

    @inbounds for j in j_lo:j_hi
        py = Float64(j)
        py1 = py - y1
        for i in i_lo:i_hi
            (body[i, j] && !supported[i, j]) || continue
            px = Float64(i)
            px1 = px - x1
            d2 = if len2 == 0.0
                px1 * px1 + py1 * py1
            else
                t = clamp((px1 * dx + py1 * dy) / len2, 0.0, 1.0)
                rx = px1 - t * dx
                ry = py1 - t * dy
                rx * rx + ry * ry
            end
            if d2 <= d2_max
                supported[i, j] = true
            end
        end
    end
end

function _max_active_abs_q(q::AbstractVector{<:Real}, active::AbstractVector{Bool})::Float64
    q_max = 0.0
    @inbounds for e in eachindex(q)
        if active[e]
            aq = abs(Float64(q[e]))
            if isfinite(aq) && aq > q_max
                q_max = aq
            end
        end
    end
    return q_max
end

function _rasterise_thick_edges!(
    supported::BitMatrix,
    body::BitMatrix,
    net::FVNetwork,
    D::Vector{Float64},
    active::BitVector,
    retract_d::Float64,
    retract_rel::Float64,
)
    d_max = _max_active_D(D, active)
    d_max > 0.0 || return

    thr = retract_rel * d_max
    d2_max = retract_d * retract_d
    xs = net.xs
    ys = net.ys
    edges = net.edges

    @inbounds for e in eachindex(edges)
        active[e] || continue
        de = D[e]
        (isfinite(de) && de >= thr) || continue
        u, v = edges[e]
        _rasterise_segment!(supported, body, xs[u], ys[u], xs[v], ys[v], retract_d, d2_max)
    end
end

function _rasterise_flux_edges!(
    supported::BitMatrix,
    body::BitMatrix,
    net::FVNetwork,
    q::Vector{Float64},
    active::BitVector,
    retract_d::Float64,
    retract_rel::Float64,
)
    q_max = _max_active_abs_q(q, active)
    q_max > 0.0 || return

    thr = retract_rel * q_max
    d2_max = retract_d * retract_d
    xs = net.xs
    ys = net.ys
    edges = net.edges

    @inbounds for e in eachindex(edges)
        active[e] || continue
        aq = abs(q[e])
        (isfinite(aq) && aq >= thr) || continue
        u, v = edges[e]
        _rasterise_segment!(supported, body, xs[u], ys[u], xs[v], ys[v], retract_d, d2_max)
    end
end

function _rasterise_route_guard!(
    supported::BitMatrix,
    body::BitMatrix,
    net::FVNetwork,
    D::Vector{Float64},
    active::BitVector,
    sink_node::Int,
    retract_d::Float64,
)
    path = least_resistance_path(net, D, active, net.inoc_node, sink_node)
    nodes = path.nodes
    length(nodes) >= 2 || return

    d2_max = retract_d * retract_d
    xs = net.xs
    ys = net.ys
    @inbounds for k in 1:(length(nodes) - 1)
        u = nodes[k]
        v = nodes[k + 1]
        _rasterise_segment!(supported, body, xs[u], ys[u], xs[v], ys[v], retract_d, d2_max)
    end
end

@inline function _is_exposed(
    body::BitMatrix,
    hab::BitMatrix,
    i::Int,
    j::Int,
    W::Int,
    H::Int,
)::Bool
    (i == 1 || i == W || j == 1 || j == H) && return true
    @inbounds for dj in -1:1, di in -1:1
        (di == 0 && dj == 0) && continue
        ni, nj = i + di, j + dj
        (!hab[ni, nj] || !body[ni, nj]) && return true
    end
    return false
end

function _mark_front_support!(
    supported::BitMatrix,
    body::BitMatrix,
    hab::BitMatrix,
    retracted::BitMatrix,
    wf::Float64,
)
    wf < 1.0 && return
    W, H = size(body)
    n_cells = W * H
    dist = fill(Inf, n_cells)
    cell_steps = zeros(UInt64, n_cells)
    heap_d = Float64[]
    heap_i = Int[]

    @inbounds for j in 1:H, i in 1:W
        (hab[i, j] && !body[i, j] && !retracted[i, j]) || continue
        for (dx, dy, _) in OFFSETS_8
            ni, nj = i + dx, j + dy
            (_in_bounds(ni, nj, W, H) && body[ni, nj]) || continue
            is_diag = (dx != 0 && dy != 0)
            is_diag && !_can_step_diag(body, i, j, dx, dy) && continue
            n_steps = is_diag ? STEP_INC_DIAG : STEP_INC_AXIAL
            nd = _steps_to_dist(n_steps)
            nd <= wf || continue
            nidx = _cell_idx(ni, nj, W)
            if nd < dist[nidx]
                dist[nidx] = nd
                cell_steps[nidx] = n_steps
                supported[ni, nj] = true
                _heap_push!(heap_d, heap_i, nd, nidx)
            end
        end
    end

    @inbounds while !isempty(heap_d)
        d, idx = _heap_pop!(heap_d, heap_i)
        d > dist[idx] && continue
        x, y = _idx_to_xy(idx, W)
        steps = cell_steps[idx]
        for (dx, dy, _) in OFFSETS_8
            nx, ny = x + dx, y + dy
            (_in_bounds(nx, ny, W, H) && body[nx, ny] && _can_step_diag(body, x, y, dx, dy)) || continue
            is_diag = (dx != 0 && dy != 0)
            n_steps = steps + (is_diag ? STEP_INC_DIAG : STEP_INC_AXIAL)
            nd = _steps_to_dist(n_steps)
            nd <= wf || continue
            nidx = _cell_idx(nx, ny, W)
            if nd < dist[nidx]
                dist[nidx] = nd
                cell_steps[nidx] = n_steps
                supported[nx, ny] = true
                _heap_push!(heap_d, heap_i, nd, nidx)
            end
        end
    end
end

function _compute_peel_geodesic(
    body_start::BitMatrix,
    supported::BitMatrix,
    hab::BitMatrix,
)::Vector{Float64}
    W, H = size(body_start)
    n_cells = W * H
    dist = fill(Inf, n_cells)
    unsup = BitMatrix(body_start .& .!supported)
    cell_steps = zeros(UInt64, n_cells)
    heap_d = Float64[]
    heap_i = Int[]

    d_axial = _steps_to_dist(STEP_INC_AXIAL)
    d_diag = _steps_to_dist(STEP_INC_DIAG)

    @inbounds for j in 1:H, i in 1:W
        unsup[i, j] || continue
        has_axial = false
        has_diag = false
        for (dx, dy, _) in OFFSETS_8
            si, sj = i + dx, j + dy
            in_b = _in_bounds(si, sj, W, H)
            is_seed = !in_b || !hab[si, sj] || !body_start[si, sj]
            is_seed || continue
            if dx == 0 || dy == 0
                has_axial = true
                break
            elseif in_b && unsup[i + dx, j] && unsup[i, j + dy]
                has_diag = true
            end
        end
        if has_axial
            idx = _cell_idx(i, j, W)
            dist[idx] = d_axial
            cell_steps[idx] = STEP_INC_AXIAL
            _heap_push!(heap_d, heap_i, d_axial, idx)
        elseif has_diag
            idx = _cell_idx(i, j, W)
            dist[idx] = d_diag
            cell_steps[idx] = STEP_INC_DIAG
            _heap_push!(heap_d, heap_i, d_diag, idx)
        end
    end

    @inbounds while !isempty(heap_d)
        d, idx = _heap_pop!(heap_d, heap_i)
        d > dist[idx] && continue
        x, y = _idx_to_xy(idx, W)
        steps = cell_steps[idx]
        for (dx, dy, _) in OFFSETS_8
            nx, ny = x + dx, y + dy
            (_in_bounds(nx, ny, W, H) && unsup[nx, ny] && _can_step_diag(unsup, x, y, dx, dy)) || continue
            is_diag = (dx != 0 && dy != 0)
            n_steps = steps + (is_diag ? STEP_INC_DIAG : STEP_INC_AXIAL)
            nd = _steps_to_dist(n_steps)
            nidx = _cell_idx(nx, ny, W)
            if nd < dist[nidx]
                dist[nidx] = nd
                cell_steps[nidx] = n_steps
                _heap_push!(heap_d, heap_i, nd, nidx)
            end
        end
    end

    return dist
end

"""
    retract_step!(m::FVModel; sink_node::Int = 0, protect_front::Bool = false) -> Int

Apply one body-retraction step (ADR-016 and amendment A1) to `m` and return the number of
cells retracted.

Support rule:
- Vein support depends on `m.params.retract_support`:
  - `:flux` (default): a body cell `(i, j)` is supported if its centre `(i, j)` lies within
    Euclidean distance `m.params.retract_d` of the straight segment of an active edge with
    `abs(m.q[e]) >= m.params.retract_rel * max(abs(m.q) over active edges)` using the flow
    already stored in `m.q` from this step (no vein support if no edge is active or
    `max |q| <= 0`).
  - `:D`: a body cell `(i, j)` is supported if its centre lies within `m.params.retract_d` of
    an active edge with `D[e] >= m.params.retract_rel * max(D over active edges)` (no vein
    support if no edge is active or `max D <= 0`).
- Route guard: when `m.params.retract_guard == true` and `sink_node > 0`, computes
  `least_resistance_path(m.net, m.D, m.active, m.net.inoc_node, sink_node)` and marks every
  body cell within `m.params.retract_d` of any segment of that path as supported (skipped
  without throwing if no path exists).
- Cells that are always supported:
  - `m.protected` (initial inoculum disc);
  - the cell of `sink_node` when `sink_node > 0`;
  - when `protect_front == true`, every body cell within 8-connected geodesic distance
    `m.params.retract_wf` (axial step `1`, diagonal `√2`, no corner cutting) over body cells
    from a *fresh boundary cell* (a habitat cell that is neither body nor retracted and is
    8-adjacent to the body).

Timer and edge switch-off:
- When `m.params.retract_peel == false` (bulk mode): for every body cell, if supported,
  `m.unsup_t[i, j] = 0.0`; otherwise `m.unsup_t[i, j] += m.params.dt`. Any body cell
  reaching `m.unsup_t[i, j] >= m.params.retract_tau - 1e-9` retracts.
- When `m.params.retract_peel == true` and `m.params.retract_peel_mode == :layer`
  (layer-by-layer peel): a body cell is *exposed* if any of its 8 neighbours (evaluated on a
  snapshot of `m.body` at the start of the step) is off-grid, non-habitat, or not body
  (empty or retracted). Supported cells and unsupported interior (non-exposed) cells reset
  `m.unsup_t[i, j] = 0.0`; only unsupported exposed cells increment
  `m.unsup_t[i, j] += m.params.dt` and retract when
  `m.unsup_t[i, j] >= m.params.retract_tau - 1e-9`, so at most one outer layer retracts per
  `retract_tau` (Chebyshev metric).
- When `m.params.retract_peel == true` and `m.params.retract_peel_mode == :distance`
  (distance-clock peel, default): on a snapshot of `m.body` at the start of the step,
  computes the 8-connected geodesic distance `G` (axial step `1`, diagonal `√2`, no corner
  cutting, exact step-count scheme) over unsupported body cells, seeded at distance `0` from
  every non-body cell (empty, retracted, non-habitat, or off-grid) 8-adjacent to an
  unsupported body cell (`G = Inf` if unreachable). Supported cells reset
  `m.unsup_t[i, j] = 0.0` and `m.peel_d0[i, j] = NaN`. An unsupported cell with
  `isnan(m.peel_d0[i, j])` and finite `G` freezes `m.peel_d0[i, j] = G`. While `m.peel_d0`
  is finite, `m.unsup_t[i, j] += m.params.dt`, and the cell retracts when
  `m.unsup_t[i, j] >= m.params.retract_tau * m.peel_d0[i, j] - 1e-9` (resetting
  `m.peel_d0[i, j] = NaN`). Unreachable cells (still `NaN`) reset `m.unsup_t[i, j] = 0.0`
  and do not retract.
- On retraction: `m.body[i, j] = false`, `m.retracted[i, j] = true`, `m.unsup_t[i, j] = 0.0`
  (and `m.peel_d0[i, j] = NaN` in `:distance` mode).
- Every edge with at least one endpoint cell retracted is deactivated (`m.active[e] = false`,
  `m.D[e] = 0.0`).
"""
function retract_step!(
    m::FVModel;
    sink_node::Int = 0,
    protect_front::Bool = false,
)::Int
    p = m.params
    net = m.net
    body = m.body
    retracted = m.retracted
    unsup_t = m.unsup_t
    W, H = size(body)

    if sink_node < 0 || sink_node > length(net.xs)
        throw(ArgumentError("sink_node=$sink_node out of range 0:$(length(net.xs))"))
    end

    supported = falses(W, H)
    if p.retract_support == :flux
        _rasterise_flux_edges!(supported, body, net, m.q, m.active, p.retract_d, p.retract_rel)
    else
        _rasterise_thick_edges!(supported, body, net, m.D, m.active, p.retract_d, p.retract_rel)
    end

    if p.retract_guard && sink_node > 0
        _rasterise_route_guard!(supported, body, net, m.D, m.active, sink_node, p.retract_d)
    end

    supported .|= m.protected
    if sink_node > 0
        si, sj = net.cell_i[sink_node], net.cell_j[sink_node]
        _in_bounds(si, sj, W, H) && (supported[si, sj] = true)
    end
    if protect_front
        _mark_front_support!(supported, body, m.layout.habitat, retracted, p.retract_wf)
    end

    n_retracted = 0
    tau_thresh = p.retract_tau - RETRACT_TIME_EPS
    dt = p.dt
    if p.retract_peel
        hab = m.layout.habitat
        body_start = copy(body)
        if p.retract_peel_mode == :distance
            peel_d0 = m.peel_d0
            G = _compute_peel_geodesic(body_start, supported, hab)
            tau = p.retract_tau
            @inbounds for j in 1:H, i in 1:W
                body_start[i, j] || continue
                if supported[i, j]
                    unsup_t[i, j] = 0.0
                    peel_d0[i, j] = NaN
                else
                    d0 = peel_d0[i, j]
                    if isnan(d0)
                        g = G[_cell_idx(i, j, W)]
                        if isfinite(g)
                            d0 = g
                            peel_d0[i, j] = d0
                        end
                    end
                    if isfinite(d0)
                        ut = unsup_t[i, j] + dt
                        if ut >= tau * d0 - RETRACT_TIME_EPS
                            body[i, j] = false
                            retracted[i, j] = true
                            unsup_t[i, j] = 0.0
                            peel_d0[i, j] = NaN
                            n_retracted += 1
                        else
                            unsup_t[i, j] = ut
                        end
                    else
                        unsup_t[i, j] = 0.0
                    end
                end
            end
        else
            @inbounds for j in 1:H, i in 1:W
                body_start[i, j] || continue
                if supported[i, j] || !_is_exposed(body_start, hab, i, j, W, H)
                    unsup_t[i, j] = 0.0
                else
                    ut = unsup_t[i, j] + dt
                    if ut >= tau_thresh
                        body[i, j] = false
                        retracted[i, j] = true
                        unsup_t[i, j] = 0.0
                        n_retracted += 1
                    else
                        unsup_t[i, j] = ut
                    end
                end
            end
        end
    else
        @inbounds for j in 1:H, i in 1:W
            body[i, j] || continue
            if supported[i, j]
                unsup_t[i, j] = 0.0
            else
                ut = unsup_t[i, j] + dt
                if ut >= tau_thresh
                    body[i, j] = false
                    retracted[i, j] = true
                    unsup_t[i, j] = 0.0
                    n_retracted += 1
                else
                    unsup_t[i, j] = ut
                end
            end
        end
    end

    active = m.active
    D = m.D
    edges = net.edges
    cell_i = net.cell_i
    cell_j = net.cell_j
    @inbounds for e in eachindex(edges)
        (active[e] || D[e] != 0.0) || continue
        u, v = edges[e]
        iu, ju = cell_i[u], cell_j[u]
        iv, jv = cell_i[v], cell_j[v]
        if (_in_bounds(iu, ju, W, H) && retracted[iu, ju]) ||
           (_in_bounds(iv, jv, W, H) && retracted[iv, jv])
            active[e] = false
            D[e] = 0.0
        end
    end

    return n_retracted
end
