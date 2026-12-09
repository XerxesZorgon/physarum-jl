# src/FrontVein/Step.jl

const WALL_MARGIN_CELLS = 5
const FAR_MARGIN_CELLS  = 5
const TIME_EPS_FRAC     = 1e-12

function _near_wall(body::BitMatrix)::Bool
    W, H = size(body)
    m = WALL_MARGIN_CELLS
    m_w = min(m, W)
    m_h = min(m, H)
    @inbounds for j in 1:m_h, i in 1:W
        body[i, j] && return true
    end
    @inbounds for j in max(1, H - m_h + 1):H, i in 1:W
        body[i, j] && return true
    end
    @inbounds for j in (m_h + 1):(H - m_h)
        for i in 1:m_w
            body[i, j] && return true
        end
        for i in max(1, W - m_w + 1):W
            body[i, j] && return true
        end
    end
    return false
end

function _near_far_point(body::BitMatrix, target::Tuple{Float64,Float64})::Bool
    W, H = size(body)
    fx, fy = target
    m = FAR_MARGIN_CELLS
    r2 = Float64(m * m)
    i_lo = max(1, floor(Int, fx - m))
    i_hi = min(W, ceil(Int, fx + m))
    j_lo = max(1, floor(Int, fy - m))
    j_hi = min(H, ceil(Int, fy + m))
    @inbounds for j in j_lo:j_hi
        dy = Float64(j) - fy
        dy2 = dy * dy
        for i in i_lo:i_hi
            body[i, j] || continue
            dx = Float64(i) - fx
            if dx * dx + dy2 <= r2
                return true
            end
        end
    end
    return false
end

function _check_stop(m::FVModel, far_target::Tuple{Float64,Float64})::Union{Nothing,Symbol}
    stop_mode = m.params.stop
    if stop_mode == :wall && _near_wall(m.body)
        return :wall
    elseif stop_mode == :far && _near_far_point(m.body, far_target)
        return :far
    elseif m.t >= m.params.tmax - TIME_EPS_FRAC * m.params.dt
        return :tmax
    end
    return nothing
end

"""
    fv_step!(m::FVModel) -> Symbol

Advance `m` by one time step in the fixed order:
1. activate edges (`activate_edges!`);
2. find the topological frontier (`frontier_nodes`);
3. solve Kirchhoff flow (`solve_flow!` with `m.params.mode`, `m.params.Q0`);
4. deliver flux and fill cells (`deliver_and_fill!` when flow status is `:ok`);
5. adapt vein conductivities (`adapt!`);
6. if `m.params.retract == :all`, retract unsupported body cells (`retract_step!(m; protect_front = true)`);
7. advance `step += 1` and `t = step * dt`.

Returns the flow status symbol (`:ok` or `:no_frontier`).
"""
function fv_step!(m::FVModel)::Symbol
    p = m.params
    activate_edges!(m.active, m.D, m.net, m.body, p)
    m.frontier = frontier_nodes(m.net, m.body, m.active; retracted = m.retracted)
    J, status = solve_flow!(m.q, m.p_node, m.net, m.D, m.active, m.frontier, p.mode, p.Q0)
    m.J = J
    if status == :ok
        deliver_and_fill!(m.body, m.counter, m.net, m.frontier, m.J, m.layout, p; retracted = m.retracted)
    end
    adapt!(m.D, m.q, m.active, p, m.r_edge)
    if p.retract == :all
        retract_step!(m; protect_front = true)
    end
    m.step += 1
    m.t = m.step * p.dt
    return status
end

"""
    run_frontvein(p::FrontVeinParams, layout::FVLayout; observer = nothing) -> (FVModel, Symbol)

Initialise and run a `FrontVein` simulation until a stop rule fires (`:wall`, `:far`, or `:tmax`).
If `observer` is provided, calls `observer(m)` after every step.

Throws an informative error if the body area does not increase for `p.stall_window` time units
before any stop rule fires.
"""
function run_frontvein(
    p::FrontVeinParams,
    layout::FVLayout;
    observer = nothing,
)::Tuple{FVModel,Symbol}
    m = init_model(p, layout)
    far_target = layout.target === nothing ?
        (Float64(p.far_point[1]), Float64(p.far_point[2])) :
        layout.target

    last_area = count(m.body)
    last_growth_t = m.t

    while true
        status = fv_step!(m)
        observer === nothing || observer(m)

        cur_area = count(m.body)
        if cur_area > last_area
            last_area = cur_area
            last_growth_t = m.t
        end

        reason = _check_stop(m, far_target)
        reason !== nothing && return (m, reason)

        stalled_for = m.t - last_growth_t
        if stalled_for >= m.params.stall_window - TIME_EPS_FRAC * m.params.dt
            error(
                "FrontVein stall detected at t=$(round(m.t; digits = 4)): " *
                "area=$cur_area has not increased for $(round(stalled_for; digits = 4)) time units " *
                "(limit $(m.params.stall_window)); frontier_size=$(length(m.frontier)), " *
                "last_flow_status=:$status",
            )
        end
    end
end
