# scripts/frontvein_common.jl
#
# Shared constants and helpers for FrontVein scripts (fidelity_frontvein.jl,
# demo_frontvein.jl). Expects `FrontVein` to be loaded in the caller scope.

const THICK_REL       = 0.1
const SETTLE_DURATION = 20.0
const TIME_MATCH_EPS  = 1e-9

# U-corridor geometry derived from FrontVein layout constants (300x300, width=25,
# U_ARM_GAP=100, U_OUTER_HEIGHT=88): left arm x=76:100, right arm x=201:225,
# y=107:194, bottom bar y=107:131; continuous habitat spans [i-0.5, i+0.5) x [j-0.5, j+0.5).
const U_W             = FrontVein.U_DEFAULT_WIDTH
const U_GAP           = FrontVein.U_ARM_GAP
const U_OUTER_H       = FrontVein.U_OUTER_HEIGHT
const U_OUTER_W       = 2 * U_W + U_GAP
const U_X_LEFT_0      = div(FrontVein.DEFAULT_W - U_OUTER_W, 2) + 1
const U_X_LEFT_1      = U_X_LEFT_0 + U_W - 1
const U_X_RIGHT_0     = U_X_LEFT_1 + U_GAP + 1
const U_X_RIGHT_1     = U_X_RIGHT_0 + U_W - 1
const U_Y_BOT_0       = div(FrontVein.DEFAULT_H - U_OUTER_H, 2) + 1
const U_Y_BOT_1       = U_Y_BOT_0 + U_W - 1
const U_Y_TOP_1       = U_Y_BOT_0 + U_OUTER_H - 1
const U_LEFT_X_HI     = U_X_LEFT_1 + 0.5
const U_RIGHT_X_LO    = U_X_RIGHT_0 - 0.5
const U_BEND_Y_HI     = U_Y_BOT_1 + 0.5
const U_LEFT_CX       = U_X_LEFT_0 + (U_W - 1) / 2.0
const U_RIGHT_CX      = U_X_RIGHT_0 + (U_W - 1) / 2.0
const U_BEND_CY       = U_Y_BOT_0 + (U_W - 1) / 2.0
const U_TOP_CY        = U_Y_TOP_1 - (U_W - 1) / 2.0

# Exact Euclidean geodesic inside the continuous habitat polygon:
# (88.0, 182.0) -> (100.5, 131.5) -> (200.5, 131.5) -> (213.0, 182.0) = 204.0481
const U_EUCL_GEODESIC = 2.0 * hypot(U_LEFT_X_HI - U_LEFT_CX, U_TOP_CY - U_BEND_Y_HI) +
                        (U_RIGHT_X_LO - U_LEFT_X_HI)

@inline max_active_D(D, active) = FrontVein._max_active_D(D, active)
@inline thick_graph_stats(net, mask) = FrontVein._thick_graph_stats(net, mask)

"""
    nearest_active_reachable_node(m::FVModel, target::Tuple{Float64,Float64}) -> Int

Return the node reachable from `m.net.inoc_node` along active positive-`D` edges
that is closest in Euclidean distance to `target`.
"""
function nearest_active_reachable_node(m::FVModel, target::Tuple{Float64,Float64})::Int
    net = m.net
    inoc = net.inoc_node
    visited = falses(length(net.xs))
    visited[inoc] = true
    q = Int[inoc]
    head = 1
    @inbounds while head <= length(q)
        u = q[head]
        head += 1
        for (v, e) in net.adj[u]
            if m.active[e] && m.D[e] > 0.0 && !visited[v]
                visited[v] = true
                push!(q, v)
            end
        end
    end
    tx, ty = target
    best_u = inoc
    best_d2 = (net.xs[inoc] - tx)^2 + (net.ys[inoc] - ty)^2
    @inbounds for u in q
        d2 = (net.xs[u] - tx)^2 + (net.ys[u] - ty)^2
        if d2 < best_d2
            best_d2 = d2
            best_u = u
        end
    end
    return best_u
end

"""
    run_settle_phase!(m::FVModel, target_node::Int; duration = SETTLE_DURATION, on_step = nothing)
        -> (ok::Bool, steps_done::Int)

Run `round(Int, duration / m.params.dt)` steps of `:flux` flow with `target_node` as the sole
sink, followed by vein adaptation (`adapt!`) and, when `m.params.retract ∈ (:post, :all)`,
body retraction (`retract_step!(m; sink_node = target_node)`).
"""
function run_settle_phase!(
    m::FVModel,
    target_node::Int;
    duration::Float64 = SETTLE_DURATION,
    on_step = nothing,
)::Tuple{Bool,Int}
    p = m.params
    n_steps = round(Int, duration / p.dt)
    settle_frontier = Int[target_node]
    steps_done = 0
    for s in 1:n_steps
        _, st = solve_flow!(m.q, m.p_node, m.net, m.D, m.active, settle_frontier, :flux, p.Q0)
        st == :ok || return (false, steps_done)
        adapt!(m.D, m.q, m.active, p, m.r_edge)
        if p.retract == :post || p.retract == :all
            retract_step!(m; sink_node = target_node)
        end
        m.step += 1
        m.t = m.step * p.dt
        m.frontier = settle_frontier
        steps_done = s
        on_step === nothing || on_step(m, s)
    end
    return (true, steps_done)
end
