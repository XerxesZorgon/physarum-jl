using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

module _RetractSettleCommon
    using ..FrontVein
    include(joinpath(@__DIR__, "..", "..", "scripts", "frontvein_common.jl"))
end

function _retract_make_net(
    coords::Vector{Tuple{Float64,Float64}},
    edges::Vector{Tuple{Int,Int}};
    inoc_node::Int = 1,
)::FVNetwork
    n = length(coords)
    xs = [c[1] for c in coords]
    ys = [c[2] for c in coords]
    ci = [floor(Int, x + 0.5) for x in xs]
    cj = [floor(Int, y + 0.5) for y in ys]
    L = [hypot(xs[v] - xs[u], ys[v] - ys[u]) for (u, v) in edges]
    adj = [Tuple{Int,Int}[] for _ in 1:n]
    for (e, (u, v)) in enumerate(edges)
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end
    return FVNetwork(xs, ys, ci, cj, edges, L, adj, inoc_node)
end

function _retract_make_model(
    p::FrontVeinParams,
    layout::FVLayout,
    net::FVNetwork,
    body::BitMatrix,
    D::Vector{Float64},
    active::BitVector;
    protected::BitMatrix = falses(size(body)),
)::FVModel
    W, H = size(body)
    n_edges = length(net.edges)
    n_nodes = length(net.xs)
    return FVModel(
        p, layout, net, D, active,
        zeros(Float64, n_edges), zeros(Float64, n_nodes), Float64[], Int[],
        body, zeros(Float64, W, H), edge_decay_rates(net, p), 0, 0.0,
        falses(W, H), zeros(Float64, W, H), protected,
    )
end

@testset "FrontVein Retraction (ADR-016)" begin
    @testset "Params defaults, validation, copy constructor, and 14-arg FVModel" begin
        p = FrontVeinParams()
        @test p.retract == :none
        @test p.retract_d == 5.0
        @test p.retract_rel == 0.1
        @test p.retract_tau == 10.0
        @test p.retract_wf == 20.0
        @test p.retract_support == :flux
        @test p.retract_guard == true
        @test p.retract_peel == true

        p2 = FrontVeinParams(p; retract = :all, retract_d = 3.0, retract_rel = 0.25,
                             retract_tau = 4.0, retract_wf = 0.0,
                             retract_support = :D, retract_guard = false, retract_peel = false)
        @test p2.retract == :all
        @test p2.retract_d == 3.0
        @test p2.retract_rel == 0.25
        @test p2.retract_tau == 4.0
        @test p2.retract_wf == 0.0
        @test p2.retract_support == :D
        @test p2.retract_guard == false
        @test p2.retract_peel == false
        @test p2.W == p.W && p2.μ == p.μ

        for mode in (:none, :post, :all)
            @test FrontVeinParams(retract = mode).retract == mode
        end
        for sup in (:flux, :D)
            @test FrontVeinParams(retract_support = sup).retract_support == sup
        end
        @test FrontVeinParams(retract_rel = 1.0).retract_rel == 1.0
        @test FrontVeinParams(retract_wf = 0.0).retract_wf == 0.0

        @test_throws ArgumentError FrontVeinParams(retract = :bad)
        @test_throws ArgumentError FrontVeinParams(retract_support = :bad)
        @test_throws ArgumentError FrontVeinParams(retract_d = 0.0)
        @test_throws ArgumentError FrontVeinParams(retract_d = -1.0)
        @test_throws ArgumentError FrontVeinParams(retract_d = NaN)
        @test_throws ArgumentError FrontVeinParams(retract_d = Inf)
        @test_throws ArgumentError FrontVeinParams(retract_rel = 0.0)
        @test_throws ArgumentError FrontVeinParams(retract_rel = -0.1)
        @test_throws ArgumentError FrontVeinParams(retract_rel = 1.01)
        @test_throws ArgumentError FrontVeinParams(retract_rel = NaN)
        @test_throws ArgumentError FrontVeinParams(retract_tau = 0.0)
        @test_throws ArgumentError FrontVeinParams(retract_tau = -1.0)
        @test_throws ArgumentError FrontVeinParams(retract_tau = Inf)
        @test_throws ArgumentError FrontVeinParams(retract_wf = -0.1)
        @test_throws ArgumentError FrontVeinParams(retract_wf = NaN)
        @test_throws ArgumentError FrontVeinParams(retract_wf = Inf)

        # 14-arg positional outer constructor compatibility
        W, H = 10, 10
        p_s = FrontVeinParams(W = W, H = H, n_nodes = 10)
        lay_s = FVLayout(trues(W, H), (5.0, 5.0), 2.0, nothing, "compat")
        net_s = _retract_make_net([(5.0, 5.0), (6.0, 5.0)], [(1, 2)])
        b_s = init_body(lay_s, p_s)
        m_old = FVModel(
            p_s, lay_s, net_s, [0.1], BitVector([true]), [0.0], [0.0, 0.0],
            Float64[], Int[], b_s, zeros(W, H), [0.15], 0, 0.0,
        )
        @test m_old.retracted == falses(W, H)
        @test m_old.unsup_t == zeros(W, H)
        @test m_old.protected == b_s
        @test m_old.protected !== m_old.body
    end

    @testset "(a) Support geometry" begin
        W, H = 40, 20
        lay = FVLayout(trues(W, H), (5.0, 10.0), 1.0, nothing, "geom")
        net = _retract_make_net([(5.0, 10.0), (25.0, 10.0)], [(1, 2)])
        p = FrontVeinParams(W = W, H = H, n_nodes = 2, dt = 1.0,
                            retract = :post, retract_d = 5.0, retract_rel = 0.1, retract_tau = 1.0,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = _retract_make_model(p, lay, net, trues(W, H), [1.0], BitVector([true]))

        n_ret = retract_step!(m)
        @test n_ret == count(m.retracted)
        @test n_ret > 0

        # Transverse distance: (15, 14) is distance 4 (<= 5), (15, 16) is distance 6 (> 5)
        @test m.body[15, 14]
        @test !m.retracted[15, 14]
        @test !m.body[15, 16]
        @test m.retracted[15, 16]

        # Beyond segment end (25, 10): (29, 10) is distance 4 (<= 5), (31, 10) is distance 6 (> 5)
        @test m.body[29, 10]
        @test !m.retracted[29, 10]
        @test !m.body[31, 10]
        @test m.retracted[31, 10]

        # No active positive edges -> no vein support
        m_zero = _retract_make_model(p, lay, net, trues(W, H), [0.0], BitVector([true]))
        @test retract_step!(m_zero) == W * H
        @test !any(m_zero.body)
    end

    @testset "(b) Timing" begin
        W, H = 10, 10
        lay = FVLayout(trues(W, H), (2.0, 2.0), 1.0, nothing, "timing")
        net = _retract_make_net([(2.0, 2.0), (3.0, 2.0)], [(1, 2)])
        p = FrontVeinParams(W = W, H = H, n_nodes = 2, dt = 0.1,
                            retract = :post, retract_tau = 10,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = _retract_make_model(p, lay, net, trues(W, H), [0.0], BitVector([false]))

        for step in 1:99
            n_ret = retract_step!(m)
            @test n_ret == 0
            @test m.body[5, 5]
            @test !m.retracted[5, 5]
        end
        n_100 = retract_step!(m)
        @test n_100 == W * H
        @test !m.body[5, 5]
        @test m.retracted[5, 5]
        @test m.unsup_t[5, 5] == 0.0

        # Timer resets to 0 when support returns
        m2 = _retract_make_model(p, lay, net, trues(W, H), [0.0], BitVector([false]))
        for _ in 1:50
            retract_step!(m2)
        end
        @test m2.unsup_t[2, 2] ≈ 5.0 atol = 1e-9
        m2.active[1] = true
        m2.D[1] = 1.0
        retract_step!(m2)
        @test m2.unsup_t[2, 2] == 0.0
    end

    @testset "(c) Edges switch-off and permanence" begin
        W, H = 24, 20
        lay = FVLayout(trues(W, H), (5.0, 10.0), 1.0, nothing, "edges")
        # Edge 1: (5,10)-(10,10) thick D=1.0; Edge 2: (10,10)-(18,10) thin D=0.01 (< 0.1*1.0)
        # Cell (18,10) is distance 8 > retract_d=5 from edge 1 -> retracts.
        net = _retract_make_net([(5.0, 10.0), (10.0, 10.0), (18.0, 10.0)], [(1, 2), (2, 3)])
        p = FrontVeinParams(W = W, H = H, n_nodes = 3, dt = 1.0,
                            retract = :post, retract_d = 5.0, retract_rel = 0.1, retract_tau = 1.0,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = _retract_make_model(p, lay, net, trues(W, H), [1.0, 0.01], BitVector([true, true]))

        retract_step!(m)
        @test m.retracted[18, 10]
        @test !m.body[18, 10]
        @test !m.active[2]
        @test m.D[2] == 0.0
        @test m.active[1]
        @test m.D[1] == 1.0

        for _ in 1:50
            n_new = activate_edges!(m.active, m.D, m.net, m.body, m.params)
            @test n_new == 0
            @test !m.active[2]
            @test m.D[2] == 0.0
        end
    end

    @testset "(d) Frontier excludes retracted neighbours" begin
        net = _retract_make_net([(2.0, 2.0), (3.0, 2.0), (4.0, 2.0)], [(1, 2), (2, 3)])
        body = falses(6, 6)
        body[2, 2] = true
        body[3, 2] = true
        active = BitVector([true, false])
        retracted = falses(6, 6)
        retracted[4, 2] = true

        @test frontier_nodes(net, body, active) == [2]
        @test frontier_nodes(net, body, active; retracted = falses(6, 6)) == [2]
        @test frontier_nodes(net, body, active; retracted = retracted) == Int[]
    end

    @testset "(e) No refill during :all run of 50 steps" begin
        W, H = 40, 40
        lay = FVLayout(trues(W, H), (20.0, 20.0), 4.0, nothing, "norefill")
        p = FrontVeinParams(W = W, H = H, n_nodes = 400, seed = 1, fill = 40.0,
                            dt = 0.1, Q0 = 1.0, mode = :flux,
                            retract = :all, retract_d = 2.0, retract_rel = 0.3,
                            retract_tau = 0.5, retract_wf = 2.0,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = FrontVein.init_model(p, lay)
        ever_retracted = falses(W, H)

        for _ in 1:50
            fv_step!(m)
            ever_retracted .|= m.retracted
            @test !any(ever_retracted .& m.body)
            @test all(ever_retracted .<= m.retracted)
        end
        @test count(ever_retracted) > 0
    end

    @testset "(f) Protection: inoculum disc and front protection" begin
        # Inoculum-disc protection
        W, H = 30, 30
        lay = FVLayout(trues(W, H), (10.0, 15.0), 4.0, nothing, "prot_inoc")
        p = FrontVeinParams(W = W, H = H, n_nodes = 150, seed = 1, dt = 0.1,
                            retract = :post, retract_tau = 0.5,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = FrontVein.init_model(p, lay)
        inoc_disc = copy(m.protected)
        @test count(inoc_disc) > 0
        # Remove all vein support and add an extra body patch outside the inoculum disc
        m.active .= false
        m.D .= 0.0
        m.body[20:25, 12:18] .= true

        for _ in 1:10
            retract_step!(m)
        end
        @test all(m.body[inoc_disc])
        @test !any(m.retracted[inoc_disc])
        @test !any(m.body[20:25, 12:18])
        @test all(m.retracted[20:25, 12:18])

        # Front protection: 40 x 10 strip, body occupies x = 1:25, fresh boundary at x = 26
        # Geodesic distance from fresh boundary (26, y) to body (x, y) is 26 - x:
        #   x in 16:25 -> distance 1..10 <= retract_wf = 10 -> protected
        #   x in 1:15  -> distance 11..25 > retract_wf = 10 -> retracts
        Wf, Hf = 40, 10
        lay_f = FVLayout(trues(Wf, Hf), (1.0, 5.0), 1.0, nothing, "prot_front")
        net_f = _retract_make_net([(1.0, 5.0), (2.0, 5.0)], [(1, 2)])
        p_f = FrontVeinParams(W = Wf, H = Hf, n_nodes = 2, dt = 0.1,
                              retract = :all, retract_tau = 0.5, retract_wf = 10.0,
                              retract_support = :D, retract_guard = false, retract_peel = false)
        body_f = falses(Wf, Hf)
        body_f[1:25, :] .= true
        m_f = _retract_make_model(p_f, lay_f, net_f, body_f, [0.0], BitVector([false]))

        for _ in 1:5
            retract_step!(m_f; protect_front = true)
        end
        @test all(m_f.body[16:25, :])
        @test !any(m_f.retracted[16:25, :])
        @test !any(m_f.body[1:15, :])
        @test all(m_f.retracted[1:15, :])

        # Retracted cells at x = 26 are NOT fresh boundary cells -> protection vanishes
        m_f.retracted[26, :] .= true
        for _ in 1:5
            retract_step!(m_f; protect_front = true)
        end
        @test !any(m_f.body[16:25, :])
        @test all(m_f.retracted[16:25, :])
    end

    @testset "(g) Off-switches (:post in fv_step!, :none bit-identity)" begin
        # :post never shrinks body inside fv_step!
        W, H = 40, 40
        lay_p = FVLayout(trues(W, H), (20.0, 20.0), 4.0, nothing, "post_off")
        p_post = FrontVeinParams(W = W, H = H, n_nodes = 300, seed = 2, fill = 40.0,
                                 dt = 0.1, mode = :flux,
                                 retract = :post, retract_d = 1.0, retract_tau = 0.5, retract_wf = 0.0,
                                 retract_support = :D, retract_guard = false, retract_peel = false)
        m_post = FrontVein.init_model(p_post, lay_p)
        for _ in 1:50
            prev = copy(m_post.body)
            fv_step!(m_post)
            @test all(prev .<= m_post.body)
            @test !any(m_post.retracted)
        end

        # :none gives a 30-tu run bit-identical to default (no retract_* keywords)
        W2, H2 = 60, 60
        lay_n = layout_centre(W = W2, H = H2)
        p_default = FrontVeinParams(W = W2, H = H2, n_nodes = 400, fill = 40.0,
                                    mode = :flux, stop = :tmax, tmax = 30.0, seed = 3)
        p_none = FrontVeinParams(W = W2, H = H2, n_nodes = 400, fill = 40.0,
                                 mode = :flux, stop = :tmax, tmax = 30.0, seed = 3,
                                 retract = :none, retract_d = 2.5, retract_rel = 0.25,
                                 retract_tau = 1.0, retract_wf = 5.0,
                                 retract_support = :D, retract_guard = false, retract_peel = false)
        m1, r1 = run_frontvein(p_default, lay_n)
        m2, r2 = run_frontvein(p_none, lay_n)
        @test r1 == :tmax && r2 == :tmax
        @test m1.body == m2.body
        @test m1.D == m2.D
        @test m1.active == m2.active
        @test m1.t === m2.t
    end

    @testset "(h) Settle hook (run_settle_phase! with :post)" begin
        W, H = 60, 60
        lay = FVLayout(trues(W, H), (15.0, 30.0), 4.0, (45.0, 30.0), "settle_small")
        p = FrontVeinParams(W = W, H = H, n_nodes = 500, seed = 1, fill = 80.0,
                            mode = :flux, stop = :far, tmax = 80.0,
                            retract = :post, retract_d = 3.0, retract_rel = 0.1, retract_tau = 2.0,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m, reason = run_frontvein(p, lay)
        @test reason == :far
        @test !any(m.retracted)

        tgt = _RetractSettleCommon.nearest_active_reachable_node(m, lay.target)
        si, sj = m.net.cell_i[tgt], m.net.cell_j[tgt]
        @test m.body[si, sj]

        area_before = count(m.body)
        ok, steps_done = _RetractSettleCommon.run_settle_phase!(m, tgt; duration = 10.0)
        @test ok == true
        @test steps_done == 100
        @test count(m.body) < area_before
        @test count(m.retracted) > 0
        @test m.body[si, sj]
        @test !m.retracted[si, sj]

        # Disconnected sink case: returns ok = false without throwing
        m_disc, _ = run_frontvein(
            FrontVeinParams(p; retract_d = 0.5, retract_rel = 0.99, retract_tau = 0.2),
            lay,
        )
        tgt2 = _RetractSettleCommon.nearest_active_reachable_node(m_disc, lay.target)
        si2, sj2 = m_disc.net.cell_i[tgt2], m_disc.net.cell_j[tgt2]
        # Force disconnect on all edges incident to tgt2 to guarantee clean :no_frontier handling
        for (_, e) in m_disc.net.adj[tgt2]
            m_disc.active[e] = false
            m_disc.D[e] = 0.0
        end
        ok2, steps2 = _RetractSettleCommon.run_settle_phase!(m_disc, tgt2; duration = 5.0)
        @test ok2 == false
        @test steps2 == 0
        @test m_disc.body[si2, sj2]
    end

    @testset "(i) Flow support" begin
        W, H = 30, 30
        lay = FVLayout(trues(W, H), (5.0, 8.0), 1.0, nothing, "flow_support")
        # Two parallel horizontal edges with equal D = 1.0:
        # Edge 1 at y = 8 (flowing), Edge 2 at y = 22 (non-flowing).
        net = _retract_make_net(
            [(5.0, 8.0), (25.0, 8.0), (5.0, 22.0), (25.0, 22.0)],
            [(1, 2), (3, 4)],
        )
        p = FrontVeinParams(W = W, H = H, n_nodes = 4, dt = 1.0,
                            retract = :post, retract_d = 5.0, retract_rel = 0.1, retract_tau = 1.0,
                            retract_support = :flux, retract_guard = false, retract_peel = false)

        for q1 in (1.0, -1.0)
            m = _retract_make_model(p, lay, net, trues(W, H), [1.0, 1.0], BitVector([true, true]))
            m.q[1] = q1
            m.q[2] = 0.0
            retract_step!(m)

            # (15, 12) is distance 4 from flowing edge 1 (y = 8) -> stays
            @test m.body[15, 12]
            @test !m.retracted[15, 12]

            # (15, 18) is distance 4 from non-flowing edge 2 (y = 22) and distance 10 (> 5) from edge 1 -> retracts
            @test !m.body[15, 18]
            @test m.retracted[15, 18]
        end

        # max |q| <= 0 gives no edge support -> all cells retract
        m_zero = _retract_make_model(p, lay, net, trues(W, H), [1.0, 1.0], BitVector([true, true]))
        @test retract_step!(m_zero) == W * H
        @test !any(m_zero.body)
    end

    @testset "(j) Route guard" begin
        W, H = 40, 30
        lay = FVLayout(trues(W, H), (5.0, 10.0), 1.0, (25.0, 10.0), "route_guard")
        # Path 1 -> 2 -> 3 along y = 10 with thin D = 0.1; far-away thick edge 4 -> 5 at y = 28 with D = 10.0.
        # With retract_rel = 1.0 and D-based support, only edge 3 is thick; the path has no D-support.
        net = _retract_make_net(
            [(5.0, 10.0), (15.0, 10.0), (25.0, 10.0), (5.0, 28.0), (25.0, 28.0)],
            [(1, 2), (2, 3), (4, 5)];
            inoc_node = 1,
        )
        p_guard = FrontVeinParams(W = W, H = H, n_nodes = 5, dt = 1.0,
                                  retract = :post, retract_d = 3.0, retract_rel = 1.0, retract_tau = 2.0,
                                  retract_support = :D, retract_guard = true, retract_peel = false)
        m_guard = _retract_make_model(p_guard, lay, net, trues(W, H), [0.1, 0.1, 10.0],
                                      BitVector([true, true, true]))

        # Run for 3 * tau = 6 steps with sink_node = 3
        for _ in 1:6
            retract_step!(m_guard; sink_node = 3)
        end
        # Cells within retract_d = 3 of path y = 10, x in 5:25 are never retracted
        for cell in ((5, 10), (10, 10), (15, 13), (20, 7), (25, 10))
            @test m_guard.body[cell...]
            @test !m_guard.retracted[cell...]
        end
        # Cell far from both the path and the thick edge retracts
        @test !m_guard.body[15, 18]
        @test m_guard.retracted[15, 18]

        # With retract_guard = false, path cells (other than the sink cell) retract over 3 * tau
        p_noguard = FrontVeinParams(p_guard; retract_guard = false)
        m_noguard = _retract_make_model(p_noguard, lay, net, trues(W, H), [0.1, 0.1, 10.0],
                                        BitVector([true, true, true]))
        for _ in 1:6
            retract_step!(m_noguard; sink_node = 3)
        end
        for cell in ((5, 10), (10, 10), (15, 13), (20, 7))
            @test !m_noguard.body[cell...]
            @test m_noguard.retracted[cell...]
        end
        @test m_noguard.body[25, 10] # sink cell itself remains always supported

        # When no path exists between inoc_node and sink_node, guard skips cleanly without throwing
        m_broken = _retract_make_model(p_guard, lay, net, trues(W, H), [0.1, 0.1, 10.0],
                                       BitVector([false, true, true]))
        for _ in 1:6
            retract_step!(m_broken; sink_node = 3)
        end
        @test !m_broken.body[10, 10]
        @test m_broken.retracted[10, 10]
    end

    @testset "(k) Edge-inward retraction" begin
        # 9x9 fully unsupported body block at x in 4:12, y in 4:12 inside a 15x15 empty habitat,
        # centre at (8, 8), dt = 1, retract_tau = 2, retract_peel = true.
        # Hand-computed layer counts (square rings):
        #   Initial 9x9 block: 9^2 = 81 cells.
        #   Ring 1 (outer ring of 9x9): 9^2 - 7^2 = 81 - 49 = 32 cells -> exposed at step 1, retracts at step 2 (total 32).
        #   Ring 2 (outer ring of 7x7): 7^2 - 5^2 = 49 - 25 = 24 cells -> exposed at step 3, retracts at step 4 (total 56).
        #   Ring 3 (outer ring of 5x5): 5^2 - 3^2 = 25 - 9  = 16 cells -> exposed at step 5, retracts at step 6 (total 72).
        #   Ring 4 (outer ring of 3x3): 3^2 - 1^2 = 9  - 1  = 8  cells -> exposed at step 7, retracts at step 8 (total 80).
        #   Centre cell (8, 8)  (1x1):  1^2       = 1 cell              -> exposed at step 9, retracts at step 10 (total 81).
        W, H = 15, 15
        lay = FVLayout(trues(W, H), (8.0, 8.0), 1.0, nothing, "peel")
        net = _retract_make_net([(8.0, 8.0), (9.0, 8.0)], [(1, 2)])
        p = FrontVeinParams(W = W, H = H, n_nodes = 2, dt = 1.0,
                            retract = :post, retract_tau = 2.0,
                            retract_support = :flux, retract_guard = false, retract_peel = true)
        body = falses(W, H)
        body[4:12, 4:12] .= true
        m = _retract_make_model(p, lay, net, body, [0.0], BitVector([false]))

        # Step 1: outer ring accumulates unsup_t = 1, no retraction yet
        @test retract_step!(m) == 0
        @test count(m.retracted) == 0
        @test count(m.body) == 81

        # Step 2: only the outer ring (32 cells) retracts; interior 7x7 remains intact
        @test retract_step!(m) == 32
        @test count(m.retracted) == 32
        @test count(m.body) == 49
        @test all(m.body[5:11, 5:11])
        @test !any(m.retracted[5:11, 5:11])

        # Step 3: ring 2 accumulates unsup_t = 1, no retraction yet
        @test retract_step!(m) == 0
        @test count(m.retracted) == 32

        # Step 4: ring 2 (24 cells) retracts -> 56 total retracted, 5x5 remains
        @test retract_step!(m) == 24
        @test count(m.retracted) == 56
        @test count(m.body) == 25
        @test all(m.body[6:10, 6:10])
        @test !any(m.retracted[6:10, 6:10])

        # Steps 5-6: ring 3 (16 cells) retracts at step 6 -> 72 total, 3x3 remains
        @test retract_step!(m) == 0
        @test retract_step!(m) == 16
        @test count(m.retracted) == 72
        @test count(m.body) == 9

        # Steps 7-8: ring 4 (8 cells) retracts at step 8 -> 80 total, only centre (8, 8) remains
        @test retract_step!(m) == 0
        @test retract_step!(m) == 8
        @test count(m.retracted) == 80
        @test count(m.body) == 1
        @test m.body[8, 8] && !m.retracted[8, 8]

        # Step 9: centre cell is now exposed (unsup_t = 1) but has NOT retracted yet
        @test retract_step!(m) == 0
        @test m.body[8, 8] && !m.retracted[8, 8]

        # Step 10: centre cell retracts
        @test retract_step!(m) == 1
        @test !m.body[8, 8] && m.retracted[8, 8]
        @test count(m.retracted) == 81
        @test !any(m.body)

        # Off-grid and non-habitat neighbours also count as exposed
        hab_edge = trues(5, 5)
        hab_edge[5, 3] = false
        lay_e = FVLayout(hab_edge, (3.0, 3.0), 1.0, nothing, "peel_edge")
        net_e = _retract_make_net([(3.0, 3.0), (4.0, 3.0)], [(1, 2)])
        p_e = FrontVeinParams(W = 5, H = 5, n_nodes = 2, dt = 1.0,
                              retract = :post, retract_tau = 1.0,
                              retract_support = :flux, retract_guard = false, retract_peel = true)
        body_e = copy(hab_edge) # fills all habitat; border cells touch off-grid, (4, 3) touches non-habitat (5, 3)
        m_e = _retract_make_model(p_e, lay_e, net_e, body_e, [0.0], BitVector([false]))
        retract_step!(m_e)
        @test m_e.retracted[1, 3]  # off-grid neighbour
        @test m_e.retracted[4, 3]  # non-habitat neighbour (5, 3)
        @test m_e.body[3, 3]       # interior cell surrounded by 8 body cells in habitat
    end

    @testset "(l) Reproducibility (legacy mode bit-identical to pre-amendment run)" begin
        # Expected values captured from the unmodified pre-amendment retract_step! on the
        # exact same 30-step :all run (W=H=30, n_nodes=250, seed=7, fill=40, dt=0.1, Q0=1.0).
        W, H = 30, 30
        lay = FVLayout(trues(W, H), (15.0, 15.0), 4.0, nothing, "repro_old")
        p = FrontVeinParams(W = W, H = H, n_nodes = 250, seed = 7, fill = 40.0,
                            dt = 0.1, Q0 = 1.0, mode = :flux,
                            retract = :all, retract_d = 2.0, retract_rel = 0.3,
                            retract_tau = 0.5, retract_wf = 2.0,
                            retract_support = :D, retract_guard = false, retract_peel = false)
        m = FrontVein.init_model(p, lay)
        for _ in 1:30
            fv_step!(m)
        end

        @test count(m.body) == 142
        @test count(m.retracted) == 6
        @test count(m.active) == 70
        @test foldl(+, m.D) === 8.063766878239896
        @test hash(m.body) === 0xc8847cb8bb06545d
        @test hash(m.retracted) === 0xb2c8d333f891c1f5
        @test hash(m.D) === 0x2d0b7636ad160c8a
        @test hash(reinterpret(UInt64, m.D)) === 0x2d0b7636ad160c8a
        @test hash(m.active) === 0x206730af742869e5
    end
end
