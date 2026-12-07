using Test, Random
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

@testset "FrontVein Veins" begin
    @testset "vein_gain formula and symmetry" begin
        p = FrontVeinParams()
        @test vein_gain(0.0, p) == 0.0
        for q_val in (0.5, 2.0)
            expected = q_val^1.3 / (1.0 + 0.01 * q_val^1.3)
            @test vein_gain(q_val, p) ≈ expected atol = 1e-15
            @test vein_gain(-q_val, p) == vein_gain(q_val, p)
        end
    end

    @testset "Analytic fixed-point convergence under constant flux" begin
        p = FrontVeinParams() # μ = 1.3, a_d = 0.01, r = 0.15, dt = 0.1, D0 = 0.1
        q_vals = [0.5, 2.0, -2.0]
        D = fill(p.D0, length(q_vals))
        active = trues(length(q_vals))

        # Analytic decay factor per step is (1 - r*dt) = 0.985;
        # after 1200 steps, 0.985^1200 * 16 < 2.2e-7 < 1e-6.
        n_steps = 1200
        for _ in 1:n_steps
            adapt!(D, q_vals, active, p)
        end

        for (i, qv) in enumerate(q_vals)
            aq = abs(qv)
            d_star = (aq^1.3 / (1.0 + 0.01 * aq^1.3)) / 0.15
            @test abs(D[i] - d_star) < 1e-6
        end
    end

    @testset "Exact exponential decay with q = 0" begin
        p = FrontVeinParams()
        n = 100
        D = [p.D0]
        q = [0.0]
        active = BitVector([true])

        for _ in 1:n
            adapt!(D, q, active, p)
        end

        expected = p.D0 * (1.0 - p.r * p.dt)^n
        @test isapprox(D[1], expected; rtol = 1e-14)
    end

    @testset "Non-negativity clamp and inactive edges unchanged" begin
        p_fast = FrontVeinParams(r = 20.0, dt = 0.1) # 1 - r*dt = -1 < 0
        D = [0.5, 7.25]
        q = [0.0, 3.0]
        active = BitVector([true, false])

        adapt!(D, q, active, p_fast)
        @test D[1] == 0.0       # clamped at >= 0
        @test D[2] == 7.25      # inactive edge untouched

        # Inactive edge stays untouched across many steps with default params
        p = FrontVeinParams()
        D2 = [0.1, 0.0, 4.2]
        q2 = [1.5, 1.5, 1.5]
        active2 = BitVector([true, false, false])
        for _ in 1:50
            adapt!(D2, q2, active2, p)
        end
        @test D2[1] != 0.1
        @test D2[2] == 0.0
        @test D2[3] == 4.2
    end

    @testset "Edge activation sets D0 only once" begin
        # 4 nodes at cells (2,2), (3,2), (5,2), (8,2) with 3 edges: (1,2), (2,3), (3,4)
        xs = [2.0, 3.0, 5.0, 8.0]
        ys = [2.0, 2.0, 2.0, 2.0]
        ci = [2, 3, 5, 8]
        cj = [2, 2, 2, 2]
        edges = [(1, 2), (2, 3), (3, 4)]
        L = [1.0, 2.0, 3.0]
        adj = [[(2, 1)], [(1, 1), (3, 2)], [(2, 2), (4, 3)], [(3, 3)]]
        net = FVNetwork(xs, ys, ci, cj, edges, L, adj, 1)

        p = FrontVeinParams(D0 = 0.25)
        body = falses(10, 10)
        body[2, 2] = true
        body[3, 2] = true # covers nodes 1 and 2 only

        active = falses(3)
        D = zeros(3)

        n1 = activate_edges!(active, D, net, body, p)
        @test n1 == 1
        @test active == BitVector([true, false, false])
        @test D == [0.25, 0.0, 0.0]

        # Modify D[1], re-activate with same body -> must NOT reset D[1]
        D[1] = 3.5
        n2 = activate_edges!(active, D, net, body, p)
        @test n2 == 0
        @test active == BitVector([true, false, false])
        @test D == [3.5, 0.0, 0.0]

        # Expand body to cover node 3 -> activates edge (2,3) only, leaves D[1] intact
        body[5, 2] = true
        n3 = activate_edges!(active, D, net, body, p)
        @test n3 == 1
        @test active == BitVector([true, true, false])
        @test D == [3.5, 0.25, 0.0]
    end

    @testset "Per-edge decay rates and 5-arg adapt! (ADR-014)" begin
        p = FrontVeinParams(D0 = 0.1, dt = 0.1, μ = 1.3, a_d = 0.01)

        # Two-rate adapt against independently computed hand values
        D = fill(0.1, 4)
        q = [0.0, 0.0, 2.0, 2.0]
        active = trues(4)
        r_edge = [0.1, 0.3, 0.1, 0.3]
        adapt!(D, q, active, p, r_edge)
        expected = [0.099, 0.097, 0.3393117141814662, 0.3373117141814662]
        for k in 1:4
            @test D[k] ≈ expected[k] atol = 1e-12
        end

        # Length mismatch guard on r_edge
        @test_throws ArgumentError adapt!(copy(D), q, active, p, [0.1, 0.3])

        # Scalar equivalence: 4-arg scalar call vs 5-arg call with fill(0.15, n) is bit-identical
        rng = Xoshiro(42)
        n = 200
        D_init = 0.05 .+ 2.0 .* rand(rng, n)
        q_rand = 4.0 .* (rand(rng, n) .- 0.5)
        act_rand = trues(n)
        D4 = copy(D_init)
        D5 = copy(D_init)
        adapt!(D4, q_rand, act_rand, p)
        adapt!(D5, q_rand, act_rand, p, fill(0.15, n))
        @test D4 == D5

        # Field guard: 4-arg adapt! throws ArgumentError when p.r is a spatial field
        p_field = FrontVeinParams(W = 10, H = 10, r = fill(0.15, 10, 10))
        @test_throws ArgumentError adapt!(copy(D), q, active, p_field)

        # Edge rates on a real network: snell_layout(side = :C) with sharp step at j = 150
        lay_c, _ = snell_layout(side = :C)
        r_step = fill(0.15, 300, 300)
        r_step[:, 151:300] .= 0.30
        p_step = FrontVeinParams(r = r_step)
        net = build_network(p_step, lay_c)
        rates = edge_decay_rates(net, p_step)
        @test length(rates) == length(net.edges)

        lo_edges = Int[]
        hi_edges = Int[]
        for (e, (u, v)) in enumerate(net.edges)
            yu, yv = net.ys[u], net.ys[v]
            if yu < 140.0 && yv < 140.0
                push!(lo_edges, e)
            elseif yu > 160.0 && yv > 160.0
                push!(hi_edges, e)
            end
        end
        @test !isempty(lo_edges)
        @test !isempty(hi_edges)
        @test all(e -> rates[e] == 0.15, lo_edges)
        @test all(e -> rates[e] == 0.30, hi_edges)
    end
end
