using Test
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
end
