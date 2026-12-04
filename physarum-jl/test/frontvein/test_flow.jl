using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

function make_synthetic_network(
    coords::Vector{Tuple{Float64,Float64}},
    edges::Vector{Tuple{Int,Int}},
    L::Vector{Float64};
    inoc_node::Int = 1,
)::FVNetwork
    n = length(coords)
    xs = [c[1] for c in coords]
    ys = [c[2] for c in coords]
    cell_i = [floor(Int, x + 0.5) for x in xs]
    cell_j = [floor(Int, y + 0.5) for y in ys]
    adj = [Tuple{Int,Int}[] for _ in 1:n]
    for (e, (u, v)) in enumerate(edges)
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end
    return FVNetwork(xs, ys, cell_i, cell_j, edges, L, adj, inoc_node)
end

@testset "FrontVein Flow" begin
    @testset "Series 3-node chain (Ohm's law)" begin
        # 1 --(c1=2)-- 2 --(c2=1)-- 3, Q0 = 2.0
        # R1 = 0.5, R2 = 1.0, R_tot = 1.5
        net = make_synthetic_network(
            [(1.0, 1.0), (3.0, 1.0), (6.0, 1.0)],
            [(1, 2), (2, 3)],
            [2.0, 3.0],
        )
        D = [4.0, 3.0] # c1 = 4/2 = 2.0, c2 = 3/3 = 1.0
        active = BitVector([true, true])
        q = zeros(2)
        p = zeros(3)

        # :flux mode: p[3]=0, p[2]=2.0, p[1]=3.0, q=[2.0, 2.0], J=[2.0]
        J, status = solve_flow!(q, p, net, D, active, [3], :flux, 2.0)
        @test status == :ok
        @test q ≈ [2.0, 2.0] atol = 1e-12
        @test p ≈ [3.0, 2.0, 0.0] atol = 1e-12
        @test J ≈ [2.0] atol = 1e-12
        @test abs(sum(J) - 2.0) < 1e-10

        # :uniform mode: p[1]=0, p[2]=-1.0, p[3]=-3.0, q=[2.0, 2.0], J=[2.0]
        J_u, status_u = solve_flow!(q, p, net, D, active, [3], :uniform, 2.0)
        @test status_u == :ok
        @test q ≈ [2.0, 2.0] atol = 1e-12
        @test p ≈ [0.0, -1.0, -3.0] atol = 1e-12
        @test J_u ≈ [2.0] atol = 1e-12
    end

    @testset "Parallel edges split flux 1:3" begin
        # Branching Y-graph: 1 -> 2 (c=1) and 1 -> 3 (c=3), frontier = [2, 3], Q0 = 4.0
        net_y = make_synthetic_network(
            [(1.0, 1.0), (2.0, 1.0), (1.0, 2.0)],
            [(1, 2), (1, 3)],
            [1.0, 1.0],
        )
        D = [1.0, 3.0]
        active = BitVector([true, true])
        q = zeros(2)
        p = zeros(3)

        J, status = solve_flow!(q, p, net_y, D, active, [2, 3], :flux, 4.0)
        @test status == :ok
        @test p ≈ [1.0, 0.0, 0.0] atol = 1e-12
        @test q ≈ [1.0, 3.0] atol = 1e-12
        @test q[2] / q[1] ≈ 3.0 atol = 1e-12
        @test J ≈ [1.0, 3.0] atol = 1e-12
        @test abs(sum(J) - 4.0) < 1e-10

        # Multigraph with two parallel edges between the same two nodes (1, 2)
        net_par = make_synthetic_network(
            [(1.0, 1.0), (2.0, 1.0)],
            [(1, 2), (1, 2)],
            [1.0, 1.0],
        )
        q2 = zeros(2)
        p2 = zeros(2)
        J2, status2 = solve_flow!(q2, p2, net_par, [1.0, 3.0], BitVector([true, true]), [2], :flux, 4.0)
        @test status2 == :ok
        @test q2 ≈ [1.0, 3.0] atol = 1e-12
        @test p2 ≈ [1.0, 0.0] atol = 1e-12
        @test J2 ≈ [4.0] atol = 1e-12
    end

    @testset "Uniform mode delivers Q0 / N to each frontier node" begin
        net = make_synthetic_network(
            [(1.0, 1.0), (2.0, 1.0), (1.0, 2.0), (0.0, 1.0)],
            [(1, 2), (1, 3), (1, 4)],
            [1.0, 1.0, 1.0],
        )
        D = [1.0, 3.0, 5.0]
        active = BitVector([true, true, true])
        q = zeros(3)
        p = zeros(4)
        Q0 = 6.0

        J, status = solve_flow!(q, p, net, D, active, [2, 3, 4], :uniform, Q0)
        @test status == :ok
        @test all(j -> isapprox(j, Q0 / 3; atol = 1e-12), J)
        @test q ≈ [2.0, 2.0, 2.0] atol = 1e-12
        @test p ≈ [0.0, -2.0, -2.0 / 3.0, -2.0 / 5.0] atol = 1e-12
        @test abs(sum(J) - Q0) < 1e-10
    end

    @testset "Inactive edges, disconnected frontier, and inoculum-on-frontier" begin
        net = make_synthetic_network(
            [(1.0, 1.0), (2.0, 1.0), (1.0, 2.0)],
            [(1, 2), (1, 3)],
            [1.0, 1.0],
        )
        D = [1.0, 3.0]
        q = zeros(2)
        p = zeros(3)

        # Inactive edge carries q = 0; disconnected frontier node gets J = 0
        J, status = solve_flow!(q, p, net, D, BitVector([true, false]), [2, 3], :flux, 4.0)
        @test status == :ok
        @test q[1] ≈ 4.0 atol = 1e-12
        @test q[2] == 0.0
        @test p[3] == 0.0
        @test J ≈ [4.0, 0.0] atol = 1e-12

        # All frontier nodes disconnected -> :no_frontier, no exception, q/p/J zeroed
        q .= 99.0
        p .= 99.0
        J_disc, status_disc = solve_flow!(q, p, net, D, BitVector([false, false]), [2, 3], :flux, 4.0)
        @test status_disc == :no_frontier
        @test all(==(0.0), q)
        @test all(==(0.0), p)
        @test all(==(0.0), J_disc)
        @test length(J_disc) == 2

        # Empty frontier -> :no_frontier
        J_emp, status_emp = solve_flow!(q, p, net, D, BitVector([true, true]), Int[], :uniform, 4.0)
        @test status_emp == :no_frontier
        @test isempty(J_emp)

        # Inoculum included in frontier: excluded from sinks
        J_inc, status_inc = solve_flow!(q, p, net, D, BitVector([true, true]), [1, 2, 3], :flux, 4.0)
        @test status_inc == :ok
        @test J_inc ≈ [0.0, 1.0, 3.0] atol = 1e-12
        @test abs(sum(J_inc) - 4.0) < 1e-10

        # Inoculum is the ONLY frontier node -> :no_frontier
        J_only, status_only = solve_flow!(q, p, net, D, BitVector([true, true]), [1], :flux, 4.0)
        @test status_only == :no_frontier
        @test J_only == [0.0]
    end

    @testset "Conservation on open-arena Delaunay disc" begin
        lc = layout_centre()
        params = FrontVeinParams(n_nodes = 2000, seed = 1)
        net = build_network(params, lc)
        cx, cy = lc.inoculum

        in_disc = [hypot(net.xs[u] - cx, net.ys[u] - cy) <= 40.0 for u in eachindex(net.xs)]
        active = BitVector([in_disc[u] && in_disc[v] for (u, v) in net.edges])
        frontier = [u for u in eachindex(net.xs)
                    if in_disc[u] && any(nbr -> !in_disc[nbr[1]], net.adj[u])]
        D = [0.1 + 0.25 * (e % 5) for e in eachindex(net.edges)]
        q = zeros(length(net.edges))
        p = zeros(length(net.xs))
        Q0 = 1.0

        for mode in (:flux, :uniform)
            J, status = solve_flow!(q, p, net, D, active, frontier, mode, Q0)
            @test status == :ok
            @test abs(sum(J) - Q0) < 1e-10
            @test all(e -> active[e] || q[e] == 0.0, eachindex(net.edges))
            if mode == :uniform
                nonzero_J = filter(>(0.0), J)
                @test all(j -> isapprox(j, Q0 / length(nonzero_J); atol = 1e-12), nonzero_J)
            end
        end
    end
end
