using Test, Random, Statistics
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

function all_segment_samples_in_habitat(
    hab::BitMatrix,
    x1::Float64,
    y1::Float64,
    x2::Float64,
    y2::Float64;
    step::Float64 = 0.5,
)::Bool
    W, H = size(hab)
    n_steps = max(1, ceil(Int, hypot(x2 - x1, y2 - y1) / step))
    for s in 0:n_steps
        t = s / n_steps
        sx = s == n_steps ? x2 : x1 + t * (x2 - x1)
        sy = s == n_steps ? y2 : y1 + t * (y2 - y1)
        si = floor(Int, sx + 0.5)
        sj = floor(Int, sy + 0.5)
        (1 <= si <= W && 1 <= sj <= H && hab[si, sj]) || return false
    end
    return true
end

function is_graph_connected(net::FVNetwork)::Bool
    n = length(net.xs)
    n == 0 && return true
    visited = falses(n)
    visited[net.inoc_node] = true
    queue = Int[net.inoc_node]
    head = 1
    while head <= length(queue)
        u = queue[head]
        head += 1
        for (v, _) in net.adj[u]
            if !visited[v]
                visited[v] = true
                push!(queue, v)
            end
        end
    end
    return all(visited)
end

@testset "FrontVein Network" begin
    @testset "Determinism and seed sensitivity" begin
        lc = layout_centre()
        p1 = FrontVeinParams(n_nodes = 2000, seed = 1)
        p2 = FrontVeinParams(n_nodes = 2000, seed = 1)
        p3 = FrontVeinParams(n_nodes = 2000, seed = 2)

        net1 = build_network(p1, lc)
        net2 = build_network(p2, lc)
        net3 = build_network(p3, lc)

        @test net1.edges == net2.edges
        @test net1.xs == net2.xs
        @test net1.ys == net2.ys
        @test net1.L == net2.L
        @test net1.edges != net3.edges
    end

    @testset "Open arena at default n_nodes = 10000" begin
        lc = layout_centre()
        p = FrontVeinParams()
        net = build_network(p, lc)

        V = length(net.xs)
        E = length(net.edges)
        @test V == p.n_nodes + 1
        @test E > 0
        @test E <= 3 * V - 6
        @test all(>(0.0), net.L)
        @test is_graph_connected(net)

        # Inoculum node placement within 1e-12
        k = net.inoc_node
        @test hypot(net.xs[k] - lc.inoculum[1], net.ys[k] - lc.inoculum[2]) <= 1e-12

        # Adjacency consistency: total directed entries == 2E
        @test sum(length, net.adj) == 2 * E
        @test all(e -> e[1] < e[2], net.edges)
        @test all(e -> isapprox(net.L[e], hypot(net.xs[net.edges[e][2]] - net.xs[net.edges[e][1]],
                                                net.ys[net.edges[e][2]] - net.ys[net.edges[e][1]]); atol = 1e-12),
                  eachindex(net.edges))

        # No wall-chord edges in open arena: max edge length <= 5x median
        @test maximum(net.L) <= 5.0 * median(net.L)
        @test all(net.edges) do (u, v)
            all_segment_samples_in_habitat(lc.habitat, net.xs[u], net.ys[u], net.xs[v], net.ys[v])
        end

        # Habitat node coordinates for seed 1 are bit-identical to the direct RNG sequence
        # (independent of temporary ghost points)
        hab_cells = findall(lc.habitat)
        n_hab = length(hab_cells)
        ix, iy = lc.inoculum
        ref_rng = Xoshiro(p.seed)
        ref_xs = Vector{Float64}(undef, V)
        ref_ys = Vector{Float64}(undef, V)
        ref_xs[1] = ix
        ref_ys[1] = iy
        for j in 2:V
            while true
                c = hab_cells[rand(ref_rng, 1:n_hab)]
                x = c[1] - 0.5 + rand(ref_rng)
                y = c[2] - 0.5 + rand(ref_rng)
                if x != ix || y != iy
                    ref_xs[j] = x
                    ref_ys[j] = y
                    break
                end
            end
        end
        @test net.inoc_node == 1
        @test net.xs == ref_xs
        @test net.ys == ref_ys
    end

    @testset "U corridor segment filtering, wall-chord exclusion, and area scaling" begin
        lu = layout_ucorridor()
        p = FrontVeinParams()
        net = build_network(p, lu)

        hab = lu.habitat
        W, H = size(hab)
        expected_V = round(Int, p.n_nodes * count(hab) / (p.W * p.H)) + 1
        @test length(net.xs) == expected_V
        @test all(>(0.0), net.L)
        @test is_graph_connected(net)

        # Inoculum node placement within 1e-12
        k = net.inoc_node
        @test hypot(net.xs[k] - lu.inoculum[1], net.ys[k] - lu.inoculum[2]) <= 1e-12

        # Every node lies in habitat
        @test all(hab[net.cell_i[i], net.cell_j[i]] for i in eachindex(net.xs))

        # No kept edge has ANY sample point (spacing <= 0.5 cell, endpoints included) outside habitat
        @test all(net.edges) do (u, v)
            all_segment_samples_in_habitat(hab, net.xs[u], net.ys[u], net.xs[v], net.ys[v])
        end

        # No wall-chord edges: max edge length <= 5x median
        @test maximum(net.L) <= 5.0 * median(net.L)
    end

    @testset "Validation" begin
        @test_throws ArgumentError build_network(FrontVeinParams(W = 100, H = 100), layout_centre())
    end
end
