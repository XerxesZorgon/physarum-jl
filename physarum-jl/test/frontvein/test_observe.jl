using Test, CSV, JSON3
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

function _make_graph(coords, edges, L; inoc_node = 1)::FVNetwork
    n = length(coords)
    xs = [Float64(c[1]) for c in coords]
    ys = [Float64(c[2]) for c in coords]
    ci = [floor(Int, x + 0.5) for x in xs]
    cj = [floor(Int, y + 0.5) for y in ys]
    adj = [Tuple{Int,Int}[] for _ in 1:n]
    for (e, (u, v)) in enumerate(edges)
        push!(adj[u], (v, e))
        push!(adj[v], (u, e))
    end
    return FVNetwork(xs, ys, ci, cj, edges, Float64.(L), adj, inoc_node)
end

@testset "FrontVein Observe" begin
    @testset "Perfect disc radial profile and Fourier modes" begin
        W, H = 300, 300
        cx, cy = 150.0, 150.0
        R = 80.0
        disc = BitMatrix([hypot(i - cx, j - cy) <= R for i in 1:W, j in 1:H])

        prof = front_radius_profile(disc, (cx, cy); angle_range = :full)
        @test length(prof.r) == 360
        @test length(prof.fourier) == 12
        @test abs(prof.mean - R) < 1.0
        @test prof.std < 1.0
        @test maximum(prof.fourier) < 0.5

        prof_q = front_radius_profile(disc, (cx, cy); angle_range = :quadrant)
        @test length(prof_q.r) == 90
        @test length(prof_q.fourier) == 6
        @test abs(prof_q.mean - R) < 1.0
        @test prof_q.std < 1.0
    end

    @testset "Synthetic 3-lobed mask (r = 80 + 15*cos(3θ))" begin
        W, H = 300, 300
        cx, cy = 150.0, 150.0
        lobed = falses(W, H)
        for j in 1:H, i in 1:W
            dx, dy = i - cx, j - cy
            d = hypot(dx, dy)
            θ = atan(dy, dx)
            if d <= 80.0 + 15.0 * cos(3.0 * θ)
                lobed[i, j] = true
            end
        end

        prof = front_radius_profile(lobed, (cx, cy); angle_range = :full)
        @test argmax(prof.fourier) == 3
        @test abs(prof.fourier[3] - 15.0) <= 2.0
        @test all(prof.fourier[n] < 2.0 for n in 1:12 if n != 3)
    end

    @testset "Flux concentration" begin
        for N in (100, 101)
            J_eq = fill(1.0 / N, N)
            @test abs(flux_concentration(J_eq) - 0.5) <= 1.0 / N + 1e-12
        end

        N = 50
        J_dom = vcat([0.9], fill(0.1 / (N - 1), N - 1))
        @test flux_concentration(J_dom) <= 1.0 / N + 1e-12

        @test isnan(flux_concentration(Float64[]))
        @test isnan(flux_concentration(zeros(10)))
    end

    @testset "Widest path (main_vein_path) on synthetic ladder graph" begin
        # 6-node ladder: top rail 1-2-3 (high D=5.0, longer L=2.0 each),
        # bottom rail 4-5-6 (low D=1.0, shorter L=1.0 each), rungs 1-4, 2-5, 3-6 (D=2.0, L=1.0)
        coords = [(1, 2), (3, 2), (5, 2), (1, 1), (3, 1), (5, 1)]
        edges = [(1, 2), (2, 3), (4, 5), (5, 6), (1, 4), (2, 5), (3, 6)]
        L = [2.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        D = [5.0, 5.0, 1.0, 1.0, 2.0, 2.0, 2.0]
        active = trues(length(edges))
        net = _make_graph(coords, edges, L)

        res = main_vein_path(net, D, active, 1, 3)
        @test res.nodes == [1, 2, 3]
        @test res.bottleneck == 5.0
        @test res.length ≈ 4.0 atol = 1e-12

        # Tie-breaking by shorter geometric length when both rails share bottleneck D = 3.0
        D_tie = [3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0]
        L_tie = [5.0, 5.0, 1.0, 1.0, 1.0, 1.0, 1.0] # top = 10, bottom via 1-4-5-6-3 = 4
        net_tie = _make_graph(coords, edges, L_tie)
        res_tie = main_vein_path(net_tie, D_tie, active, 1, 3)
        @test res_tie.nodes == [1, 4, 5, 6, 3]
        @test res_tie.bottleneck == 3.0
        @test res_tie.length ≈ 4.0 atol = 1e-12

        # Unreachable when all edges inactive
        res_none = main_vein_path(net, D, falses(length(edges)), 1, 3)
        @test isempty(res_none.nodes)
        @test res_none.bottleneck == 0.0
        @test isinf(res_none.length)
    end

    @testset "Vein graph cycle rank and trunk-to-rim reach" begin
        # 5-node graph: edges (1,2), (2,3), (3,4), (4,5) form a tree; (1,5) closes 1 loop
        coords = [(50, 50), (56, 50), (62, 50), (68, 50), (75, 50)]
        edges = [(1, 2), (2, 3), (3, 4), (4, 5), (1, 5)]
        L = [6.0, 6.0, 6.0, 7.0, 25.0]
        net = _make_graph(coords, edges, L)
        active = trues(5)

        # Tree: 4 thick edges, 5th below thr = 1.0 -> cycle rank = 0
        D_tree = [2.0, 2.0, 2.0, 2.0, 0.5]
        vm_tree = vein_graph_metrics(net, D_tree, active; thr = 1.0)
        @test vm_tree.n_veins == 4
        @test vm_tree.cycle_rank == 0
        @test vm_tree.reaches_rim === nothing

        # One loop: 5 thick edges -> cycle rank = 1
        D_loop = [2.0, 2.0, 2.0, 2.0, 2.0]
        vm_loop = vein_graph_metrics(net, D_loop, active; thr = 1.0)
        @test vm_loop.n_veins == 5
        @test vm_loop.cycle_rank == 1

        # With body disc radius 30 centred at (50, 50): (79, 51) is on the rim (since (80,51) is at r=sqrt(901)>30).
        # Node 5 at (75, 50) has nearest rim cell (79, 51) at dist sqrt(4^2 + 1^2) = sqrt(17) <= 10; path length = 25.
        body = BitMatrix([hypot(i - 50.0, j - 50.0) <= 30.0 for i in 1:100, j in 1:100])
        vm_reach = vein_graph_metrics(net, D_tree, active; thr = 1.0, body = body)
        @test vm_reach.reaches_rim == true
        @test vm_reach.tip_to_rim ≈ sqrt(17.0) atol = 1e-12
        @test vm_reach.trunk_length ≈ 25.0 atol = 1e-12

        # Short trunk stopping at node 3 (62, 50) -> nearest rim cell (79, 51) at dist sqrt(17^2 + 1^2) = sqrt(290) > 10
        D_short = [2.0, 2.0, 0.2, 0.2, 0.2]
        vm_short = vein_graph_metrics(net, D_short, active; thr = 1.0, body = body)
        @test vm_short.reaches_rim == false
        @test vm_short.tip_to_rim ≈ sqrt(290.0) atol = 1e-12
    end

    @testset "Recorder and write_outputs round-trip" begin
        lay = FVLayout(trues(40, 40), (15.0, 20.0), 4.0, (29.0, 20.0), "rec_test")
        p = FrontVeinParams(W = 40, H = 40, n_nodes = 400, fill = 40.0,
                            mode = :uniform, stop = :far, tmax = 30.0, seed = 1)
        rec = FrontVein.Recorder(frame_every = 1.0)
        m, reason = run_frontvein(p, lay; observer = rec)

        @test reason == :far
        @test rec.arrival_time !== nothing
        @test rec.arrival_time ≈ m.t atol = 1e-12
        @test !isempty(rec.frames)

        mktempdir() do tmpdir
            FrontVein.write_outputs(rec, m, tmpdir; reason = reason)
            s_path = joinpath(tmpdir, "summary.json")
            m_path = joinpath(tmpdir, "metrics.csv")
            @test isfile(s_path)
            @test isfile(m_path)

            s = JSON3.read(read(s_path, String))
            @test s["layout"] == "rec_test"
            @test s["stop_reason"] == "far"
            @test s["final_t"] ≈ m.t atol = 1e-12
            @test s["area"] == count(m.body)
            @test s["arrival_time"] ≈ rec.arrival_time atol = 1e-12
            @test s["n_frames"] == length(rec.frames)

            tbl = CSV.File(m_path)
            @test length(tbl) == length(rec.frames)
            @test :t in tbl.names
            @test :area in tbl.names
            @test :r_mean in tbl.names
            @test :flux_conc in tbl.names
            @test :n_veins in tbl.names
            @test :cycle_rank in tbl.names
        end
    end

    @testset "Least-resistance path vs widest path on trunk-plus-rim graph" begin
        # Synthetic graph mirroring the demo-keyframe rim-detour phenomenon:
        #   Inoculum node 1 -> end node 5 via:
        #   - Thick trunk 1-2-3-5: (1,2) L=10 D=10, (2,3) L=10 D=10, short fringe connector (3,5) L=1 D=0.1
        #     -> total resistance = 10/10 + 10/10 + 1/0.1 = 12.0, length = 21.0, bottleneck = 0.1
        #   - Thin rim detour 1-4-6-5: three edges of L=10, D=0.2
        #     -> total resistance = 10/0.2 * 3 = 150.0, length = 30.0, bottleneck = 0.2
        coords = [(1, 1), (11, 1), (21, 1), (1, 11), (22, 1), (11, 11)]
        edges  = [(1, 2), (2, 3), (3, 5), (1, 4), (4, 6), (6, 5)]
        L      = [10.0, 10.0, 1.0, 10.0, 10.0, 10.0]
        D      = [10.0, 10.0, 0.1, 0.2, 0.2, 0.2]
        active = trues(length(edges))
        net    = _make_graph(coords, edges, L)

        # Hydraulic least-resistance path takes the thick trunk [1, 2, 3, 5]
        lr = least_resistance_path(net, D, active, 1, 5)
        @test lr.nodes == [1, 2, 3, 5]
        @test lr.resistance ≈ 12.0 atol = 1e-12
        @test lr.length ≈ 21.0 atol = 1e-12

        # Widest path (main_vein_path) prefers the higher bottleneck (0.2 > 0.1) along the thin rim [1, 4, 6, 5]
        wp = main_vein_path(net, D, active, 1, 5)
        @test wp.nodes == [1, 4, 6, 5]
        @test wp.bottleneck ≈ 0.2 atol = 1e-12
        @test wp.length ≈ 30.0 atol = 1e-12

        # When the trunk stays thick to the end (D[3] = 10.0), both take [1, 2, 3, 5]
        D_full_trunk = [10.0, 10.0, 10.0, 0.2, 0.2, 0.2]
        lr2 = least_resistance_path(net, D_full_trunk, active, 1, 5)
        wp2 = main_vein_path(net, D_full_trunk, active, 1, 5)
        @test lr2.nodes == [1, 2, 3, 5]
        @test lr2.resistance ≈ 2.1 atol = 1e-12
        @test wp2.nodes == [1, 2, 3, 5]
        @test wp2.bottleneck ≈ 10.0 atol = 1e-12
    end

    @testset "Least-resistance path on series chain and edge cases" begin
        # 4-node chain: L = [2, 3, 5], D = [4.0, 1.5, 2.5]
        # Hand-computed resistance: 2/4 + 3/1.5 + 5/2.5 = 0.5 + 2.0 + 2.0 = 4.5, length = 10.0
        coords = [(1, 1), (3, 1), (6, 1), (11, 1)]
        edges  = [(1, 2), (2, 3), (3, 4)]
        L      = [2.0, 3.0, 5.0]
        D      = [4.0, 1.5, 2.5]
        active = trues(3)
        net    = _make_graph(coords, edges, L)

        res = least_resistance_path(net, D, active, 1, 4)
        @test res.nodes == [1, 2, 3, 4]
        @test res.resistance ≈ 4.5 atol = 1e-12
        @test res.length ≈ 10.0 atol = 1e-12

        # Zero-D edge excluded -> unreachable
        res_zero = least_resistance_path(net, [4.0, 0.0, 2.5], active, 1, 4)
        @test isempty(res_zero.nodes)
        @test isinf(res_zero.resistance)
        @test isinf(res_zero.length)

        # Negative-D edge excluded -> unreachable
        res_neg = least_resistance_path(net, [4.0, -1.0, 2.5], active, 1, 4)
        @test isempty(res_neg.nodes)
        @test isinf(res_neg.resistance)

        # Inactive edge excluded -> unreachable
        res_inact = least_resistance_path(net, D, BitVector([true, false, true]), 1, 4)
        @test isempty(res_inact.nodes)
        @test isinf(res_inact.resistance)
        @test isinf(res_inact.length)

        # Trivial from == to
        res_same = least_resistance_path(net, D, active, 2, 2)
        @test res_same.nodes == [2]
        @test res_same.resistance == 0.0
        @test res_same.length == 0.0
    end

    @testset "thick_mask relative threshold selection" begin
        # Edge 4 has D=50.0 but is inactive, so max(D over active) = 10.0 -> threshold = 1.0 at rel=0.1.
        # Hand-computed: [10.0>=1, 1.0>=1, 0.99<1, inactive, 0.0<1, 2.5>=1] = [true, true, false, false, false, true]
        D      = [10.0, 1.0, 0.99, 50.0, 0.0, 2.5]
        active = BitVector([true, true, true, false, true, true])
        @test thick_mask(D, active; rel = 0.1) == BitVector([true, true, false, false, false, true])

        # Custom rel = 0.25 -> threshold = 2.5 -> edges 1 and 6 only
        @test thick_mask(D, active; rel = 0.25) == BitVector([true, false, false, false, false, true])

        # No active positive edges -> all false
        @test thick_mask([0.0, 0.0, 5.0], BitVector([true, true, false])) == falses(3)
        @test thick_mask(D, falses(6)) == falses(6)
    end

    @testset "trunk_reach on synthetic star (full spoke and cut-short spoke)" begin
        # Star centred at inoculum node 1 = (50, 50) with 4 spokes reaching radius 30:
        #   East:  1(50,50) - 2(60,50) - 3(70,50) - 4(80,50)   [edges 1, 2, 3]
        #   North: 1(50,50) - 5(50,65) - 6(50,80)              [edges 4, 5]
        #   West:  1(50,50) - 7(35,50) - 8(20,50)              [edges 6, 7]
        #   South: 1(50,50) - 9(50,35) - 10(50,20)             [edges 8, 9]
        coords = [
            (50, 50), (60, 50), (70, 50), (80, 50),
            (50, 65), (50, 80),
            (35, 50), (20, 50),
            (50, 35), (50, 20),
        ]
        edges = [(1, 2), (2, 3), (3, 4), (1, 5), (5, 6), (1, 7), (7, 8), (1, 9), (9, 10)]
        L     = [10.0, 10.0, 10.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0]
        net   = _make_graph(coords, edges, L)
        body  = BitMatrix([hypot(i - 50.0, j - 50.0) <= 30.0 for i in 1:100, j in 1:100])
        active   = trues(length(edges))
        frontier = [4, 6, 8, 10]

        # Case 1: East spoke is thick (D = 10.0) all the way to rim node 4; other spokes thin (D = 0.2)
        D_full = [10.0, 10.0, 10.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2]
        tr_full = trunk_reach(net, D_full, active, body, frontier, 1; rel = 0.1)
        @test tr_full.gap ≈ 0.0 atol = 1e-12
        @test tr_full.frontier_node == 4
        @test tr_full.path == [1, 2, 3, 4]
        @test tr_full.last_thick_node == 4

        # Case 2: Cut East spoke short at node 3 (70, 50) -> edge (3, 4) thin (D = 0.2 < 1.0)
        # Hand-computed gap = hypot(80 - 70, 50 - 50) = 10.0
        D_cut1 = [10.0, 10.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2]
        tr_cut1 = trunk_reach(net, D_cut1, active, body, frontier, 1; rel = 0.1)
        @test tr_cut1.gap ≈ 10.0 atol = 1e-12
        @test tr_cut1.frontier_node == 4
        @test tr_cut1.path == [1, 2, 3, 4]
        @test tr_cut1.last_thick_node == 3

        # Case 3: Break middle edge (2, 3) even though (3, 4) is thick -> walk must stop at node 2 (60, 50)
        # Hand-computed gap = hypot(80 - 60, 50 - 50) = 20.0
        D_cut2 = [10.0, 0.2, 10.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2]
        tr_cut2 = trunk_reach(net, D_cut2, active, body, frontier, 1; rel = 0.1)
        @test tr_cut2.gap ≈ 20.0 atol = 1e-12
        @test tr_cut2.frontier_node == 4
        @test tr_cut2.last_thick_node == 2

        # Empty / unreachable frontier -> Inf gap
        tr_empty = trunk_reach(net, D_full, active, body, Int[], 1)
        @test isinf(tr_empty.gap)
        @test tr_empty.frontier_node == 0
        @test isempty(tr_empty.path)
    end

    @testset "Snell observables (M16)" begin
        A = (80.0, 50.0)
        B = (220.0, 250.0)
        yb = 150.0

        # Fermat crossing hand-computed values and Snell sine ratio
        x_21 = fermat_crossing(A, B, yb, 2, 1)
        x_12 = fermat_crossing(A, B, yb, 1, 2)
        x_11 = fermat_crossing(A, B, yb, 1, 1)
        @test x_21 ≈ 181.8159015436 atol = 1e-6
        @test x_12 ≈ 118.1840984564 atol = 1e-6
        @test x_11 ≈ 150.0 atol = 1e-6

        for (xc, v1, v2) in ((x_21, 2.0, 1.0), (x_12, 1.0, 2.0))
            θ1 = atand(xc - A[1], yb - A[2])
            θ2 = atand(B[1] - xc, B[2] - yb)
            @test sind(θ1) / sind(θ2) ≈ v1 / v2 atol = 1e-8
        end

        # Bent path: (80, 50) -> (170, 150) -> (220, 250) sampled at every integer y in 50:250
        bent_path = Tuple{Float64,Float64}[
            y <= 150 ?
                (80.0 + (170.0 - 80.0) * (y - 50) / 100.0, Float64(y)) :
                (170.0 + (220.0 - 170.0) * (y - 150) / 100.0, Float64(y))
            for y in 50:250
        ]
        @test crossing_x(bent_path, yb) ≈ 170.0 atol = 1e-9
        θ1_b, θ2_b = side_angles(bent_path, yb)
        @test θ1_b ≈ 41.98721250 atol = 1e-6
        @test θ2_b ≈ 26.56505118 atol = 1e-6
        @test snell_residual(θ1_b, θ2_b, 2, 1) ≈ 7.02398722 atol = 1e-6
        @test snell_residual(θ1_b, θ2_b, 1, 1) ≈ -15.42216132 atol = 1e-6

        # Straight path: (80, 50) -> (220, 250) sampled at every integer y in 50:250
        straight_path = Tuple{Float64,Float64}[
            (80.0 + (220.0 - 80.0) * (y - 50) / 200.0, Float64(y))
            for y in 50:250
        ]
        @test crossing_x(straight_path, yb) ≈ 150.0 atol = 1e-9
        θ1_s, θ2_s = side_angles(straight_path, yb)
        @test θ1_s ≈ 34.99202020 atol = 1e-6
        @test θ2_s ≈ 34.99202020 atol = 1e-6
        @test snell_residual(θ1_s, θ2_s, 1, 1) ≈ 0.0 atol = 1e-9

        # Critical-angle / NaN cases
        @test isnan(snell_residual(80.0, 10.0, 1, 2))
        @test isnan(crossing_x([(80.0, 50.0), (100.0, 100.0)], yb))
        s1_nan, s2_nan = side_angles([(80.0, 140.0), (90.0, 160.0)], yb)
        @test isnan(s1_nan)
        @test isnan(s2_nan)

        # Front speed in a 300 x 300 all-habitat grid
        hab = trues(300, 300)
        body1 = falses(300, 300)
        body2 = falses(300, 300)
        body1[:, 1:30] .= true
        body2[:, 1:40] .= true

        reg_all = trues(300, 300)
        @test region_front_speed(body1, body2, hab, reg_all, 5) === 2.0

        reg_sub = falses(300, 300)
        reg_sub[1:100, :] .= true
        @test region_front_speed(body1, body2, hab, reg_sub, 5) === 2.0

        # Empty-frontier case returns NaN
        @test isnan(region_front_speed(falses(300, 300), falses(300, 300), hab, reg_all, 5))
        @test isnan(region_front_speed(trues(300, 300), trues(300, 300), hab, reg_all, 5))
    end

    @testset "Risk observables (ADR-014, M17)" begin
        P = (80.0, 50.0)
        T = (220.0, 250.0)
        yb = 150.0

        # risk_crossing: lower side risky (n1 = ρ, n2 = 1)
        @test risk_crossing(P, T, yb, 1.0,  1.0) ≈ 150.0    atol = 0.01
        @test risk_crossing(P, T, yb, 1.5,  1.0) ≈ 129.8750 atol = 0.01
        @test risk_crossing(P, T, yb, 2.0,  1.0) ≈ 118.1841 atol = 0.01
        @test risk_crossing(P, T, yb, 2.14, 1.0) ≈ 115.8098 atol = 0.01
        @test risk_crossing(P, T, yb, 3.0,  1.0) ≈ 105.8955 atol = 0.01

        # risk_crossing: upper side risky (n1 = 1, n2 = ρ)
        @test risk_crossing(P, T, yb, 1.0, 1.0)  ≈ 150.0    atol = 0.01
        @test risk_crossing(P, T, yb, 1.0, 1.5)  ≈ 170.1250 atol = 0.01
        @test risk_crossing(P, T, yb, 1.0, 2.0)  ≈ 181.8159 atol = 0.01
        @test risk_crossing(P, T, yb, 1.0, 2.14) ≈ 184.1902 atol = 0.01
        @test risk_crossing(P, T, yb, 1.0, 3.0)  ≈ 194.1045 atol = 0.01

        # risk_optimal_path on hand-constructed diamond graph
        coords = [(0.0, 0.0), (1.0, 1.0), (1.0, -1.0), (2.0, 0.0)]
        edges  = [(1, 2), (2, 4), (1, 3), (3, 4)]
        L      = fill(sqrt(2.0), 4)
        net_d  = _make_graph(coords, edges, L)
        act_d  = trues(4)

        rp1 = risk_optimal_path(net_d, [1.0, 1.0, 0.5, 0.5], act_d, 1, 4)
        @test rp1.nodes == [1, 3, 4]
        @test rp1.resistance ≈ sqrt(2.0) atol = 1e-9

        rp2 = risk_optimal_path(net_d, [0.5, 0.5, 1.0, 1.0], act_d, 1, 4)
        @test rp2.nodes == [1, 2, 4]
        @test rp2.resistance ≈ sqrt(2.0) atol = 1e-9

        # Record-only (no assertion): discrete risk_optimal_path crossing on snell_layout(side = :C)
        lay_c, _ = snell_layout(side = :C)
        p_a = FrontVeinParams(r = light_field(2.0, :A))
        net_c = build_network(p_a, lay_c)
        r_edge_a = edge_decay_rates(net_c, p_a)
        tgt_u = argmin(u -> (net_c.xs[u] - 220.0)^2 + (net_c.ys[u] - 250.0)^2, 1:length(net_c.xs))
        rp_c = risk_optimal_path(net_c, r_edge_a, trues(length(net_c.edges)), net_c.inoc_node, tgt_u)
        path_c = Tuple{Float64,Float64}[(net_c.xs[u], net_c.ys[u]) for u in rp_c.nodes]
        xc_disc = crossing_x(path_c, 150.0)
        println("T093 record-only discrete risk_optimal_path (side :A, ρ=2): x_cross = ",
                round(xc_disc; digits = 4), ", offset from 118.1841 = ", round(xc_disc - 118.1841; digits = 4))
    end
end
