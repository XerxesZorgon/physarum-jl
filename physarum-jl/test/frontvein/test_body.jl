using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

@testset "FrontVein Body" begin
    @testset "init_body disc geometry and habitat intersection" begin
        lc = layout_centre()
        p = FrontVeinParams()
        body = init_body(lc, p)
        @test size(body) == (300, 300)
        # Integer lattice points in x^2 + y^2 <= 25: 1 + 4*5 + 4*(4+4+4+3) = 81
        @test count(body) == 81
        cx, cy = lc.inoculum
        @test all(hypot(i - cx, j - cy) <= lc.inoc_radius for idx in findall(body) for (i, j) in (Tuple(idx),))

        # Habitat exclusion respected by init_body
        hab = trues(40, 40)
        hab[21:40, :] .= false
        lay = FVLayout(hab, (20.0, 20.0), 5.0, nothing, "half")
        p_small = FrontVeinParams(W = 40, H = 40, n_nodes = 200)
        b_half = init_body(lay, p_small)
        @test !any(b_half .& .!hab)
        @test count(b_half) > 0
        @test count(b_half) < 81
    end

    @testset "frontier_nodes topological definition and sorting" begin
        # Nodes 1, 2, 3, 5 in body; node 4 outside body.
        # Edges: (1,2) active, (2,3) active, (3,4) inactive, (5,4) inactive.
        # Only node 3 has an active edge AND a Delaunay neighbour outside body.
        xs = [2.0, 3.0, 4.0, 5.0, 4.0]
        ys = [2.0, 2.0, 2.0, 2.0, 3.0]
        ci = [2, 3, 4, 5, 4]
        cj = [2, 2, 2, 2, 3]
        edges = [(1, 2), (2, 3), (3, 4), (4, 5)]
        L = [1.0, 1.0, 1.0, sqrt(2.0)]
        adj = [
            [(2, 1)],
            [(1, 1), (3, 2)],
            [(2, 2), (4, 3)],
            [(3, 3), (5, 4)],
            [(4, 4)],
        ]
        net = FVNetwork(xs, ys, ci, cj, edges, L, adj, 1)
        body = falses(10, 10)
        body[2, 2] = true
        body[3, 2] = true
        body[4, 2] = true
        body[4, 3] = true
        active = BitVector([true, true, false, false])

        @test frontier_nodes(net, body, active) == [3]

        # If (4,5) is still inactive, activating an edge (2,5) makes node 5 a frontier node too (sorted: [3, 5])
        edges2 = [(1, 2), (2, 3), (3, 4), (4, 5), (2, 5)]
        L2 = [1.0, 1.0, 1.0, sqrt(2.0), sqrt(2.0)]
        adj2 = [
            [(2, 1)],
            [(1, 1), (3, 2), (5, 5)],
            [(2, 2), (4, 3)],
            [(3, 3), (5, 4)],
            [(4, 4), (2, 5)],
        ]
        net2 = FVNetwork(xs, ys, ci, cj, edges2, L2, adj2, 1)
        @test frontier_nodes(net2, body, BitVector([true, true, false, false, true])) == [3, 5]
    end

    @testset "Voronoi tie-breaking and closed-hole surplus carry-over" begin
        # Tie-breaking: boundary cell (3, 2) is equidistant from node 1 at (2,2) and node 2 at (4,2).
        # Lowest node index (node 1) must win even if frontier is passed as [2, 1].
        hab = falses(6, 6)
        hab[2, 2] = true
        hab[3, 2] = true
        lay = FVLayout(hab, (2.0, 2.0), 1.0, nothing, "tie")
        net = FVNetwork([2.0, 4.0], [2.0, 2.0], [2, 4], [2, 2], [(1, 2)], [2.0],
                        [[(2, 1)], [(1, 1)]], 1)
        p = FrontVeinParams(W = 6, H = 6, n_nodes = 10, fill = 1.0, dt = 0.1)
        body = falses(6, 6)
        body[2, 2] = true
        counter = zeros(6, 6)

        # J = [0.0, 2.0] for frontier = [2, 1]: node 1 gets (3,2), node 2 has J=0 so no fallback
        delivered, n_fb = deliver_and_fill!(body, counter, net, [2, 1], [0.0, 2.0], lay, p)
        @test delivered ≈ 0.2 atol = 1e-12
        @test n_fb == 0
        @test counter[3, 2] ≈ 0.2 atol = 1e-12

        # Closed 1-cell hole surplus carry-over:
        # 5x5 habitat with body forming a ring around hole (3,3), plus outer empty boundary cells.
        hab_h = trues(7, 7)
        lay_h = FVLayout(hab_h, (3.0, 3.0), 1.0, nothing, "hole")
        body_h = falses(7, 7)
        body_h[2:4, 2:4] .= true
        body_h[3, 3] = false # 1-cell hole completely surrounded by body
        counter_h = zeros(7, 7)
        # Preload hole above threshold so a tiny delivery fills it with surplus = 0.5
        counter_h[3, 3] = 1.4
        net_h = FVNetwork([3.0], [3.0], [3], [3], Tuple{Int,Int}[], Float64[], [Tuple{Int,Int}[]], 1)
        p_h = FrontVeinParams(W = 7, H = 7, n_nodes = 10, fill = 1.0, dt = 0.1)
        init_mass = sum(counter_h)
        init_area = count(body_h)
        del_h, _ = deliver_and_fill!(body_h, counter_h, net_h, [1], [1.0], lay_h, p_h)
        @test body_h[3, 3] # hole filled
        @test counter_h[3, 3] == 0.0
        @test abs((count(body_h) - init_area) / p_h.fill + sum(counter_h) - (init_mass + del_h)) < 1e-12
    end

    @testset "Mass balance, monotonicity, and habitat exclusion over 50 steps" begin
        for smooth_val in (0.0, 1.5)
            W, H = 40, 40
            hab = trues(W, H)
            hab[25:40, :] .= false # wall the body will reach
            lay = FVLayout(hab, (15.0, 20.0), 4.0, nothing, "walled")
            p = FrontVeinParams(W = W, H = H, n_nodes = 400, seed = 1, fill = 20.0,
                                dt = 0.1, Q0 = 1.0, smooth = smooth_val)
            net = build_network(p, lay)
            body = init_body(lay, p)
            counter = zeros(W, H)
            active = falses(length(net.edges))
            D = zeros(length(net.edges))
            activate_edges!(active, D, net, body, p)

            init_area = count(body)
            cum_inflow = 0.0
            max_mb_err = 0.0

            for _ in 1:50
                prev_body = copy(body)
                frontier = frontier_nodes(net, body, active)
                @test !isempty(frontier)
                J = fill(p.Q0 / length(frontier), length(frontier))
                expected_step = sum(J) * p.dt
                delivered, _ = deliver_and_fill!(body, counter, net, frontier, J, lay, p)
                @test abs(delivered - expected_step) < 1e-12
                cum_inflow += expected_step

                # Explicit conserved quantity: (area - initial area)/fill + sum(counter) == cumulative sum(J)*dt
                conserved = (count(body) - init_area) / p.fill + sum(counter)
                err = abs(conserved - cum_inflow)
                err > max_mb_err && (max_mb_err = err)

                # Habitat exclusion and monotonicity
                @test !any(body .& .!hab)
                @test all(prev_body .<= body)

                # No empty boundary cell left over threshold
                @test maximum(counter) < 1.0 / p.fill + 1e-15

                activate_edges!(active, D, net, body, p)
            end

            @test max_mb_err < 1e-10
            expected_cells = floor(Int, cum_inflow * p.fill)
            pending_cells = sum(counter) * p.fill
            @test isapprox((count(body) - init_area) + pending_cells, cum_inflow * p.fill; atol = 1e-8)
            @test count(body) - init_area <= expected_cells
        end
    end

    @testset "Percolation regression (open arena, 10000 nodes, 200 steps)" begin
        p = FrontVeinParams() # W=300, H=300, n_nodes=10000, seed=1, Q0=1.0, fill=308.0, dt=0.1
        lc = layout_centre()
        net = build_network(p, lc)
        body = init_body(lc, p)
        counter = zeros(p.W, p.H)
        active = falses(length(net.edges))
        D = zeros(length(net.edges))
        activate_edges!(active, D, net, body, p)

        init_area = count(body)
        cum_inflow = 0.0
        min_frontier = typemax(Int)

        for _ in 1:200
            frontier = frontier_nodes(net, body, active)
            nf = length(frontier)
            nf < min_frontier && (min_frontier = nf)
            nf == 0 && break

            J = fill(p.Q0 / nf, nf)
            delivered, _ = deliver_and_fill!(body, counter, net, frontier, J, lc, p)
            cum_inflow += delivered
            activate_edges!(active, D, net, body, p)
        end

        @test min_frontier > 0
        @test count(body) > init_area
        conserved = (count(body) - init_area) / p.fill + sum(counter)
        @test abs(conserved - cum_inflow) < 1e-10
    end

    @testset "Geodesic Voronoi: two-room habitat with narrow door (no cross-wall delivery)" begin
        # Two rooms (x in 2:14 and x in 16:28, y in 2:29) separated by wall at x = 15,
        # joined only by a narrow 2-cell door at x = 15, y in 2:3.
        W, H = 30, 30
        hab = falses(W, H)
        hab[2:14, 2:29]  .= true  # Room A
        hab[16:28, 2:29] .= true  # Room B
        hab[15, 2:3]     .= true  # Narrow door at bottom
        lay = FVLayout(hab, (8.0, 25.0), 1.0, nothing, "two_rooms")
        p = FrontVeinParams(W = W, H = H, n_nodes = 100, fill = 1.0, dt = 0.1)

        # Case 1: Room A node (14, 25) is Euclidean-closer (dist 2) to Room B boundary cell
        # (16, 25) than Room B node (20, 25) (dist 4), but geodesic path through the door at
        # y = 3 is > 40 cells. Node 1 (Room A) must NEVER receive Room B's boundary cell.
        body1 = falses(W, H)
        body1[13, 25] = true  # body in Room A -> creates empty boundary cell (14, 25) etc.
        body1[17, 25] = true  # body in Room B -> creates empty boundary cell (16, 25) etc.
        # Node 1 in Room A at (13, 25); Node 2 in Room B at (20, 25)
        net1 = FVNetwork(
            [13.0, 20.0], [25.0, 25.0], [13, 20], [25, 25],
            Tuple{Int,Int}[], Float64[], [Tuple{Int,Int}[], Tuple{Int,Int}[]], 1,
        )
        counter1 = zeros(W, H)
        # Only Room A node (node 1) carries flux; Room B node (node 2) carries 0.
        del1, fb1 = deliver_and_fill!(body1, counter1, net1, [1, 2], [5.0, 0.0], lay, p)
        @test del1 ≈ 0.5 atol = 1e-12
        @test fb1 == 0
        # Zero mass delivered anywhere in Room B (x >= 16)
        @test sum(counter1[16:28, :]) == 0.0
        @test sum(counter1[2:14, :]) ≈ 0.5 atol = 1e-12

        # Case 2: Fallback in Room A must also go to Room A's boundary (geodesically nearer),
        # NOT across the wall to Room B's boundary (Euclidean nearer).
        # Body in Room A has boundary around (14, 10); Body in Room B has boundary at (16, 25).
        # Node 1 at (14, 25) (Room A) has counts == 0 because Node 2 at (14, 10) wins Room A's
        # boundary and Node 3 at (18, 25) wins Room B's boundary.
        # Geodesic from (14, 25) to Room A boundary (14, 11) is 14; via door to (16, 25) is > 40.
        body2 = falses(W, H)
        body2[14, 10] = true
        body2[17, 25] = true
        net2 = FVNetwork(
            [14.0, 14.0, 18.0], [25.0, 10.0, 25.0], [14, 14, 18], [25, 10, 25],
            Tuple{Int,Int}[], Float64[],
            [Tuple{Int,Int}[], Tuple{Int,Int}[], Tuple{Int,Int}[]], 1,
        )
        counter2 = zeros(W, H)
        # Give flux ONLY to fallback node 1 (in Room A at (14, 25))
        del2, fb2 = deliver_and_fill!(body2, counter2, net2, [1, 2, 3], [3.0, 0.0, 0.0], lay, p)
        @test del2 ≈ 0.3 atol = 1e-12
        @test fb2 == 1
        @test sum(counter2[16:28, :]) == 0.0
        @test counter2[14, 11] ≈ 0.3 atol = 1e-12

        # Case 3: When the door path IS shorter, Room A node DOES receive a cell in Room B.
        # Node 1 in Room A right at door (14, 2); Node 2 far away in Room B at (28, 28).
        # Body cell in Room B at (17, 2) creates empty boundary cell (16, 2) in Room B,
        # which is geodesic distance 2 from Node 1 through (15, 2), vs > 26 from Node 2.
        body3 = falses(W, H)
        body3[17, 2] = true
        net3 = FVNetwork(
            [14.0, 28.0], [2.0, 28.0], [14, 28], [2, 28],
            Tuple{Int,Int}[], Float64[], [Tuple{Int,Int}[], Tuple{Int,Int}[]], 1,
        )
        counter3 = zeros(W, H)
        del3, fb3 = deliver_and_fill!(body3, counter3, net3, [1, 2], [4.0, 0.0], lay, p)
        @test del3 ≈ 0.4 atol = 1e-12
        @test fb3 == 0
        @test counter3[16, 2] > 0.0
        @test sum(counter3[16:28, :]) ≈ 0.4 atol = 1e-12

        # Case 4: Exact geodesic tie-breaking (mixed axial+diagonal steps) & no corner cutting.
        # 5x5 habitat with wall at (3, 3) and (2, 2); check tie broken by lowest node index
        # when both nodes are inside habitat at identical geodesic distance (1 + sqrt(2)).
        hab_t = trues(7, 7)
        lay_t = FVLayout(hab_t, (2.0, 2.0), 1.0, nothing, "geod_tie")
        p_t = FrontVeinParams(W = 7, H = 7, n_nodes = 10, fill = 1.0, dt = 0.1)
        body_t = falses(7, 7)
        body_t[4, 4] = true
        # Target empty boundary cell (4, 3):
        # Node 1 at (2, 2) -> dx=2, dy=1 -> dist = 1 + sqrt(2)
        # Node 2 at (6, 2) -> dx=2, dy=1 -> dist = 1 + sqrt(2)
        # Passing frontier as [2, 1]: node 1 (lower index) MUST win (4, 3).
        net_t = FVNetwork(
            [2.0, 6.0], [2.0, 2.0], [2, 6], [2, 2],
            Tuple{Int,Int}[], Float64[], [Tuple{Int,Int}[], Tuple{Int,Int}[]], 1,
        )
        counter_t = zeros(7, 7)
        deliver_and_fill!(body_t, counter_t, net_t, [2, 1], [0.0, 2.0], lay_t, p_t)
        @test counter_t[4, 3] > 0.0

        # No corner cutting: 4x4 habitat with diagonal barrier at (2, 3) and (3, 2).
        # Node 1 at (2, 2) cannot step diagonally to (3, 3) because both axial neighbours are walls;
        # so empty boundary cell (3, 3) is unreachable from Node 1 and MUST go to Node 2 at (4, 4) (dist sqrt(2)).
        hab_cc = falses(5, 5)
        hab_cc[2, 2] = true
        hab_cc[3, 3] = true
        hab_cc[4, 3] = true
        hab_cc[3, 4] = true
        hab_cc[4, 4] = true
        lay_cc = FVLayout(hab_cc, (2.0, 2.0), 1.0, nothing, "no_corner_cut")
        p_cc = FrontVeinParams(W = 5, H = 5, n_nodes = 10, fill = 1.0, dt = 0.1)
        body_cc = falses(5, 5)
        body_cc[4, 4] = true
        net_cc = FVNetwork(
            [2.0, 4.0], [2.0, 4.0], [2, 4], [2, 4],
            Tuple{Int,Int}[], Float64[], [Tuple{Int,Int}[], Tuple{Int,Int}[]], 1,
        )
        counter_cc = zeros(5, 5)
        deliver_and_fill!(body_cc, counter_cc, net_cc, [1, 2], [0.0, 3.0], lay_cc, p_cc)
        @test counter_cc[3, 3] ≈ 0.1 atol = 1e-12
    end

    @testset "Spatial fill field: two-region strip (hand-computed thresholds & surplus)" begin
        # 10 x 5 strip: left half x <= 5 has fill = 308 (threshold 1/308),
        # right half x > 5 has fill = 154 (threshold 1/154 = 2/308).
        W, H = 10, 5
        hab = trues(W, H)
        fill_field = Matrix{Float64}(undef, W, H)
        fill_field[1:5, :] .= 308.0
        fill_field[6:10, :] .= 154.0
        p = FrontVeinParams(W = W, H = H, n_nodes = 20, fill = fill_field)

        # Two isolated seed cells far enough apart that their 8-neighbourhoods do not overlap:
        # Left seed at (2, 3), feed boundary cell cL = (3, 3) (7 empty 8-neighbours in x in 2:4).
        # Right seed at (9, 3), feed boundary cell cR = (8, 3) (7 empty 8-neighbours in x in 7:9).
        body = falses(W, H)
        body[2, 3] = true
        body[9, 3] = true
        counter = zeros(W, H)

        is_bnd = falses(W, H)
        bnd = Tuple{Int,Int}[]
        FrontVein._empty_boundary!(is_bnd, bnd, body, hab)
        dist = fill(Inf, W * H)
        cell_steps = zeros(UInt64, W * H)
        fb_stamp = Int[]
        fb_heap_d = Float64[]
        fb_heap_i = Int[]

        # Constant supply per step: s = 1/1024 (exact in binary floating-point).
        # Left threshold 1/308: 3/1024 < 1/308 < 4/1024 -> joins on step 4,
        #   surplus_L = 4/1024 - 1/308 = 13/19712, split equally across 7 neighbours.
        # Right threshold 1/154: 6/1024 < 1/154 < 7/1024 -> joins on step 7,
        #   surplus_R = 7/1024 - 1/154 = 27/78848, split equally across 7 neighbours.
        s = 1.0 / 1024.0
        expected_surplus_L = 13.0 / 19712.0
        expected_surplus_R = 27.0 / 78848.0

        for step in 1:7
            !body[3, 3] && (counter[3, 3] += s)
            !body[8, 3] && (counter[8, 3] += s)
            FrontVein._empty_boundary!(is_bnd, bnd, body, hab)
            FrontVein._fill_and_carry_surplus!(
                body, counter, hab, is_bnd, bnd, dist, cell_steps,
                fb_stamp, fb_heap_d, fb_heap_i, 0, p,
            )
            if step < 4
                @test !body[3, 3]
                @test !body[8, 3]
                @test count(body) == 2
            elseif step < 7
                @test body[3, 3]
                @test !body[8, 3]
                @test count(body) == 3
            else
                @test body[3, 3]
                @test body[8, 3]
                @test count(body) == 4
            end
        end

        @test count(body[1:5, :]) == 2
        @test count(body[6:10, :]) == 2
        @test counter[3, 3] == 0.0
        @test counter[8, 3] == 0.0

        left_nbrs  = [(2, 2), (2, 4), (3, 2), (3, 4), (4, 2), (4, 3), (4, 4)]
        right_nbrs = [(7, 2), (7, 3), (7, 4), (8, 2), (8, 4), (9, 2), (9, 4)]
        @test all(isapprox(counter[i, j], expected_surplus_L / 7.0; atol = 1e-15) for (i, j) in left_nbrs)
        @test all(isapprox(counter[i, j], expected_surplus_R / 7.0; atol = 1e-15) for (i, j) in right_nbrs)
        @test isapprox(sum(counter[1:5, :]), expected_surplus_L; atol = 1e-15)
        @test isapprox(sum(counter[6:10, :]), expected_surplus_R; atol = 1e-15)
    end

    @testset "Spatial fill field: mass conservation over short run" begin
        W, H = 40, 40
        lay = layout_centre(W = W, H = H)
        fill_field = Matrix{Float64}(undef, W, H)
        fill_field[1:20, :] .= 308.0
        fill_field[21:40, :] .= 154.0
        p = FrontVeinParams(W = W, H = H, n_nodes = 400, seed = 1,
                            fill = fill_field, dt = 0.1, Q0 = 1.0, mode = :flux)
        m = FrontVein.init_model(p, lay)
        init_mask = copy(m.body)
        total_delivered = 0.0

        for _ in 1:30
            status = fv_step!(m)
            @test status == :ok
            total_delivered += sum(m.J) * p.dt
        end

        newly_filled = m.body .& .!init_mask
        @test count(newly_filled[1:20, :]) > 0
        @test count(newly_filled[21:40, :]) > 0

        spent = sum(1.0 / FrontVein.fill_at(p, I[1], I[2]) for I in findall(newly_filled))
        carried = sum(m.counter)
        @test total_delivered > 0.0
        @test abs((spent + carried) - total_delivered) / total_delivered < 1e-12
    end
end
