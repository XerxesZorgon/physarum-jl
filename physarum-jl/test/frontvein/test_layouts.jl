using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

function count_components_4(mask::BitMatrix)::Int
    W, H = size(mask)
    visited = falses(W, H)
    n_comp = 0
    queue = Tuple{Int,Int}[]
    for j in 1:H, i in 1:W
        if mask[i, j] && !visited[i, j]
            n_comp += 1
            visited[i, j] = true
            push!(queue, (i, j))
            head = 1
            while head <= length(queue)
                x, y = queue[head]
                head += 1
                for (dx, dy) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                    nx, ny = x + dx, y + dy
                    if 1 <= nx <= W && 1 <= ny <= H && mask[nx, ny] && !visited[nx, ny]
                        visited[nx, ny] = true
                        push!(queue, (nx, ny))
                    end
                end
            end
            empty!(queue)
        end
    end
    return n_comp
end

@testset "FrontVein Layouts" begin
    @testset "Centre and corner habitats" begin
        lc = layout_centre()
        @test size(lc.habitat) == (300, 300)
        @test all(lc.habitat)
        @test lc.inoculum == (150.0, 150.0)
        @test lc.inoc_radius == 5.0
        @test lc.target === nothing
        @test lc.name == "centre"
        @test_throws ArgumentError shortest_path_length(lc)
        @test_throws ArgumentError centre_line_length(lc)

        lco = layout_corner()
        @test size(lco.habitat) == (300, 300)
        @test all(lco.habitat)
        @test lco.inoculum == (65.0, 65.0)
        @test lco.target == (235.0, 235.0)
        @test lco.inoc_radius == 5.0
        @test lco.name == "corner"
        @test shortest_path_length(lco) ≈ 170.0 * sqrt(2.0) atol = 1e-10
        @test_throws ArgumentError centre_line_length(lco)
    end

    @testset "U corridor geometry, connectivity, and ratio" begin
        lu = layout_ucorridor()
        hab = lu.habitat
        @test size(hab) == (300, 300)
        @test lu.inoc_radius == 5.0
        @test lu.name == "ucorridor"

        # At least a 20-cell margin on all sides
        @test !any(hab[1:20, :])
        @test !any(hab[281:300, :])
        @test !any(hab[:, 1:20])
        @test !any(hab[:, 281:300])

        # Outer height is 88 cells (y in 107:194), arm gap is 100 cells (x in 101:200)
        ys_occ = [j for j in 1:300 if any(@view hab[:, j])]
        @test maximum(ys_occ) - minimum(ys_occ) + 1 == 88

        # Constant width of 25 ± 1 cells across each vertical arm and bottom bar, and 100-cell gap
        for y in (140, 160, 190)
            left_w  = count(@view hab[1:150, y])
            right_w = count(@view hab[151:300, y])
            @test abs(left_w - 25) <= 1
            @test abs(right_w - 25) <= 1
            @test !any(@view hab[101:200, y])
        end
        for x in (140, 150, 160)
            bar_w = count(@view hab[x, :])
            @test abs(bar_w - 25) <= 1
        end

        # Single connected component; inoculum and target inside habitat
        @test count_components_4(hab) == 1
        ix, iy = round(Int, lu.inoculum[1]), round(Int, lu.inoculum[2])
        tx, ty = round(Int, lu.target[1]),   round(Int, lu.target[2])
        @test hab[ix, iy]
        @test hab[tx, ty]

        # Hand-computed lengths for width = 25, gap = 100, outer height = 88:
        # Left arm x in 76:100, right arm x in 201:225, y in 107:194, bar y in 107:131.
        # Inoculum (88, 182), target (213, 182).
        # Arm drop = 63, bar span = 125 => centre line = 2*63 + 125 = 251.0.
        # Shortest path (no corner cutting around (101,132) & (200,132), via (100,131) & (201,131)):
        # 2 * (39 + 12*sqrt(2)) + 101 = 179 + 24*sqrt(2) ≈ 212.941125; ratio ≈ 1.17873.
        cl = centre_line_length(lu)
        sp = shortest_path_length(lu)
        @test cl ≈ 251.0 atol = 1e-10
        @test sp ≈ 179.0 + 24.0 * sqrt(2.0) atol = 1e-10
        ratio = cl / sp
        @test 1.15 <= ratio <= 1.20
    end

    @testset "Snake corridor geometry and connectivity" begin
        ls = layout_snake()
        hab = ls.habitat
        @test size(hab) == (300, 300)
        @test ls.name == "snake"
        @test count_components_4(hab) == 1

        ix, iy = round(Int, ls.inoculum[1]), round(Int, ls.inoculum[2])
        tx, ty = round(Int, ls.target[1]),   round(Int, ls.target[2])
        @test hab[ix, iy]
        @test hab[tx, ty]

        # Constant lane width 25 across all 3 horizontal arms and 2 vertical connectors
        @test count(@view hab[150, 1:100]) == 25      # bottom arm
        @test count(@view hab[150, 101:200]) == 25    # middle arm
        @test count(@view hab[150, 201:300]) == 25    # top arm
        @test count(@view hab[:, 100]) == 25          # right connector
        @test count(@view hab[:, 200]) == 25          # left connector

        # Hand-computed lengths:
        # 3 horizontal legs of 215 + 2 vertical legs (107 + 108 = 215) => 860.0
        # Shortest path = 716 + 48*sqrt(2)
        cl = centre_line_length(ls)
        sp = shortest_path_length(ls)
        @test cl ≈ 860.0 atol = 1e-10
        @test sp ≈ 716.0 + 48.0 * sqrt(2.0) atol = 1e-10
        @test sp < cl
    end

    @testset "Open rectangle shortest path vs Euclidean distance" begin
        rect = trues(120, 100)
        for (p1, p2) in (
            ((10.0, 10.0), (110.0, 10.0)),   # 0 deg
            ((10.0, 10.0), (90.0, 90.0)),    # 45 deg
            ((10.0, 10.0), (110.0, 80.0)),   # ~35 deg
            ((10.0, 10.0), (110.0, 30.0)),   # ~11.3 deg
        )
            lay = FVLayout(rect, p1, 5.0, p2, "rect")
            eucl = hypot(p2[1] - p1[1], p2[2] - p1[2])
            sp = shortest_path_length(lay)
            @test sp >= eucl - 1e-12
            @test abs(sp - eucl) / eucl <= 0.08
        end
    end

    @testset "No-corner-cutting rule in shortest_path_length" begin
        # L-shaped 2x2: (2,1) is wall, so (1,1) -> (2,2) must go through (1,2) with length 2
        hab_L = BitMatrix([true true; false true])
        lay_L = FVLayout(hab_L, (1.0, 1.0), 1.0, (2.0, 2.0), "L")
        @test shortest_path_length(lay_L) ≈ 2.0 atol = 1e-12

        # Checkerboard 2x2: diagonal cells only => disconnected (Inf)
        hab_diag = BitMatrix([true false; false true])
        lay_diag = FVLayout(hab_diag, (1.0, 1.0), 1.0, (2.0, 2.0), "diag")
        @test isinf(shortest_path_length(lay_diag))
    end

    @testset "Snell layout" begin
        lay, field = snell_layout()
        @test lay isa FVLayout
        @test field isa Matrix{Float64}
        @test size(lay.habitat) == (300, 300)
        @test all(lay.habitat)
        @test size(field) == (300, 300)
        @test lay.inoculum == (80.0, 50.0)
        @test lay.target == (220.0, 250.0)
        @test lay.inoc_radius == 5.0
        @test lay.name == "snell"

        # Default incidence angle with boundary normal (y-axis): atan(140/200) = 34.99°
        dx = lay.target[1] - lay.inoculum[1]
        dy = lay.target[2] - lay.inoculum[2]
        angle_deg = atand(abs(dx), abs(dy))
        @test abs(angle_deg - 35.0) <= 1.0

        # Accepted by FrontVeinParams
        p = FrontVeinParams(fill = field)
        @test p.fill === field
        @test FrontVein.fill_at(p, 80, 150) == field[80, 150]

        # Non-default W x H sizing
        lay_sz, field_sz = snell_layout(W = 320, H = 280)
        @test size(lay_sz.habitat) == (320, 280)
        @test size(field_sz) == (320, 280)
        @test FrontVeinParams(W = 320, H = 280, fill = field_sz) isa FrontVeinParams

        # Hand-computed tabulated values at y = 140, 150, 160 (fill1 = 308, w = 4)
        table = (
            (2.0, :A, 155.0306990423, 231.0,          306.9693009577),
            (2.0, :B, 306.9693009577, 231.0,          155.0306990423),
            (1.5, :A, 206.0204660282, 256.6666666667, 307.3128673051),
            (1.5, :B, 307.3128673051, 256.6666666667, 206.0204660282),
        )
        for (k_val, side_val, e140, e150, e160) in table
            _, f = snell_layout(k = k_val, w = 4.0, side = side_val, fill1 = 308.0)
            for (y, expected) in ((140, e140), (150, e150), (160, e160))
                @test f[1, y]   ≈ expected atol = 1e-9
                @test f[150, y] ≈ expected atol = 1e-9
                @test f[300, y] ≈ expected atol = 1e-9
            end
        end

        # side = :C is uniform 308.0 everywhere
        _, field_c = snell_layout(side = :C)
        @test all(==(308.0), field_c)

        # w = 0 sharp step
        _, field_step_a = snell_layout(w = 0, k = 2, side = :A)
        @test all(==(154.0), @view field_step_a[:, 149])
        @test all(==(308.0), @view field_step_a[:, 150])

        _, field_step_b = snell_layout(w = 0, k = 2, side = :B)
        @test all(==(308.0), @view field_step_b[:, 149])
        @test all(==(154.0), @view field_step_b[:, 150])

        # Invalid arguments throw ArgumentError
        @test_throws ArgumentError snell_layout(k = 0.0)
        @test_throws ArgumentError snell_layout(k = -2.0)
        @test_throws ArgumentError snell_layout(k = NaN)
        @test_throws ArgumentError snell_layout(k = Inf)
        @test_throws ArgumentError snell_layout(w = -0.1)
        @test_throws ArgumentError snell_layout(w = NaN)
        @test_throws ArgumentError snell_layout(w = Inf)
        @test_throws ArgumentError snell_layout(side = :D)
        @test_throws ArgumentError snell_layout(fill1 = 0.0)
        @test_throws ArgumentError snell_layout(fill1 = -1.0)
        @test_throws ArgumentError snell_layout(x0 = 0)
        @test_throws ArgumentError snell_layout(x0 = 301)
        @test_throws ArgumentError snell_layout(x0 = 200, Δ = 140)
        @test_throws ArgumentError snell_layout(x0 = 80, Δ = -100)
        @test_throws ArgumentError snell_layout(H = 200)
        @test_throws ArgumentError snell_layout(W = 0)
        @test_throws ArgumentError snell_layout(H = 0)
    end

    @testset "light_field (ADR-014)" begin
        # Size and profile for ρ = 2, side :B (upper half lit)
        fB = light_field(2.0, :B)
        @test size(fB) == (300, 300)
        @test fB[1, 50]    ≈ 0.15  atol = 1e-12
        @test fB[150, 50]  ≈ 0.15  atol = 1e-12
        @test fB[1, 250]   ≈ 0.30  atol = 1e-12
        @test fB[150, 250] ≈ 0.30  atol = 1e-12
        @test fB[1, 150]   ≈ 0.225 atol = 1e-12
        @test fB[300, 150] ≈ 0.225 atol = 1e-12

        # Side :A mirrors :B (lower half lit)
        fA = light_field(2.0, :A)
        @test size(fA) == (300, 300)
        @test fA[1, 50]    ≈ 0.30  atol = 1e-12
        @test fA[150, 250] ≈ 0.15  atol = 1e-12
        @test fA[150, 150] ≈ 0.225 atol = 1e-12

        # ρ = 1 gives exactly 0.15 everywhere
        f1A = light_field(1.0, :A)
        f1B = light_field(1.0, :B)
        @test all(==(0.15), f1A)
        @test all(==(0.15), f1B)

        # Scalar equivalence with T092 on default snell_layout(side = :C) network
        lay_c, _ = snell_layout(side = :C)
        p_scalar = FrontVeinParams(r = 0.15)
        p_field  = FrontVeinParams(r = light_field(1.0, :A))
        net_c = build_network(p_scalar, lay_c)
        @test edge_decay_rates(net_c, p_field) == edge_decay_rates(net_c, p_scalar)

        # Bad inputs throw ArgumentError
        @test_throws ArgumentError light_field(0.0, :A)
        @test_throws ArgumentError light_field(-1.0, :A)
        @test_throws ArgumentError light_field(NaN, :A)
        @test_throws ArgumentError light_field(Inf, :A)
        @test_throws ArgumentError light_field(2.0, :C)
        @test_throws ArgumentError light_field(2.0, :A; w = 0.0)
        @test_throws ArgumentError light_field(2.0, :A; w = -1.0)
        @test_throws ArgumentError light_field(2.0, :A; r_dark = 0.0)
        @test_throws ArgumentError light_field(2.0, :A; r_dark = -0.1)
        @test_throws ArgumentError light_field(2.0, :A; W = 0)
        @test_throws ArgumentError light_field(2.0, :A; H = 0)
    end
end
