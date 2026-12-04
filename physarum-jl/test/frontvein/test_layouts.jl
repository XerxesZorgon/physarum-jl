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
end
