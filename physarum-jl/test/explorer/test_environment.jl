using Test
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Environment & Region Shapes" begin
    @testset "HalfPlane factor map (mid-height)" begin
        W, H = 200, 200
        hp = RegionHalfPlane((0.0, 100.0), (0.0, 1.0))
        reg = Region(hp, 0.5, 0.2, 2.0)
        S, Wt, Λ = factor_maps([reg], W, H)

        # Rows 1..100 must be 1.0
        @test all(S[:, 1:100] .== 1.0)
        @test all(Wt[:, 1:100] .== 1.0)
        @test all(Λ[:, 1:100] .== 1.0)

        # Rows 101..200 must match region factors
        @test all(S[:, 101:200] .== 0.5)
        @test all(Wt[:, 101:200] .== 0.2)
        @test all(Λ[:, 101:200] .== 2.0)
    end

    @testset "arm :control produces all ones" begin
        hp = RegionHalfPlane((0.0, 100.0), (0.0, 1.0))
        ctrl_regions = arm(:control; shape = hp)
        @test isempty(ctrl_regions)
        S, Wt, Λ = factor_maps(ctrl_regions, 200, 200)
        @test all(S .== 1.0)
        @test all(Wt .== 1.0)
        @test all(Λ .== 1.0)
    end

    @testset "Overlapping RegionRect resolution" begin
        # r1 covers x in [10, 40), y in [10, 40)
        r1 = Region(RegionRect(10.0, 10.0, 40.0, 40.0), 0.8, 0.8, 1.2)
        # r2 covers x in [25, 50), y in [25, 50)
        r2 = Region(RegionRect(25.0, 25.0, 50.0, 50.0), 0.3, 0.1, 3.0)

        S, Wt, Λ = factor_maps([r1, r2], 100, 100)

        # Non-overlapping r1 cell: (15.5, 15.5) -> index (16, 16)
        @test S[16, 16] == 0.8
        @test Wt[16, 16] == 0.8
        @test Λ[16, 16] == 1.2

        # Overlapping cell: (30.5, 30.5) -> index (31, 31) -> r2 wins
        @test S[31, 31] == 0.3
        @test Wt[31, 31] == 0.1
        @test Λ[31, 31] == 3.0

        # Non-overlapping r2 cell: (45.5, 45.5) -> index (46, 46)
        @test S[46, 46] == 0.3
        @test Wt[46, 46] == 0.1
        @test Λ[46, 46] == 3.0

        # Background cell: (5.5, 5.5) -> index (6, 6)
        @test S[6, 6] == 1.0
        @test Wt[6, 6] == 1.0
        @test Λ[6, 6] == 1.0
    end

    @testset "RegionDisc and RegionPolygon cell counts" begin
        W, H = 50, 50
        # Square polygon covering [10, 30) x [10, 30)
        poly = RegionPolygon([(10.0, 10.0), (30.0, 10.0), (30.0, 30.0), (10.0, 30.0)])
        poly_mask = shape_mask(poly, W, H)
        # Cell centres: 10.5 (i=11) .. 29.5 (i=30) -> exactly 20x20 = 400 cells
        @test count(poly_mask) == 400

        # RegionDisc: centre (25, 25), radius 10 -> exactly 316 cells
        disc = RegionDisc(25.0, 25.0, 10.0)
        disc_mask = shape_mask(disc, W, H)
        @test count(disc_mask) == 316
    end

    @testset "Validation & Error handling" begin
        rect = RegionRect(0.0, 0.0, 10.0, 10.0)
        # s bounds: 0 < s <= 1
        @test_throws ArgumentError Region(rect, 0.0, 0.5, 1.0)
        @test_throws ArgumentError Region(rect, -0.1, 0.5, 1.0)
        @test_throws ArgumentError Region(rect, 1.1, 0.5, 1.0)

        # w bounds: -1 <= w <= 1
        @test_throws ArgumentError Region(rect, 0.5, 1.5, 1.0)
        @test_throws ArgumentError Region(rect, 0.5, -1.5, 1.0)

        # λ bounds: λ >= 0
        @test_throws ArgumentError Region(rect, 0.5, 0.5, -1.0)

        # Valid boundaries
        @test Region(rect, 1.0, 1.0, 0.0) isa Region
        @test Region(rect, 0.001, -1.0, 10.0) isa Region

        # Unknown arm
        @test_throws ArgumentError arm(:unknown_arm; shape = rect)

        # Arms value checks
        arm_speed = arm(:speed; shape = rect, s = 0.3)
        @test length(arm_speed) == 1
        @test (arm_speed[1].s, arm_speed[1].w, arm_speed[1].λ) == (0.3, 1.0, 1.0)

        arm_light = arm(:light; shape = rect, w = 0.1)
        @test length(arm_light) == 1
        @test (arm_light[1].s, arm_light[1].w, arm_light[1].λ) == (1.0, 0.1, 1.0)

        arm_both = arm(:both; shape = rect, s = 0.4, w = -0.5)
        @test length(arm_both) == 1
        @test (arm_both[1].s, arm_both[1].w, arm_both[1].λ) == (0.4, -0.5, 1.0)

        arm_decay = arm(:decay; shape = rect, λ = 3.0)
        @test length(arm_decay) == 1
        @test (arm_decay[1].s, arm_decay[1].w, arm_decay[1].λ) == (1.0, 1.0, 3.0)
    end
end
