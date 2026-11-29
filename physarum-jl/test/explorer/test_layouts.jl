using Test, Random
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Layouts" begin
    @testset "1. foods_polygon geometry" begin
        centre = (100.0, 100.0)
        r = 50.0
        for n in (1, 2, 3, 5)
            foods = foods_polygon(n, r, centre)
            @test length(foods) == n
            for f in foods
                @test hypot(f.cx - centre[1], f.cy - centre[2]) ≈ r atol = 1e-9
            end
            if n >= 2
                angles = [atan(f.cy - centre[2], f.cx - centre[1]) for f in foods]
                expected_gap = 2π / n
                for k in 1:n
                    θ1 = angles[k]
                    θ2 = angles[mod1(k + 1, n)]
                    gap = mod(θ2 - θ1, 2π)
                    @test gap ≈ expected_gap atol = 1e-9
                end
            end
        end
    end

    @testset "2. foods_random reproducibility, margins, and min_sep" begin
        f1 = foods_random(5, Xoshiro(7), 200, 200)
        f2 = foods_random(5, Xoshiro(7), 200, 200)

        @test length(f1) == 5
        @test [(f.cx, f.cy) for f in f1] == [(f.cx, f.cy) for f in f2]
        @test all(10.0 <= f.cx <= 190.0 && 10.0 <= f.cy <= 190.0 for f in f1)
        for i in 1:length(f1), j in (i + 1):length(f1)
            @test hypot(f1[i].cx - f1[j].cx, f1[i].cy - f1[j].cy) >= 20.0
        end
    end

    @testset "3. nakagaki_layout geometry, lit region, and validation" begin
        layout = nakagaki_layout(arm_kind = :light)
        W, H = layout.W, layout.H

        @test length(layout.foods) == 2
        f1, f2 = layout.foods[1], layout.foods[2]
        @test f1.cx < W / 2 && f1.cy > H / 2
        @test f2.cx > W / 2 && f2.cy < H / 2

        lit_mask = shape_mask(layout.regions[1].shape, W, H)
        m1 = food_mask(f1, W, H)
        m2 = food_mask(f2, W, H)
        @test all(lit_mask[m1])
        @test !any(lit_mask[m2])

        _, Wt, _ = factor_maps(layout.regions, W, H)
        @test all(Wt[lit_mask] .== 0.2)
        @test all(Wt[.!lit_mask] .== 1.0)

        @test isempty(nakagaki_layout(arm_kind = :control).regions)
        @test_throws ArgumentError nakagaki_layout(lit_fraction = 1.0)
        @test_throws ArgumentError nakagaki_layout(lit_fraction = 0.0)
    end

    @testset "4. init_agents :condensation count, occupancy, and determinism" begin
        layout = open_layout(100, 100)
        p = ExplorerParams(W = 100, H = 100, init_mode = :condensation, pct_pop = 5.0)

        agents1, owner1, next_id1 = init_agents(p, layout, Xoshiro(42))
        agents2, owner2, next_id2 = init_agents(p, layout, Xoshiro(42))

        @test length(agents1) == 500
        @test count(!=(0), owner1) == 500
        @test allunique(a.id for a in agents1)
        @test next_id1[] == Int32(501)
        @test all(a1.x == a2.x && a1.y == a2.y for (a1, a2) in zip(agents1, agents2))
    end

    @testset "5. init_agents :inoculum disc count and validation" begin
        layout = open_layout(100, 100; inoculum = (50.0, 50.0), inoculum_r = 5.0)
        p = ExplorerParams(W = 100, H = 100, init_mode = :inoculum)

        agents, owner, next_id = init_agents(p, layout, Xoshiro(1))

        @test length(agents) == 80
        @test count(!=(0), owner) == 80
        @test next_id[] == Int32(81)
        @test all(hypot(a.x - 50.0, a.y - 50.0) <= 5.0 for a in agents)
        @test_throws ArgumentError init_agents(p, open_layout(100, 100), Xoshiro(1))
    end

    @testset "6. init_agents :condensation respects non-habitable cells" begin
        habitat = trues(100, 100)
        habitat[1:50, :] .= false
        layout = Layout(100, 100, habitat, Food[], Region[], nothing, 5.0)
        p = ExplorerParams(W = 100, H = 100, init_mode = :condensation, pct_pop = 5.0)

        agents, owner, _ = init_agents(p, layout, Xoshiro(7))

        @test length(agents) == 250
        @test all(habitat[floor(Int, a.x) + 1, floor(Int, a.y) + 1] for a in agents)
        @test all(owner[1:50, :] .== Int32(0))
    end
end
