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

    @testset "corner layout" begin
        start = (65.0, 65.0)
        food = (235.0, 235.0)
        by = 150.0

        @test least_time_crossing(start, food, by, 1.0, 1.0) ≈ 150.0 atol = 1e-3
        @test least_time_crossing(start, food, by, 1.0, 0.75) ≈ 172.993 atol = 1e-3
        x_half = least_time_crossing(start, food, by, 1.0, 0.5)
        @test x_half ≈ 195.7525 atol = 1e-3
        @test least_time_crossing(start, food, by, 1.0, 1 / 3) ≈ 209.5034 atol = 1e-3

        @test least_time_crossing(start, food, by, 0.4, 0.4) ≈ 150.0 atol = 1e-9
        @test least_time_crossing(start, food, by, 0.5, 1.0) < 150.0

        sin_below = (x_half - start[1]) / hypot(x_half - start[1], by - start[2])
        sin_above = (food[1] - x_half) / hypot(food[1] - x_half, food[2] - by)
        @test sin_below / sin_above ≈ 2.0 atol = 1e-6

        lay_speed_single = corner_layout(arm_kind = :speed, start_food = false)
        @test length(lay_speed_single.foods) == 1
        rmask = shape_mask(lay_speed_single.regions[1].shape, 300, 300)
        fmask = food_mask(lay_speed_single.foods[1], 300, 300)
        @test all(rmask[fmask])
        inoc_i, inoc_j = floor(Int, lay_speed_single.inoculum[1]) + 1, floor(Int, lay_speed_single.inoculum[2]) + 1
        @test !rmask[inoc_i, inoc_j]
        S, _, _ = factor_maps(lay_speed_single.regions, 300, 300)
        @test all(S[:, 151:300] .== 0.5)
        @test all(S[:, 1:150] .== 1.0)
        @test isempty(corner_layout(arm_kind = :control).regions)

        lay_default = corner_layout()
        @test length(lay_default.foods) == 2
        @test (lay_default.foods[1].cx, lay_default.foods[1].cy) == (65.0, 65.0)
        @test (lay_default.foods[2].cx, lay_default.foods[2].cy) == (235.0, 235.0)

        lay_speed = corner_layout(arm_kind = :speed)
        @test length(lay_speed.foods) == 2
        rmask_def = shape_mask(lay_speed.regions[1].shape, 300, 300)
        fmask1 = food_mask(lay_speed.foods[1], 300, 300)
        fmask2 = food_mask(lay_speed.foods[2], 300, 300)
        @test !any(rmask_def[fmask1])
        @test all(rmask_def[fmask2])

        lay_no_start = corner_layout(start_food = false)
        @test length(lay_no_start.foods) == 1
        @test (lay_no_start.foods[1].cx, lay_no_start.foods[1].cy) == (235.0, 235.0)

        @test_throws ArgumentError corner_layout(start = (65.0, 160.0))
        @test_throws ArgumentError least_time_crossing((65.0, 160.0), food, by, 1.0, 0.5)
        @test_throws ArgumentError least_time_crossing(start, food, by, 1.0, 0.0)

        p = ExplorerParams(init_mode = :inoculum, pop_mode = :adaptive, max_steps = 20)
        m = init_model(p, corner_layout(arm_kind = :both); seed = 1)
        for _ in 1:20
            explorer_step!(m)
        end
        @test m.step == 20
        @test count(!=(0), m.owner) == length(m.agents)
    end
end
