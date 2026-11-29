using Test, CSV, JSON3
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Observe" begin
    @testset "1. boundary_crossing on half-plane and non-half-plane" begin
        W, H = 100, 100
        habitat = trues(W, H)
        trail = zeros(W, H)
        trail[37, :] .= 5.0

        owner = zeros(Int32, W, H)
        owner[37, 50] = Int32(1)
        owner[41, 51] = Int32(2)

        hp = RegionHalfPlane((0.0, 50.0), (0.0, 1.0))
        res = boundary_crossing(trail, owner, habitat, hp)

        @test res.tw_mean == 36.5
        @test res.tw_argmax == 36.5
        @test res.occ_mean == 38.5
        @test res.n_occ == 2

        res_disc = boundary_crossing(trail, owner, habitat, RegionDisc(50.0, 50.0, 10.0))
        @test isnan(res_disc.tw_mean)
        @test isnan(res_disc.tw_argmax)
        @test isnan(res_disc.occ_mean)
        @test res_disc.n_occ == 0
    end

    @testset "2. Connectivity tracking" begin
        layout = open_layout(100, 100; foods = foods_list([(20.0, 50.0), (80.0, 50.0)]))
        p = ExplorerParams(W = 100, H = 100, pct_pop = 0.0)
        m = init_model(p, layout; seed = 1)
        a = ExplorerAgent(1, 20.5, 50.5, 0.0)
        push!(m.agents, a)
        place_agents!(m.owner, m.agents)

        r = Recorder(m)

        m.step = 1
        r(m)

        a.x, a.y = 50.5, 50.5
        place_agents!(m.owner, m.agents)
        m.step = 2
        r(m)

        a.x, a.y = 80.5, 50.5
        place_agents!(m.owner, m.agents)
        m.step = 3
        r(m)

        a.x, a.y = 20.5, 50.5
        place_agents!(m.owner, m.agents)
        m.step = 4
        r(m)

        @test r.connectivity[1, 2] == 1.0
        @test r.connectivity[2, 1] == 1.0
        @test r.connectivity[1, 1] == 0.0
        @test r.connectivity[2, 2] == 0.0
    end

    @testset "3. First contact" begin
        layout = open_layout(100, 100; foods = foods_list([(20.0, 50.0), (80.0, 50.0)]))
        p = ExplorerParams(W = 100, H = 100, pct_pop = 0.0)
        m = init_model(p, layout; seed = 1)
        m.step = 5

        a = ExplorerAgent(1, 80.5, 50.5, 0.0)
        push!(m.agents, a)
        place_agents!(m.owner, m.agents)

        r = Recorder(m)
        r(m)

        @test r.first_contact == [-1, 5]
    end

    @testset "4. write_outputs schema, CSVs, and binary snapshots" begin
        p = ExplorerParams(pct_pop = 5.0, max_steps = 30, snapshot_every = 10)
        layout = nakagaki_layout(W = 60, H = 30, arm_kind = :light, food_radius = 4.0)
        m = init_model(p, layout; seed = 3)
        r = Recorder(m)

        for _ in 1:30
            explorer_step!(m)
            r(m)
        end

        dir = mktempdir()
        write_outputs(r, m, dir; seed = 3)

        expected_files = (
            "summary.json",
            "population.csv",
            "crossings.csv",
            "connectivity.csv",
            "snapshots_trail.bin",
            "snapshots_occ.bin",
        )
        for fname in expected_files
            @test isfile(joinpath(dir, fname))
        end

        summary = JSON3.read(read(joinpath(dir, "summary.json"), String))
        @test summary.seed == 3
        @test summary.steps == 30
        @test summary.snapshot_shape == [60, 30, 3]

        cr = CSV.File(joinpath(dir, "crossings.csv"))
        @test length(cr) == 3
        @test cr.names == [:step, :region, :tw_mean, :tw_argmax, :occ_mean, :n_occ]

        @test filesize(joinpath(dir, "snapshots_trail.bin")) == 4 * 60 * 30 * 3
        @test filesize(joinpath(dir, "snapshots_occ.bin")) == 60 * 30 * 3
    end

    @testset "5. Recorder as observer in run_explorer" begin
        p = ExplorerParams(pct_pop = 5.0, max_steps = 30, snapshot_every = 10)
        layout = nakagaki_layout(W = 60, H = 30, arm_kind = :light, food_radius = 4.0)
        r2 = Recorder(init_model(p, layout; seed = 3))

        run_explorer(p, layout; seed = 3, observer = r2)

        @test length(r2.population) == 30
    end

    @testset "path_angles" begin
        function bent_trail(xs_cross::Float64)
            tr = zeros(300, 300)
            for j in 1:300
                y = j - 0.5
                (65.0 <= y <= 235.0) || continue
                x_path = y < 150.0 ?
                    65.0 + (xs_cross - 65.0) * (y - 65.0) / (150.0 - 65.0) :
                    xs_cross + (235.0 - xs_cross) * (y - 150.0) / (235.0 - 150.0)
                for i in 1:300
                    if abs((i - 0.5) - x_path) <= 1.5
                        tr[i, j] = 1.0
                    end
                end
            end
            return tr
        end

        # 1. Straight 45° line
        tr1 = zeros(300, 300)
        for j in 1:300, i in 1:300
            abs(i - j) <= 1 && (tr1[i, j] = 1.0)
        end
        res1 = path_angles(tr1, 150.0)
        @test res1.ok == true
        @test res1.θ_below ≈ π / 4 atol = 0.02
        @test res1.θ_above ≈ π / 4 atol = 0.02
        @test res1.x_cross ≈ 150.0 atol = 1.0

        # 2. Bent least-time path for s = 0.5
        xs_half = least_time_crossing((65.0, 65.0), (235.0, 235.0), 150.0, 1.0, 0.5)
        res2 = path_angles(bent_trail(xs_half), 150.0)
        @test res2.ok == true
        @test sin(res2.θ_below) / sin(res2.θ_above) ≈ 2.0 atol = 0.1
        @test res2.x_cross ≈ xs_half atol = 2.0

        # 3. Same construction with v_above = 1 (straight line)
        xs_one = least_time_crossing((65.0, 65.0), (235.0, 235.0), 150.0, 1.0, 1.0)
        res3 = path_angles(bent_trail(xs_one), 150.0)
        @test res3.ok == true
        @test sin(res3.θ_below) / sin(res3.θ_above) ≈ 1.0 atol = 0.05

        # 4. Empty trail
        res4 = path_angles(zeros(300, 300), 150.0)
        @test res4.ok == false
        @test isnan(res4.θ_below)
        @test isnan(res4.θ_above)
        @test isnan(res4.x_cross)

        # 5. Only one side populated
        tr5 = copy(tr1)
        for j in 1:300
            (j - 0.5) > 150.0 && (tr5[:, j] .= 0.0)
        end
        res5 = path_angles(tr5, 150.0)
        @test res5.ok == false

        # 6a. No crossing: inoculum blob below + food halo above
        tr6a = zeros(300, 300)
        for j in 1:300, i in 1:300
            x, y = i - 0.5, j - 0.5
            if hypot(x - 65.0, y - 65.0) <= 40.0
                tr6a[i, j] = 1.0
            end
            d_food = hypot(x - 235.0, y - 235.0)
            if d_food <= 60.0
                tr6a[i, j] = max(tr6a[i, j], 0.5 * exp(-d_food / 20.0))
            end
        end
        res6a = path_angles(tr6a, 150.0)
        @test res6a.ok == false
        @test occursin("boundary", res6a.reason)
        @test isnan(res6a.θ_below) && isnan(res6a.θ_above) && isnan(res6a.x_cross)

        # 6b. Bent path (s = 0.5) plus faint food halo
        tr6b = bent_trail(xs_half)
        for j in 1:300, i in 1:300
            d_food = hypot((i - 0.5) - 235.0, (j - 0.5) - 235.0)
            if d_food <= 60.0
                tr6b[i, j] += 0.01 * exp(-d_food / 20.0)
            end
        end
        res6b = path_angles(tr6b, 150.0; exclude = [((65.0, 65.0), 20.0), ((235.0, 235.0), 20.0)])
        @test res6b.ok == true
        @test sin(res6b.θ_below) / sin(res6b.θ_above) ≈ 2.0 atol = 0.1
        @test isempty(res6b.reason)

        # 6c. Wide blob at y = 110 rejected by max_width
        tr6c = bent_trail(xs_half)
        j0_blob = round(Int, 110.0 + 0.5)
        for j in (j0_blob - 1):(j0_blob + 1)
            y = j - 0.5
            x_path = 65.0 + (xs_half - 65.0) * (y - 65.0) / (150.0 - 65.0)
            for i in 1:300
                if abs((i - 0.5) - x_path) <= 20.0
                    tr6c[i, j] = 1.0
                end
            end
        end
        res6c = path_angles(tr6c, 150.0)
        @test res6c.n_levels_below == 2
        @test res6c.ok == true

        # 6d. Near-normal vertical line rejected
        tr6d = zeros(300, 300)
        for j in 1:300
            y = j - 0.5
            (65.0 <= y <= 235.0) || continue
            for i in 149:151
                tr6d[i, j] = 1.0
            end
        end
        res6d = path_angles(tr6d, 150.0)
        @test res6d.ok == false
        @test occursin("near-normal", res6d.reason)
        @test isnan(res6d.θ_below) && isnan(res6d.θ_above) && isnan(res6d.x_cross)
    end
end
