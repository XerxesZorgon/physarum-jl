using Test, Random, CSV, JSON3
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
end
