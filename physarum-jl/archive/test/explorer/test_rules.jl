using Test, Random
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Rules" begin
    @testset "place_agents! validation" begin
        owner = zeros(Int32, 10, 10)
        @test_throws ArgumentError place_agents!(owner, [ExplorerAgent(1, -0.1, 5.0, 0.0)])
        @test_throws ArgumentError place_agents!(owner, [ExplorerAgent(1, 10.0, 5.0, 0.0)])
        @test_throws ArgumentError place_agents!(owner, [
            ExplorerAgent(1, 2.2, 3.3, 0.0),
            ExplorerAgent(2, 2.8, 3.7, 0.0),
        ])
    end

    @testset "(a) Fig. 3 sensory table branches" begin
        W, H = 41, 41
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, SO = 9.0, SA_deg = 45.0, RA_deg = 45.0, pCD = 0.0)
        RA = deg2rad(p.RA_deg)

        function run_case(f_val, fl_val, fr_val)
            trail = zeros(W, H)
            trail[30, 21] = f_val
            trail[27, 27] = fl_val
            trail[27, 15] = fr_val
            a = ExplorerAgent(1, 20.5, 20.5, 0.0)
            sensory_pass!([a], trail, habitat, nothing, p, Xoshiro(1))
            return a.θ
        end

        @test run_case(3.0, 1.0, 1.0) == 0.0
        @test abs(run_case(1.0, 3.0, 3.0)) ≈ RA
        @test run_case(2.0, 1.0, 3.0) ≈ -RA
        @test run_case(2.0, 3.0, 1.0) ≈ RA
        @test run_case(2.0, 2.0, 2.0) == 0.0
    end

    @testset "(b) 500 agents, 1000 iterations occupancy invariant" begin
        W, H = 100, 100
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H)
        rng = Xoshiro(42)

        cells = CartesianIndices((W, H))
        chosen = shuffle(rng, 1:(W * H))[1:500]
        agents = [
            ExplorerAgent(k, cells[idx][1] - 0.5, cells[idx][2] - 0.5, 2π * rand(rng))
            for (k, idx) in enumerate(chosen)
        ]

        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        trail = zeros(W, H)

        ok_count = true
        ok_owner = true
        for _ in 1:1000
            motor_pass!(agents, owner, trail, habitat, nothing, p, rng)
            sensory_pass!(agents, trail, habitat, nothing, p, rng)
            trail .*= 0.9
            ok_count &= count(!=(0), owner) == 500
            ok_owner &= all(owner[floor(Int, a.x) + 1, floor(Int, a.y) + 1] == a.id for a in agents)
        end

        @test ok_count
        @test ok_owner
    end

    @testset "(c) Blocked by wall and by occupied cell" begin
        W, H = 10, 10
        habitat = trues(W, H)
        habitat[2, 2] = false
        p = ExplorerParams(W = W, H = H)

        b = ExplorerAgent(1, 2.5, 1.5, π, true)
        a = ExplorerAgent(2, 3.5, 1.5, π, true)
        agents = [b, a]

        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        trail = zeros(W, H)

        motor_pass!(agents, owner, trail, habitat, nothing, p, Xoshiro(7))

        @test b.moved == false
        @test a.moved == false
        @test b.θ != π
        @test a.θ != π
        @test all(trail .== 0.0)
    end

    @testset "(d) S ≡ 1 matches S === nothing including RNG state" begin
        W, H = 30, 30
        habitat = trues(W, H)
        habitat[15, 10:20] .= false
        p = ExplorerParams(W = W, H = H)

        setup_rng = Xoshiro(99)
        valid_cells = findall(habitat)
        chosen = shuffle(setup_rng, valid_cells)[1:100]
        agents1 = [
            ExplorerAgent(k, idx[1] - 0.5, idx[2] - 0.5, 2π * rand(setup_rng))
            for (k, idx) in enumerate(chosen)
        ]
        agents2 = [ExplorerAgent(a.id, a.x, a.y, a.θ, a.moved) for a in agents1]

        owner1 = zeros(Int32, W, H)
        owner2 = zeros(Int32, W, H)
        place_agents!(owner1, agents1)
        place_agents!(owner2, agents2)

        trail1 = zeros(W, H)
        trail2 = zeros(W, H)

        rng1 = Xoshiro(1234)
        rng2 = copy(rng1)

        motor_pass!(agents1, owner1, trail1, habitat, ones(W, H), p, rng1)
        motor_pass!(agents2, owner2, trail2, habitat, nothing, p, rng2)

        @test all(
            a1.x == a2.x && a1.y == a2.y && a1.θ == a2.θ && a1.moved == a2.moved
            for (a1, a2) in zip(agents1, agents2)
        )
        @test trail1 == trail2
        @test owner1 == owner2
        @test rng1 == rng2
    end

    @testset "(e) Own-cell move counts as success (ADR-008)" begin
        W, H = 20, 20
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, SS = 1.0)

        a = ExplorerAgent(1, 5.05, 5.05, π / 4)
        agents = [a]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        trail = zeros(W, H)

        motor_pass!(agents, owner, trail, habitat, nothing, p, Xoshiro(1))

        @test a.moved == true
        @test trail[6, 6] == p.depT
        @test owner[6, 6] == a.id
    end

    @testset "(f) Per-sensor light weighting (Wt = 0.2 on F)" begin
        W, H = 41, 41
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, SO = 9.0, SA_deg = 45.0, RA_deg = 45.0, pCD = 0.0)
        RA = deg2rad(p.RA_deg)

        trail = zeros(W, H)
        trail[30, 21] = 10.0
        trail[27, 27] = 10.0
        trail[27, 15] = 10.0

        Wt = ones(W, H)
        Wt[30, 21] = 0.2

        a = ExplorerAgent(1, 20.5, 20.5, 0.0)
        sensory_pass!([a], trail, habitat, Wt, p, Xoshiro(1))

        @test abs(a.θ) ≈ RA
    end

    @testset "(g) Probabilistic speed S ≡ 0.5 move fraction" begin
        W, H = 200, 200
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H)
        S = fill(0.5, W, H)

        a = ExplorerAgent(1, 100.5, 100.5, 0.3)
        agents = [a]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        trail = zeros(W, H)
        rng = Xoshiro(2026)

        n_steps = 10_000
        n_moved = 0
        for _ in 1:n_steps
            motor_pass!(agents, owner, trail, habitat, S, p, rng)
            n_moved += a.moved
            if a.x < 10.0 || a.x > W - 10.0 || a.y < 10.0 || a.y > H - 10.0
                owner[floor(Int, a.x) + 1, floor(Int, a.y) + 1] = Int32(0)
                a.x = 100.5
                a.y = 100.5
                owner[101, 101] = a.id
            end
        end

        frac = n_moved / n_steps
        @test 0.47 <= frac <= 0.53
    end

    @testset "(h) Negative repellent sensor weight preserved after sMin threshold" begin
        W, H = 41, 41
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, SO = 9.0, SA_deg = 45.0, RA_deg = 45.0, pCD = 0.0)
        RA = deg2rad(p.RA_deg)

        trail = zeros(W, H)
        trail[27, 27] = 10.0

        Wt = ones(W, H)
        Wt[27, 27] = -0.2

        a = ExplorerAgent(1, 20.5, 20.5, 0.0)
        sensory_pass!([a], trail, habitat, Wt, p, Xoshiro(1))

        @test a.θ ≈ -RA
    end
end
