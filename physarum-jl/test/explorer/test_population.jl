using Test, Random
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Population" begin
    @testset "1. Isolated agent grows" begin
        W, H = 100, 100
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, pop_mode = :adaptive)
        agents = [ExplorerAgent(1, 50.5, 50.5, 0.0, true)]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(2))

        population_step!(agents, owner, habitat, p, Xoshiro(1), 3, next_id)

        @test length(agents) == 2
        daughter = agents[2]
        @test daughter.id == Int32(2)
        pi, pj = floor(Int, agents[1].x) + 1, floor(Int, agents[1].y) + 1
        di, dj = floor(Int, daughter.x) + 1, floor(Int, daughter.y) + 1
        @test abs(di - pi) <= 1 && abs(dj - pj) <= 1
        @test (di, dj) != (pi, pj)
        @test owner[di, dj] == Int32(2)
        @test next_id[] == Int32(3)
    end

    @testset "2. Unmoved isolated agent does not grow" begin
        W, H = 100, 100
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, pop_mode = :adaptive)
        agents = [ExplorerAgent(1, 50.5, 50.5, 0.0, false)]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(2))

        population_step!(agents, owner, habitat, p, Xoshiro(1), 3, next_id)

        @test length(agents) == 1
        @test next_id[] == Int32(2)
    end

    @testset "3. Crowding removal in 5x5 window" begin
        W, H = 100, 100
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, pop_mode = :adaptive)

        # Place centre agent (id 1) at cell (50, 50), plus 21 others in 48:52 × 48:52
        coords = [(50, 50)]
        for j in 48:52, i in 48:52
            (i == 50 && j == 50) && continue
            push!(coords, (i, j))
            length(coords) == 22 && break
        end
        agents = [ExplorerAgent(k, c[1] - 0.5, c[2] - 0.5, 0.0, false) for (k, c) in enumerate(coords)]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(23))

        population_step!(agents, owner, habitat, p, Xoshiro(1), 3, next_id)

        @test !any(a -> a.id == Int32(1), agents)
        @test owner[50, 50] == Int32(0)
    end

    @testset "4. Shrinkage with p_remove = 1.0 empties population" begin
        W, H = 50, 50
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, pop_mode = :shrinkage, p_remove = 1.0)
        rng = Xoshiro(7)

        cells = CartesianIndices((W, H))
        chosen = shuffle(rng, 1:(W * H))[1:100]
        agents = [
            ExplorerAgent(k, cells[idx][1] - 0.5, cells[idx][2] - 0.5, 2π * rand(rng), true)
            for (k, idx) in enumerate(chosen)
        ]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(101))

        population_step!(agents, owner, habitat, p, rng, 1, next_id)

        @test isempty(agents)
        @test count(!=(0), owner) == 0
    end

    @testset "5. Off-steps and :fixed leave state and RNG unchanged" begin
        W, H = 40, 40
        habitat = trues(W, H)

        # :adaptive at step = 4 (pop_every = 3)
        p_adapt = ExplorerParams(W = W, H = H, pop_mode = :adaptive, pop_every = 3)
        agents_a = [ExplorerAgent(1, 20.5, 20.5, 0.0, true)]
        owner_a = zeros(Int32, W, H)
        place_agents!(owner_a, agents_a)
        owner_a_before = copy(owner_a)
        rng_a = Xoshiro(123)
        rng_a_before = copy(rng_a)
        next_id_a = Ref(Int32(2))

        population_step!(agents_a, owner_a, habitat, p_adapt, rng_a, 4, next_id_a)

        @test length(agents_a) == 1
        @test owner_a == owner_a_before
        @test next_id_a[] == Int32(2)
        @test rng_a == rng_a_before

        # :fixed at any step (including multiples of pop_every)
        p_fixed = ExplorerParams(W = W, H = H, pop_mode = :fixed)
        agents_f = [ExplorerAgent(1, 20.5, 20.5, 0.0, true)]
        owner_f = zeros(Int32, W, H)
        place_agents!(owner_f, agents_f)
        owner_f_before = copy(owner_f)
        rng_f = Xoshiro(456)
        rng_f_before = copy(rng_f)
        next_id_f = Ref(Int32(2))

        population_step!(agents_f, owner_f, habitat, p_fixed, rng_f, 3, next_id_f)

        @test length(agents_f) == 1
        @test owner_f == owner_f_before
        @test next_id_f[] == Int32(2)
        @test rng_f == rng_f_before
    end

    @testset "6. Consistency over 300 adaptive steps" begin
        W, H = 60, 60
        habitat = trues(W, H)
        p = ExplorerParams(W = W, H = H, pop_mode = :adaptive)
        rng = Xoshiro(2026)

        cells = CartesianIndices((W, H))
        chosen = shuffle(rng, 1:(W * H))[1:300]
        agents = [
            ExplorerAgent(k, cells[idx][1] - 0.5, cells[idx][2] - 0.5, 2π * rand(rng), rand(rng, Bool))
            for (k, idx) in enumerate(chosen)
        ]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(301))

        ok_count = true
        ok_owner = true
        ok_unique = true

        for step in 1:300
            for a in agents
                a.moved = rand(rng, Bool)
            end
            population_step!(agents, owner, habitat, p, rng, step, next_id)
            ok_count &= count(!=(0), owner) == length(agents)
            ok_owner &= all(owner[floor(Int, a.x) + 1, floor(Int, a.y) + 1] == a.id for a in agents)
            ok_unique &= allunique(a.id for a in agents)
        end

        @test ok_count
        @test ok_owner
        @test ok_unique
    end

    @testset "7. Walls block birth when all 8 neighbours are non-habitable" begin
        W, H = 30, 30
        habitat = trues(W, H)
        # Agent at (15.5, 15.5) -> cell (16, 16)
        habitat[15:17, 15:17] .= false
        habitat[16, 16] = true

        p = ExplorerParams(W = W, H = H, pop_mode = :adaptive)
        agents = [ExplorerAgent(1, 15.5, 15.5, 0.0, true)]
        owner = zeros(Int32, W, H)
        place_agents!(owner, agents)
        next_id = Ref(Int32(2))

        population_step!(agents, owner, habitat, p, Xoshiro(1), 3, next_id)

        @test length(agents) == 1
        @test next_id[] == Int32(2)
    end
end
