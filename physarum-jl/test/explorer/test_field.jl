using Test, Random
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Field" begin
    @testset "1. Mass conservation on zero-border field" begin
        W, H = 50, 50
        habitat = trues(W, H)
        trail = zeros(W, H)
        rng = Xoshiro(42)
        # Random positive values strictly inside cells [3:48, 3:48]
        trail[3:48, 3:48] .= rand(rng, 46, 46) .+ 0.1
        buf = zeros(W, H)

        before_sum = sum(trail)
        mean_filter!(trail, buf, habitat)
        after_sum = sum(trail)

        @test abs(after_sum - before_sum) < 1e-12 * before_sum
    end

    @testset "2. Matches the original mean filter on all-true habitat" begin
        # Reference implementation from src/Step.jl
        function ref_mean_filter!(chemo::Matrix{Float64}, buf::Matrix{Float64})
            copy!(buf, chemo)
            rows, cols = size(chemo)
            @inbounds for j in 1:cols, i in 1:rows
                s, n = 0.0, 0
                for dj in -1:1, di in -1:1
                    ni, nj = i + di, j + dj
                    if 1 <= ni <= rows && 1 <= nj <= cols
                        s += buf[ni, nj]
                        n += 1
                    end
                end
                chemo[i, j] = s / n
            end
        end

        W, H = 50, 50
        rng = Xoshiro(123)
        initial_data = rand(rng, W, H)

        trail_new = copy(initial_data)
        buf_new   = zeros(W, H)
        habitat   = trues(W, H)
        mean_filter!(trail_new, buf_new, habitat)

        trail_ref = copy(initial_data)
        buf_ref   = zeros(W, H)
        ref_mean_filter!(trail_ref, buf_ref)

        @test trail_new == trail_ref
    end

    @testset "3. Walls and non-habitable cells (5x5 example)" begin
        W, H = 5, 5
        habitat = trues(W, H)
        # Column 3 is false (wall)
        habitat[3, :] .= false

        # Initial field with distinct values
        trail = reshape(Float64.(1:25), 5, 5)
        buf = zeros(5, 5)
        initial_copy = copy(trail)

        mean_filter!(trail, buf, habitat)

        # Wall column must be 0.0
        @test all(trail[3, :] .== 0.0)

        # For cell (2, 3), neighbours in 3x3 window are i in 1:3, j in 2:4.
        # Since column 3 is non-habitable, habitable neighbours are i in 1:2, j in 2:4 (6 cells).
        expected_2_3 = sum(initial_copy[1:2, 2:4]) / 6.0
        @test trail[2, 3] ≈ expected_2_3

        # For cell (4, 3), habitable neighbours are i in 4:5, j in 2:4 (6 cells).
        expected_4_3 = sum(initial_copy[4:5, 2:4]) / 6.0
        @test trail[4, 3] ≈ expected_4_3
    end

    @testset "4. Decay" begin
        W, H = 20, 20
        Λ = fill(1.0, W, H)
        # rows j > H/2 (top half in grid coordinates) have Λ = 2.0
        Λ[:, 11:20] .= 2.0
        decayT = 0.1
        trail = fill(10.0, W, H)

        decay!(trail, Λ, decayT)

        # Bottom half (j <= 10): 10.0 * (1 - 1.0 * 0.1) = 9.0
        @test all(trail[:, 1:10] .== 9.0)
        # Top half (j > 10): 10.0 * (1 - 2.0 * 0.1) = 8.0
        @test all(trail[:, 11:20] .== 8.0)

        # Loss check against formula
        expected_loss = Λ .* decayT .* 10.0
        actual_loss = 10.0 .- trail
        @test maximum(abs.(actual_loss .- expected_loss)) < 1e-12
    end

    @testset "5. Decay clamp" begin
        W, H = 10, 10
        Λ = fill(20.0, W, H)
        decayT = 0.1
        trail = fill(10.0, W, H)

        decay!(trail, Λ, decayT)

        @test all(trail .== 0.0)
    end

    @testset "6. Projection" begin
        W, H = 50, 50
        trail = zeros(W, H)
        food = Food(25.0, 25.0, 3.0, 100.0)
        wProj = 0.05
        fmask = food_mask(food, W, H)

        # 5-argument method
        project_foods!(trail, [food], wProj, W, H)

        @test all(trail[fmask] .== 5.0)
        @test all(trail[.!fmask] .== 0.0)

        # Precomputed cells method equivalence
        cells = food_cells([food], W, H)
        trail_precomp = zeros(W, H)
        project_foods!(trail_precomp, [food], cells, wProj)

        @test trail_precomp == trail
    end
end
