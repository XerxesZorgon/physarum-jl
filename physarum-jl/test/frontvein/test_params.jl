using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

@testset "FrontVeinParams" begin
    @testset "Defaults" begin
        p = FrontVeinParams()
        @test p.W == 300
        @test p.H == 300
        @test p.n_nodes == 10000
        @test p.seed == 1
        @test p.μ == 1.3
        @test p.D0 == 0.1
        @test p.r == 0.15
        @test p.a_d == 0.01
        @test p.dt == 0.1
        @test p.Q0 == 1.0
        @test p.fill == 308.0
        @test p.mode == :flux
        @test p.smooth == 0.0
        @test p.tmax == 300.0
        @test p.stop == :wall
        @test p.far_point == (235, 235)
        @test p.stall_window == 20.0
        @test p.A == 0.0
    end

    @testset "Keyword copy constructor" begin
        p = FrontVeinParams()
        p2 = FrontVeinParams(p; μ = 1.5)
        @test p2.μ == 1.5
        for f in fieldnames(FrontVeinParams)
            f == :μ && continue
            @test getfield(p2, f) == getfield(p, f)
        end
        @test_throws ArgumentError FrontVeinParams(p; W = 0)
    end

    @testset "Valid boundary and symbol values" begin
        @test FrontVeinParams(D0 = 0.0) isa FrontVeinParams
        @test FrontVeinParams(smooth = 0.0) isa FrontVeinParams
        @test FrontVeinParams(mode = :flux) isa FrontVeinParams
        @test FrontVeinParams(mode = :uniform) isa FrontVeinParams
        @test FrontVeinParams(stop = :wall) isa FrontVeinParams
        @test FrontVeinParams(stop = :far) isa FrontVeinParams
        @test FrontVeinParams(stop = :tmax) isa FrontVeinParams
    end

    @testset "Validation errors" begin
        @test_throws ArgumentError FrontVeinParams(W = 0)
        @test_throws ArgumentError FrontVeinParams(W = -1)
        @test_throws ArgumentError FrontVeinParams(H = 0)
        @test_throws ArgumentError FrontVeinParams(H = -1)
        @test_throws ArgumentError FrontVeinParams(n_nodes = 0)
        @test_throws ArgumentError FrontVeinParams(n_nodes = -10)
        @test_throws ArgumentError FrontVeinParams(μ = 0.0)
        @test_throws ArgumentError FrontVeinParams(μ = -0.5)
        @test_throws ArgumentError FrontVeinParams(D0 = -0.01)
        @test_throws ArgumentError FrontVeinParams(r = 0.0)
        @test_throws ArgumentError FrontVeinParams(r = -0.1)
        @test_throws ArgumentError FrontVeinParams(dt = 0.0)
        @test_throws ArgumentError FrontVeinParams(dt = -0.1)
        @test_throws ArgumentError FrontVeinParams(Q0 = 0.0)
        @test_throws ArgumentError FrontVeinParams(Q0 = -1.0)
        @test_throws ArgumentError FrontVeinParams(fill = 0.0)
        @test_throws ArgumentError FrontVeinParams(fill = -1.0)
        @test_throws ArgumentError FrontVeinParams(mode = :invalid)
        @test_throws ArgumentError FrontVeinParams(smooth = -0.1)
        @test_throws ArgumentError FrontVeinParams(tmax = 0.0)
        @test_throws ArgumentError FrontVeinParams(tmax = -1.0)
        @test_throws ArgumentError FrontVeinParams(stop = :invalid)
        @test_throws ArgumentError FrontVeinParams(stall_window = 0.0)
        @test_throws ArgumentError FrontVeinParams(stall_window = -1.0)

        for bad_A in (0.1, -0.1)
            err = try
                FrontVeinParams(A = bad_A)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("oscillation not implemented", err.msg)
        end
    end

    @testset "Spatial fill field and fill_at accessor" begin
        # Scalar default and integer conversion
        p_def = FrontVeinParams()
        @test p_def.fill === 308.0
        @test FrontVein.fill_at(p_def, 1, 1) === 308.0
        @test FrontVein.fill_at(p_def, 150, 150) === 308.0
        p_int = FrontVeinParams(fill = 154)
        @test p_int.fill === 154.0
        @test FrontVein.fill_at(p_int, 5, 7) === 154.0

        # Valid W x H field accepted and indexed by (i, j)
        W, H = 10, 8
        field = fill(308.0, W, H)
        field[6:10, :] .= 154.0
        p_field = FrontVeinParams(W = W, H = H, fill = field)
        @test p_field.fill isa Matrix{Float64}
        @test size(p_field.fill) == (W, H)
        @test FrontVein.fill_at(p_field, 1, 1) == 308.0
        @test FrontVein.fill_at(p_field, 5, 8) == 308.0
        @test FrontVein.fill_at(p_field, 6, 1) == 154.0
        @test FrontVein.fill_at(p_field, 10, 8) == 154.0

        # Keyword copy constructor preserves field
        p_copy = FrontVeinParams(p_field; r = 0.075)
        @test p_copy.r == 0.075
        @test FrontVein.fill_at(p_copy, 6, 4) == 154.0

        # Invalid scalar fill (NaN / Inf)
        @test_throws ArgumentError FrontVeinParams(fill = NaN)
        @test_throws ArgumentError FrontVeinParams(fill = Inf)

        # Wrong-size fields throw ArgumentError
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = fill(308.0, W - 1, H))
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = fill(308.0, W, H + 1))

        # Negative, zero, NaN, and Inf entries throw ArgumentError
        f_neg = copy(field); f_neg[3, 4] = -1.0
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = f_neg)

        f_zero = copy(field); f_zero[7, 2] = 0.0
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = f_zero)

        f_nan = copy(field); f_nan[2, 2] = NaN
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = f_nan)

        f_inf = copy(field); f_inf[8, 6] = Inf
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, fill = f_inf)
    end

    @testset "Spatial vein decay r field and r_at accessor" begin
        # Scalar default and integer conversion
        p_def = FrontVeinParams()
        @test p_def.r === 0.15
        @test r_at(p_def, 1, 1) === 0.15
        @test r_at(p_def, 150, 150) === 0.15
        p_int = FrontVeinParams(r = 1)
        @test p_int.r === 1.0
        @test r_at(p_int, 5, 7) === 1.0

        # Valid W x H field accepted and indexed by (i, j)
        W, H = 10, 8
        r_field = fill(0.15, W, H)
        r_field[:, 5:8] .= 0.30
        p_rf = FrontVeinParams(W = W, H = H, r = r_field)
        @test p_rf.r isa Matrix{Float64}
        @test size(p_rf.r) == (W, H)
        @test r_at(p_rf, 1, 1) == 0.15
        @test r_at(p_rf, 10, 4) == 0.15
        @test r_at(p_rf, 1, 5) == 0.30
        @test r_at(p_rf, 10, 8) == 0.30

        # Keyword copy constructor preserves r field
        p_copy = FrontVeinParams(p_rf; μ = 1.4)
        @test p_copy.μ == 1.4
        @test r_at(p_copy, 4, 6) == 0.30

        # Invalid scalar r (NaN / Inf)
        @test_throws ArgumentError FrontVeinParams(r = NaN)
        @test_throws ArgumentError FrontVeinParams(r = Inf)

        # Wrong-size fields throw ArgumentError
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = fill(0.15, W - 1, H))
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = fill(0.15, W, H + 1))

        # Zero, negative, NaN, and Inf entries throw ArgumentError
        r_zero = copy(r_field); r_zero[3, 4] = 0.0
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = r_zero)

        r_neg = copy(r_field); r_neg[7, 2] = -0.1
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = r_neg)

        r_nan = copy(r_field); r_nan[2, 2] = NaN
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = r_nan)

        r_inf = copy(r_field); r_inf[8, 6] = Inf
        @test_throws ArgumentError FrontVeinParams(W = W, H = H, r = r_inf)
    end
end
