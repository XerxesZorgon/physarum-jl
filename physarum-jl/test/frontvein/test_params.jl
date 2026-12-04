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
end
