using Test
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "ExplorerParams" begin
    @testset "Defaults (Jones 2010 Table 1)" begin
        p = ExplorerParams()
        @test p.W == 200
        @test p.H == 200
        @test p.pct_pop == 5.0
        @test p.decayT == 0.1
        @test p.wProj == 0.05
        @test p.SA_deg == 22.5
        @test p.RA_deg == 45.0
        @test p.SO == 9.0
        @test p.SW == 1
        @test p.SS == 1.0
        @test p.depT == 5.0
        @test p.pCD == 0.0
        @test p.sMin == 0.0
        @test p.init_mode == :condensation
        @test p.pop_mode == :fixed
        @test p.p_remove == 0.00025
        @test p.pop_every == 3
        @test p.grow_window == 9
        @test p.grow_min == 1
        @test p.grow_max == 10
        @test p.shrink_window == 5
        @test p.shrink_max == 20
        @test p.deposit_speed_exponent == 0.0
        @test p.max_steps == 5000
        @test p.snapshot_every == 50
        @test p.node_radius == 11.0
        @test p.node_inc == 1.0
        @test p.field_boundary == :zeroflux
    end

    @testset "Copy-with-overrides constructor" begin
        p = ExplorerParams()
        p2 = ExplorerParams(p; SA_deg = 30.0, W = 100)
        @test p2.SA_deg == 30.0
        @test p2.W == 100
        @test p2.H == p.H
        @test p2.decayT == p.decayT
    end

    @testset "Presets" begin
        default_p = ExplorerParams()
        fields = fieldnames(ExplorerParams)

        # :jones_default
        jd = explorer_preset(:jones_default)
        for f in fields
            @test getfield(jd, f) == getfield(default_p, f)
        end

        # :minimising (SA_deg = 45.0)
        m = explorer_preset(:minimising)
        @test m.SA_deg == 45.0
        for f in fields
            f == :SA_deg && continue
            @test getfield(m, f) == getfield(default_p, f)
        end

        # :steiner_fig19 (SA_deg = 45.0, pct_pop = 2.0, wProj = 0.01)
        s = explorer_preset(:steiner_fig19)
        @test s.SA_deg == 45.0
        @test s.pct_pop == 2.0
        @test s.wProj == 0.01
        for f in fields
            f in (:SA_deg, :pct_pop, :wProj) && continue
            @test getfield(s, f) == getfield(default_p, f)
        end

        # Unknown preset
        @test_throws ArgumentError explorer_preset(:invalid_preset)
    end

    @testset "Validation" begin
        @test_throws ArgumentError ExplorerParams(init_mode = :invalid_init)
        @test_throws ArgumentError ExplorerParams(pop_mode = :invalid_pop)
        @test ExplorerParams(init_mode = :condensation) isa ExplorerParams
        @test ExplorerParams(init_mode = :shrinkage) isa ExplorerParams
        @test ExplorerParams(init_mode = :inoculum) isa ExplorerParams
        @test ExplorerParams(pop_mode = :fixed) isa ExplorerParams
        @test ExplorerParams(pop_mode = :shrinkage) isa ExplorerParams
        @test ExplorerParams(pop_mode = :adaptive) isa ExplorerParams
        @test ExplorerParams(field_boundary = :zeroflux) isa ExplorerParams
        @test ExplorerParams(field_boundary = :absorbing) isa ExplorerParams
        @test_throws ArgumentError ExplorerParams(field_boundary = :foo)
    end
end
