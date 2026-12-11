using Test
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

@testset "Explorer Model Loop" begin
    @testset "1. Determinism (500 steps)" begin
        p = ExplorerParams(pct_pop = 5.0, max_steps = 500)
        layout = open_layout(100, 100; foods = foods_polygon(2, 30.0, (50.0, 50.0)))

        m1 = run_explorer(p, layout; seed = 11)
        m2 = run_explorer(p, layout; seed = 11)

        @test m1.trail == m2.trail
        @test length(m1.agents) == length(m2.agents)
        @test all(
            (a1.id, a1.x, a1.y, a1.θ, a1.moved) == (a2.id, a2.x, a2.y, a2.θ, a2.moved)
            for (a1, a2) in zip(m1.agents, m2.agents)
        )
    end

    @testset "2. Neutral region equals no regions" begin
        p = ExplorerParams(pct_pop = 5.0, max_steps = 500)
        foods = foods_polygon(2, 30.0, (50.0, 50.0))
        layout_a = open_layout(100, 100; foods = foods)
        layout_b = open_layout(
            100, 100;
            foods = foods,
            regions = [Region(RegionHalfPlane((0.0, 50.0), (0.0, 1.0)), 1.0, 1.0, 1.0)],
        )

        m_a = run_explorer(p, layout_a; seed = 11)
        m_b = run_explorer(p, layout_b; seed = 11)

        @test m_a.trail == m_b.trail
        @test length(m_a.agents) == length(m_b.agents)
        @test all(
            (a1.id, a1.x, a1.y, a1.θ, a1.moved) == (a2.id, a2.x, a2.y, a2.θ, a2.moved)
            for (a1, a2) in zip(m_a.agents, m_b.agents)
        )
    end

    @testset "3. Smoke runs across modes and Nakagaki arms" begin
        p_cond = ExplorerParams(init_mode = :condensation, pop_mode = :fixed, pct_pop = 5.0, max_steps = 100)
        l_cond = open_layout(100, 100; foods = foods_polygon(2, 30.0, (50.0, 50.0)))
        m_cond = run_explorer(p_cond, l_cond; seed = 1)
        @test m_cond.step == 100
        @test count(!=(0), m_cond.owner) == length(m_cond.agents)

        p_shr = ExplorerParams(init_mode = :shrinkage, pop_mode = :shrinkage, pct_pop = 50.0, max_steps = 100)
        l_shr = open_layout(100, 100; foods = foods_polygon(2, 30.0, (50.0, 50.0)))
        m_shr = run_explorer(p_shr, l_shr; seed = 2)
        @test m_shr.step == 100
        @test count(!=(0), m_shr.owner) == length(m_shr.agents)

        p_inoc = ExplorerParams(init_mode = :inoculum, pop_mode = :adaptive, max_steps = 100)
        l_inoc = open_layout(100, 100; inoculum = (50.0, 50.0), foods = foods_polygon(3, 30.0, (50.0, 50.0)))
        m_inoc = run_explorer(p_inoc, l_inoc; seed = 3)
        @test m_inoc.step == 100
        @test count(!=(0), m_inoc.owner) == length(m_inoc.agents)

        p_nak = ExplorerParams(init_mode = :shrinkage, pop_mode = :shrinkage, pct_pop = 50.0, max_steps = 100)
        for a in (:control, :speed, :light, :both, :decay)
            l_nak = nakagaki_layout(arm_kind = a)
            m_nak = run_explorer(p_nak, l_nak; seed = 4)
            @test m_nak.step == 100
            @test count(!=(0), m_nak.owner) == length(m_nak.agents)
        end
    end

    @testset "4. Observer hook" begin
        steps = Int[]
        p = ExplorerParams(pct_pop = 2.0, max_steps = 25)
        layout = open_layout(50, 50)

        run_explorer(p, layout; seed = 5, observer = m -> push!(steps, m.step))

        @test steps == collect(1:25)
    end

    @testset "5. :fixed keeps population constant for 200 steps" begin
        p = ExplorerParams(init_mode = :condensation, pop_mode = :fixed, pct_pop = 5.0, max_steps = 200)
        layout = open_layout(80, 80)
        expected = round(Int, 5.0 / 100 * 80 * 80)
        counts = Int[]

        m = run_explorer(p, layout; seed = 9, observer = m -> push!(counts, length(m.agents)))

        @test length(m.agents) == expected
        @test all(==(expected), counts)
    end

    @testset "6. Absorbing boundary reduces total trail vs zeroflux" begin
        layout = nakagaki_layout(arm_kind = :control)
        p_zf = ExplorerParams(
            W = layout.W, H = layout.H,
            init_mode = :shrinkage, pop_mode = :shrinkage,
            pct_pop = 50.0, max_steps = 100,
            field_boundary = :zeroflux,
        )
        p_ab = ExplorerParams(p_zf; field_boundary = :absorbing)

        m_zf = run_explorer(p_zf, layout; seed = 7)
        m_ab = run_explorer(p_ab, layout; seed = 7)

        @test m_ab.step == 100
        @test sum(m_ab.trail) < sum(m_zf.trail)
    end
end
