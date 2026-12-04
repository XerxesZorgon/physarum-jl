using Test
isdefined(Main, :FrontVein) || include(joinpath(@__DIR__, "..", "..", "src", "FrontVein", "FrontVein.jl"))
using .FrontVein

@testset "FrontVein Model, Step and Run" begin
    @testset "Uniform growth rate in centre layout (10000 nodes, t = 20..80)" begin
        p = FrontVeinParams(mode = :uniform, stop = :tmax, tmax = 80.0, seed = 1)
        lc = layout_centre()
        area_20 = Ref(0)
        area_80 = Ref(0)

        m, reason = run_frontvein(p, lc; observer = m -> begin
            if m.step == 200
                area_20[] = count(m.body)
            elseif m.step == 800
                area_80[] = count(m.body)
            end
        end)

        @test reason == :tmax
        @test m.step == 800
        @test m.t ≈ 80.0 atol = 1e-12
        @test area_20[] > 0
        @test area_80[] > area_20[]

        rate = (area_80[] - area_20[]) / (80.0 - 20.0)
        expected_rate = p.Q0 * p.fill # 1.0 * 308.0 = 308.0 cells per time unit
        @test abs(rate - expected_rate) / expected_rate <= 0.05
    end

    @testset "Determinism (bit-identical twice to t = 30)" begin
        p = FrontVeinParams(n_nodes = 2000, mode = :flux, stop = :tmax, tmax = 30.0, seed = 7)
        lc = layout_centre()

        m1, r1 = run_frontvein(p, lc)
        m2, r2 = run_frontvein(p, lc)

        @test r1 == :tmax
        @test r2 == :tmax
        @test m1.step == m2.step == 300
        @test m1.t == m2.t
        @test m1.body == m2.body
        @test m1.D == m2.D
        @test m1.counter == m2.counter
        @test m1.q == m2.q
        @test m1.J == m2.J
    end

    @testset "Stop rules (:wall, :far, :tmax)" begin
        # :wall — inoculum close to left wall in a 40x40 open arena
        lay_wall = FVLayout(trues(40, 40), (12.0, 20.0), 4.0, nothing, "near_wall")
        p_wall = FrontVeinParams(W = 40, H = 40, n_nodes = 400, fill = 40.0,
                                 mode = :uniform, stop = :wall, tmax = 100.0, seed = 1)
        m_w, r_w = run_frontvein(p_wall, lay_wall)
        @test r_w == :wall
        @test m_w.t < p_wall.tmax
        @test any(idx -> idx[1] <= 5 || idx[1] > 35 || idx[2] <= 5 || idx[2] > 35, findall(m_w.body))

        # :far — inoculum near layout.target in a 40x40 open arena
        lay_far = FVLayout(trues(40, 40), (15.0, 20.0), 4.0, (25.0, 20.0), "near_far")
        p_far = FrontVeinParams(W = 40, H = 40, n_nodes = 400, fill = 40.0,
                                mode = :uniform, stop = :far, tmax = 100.0, seed = 1)
        m_f, r_f = run_frontvein(p_far, lay_far)
        @test r_f == :far
        @test m_f.t < p_far.tmax
        @test any(idx -> hypot(idx[1] - 25.0, idx[2] - 20.0) <= 5.0, findall(m_f.body))

        # :far fallback to p.far_point when layout.target === nothing
        lay_far_fb = FVLayout(trues(40, 40), (15.0, 20.0), 4.0, nothing, "far_fallback")
        p_far_fb = FrontVeinParams(W = 40, H = 40, n_nodes = 400, fill = 40.0,
                                   mode = :uniform, stop = :far, far_point = (25, 20),
                                   tmax = 100.0, seed = 1)
        m_fb, r_fb = run_frontvein(p_far_fb, lay_far_fb)
        @test r_fb == :far
        @test m_fb.t < p_far_fb.tmax

        # :tmax
        lay_t = FVLayout(trues(40, 40), (20.0, 20.0), 4.0, nothing, "tmax_case")
        p_t = FrontVeinParams(W = 40, H = 40, n_nodes = 400, fill = 40.0,
                              mode = :uniform, stop = :tmax, tmax = 5.0, seed = 1)
        m_t, r_t = run_frontvein(p_t, lay_t)
        @test r_t == :tmax
        @test m_t.step == 50
        @test m_t.t ≈ 5.0 atol = 1e-12
    end

    @testset "Stall detector fires when Q0 is forced to ~0 after t = 5" begin
        lay = FVLayout(trues(50, 50), (25.0, 25.0), 4.0, nothing, "stall_case")
        p = FrontVeinParams(W = 50, H = 50, n_nodes = 500, fill = 40.0,
                            mode = :uniform, stop = :tmax, tmax = 50.0,
                            stall_window = 5.0, seed = 1)
        err = try
            run_frontvein(p, lay; observer = m -> begin
                if m.t >= 5.0 && m.params.Q0 > 1e-10
                    m.params = FrontVeinParams(m.params; Q0 = 1e-12)
                end
            end)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("t=", err.msg)
        @test occursin("area=", err.msg)
        @test occursin("frontier_size=", err.msg)
        @test occursin("last_flow_status=", err.msg)
    end

    @testset "U-corridor 1-seed flux run reaches target as one component with main vein" begin
        lu = layout_ucorridor()
        p = FrontVeinParams(mode = :flux, stop = :far, tmax = 300.0, seed = 1)
        rec = FrontVein.Recorder()
        m, reason = run_frontvein(p, lu; observer = rec)

        @test reason == :far
        @test rec.arrival_time !== nothing
        @test rec.arrival_time ≈ m.t atol = 1e-12
        @test count_components_8(m.body) == 1
        @test !any(m.body .& .!lu.habitat)

        # Nearest active node to layout.target (since :far stops 5 cells before the exact target cell)
        tx, ty = lu.target
        has_active = falses(length(m.net.xs))
        for (e, (u, v)) in enumerate(m.net.edges)
            if m.active[e]
                has_active[u] = true
                has_active[v] = true
            end
        end
        dists = [has_active[u] ? hypot(m.net.xs[u] - tx, m.net.ys[u] - ty) : Inf
                 for u in eachindex(m.net.xs)]
        tgt_node = argmin(dists)
        @test dists[tgt_node] <= 10.0

        vp = main_vein_path(m.net, m.D, m.active, m.net.inoc_node, tgt_node)
        @test !isempty(vp.nodes)
        @test vp.nodes[1] == m.net.inoc_node
        @test vp.nodes[end] == tgt_node
        @test vp.bottleneck > 0.0
        @test isfinite(vp.length)
        @test vp.length > 0.0
    end
end
