# scripts/fingerprint_explorer.jl
#
# Deterministic behaviour fingerprint for refactoring verification.

include(joinpath(@__DIR__, "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

const CASES = (
    (
        name = "nakagaki_both",
        layout = nakagaki_layout(arm_kind = :both),
        params = ExplorerParams(init_mode = :shrinkage, pop_mode = :shrinkage, pct_pop = 50.0, max_steps = 200),
        seed = 7,
    ),
    (
        name = "inoculum_decay",
        layout = open_layout(
            200, 200;
            foods = foods_polygon(3, 60.0, (100.0, 100.0)),
            regions = arm(:decay; shape = RegionHalfPlane((0.0, 100.0), (0.0, 1.0))),
            inoculum = (100.0, 30.0),
        ),
        params = ExplorerParams(init_mode = :inoculum, pop_mode = :adaptive, max_steps = 300),
        seed = 7,
    ),
    (
        name = "condensation_light",
        layout = open_layout(
            100, 100;
            foods = foods_polygon(2, 30.0, (50.0, 50.0)),
            regions = arm(:light; shape = RegionHalfPlane((0.0, 50.0), (0.0, 1.0))),
        ),
        params = ExplorerParams(pct_pop = 5.0, max_steps = 300),
        seed = 7,
    ),
)

for c in CASES
    m = run_explorer(c.params, c.layout; seed = c.seed)
    h = hash([(a.id, a.x, a.y, a.θ) for a in m.agents])
    println("$(c.name) $(repr(sum(m.trail))) $(length(m.agents)) $(repr(h))")
end
