# scripts/fingerprint_frontvein.jl
#
# Deterministic FrontVein regression fingerprint across four reference runs.
# Prints one line per run: `name t area foldl(+, D) hash(body) hash(D)`
# with floats formatted via `repr` for bit-exact comparison.

include(joinpath(@__DIR__, "cli_common.jl"))
include(joinpath(PROJECT_ROOT, "src", "FrontVein", "FrontVein.jl"))

using .FrontVein

function main()
    cases = (
        ("centre_flux_t30",    FrontVeinParams(seed = 1, mode = :flux,    stop = :tmax, tmax = 30.0), layout_centre()),
        ("centre_uniform_t30", FrontVeinParams(seed = 1, mode = :uniform, stop = :tmax, tmax = 30.0), layout_centre()),
        ("ucorridor_flux_far", FrontVeinParams(seed = 1, mode = :flux,    stop = :far),               layout_ucorridor()),
        ("corner_flux_t40",    FrontVeinParams(seed = 2, mode = :flux,    stop = :tmax, tmax = 40.0), layout_corner()),
    )

    for (name, p, layout) in cases
        m, _ = run_frontvein(p, layout)
        d_sum = foldl(+, m.D)
        println(name, " ", repr(m.t), " ", count(m.body), " ", repr(d_sum), " ", hash(m.body), " ", hash(m.D))
    end
end

main()
