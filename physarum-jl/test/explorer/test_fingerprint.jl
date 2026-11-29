# Fingerprint regression test against test/explorer/fingerprint_reference.txt.
# - Column 2 (trail sum) uses sequential `foldl(+, m.trail)` rather than `Base.sum`
#   so the result is invariant under `--check-bounds=yes` (used by `Pkg.test()`).
# - Column 4 (agent state hash) uses `Base.hash`, which is not guaranteed stable
#   across Julia major/minor upgrades. Regenerate `fingerprint_reference.txt` only
#   when the model is known to be unchanged, and confirm columns 2-3 (and 4 when
#   not upgrading Julia) before accepting new reference lines.

using Test
isdefined(Main, :Explorer) || include(joinpath(@__DIR__, "..", "..", "src", "Explorer", "Explorer.jl"))
using .Explorer

include(joinpath(@__DIR__, "..", "..", "scripts", "fingerprint_explorer.jl"))

@testset "fingerprint" begin
    ref = filter(!isempty, readlines(joinpath(@__DIR__, "fingerprint_reference.txt")))
    got = fingerprint_lines()
    for i in 1:3
        @test got[i] == ref[i]
    end
    @test got == ref
end
