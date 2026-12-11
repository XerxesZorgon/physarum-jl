# ADR-002: Diffusion Operator — 3×3 Mean Filter
**Date:** 2026-05-06
**Status:** Accepted

## Context
The chemoattractant field must spread from high-concentration areas to
neighbouring cells each tick to create the gradients that agents follow.
The choice of diffusion operator affects trail sharpness, gradient
distinguishability, and ultimately whether the pruning mechanism produces
a single dominant tube or a diffuse ring.

## Decision
Use a 3×3 mean filter (each interior cell becomes the average of itself
and its 8 Moore neighbours) applied in-place using a single buffer copy.

## Rationale
- Jones (2010) specifies the 3×3 mean filter explicitly. This is not a
  fractional-spread operator; it is an averaging operation that conserves
  total chemoattractant mass in the interior of the domain.
- NetLogo's `diffuse` primitive spreads a fraction of each cell's value
  outward — a different operator that does not conserve mass and produces
  wider, blurrier trails. This was a contributing cause of the ring
  attractor in the NetLogo prototype.
- The mean filter produces tighter, more distinct trails. At decay-rate
  0.1 (Jones 2010), the combination of mean-filter diffusion and decay
  allows low-flux paths to fade within ~20 ticks after agents abandon
  them, enabling clean pruning.
- In Julia, the mean filter is four array operations on a preallocated
  buffer — faster than NetLogo's per-patch agent loop.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| NetLogo-style fractional diffuse | Not Jones (2010); produces blurrier trails; contributed to ring attractor in prototype |
| Gaussian convolution (σ > 0.5) | Excessive blurring; trails merge before pruning can occur |
| No diffusion (deposit only, no spread) | Agents cannot sense paths they are not directly on; exploration collapses to single random walk |
| DSP.jl conv2 | Correct result but heavier dependency for a 3×3 kernel; hand-rolled loop is faster and explicit |

## Consequences
- A `buf::Matrix{Float64}` of the same size as `chemo` is allocated once
  at model initialisation and reused every tick — no allocation in the
  hot path.
- Boundary cells (edges and corners) use partial-neighbourhood averages
  (reflecting boundary condition): only existing neighbours are included
  in the mean. This is equivalent to zero-flux (Neumann) boundaries.
- Food and source patches are replenished to their fixed values *after*
  diffusion and decay, not before, so they act as Dirichlet sources that
  continuously restore the gradient.

## Implementation
```julia
function mean_filter!(chemo::Matrix{Float64}, buf::Matrix{Float64})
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
```
