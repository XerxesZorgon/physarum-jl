# ADR-011: Vein representation for the FrontVein model
**Status:** ACCEPTED by John 2026-11-30 21:17 (N2). N3 c² sweep not pursued.
**Context docs:** FEATURE-frontvein-model.md (open question 1), tasks_frontvein.md (T064–T066), LIT_REVIEW_search_phase.md

## Context
The FrontVein model needs a layer in which veins form behind the front. Three options were considered:
- (N1) the grid's own 8-neighbour lattice — rejected by John (it would bias vein directions to 0°/45°/90°);
- (N2) Tero-type current reinforcement on a random Delaunay network;
- (N3) the Hu–Cai continuum conductance field.
Two observation spikes were run on the same prescribed growing disc (radius 5 → 140 cells, centre source, sinks spread over a 6-cell edge band, one seed).

## Evidence
| Spike | Result |
|---|---|
| S2a, N2 Delaunay, μ = 1.3 and 4/3 | Hierarchical venation: a few thick trunks branching outward into a dense fringe of fine veins at the edge; interior veins between trunks die; thick veins form a tree (cycle rank 0). Closest of all runs to John's dish photo. |
| S2a, N2, μ = 1.0 | A dense, even, radial fine network with no trunks — consistent with Akita et al 2017 (μ > 1 gives trees). |
| S2b, N3 Hu–Cai, γ = 0.5 / 0.75 | No network: m stayed at seed-noise level (max \|m\|² ≈ 1e−4); identical results for both γ. |
| S2b, N3, γ = 1.0 | Only a spot at the source (max \|m\|² ≈ 0.06); no veins elsewhere. |

The N3 result is **not evidence against N3**. It used defaults that were never tuned, and growth outweighs decay only where $c^2|\nabla p|^2$ exceeds the decay coefficient. With $c^2$ calibrated so that the *mean* of $c^2|\nabla p|^2$ is 1, and with $|\nabla p|$ falling roughly as $1/r$ from a point source, that condition holds only near the source. For γ < 1 the decay $|m|^{2(\gamma-1)}m$ is very strong at small $|m|$, so freshly seeded noise is killed at once. A fair test of N3 needs a sweep of $c^2$ (and of the seed amplitude). That is untested, not refuted.

## Decision (proposed)
Use **N2** (current reinforcement on a seeded random Delaunay network, μ = 1.3 as in Schenz, with μ = 4/3 as a sensitivity case) for FrontVein milestone 1.

## Consequences
- + Reproduces the qualitative hierarchy of the real organism (trunks, branching, a fine fringe at the edge) with no lattice directions.
- + Matches the method of Schenz et al 2017 and Akita et al 2017, so results are comparable.
- + Cost is acceptable: about 60 s for 200 time units with 10 000 nodes.
- − Veins can only follow pre-placed edges, so they zigzag slightly at the node spacing (about 3 cells). The angles used later for the Snell test must be measured on a smoothed vein path, averaged over several random networks (seeds).
- − Directional bias was not measurable from the S2a histograms (105–165 thick edges are too few). A dedicated isotropy test is needed (e.g. a straight vein grown at several rotation angles).
- − The interior between trunks empties, whereas the real fan keeps a fine mesh. This may be a consequence of the single point source and no oscillation (A = 0); review it after coupling to the front.
- Open: if John wants N3 given a fair chance, a short c² sweep (one spike, about 3 runs) before this ADR is accepted.
