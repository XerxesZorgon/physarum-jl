# ADR-012: The front is driven by vein supply (replaces Schenz's reaction–diffusion front)
**Status:** ACCEPTED by John 2026-12-03 19:58
**Context docs:** FEATURE-frontvein-model.md, ADR-011 (veins on a Delaunay network, μ = 1.3), tasks_frontvein.md (T064, T067, T068)

## Context
The FEATURE draft took Schenz et al. 2017's reaction–diffusion band (u, v, w) as the leading edge. Spike S1 (T064) showed that, on its own and with a constant supply term, this band produces a smooth disc in an open arena. It shows no lobes or digitation, and is insensitive to noise. Its body is thickest at the inoculum, whereas the real organism is thickest at the front. John's reference images show separate fans with scalloped rims, each fed by a main vein.

Spike S3 (T067) replaced the band with a supply-driven front: the body grows only where veins deliver cytoplasm. The seed sweep S3b (T068) repeated it over 8 random networks, with a uniform-delivery control.

## Evidence (S3b, 8 seeds each, measured when the mean front radius reaches R*)
| Group | r(θ) std (cells) | Flux concentration* | Final t / stop |
|---|---|---|---|
| flux, centre (R* = 100) | 7.08 ± 1.83 | 0.20 ± 0.03 | 151.5 ± 16.8, wall |
| uniform, centre | 3.75 ± 0.71 | 0.50 (by construction) | 196.1 ± 7.5, wall |
| flux, corner (R* = 150, 0–90°) | 10.12 ± 4.59 | 0.11 ± 0.07 | reaches far corner at 231.8 ± 18.0 |
| uniform, corner | 3.91 ± 1.16 | 0.50 | reaches far corner at 253.3 ± 5.8 |

\*Flux concentration is the smallest fraction of frontier nodes that carries 50 % of the delivered flux.

- **Centre, flux:** every seed has a lobed outline (2–4 broad bulges), each fed by a thick trunk with a fine-vein fringe at the rim. The roughness is about 1.9× the control's; the difference is more than twice the spread between seeds.
- **Corner, flux:** 6 of 8 seeds grow one fern-like fan toward the far corner, with a trunk splitting into 2–4 branches. That is the closest match so far to John's dish photo. Seeds 2 and 7 instead show a broad band whose trunk stops short of the rim.
- **Speed:** flux runs reach the far corner earlier and with more spread than the control, consistent with fingering.
- The lobe-count metric does **not** separate the groups (uniform also scores about 3 at the centre). It is too sensitive at a 5-cell prominence, so r(θ) std and flux concentration are the useful measures.
- The instability grows with radius: in the single run S3, r(θ) std reached about 20 at R ≈ 120. The 300 × 300 arena limits how far it can develop.

## Decision (proposed)
Replace the reaction–diffusion front with a **supply-driven front**:
1. **Body:** an occupancy mask on the 300 × 300 grid. It only grows; retraction is deferred.
2. **Frontier:** active Delaunay nodes that have at least one neighbour outside the body. It is topological and has no radius parameter, so it cannot fall below percolation (T067 diagnosis: a 3-cell reach gives z = π, below z_c ≈ 4.51).
3. **Flow:** Kirchhoff flow on active veins. The inflow Q₀ enters at the inoculum, and frontier nodes are sinks held at p = 0, so flux goes where conductance leads.
4. **Delivery:** each empty boundary cell is fed by its nearest frontier node (Voronoi assignment). A cell joins the body when its accumulated supply reaches 1/fill, and any surplus is carried over, so mass is conserved to about 1e−13.
5. **Veins:** as ADR-011 (μ = 1.3, D₀ = 0.1, r = 0.15, a_d = 0.01).

Keep the uniform-delivery mode as a built-in control, since it isolates the effect of the coupling.

## Consequences
- **+** It reproduces lobed growth, trunk-fed fans and a fine-vein rim. These emerge from one feedback loop: more supply → faster advance → stronger vein. Nothing is imposed.
- **+** It has fewer free parameters than the full Schenz model (Q₀, fill and the vein parameters), and no reaction–diffusion constants to tune.
- **+** It suggests natural handles for the later environment arms:
  - **"slow region":** more mass needed per cell (a fill(x) that changes across the arena) or lower delivery there;
  - **"light":** faster vein decay, r(x), as in Nakagaki 2007.
  
  These are two separate mechanisms, which avoids the confound found with the Jones arms. *To be decided in a later ADR before the Snell runs.*
- **−** It departs from Schenz's published mechanism, so Schenz's checks (centre-in-centre in corridors) must be re-tested with this front. They are not inherited.
- **−** There is no retraction yet. The emptied interior stays "occupied", so crescent migration and pruning are not represented.
- **−** Fresh edges start thin (D₀), so the fine rim fringe is partly built in.
- **−** The lobe-count metric needs replacing. Use r(θ) std / r̄ and the amplitudes of the Fourier modes.
- **−** In 2 of 8 corner seeds the trunk does not reach the rim. This may come from the stop rule or from the panel cropping, and needs checking in the module's tests.
