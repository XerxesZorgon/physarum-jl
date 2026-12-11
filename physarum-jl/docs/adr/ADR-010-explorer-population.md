# ADR-010: Jones Explorer — population rules
**Date:** 2026-11-28
**Status:** Accepted (John, 2026-11-28)
**Feature:** FEATURE-jones-explorer.md
**Sources:** Jones 2010 §4.2 (`Papers/artl.2010.16.2.pdf`); Jones 2011 §3.3 and §5.1 (`Papers/2011 Naco uc09 paper author copy.pdf`) — both read from the local PDFs.

## Decision
Three population modes, selected by `pop_mode`:

| Mode | Rule (as published) |
|---|---|
| `:fixed` | No births or deaths. |
| `:shrinkage` | Each agent removed with probability `p_remove` per step (Jones: 0.00025, start at %p 50); removed agents are never re-added. |
| `:adaptive` | Every 3 scheduler steps, for each agent (results tagged first, then applied): **growth** — if there are between 1 and 10 agents in the 9 × 9 neighbourhood centred on the agent and the agent moved forward successfully, it tries to divide into an empty location in its immediate (3 × 3) neighbourhood; **shrinkage** — if there are between 0 and 20 agents in its 5 × 5 neighbourhood it survives, otherwise it is removed. |

## Implementation choices not specified by Jones
- Daughter cell: chosen uniformly at random from empty habitable cells in the 3 × 3 neighbourhood; daughter position = cell centre, heading uniform random.
- Tag-then-apply: all growth and shrinkage tags are computed on the same snapshot of the occupancy grid, then births and removals are applied in a shuffled order; a birth target taken earlier in the order is skipped.
- Counts include the agent itself.
These choices are recorded as parameters where practical (`daughter_heading = :random | :parent`).

## Consequences
- `:adaptive` is what lets an inoculum spread outward (the exploration case). `:shrinkage` is the Nakagaki-style pruning case.
- Growth requires a successful move, so a region with speed factor $s < 1$ also slows births there. That is a consequence of the published rule, and it must be kept in mind when reading the speed arm.
