# ADR-008: Jones Explorer — real-valued positions, occupancy on the rounded cell
**Date:** 2026-11-28
**Status:** Accepted (John, 2026-11-28)
**Feature:** FEATURE-jones-explorer.md

## Context
The quantity under study is path direction. Agents that step between integer cells can only move along the 8 lattice directions, which biases headings toward 0°, 45°, 90°… and can look like bending.

## Decision
Each agent stores a floating-point position (x, y) and heading θ. A move proposes (x + SS·cos θ, y + SS·sin θ). The target cell is the rounded proposed position. The move succeeds if that cell is habitable and either empty or already owned by the moving agent; on success the agent takes the new real position and ownership moves to the new cell.

## Rationale
- This is Jones's own "semi-continuous" framework (Jones 2010, §2): each cell holds one agent, and agents keep an internal floating-point position and direction that is rounded to the nearest cell.
- Headings are continuous, so lattice-direction bias is limited to the rounding of occupancy.

## Consequences
- With SS = 1 an agent can land in its own cell (e.g. heading near 45° from a cell edge). The move counts as successful and deposits, as in Jones. Unit tests must cover this case.
- An isotropy check (spread of a uniform population in 8 directions) is an observation, not a pass/fail criterion.
