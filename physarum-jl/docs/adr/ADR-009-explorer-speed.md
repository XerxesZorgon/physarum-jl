# ADR-009: Jones Explorer — how a region changes agent speed
**Date:** 2026-11-28
**Status:** Accepted (John, 2026-11-28)
**Feature:** FEATURE-jones-explorer.md

## Context
No Jones paper changes agent speed by region. The speed arm needs a rule. Let $s(\mathbf{x}) \in (0, 1]$ be the speed factor of the region containing the agent.

## Decision
Probabilistic motion: in the motor pass, an agent in a region with factor $s$ attempts its move with probability $s$; otherwise it skips the motor stage this step (no move, no deposit, heading unchanged). Step size stays SS. Deposit per successful move is $\text{depT}\cdot s^{k}$ with `deposit_speed_exponent` $k = 0$ by default.

## Rationale
- Mean speed is $s\cdot$SS, while each successful move lays the same trail, so "slower" is not silently "lays less trail per cell".
- Fractional step length ($\text{SS} = s$) often lands in the agent's own cell; each such "move" deposits again, inflating trail in slow regions by roughly $1/s$ — an artefact.
- Skipping a whole motor stage keeps the Jones blocked-move rule (random reorientation) tied to real collisions only.

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Fractional step length | Repeated same-cell deposits in slow regions (artefact above) |
| Deterministic skip (move every 1/s steps) | Phase-locks agents; only works for s = 1/n |

## Consequences
- At steady state the trail an agent lays per unit time in a slow region is reduced by $s$, much as a trail-decay factor $\lambda$ would weaken it. Observations must compare the speed arm against the decay arm (FEATURE §Environment) before attributing any effect to speed itself.
- $s = 1$ everywhere must reproduce the no-region run exactly (no RNG draw is consumed when $s = 1$).
