# ADR-003: Test Strategy
**Date:** 2026-05-22
**Status:** Accepted

## Context
We need a policy for testing the notebook implementation, given that the algorithmic logic is imported from `PhysarumSim`.

## Decision
We will rely on the `PhysarumSim` package's existing unit tests for correctness of the Jones and Tero models. The notebook itself will be validated via End-to-End Visual Verification. 

## Rationale
- Pluto notebooks are notoriously difficult to unit-test in standard CI pipelines without specialized plugins (like PlutoTest). 
- The product is fundamentally a visual and educational artifact; its primary failure modes are visual (e.g., animations failing to render, or plots having the wrong bounds).
- "Pass" is defined as: Notebook opens, UI elements bind correctly, animations render, and Monte Carlo plots display the expected characteristic shape (Jones MC matches Tero MC statistically).

## Alternatives Considered
| Option | Rejected Because |
|---|---|
| Extracting Pluto notebook code to `.jl` for unit testing | Defeats the purpose of the notebook format; logic should live in `PhysarumSim` anyway. |
| PlutoSliderServer / PlutoTest | Introduces unnecessary infrastructure overhead for a standalone blog supplement. |

## Consequences
Antigravity execution loops will rely on manual visual confirmations or explicitly scripted "render check" assertions embedded in the notebook cells rather than a separate test suite.
