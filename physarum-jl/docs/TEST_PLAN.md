# Test Plan
**Project:** Physarum Snell's Law Pluto Notebook  **Date:** 2026-05-22

## Test Types
| Type | Tool | Coverage Target | Who Runs It |
|---|---|---|---|
| Core Logic | Julia `Pkg.test` | Existing `PhysarumSim` coverage | Antigravity |
| Visual Integration | Manual visual check / Pluto | 100% of notebook cells | User / Antigravity via cell outputs |

## Definition of Pass
- `Pkg.test("PhysarumSim")` passes (ensuring no core regressions).
- The Pluto notebook executes from top to bottom with no cell errors.
- The Jones model animation successfully renders and correctly shows the path evolving.
- The Tero model animation successfully renders and correctly shows the path evolving.
- Both Monte Carlo plots generate without error and display reasonable comparative density curves.

## Failure Protocol
If a visual test fails or a notebook cell errors, Antigravity will report the stack trace or error output verbatim, diagnose the cause within the notebook cell code, and propose a fix.
