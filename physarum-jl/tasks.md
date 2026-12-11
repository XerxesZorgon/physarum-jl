## Task 001: Bootstrap Notebook and UI Variables
**Status:** [ ] Pending
**Milestone:** M1
**Depends on:** —

### What to do
Create a new file `notebooks/PhysarumSim.jl` representing the Pluto notebook. Add the initial setup cells containing direct `include("../src/...")` statements for the underlying source files (bypassing the `PhysarumSim` module) and importing `PlutoUI`, `CairoMakie`, etc. Define the reactive UI variables (using `PlutoUI.combine` or `@bind`) for zone speeds (`v1`, `v2`), decay rates, replicate counts, and the new Tero noise parameter. Generate a valid `PhysarumParams` and `TeroParams` from these UI controls.

### Files touched
- `notebooks/PhysarumSim.jl` — create file and setup cells

### Acceptance Criterion
Running the notebook code using Julia evaluates the setup cells without errors, and the parameter structs instantiate correctly.

### On Failure
Report the Julia stack trace or syntax error.


## Task 002: Implement Jones Model Animation
**Status:** [ ] Pending
**Milestone:** M2
**Depends on:** Task 001

### What to do
Add notebook cells to instantiate the Jones model from the UI parameters. Write a cell that uses `CairoMakie.record` to step through the agent model (`step!(model, 1)`) for `max_ticks`, saving the heatmap of the chemo field and agent positions at each frame to `tempdir() * "/jones.mp4"`. Display the video in Pluto using `PlutoUI.LocalResource`.

### Files touched
- `notebooks/PhysarumSim.jl` — add animation cell

### Acceptance Criterion
The cell executes without errors and successfully returns a `PlutoUI.LocalResource` object pointing to a valid `.mp4` file.

### On Failure
Report the Makie rendering error or `Agents.step!` error.


## Task 003: Implement Tero Model Animation
**Status:** [ ] Pending
**Milestone:** M2
**Depends on:** Task 002

### What to do
Add notebook cells to run `solve_tero(tero_params)`. Extract the ODESolution `sol`. Use `CairoMakie.record` to iterate over a time range (e.g. `range(0, sol.t[end], length=100)`), computing the interpolated conductance field `tero_conductance_field` for each step, and save the heatmap to `tempdir() * "/tero.mp4"`. Display the video in Pluto using `PlutoUI.LocalResource`.

### Files touched
- `notebooks/PhysarumSim.jl` — add Tero animation cell

### Acceptance Criterion
The cell executes without errors and successfully returns a `PlutoUI.LocalResource` object pointing to a valid `.mp4` file.

### On Failure
Report the DifferentialEquations interpolation error or Makie rendering error.


## Task 004: Implement Jones and Tero Monte Carlo
**Status:** [ ] Pending
**Status:** [x] Complete
**Milestone:** M3
**Depends on:** Task 003

### What to do
Add cells to perform Monte Carlo runs. For Jones, use the existing `monte_carlo(sim_params, n_reps, ...)` method. For Tero, write a custom loop that runs `solve_tero` `n_reps` times, each time adding a small uniform noise (scaled by the UI noise parameter) to the initialized edge lengths `L`, and recording `tero_x_cross`. Finally, create a single combined CairoMakie Figure plotting the density distributions of both models' `x_cross` values.

### Files touched
- `notebooks/PhysarumSim.jl` — add MC cells and plots

### Acceptance Criterion
The cells execute without errors and output a CairoMakie Figure showing density curves.

### On Failure
Report the Array/statistics computation error or CairoMakie plotting error.


## Task 005: Update README and Finish
**Status:** [x] Complete
**Milestone:** M4
**Depends on:** Task 004

### What to do
Update the project `README.md` to mention the new `notebooks/PhysarumSim.jl` notebook and how to run it. Add descriptive Markdown cells between the code blocks in the notebook to explain the educational narrative (Snell's Law, how the models differ). 

### Files touched
- `README.md` — append instructions
- `notebooks/PhysarumSim.jl` — add markdown text cells

### Acceptance Criterion
The README contains instructions for the new notebook, and the notebook has formatted explanatory text.

### On Failure
Report any file write errors or markdown syntax issues.
