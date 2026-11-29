# Jones Explorer — Output Schema

`write_outputs(recorder, model, dir; seed)` writes six files into `dir`.

## Files

### `summary.json`
Run metadata, parameters, geometry, and snapshot shape:
- `seed` (`Int`): RNG seed used for `Xoshiro(seed)`.
- `steps` (`Int`): total steps completed (`model.step`).
- `W`, `H` (`Int`): layout grid width and height.
- `params` (`Object`): all `ExplorerParams` fields (`Symbol` fields serialized as strings).
- `foods` (`Array`): list of `{cx, cy, r, strength}`.
- `regions` (`Array`): list of region objects with `type` (`"RegionHalfPlane"`, `"RegionRect"`, `"RegionDisc"`, `"RegionPolygon"`), shape-specific geometry fields, and factors `s`, `w`, `λ`.
- `first_contact` (`Array{Int}`): step of first agent occupancy in each food mask (`-1` if never contacted).
- `final_population` (`Int`): `length(model.agents)` at the end of the run.
- `snapshot_steps` (`Array{Int}`): step numbers at which snapshots were recorded.
- `snapshot_shape` (`[W, H, K]`): dimensions of the binary snapshot arrays (`K = length(snapshot_steps)`).
- `files` (`Object`): map of logical names to the six output filenames.

### `population.csv`
One row per simulation step:
- `step` (`Int`): step index (`1..steps`).
- `n` (`Int`): number of live agents after `explorer_step!`.

### `crossings.csv`
One row per `(snapshot_step, region)` pair (recorded whenever `step % snapshot_every == 0`):
- `step` (`Int`): snapshot step.
- `region` (`Int`): 1-based index into `layout.regions`.
- `tw_mean` (`Float64`): trail-weighted mean tangent coordinate along the boundary band (`-1 <= d < 1`), `NaN` if trail is zero in the band or shape is not a `RegionHalfPlane`.
- `tw_argmax` (`Float64`): tangent coordinate of the band cell with maximum trail (first in column-major order on ties), `NaN` if all zero or non-half-plane.
- `occ_mean` (`Float64`): mean tangent coordinate of occupied band cells, `NaN` if none or non-half-plane.
- `n_occ` (`Int`): count of occupied band cells (`0` for non-half-plane shapes).

### `connectivity.csv`
Jones (2011, §5.3) directed node connectivity table — one row per nonzero entry:
- `from` (`Int`): 1-based source food index.
- `to` (`Int`): 1-based destination food index.
- `weight` (`Float64`): accumulated transition weight (`node_inc` per agent transit).

### `snapshots_trail.bin` and `snapshots_occ.bin`
Raw concatenated column-major binary arrays of shape `W × H × K` (`W, H, K = snapshot_shape` in `summary.json`, index `i ∈ 1:W` fastest, `j ∈ 1:H` next, snapshot `k ∈ 1:K` slowest):
- `snapshots_trail.bin`: raw `Float32` (little-endian), total size `4 * W * H * K` bytes.
- `snapshots_occ.bin`: raw `UInt8` (`0` = empty, `1` = occupied), total size `W * H * K` bytes.

## Reading snapshots

### Julia
```julia
using JSON3
W, H, K = JSON3.read(read("summary.json", String)).snapshot_shape
trail = reshape(reinterpret(Float32, read("snapshots_trail.bin")), W, H, K)
```

### Python
```python
import json, numpy as np
W, H, K = json.load(open("summary.json"))["snapshot_shape"]
trail = np.fromfile("snapshots_trail.bin", dtype=np.float32).reshape((W, H, K), order="F")
```
(Replace `Float32`/`np.float32` and `snapshots_trail.bin` with `UInt8`/`np.uint8` and `snapshots_occ.bin` for occupancy snapshots.)
