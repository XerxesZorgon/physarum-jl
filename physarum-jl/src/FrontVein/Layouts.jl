# src/FrontVein/Layouts.jl

const DEFAULT_W           = 300
const DEFAULT_H           = 300
const INOC_RADIUS         = 5.0

const CENTRE_INOCULUM     = (150.0, 150.0)
const CORNER_INOCULUM     = (65.0, 65.0)
const CORNER_TARGET       = (235.0, 235.0)

const U_DEFAULT_WIDTH     = 25
const U_MARGIN            = 20
const U_OUTER_HEIGHT      = 88
const U_ARM_GAP           = 100

const SNAKE_DEFAULT_WIDTH = 25
const SNAKE_MARGIN        = 30

const SNELL_Y_INOC        = 50.0
const SNELL_Y_TARGET      = 250.0
const SNELL_Y_BOUNDARY    = 150.0
const SNELL_ALLOWED_SIDES = (:A, :B, :C)
const SNELL_DEFAULT_K     = 2.0
const SNELL_DEFAULT_W     = 4.0
const SNELL_DEFAULT_X0    = 80
const SNELL_DEFAULT_DELTA = 140
const SNELL_DEFAULT_FILL1 = 308.0

const STEP_AXIAL          = 1.0
const STEP_DIAG           = sqrt(2.0)
const OFFSETS_8           = (
    ( 1,  0, STEP_AXIAL),
    (-1,  0, STEP_AXIAL),
    ( 0,  1, STEP_AXIAL),
    ( 0, -1, STEP_AXIAL),
    ( 1,  1, STEP_DIAG),
    ( 1, -1, STEP_DIAG),
    (-1,  1, STEP_DIAG),
    (-1, -1, STEP_DIAG),
)

struct FVLayout
    habitat::BitMatrix
    inoculum::Tuple{Float64,Float64}
    inoc_radius::Float64
    target::Union{Nothing,Tuple{Float64,Float64}}
    name::String
end

"""
    layout_centre(; W = 300, H = 300)

Open `W × H` arena with all cells habitable, inoculum at the centre `(W/2, H/2)`
(`(150.0, 150.0)` for `300 × 300`), radius `INOC_RADIUS` (5 cells), and no target.
"""
function layout_centre(; W::Integer = DEFAULT_W, H::Integer = DEFAULT_H)::FVLayout
    W_i, H_i = Int(W), Int(H)
    (W_i > 0 && H_i > 0) || throw(ArgumentError("W and H must be positive; got ($W_i, $H_i)"))
    inoc = (W_i == DEFAULT_W && H_i == DEFAULT_H) ? CENTRE_INOCULUM : (W_i / 2.0, H_i / 2.0)
    return FVLayout(trues(W_i, H_i), inoc, INOC_RADIUS, nothing, "centre")
end

"""
    layout_corner(; W = 300, H = 300)

Open `W × H` arena with all cells habitable, inoculum at `(65.0, 65.0)` and
target at `(235.0, 235.0)` (for default `300 × 300`).
"""
function layout_corner(; W::Integer = DEFAULT_W, H::Integer = DEFAULT_H)::FVLayout
    W_i, H_i = Int(W), Int(H)
    (W_i > 0 && H_i > 0) || throw(ArgumentError("W and H must be positive; got ($W_i, $H_i)"))
    (1.0 <= CORNER_INOCULUM[1] <= W_i && 1.0 <= CORNER_INOCULUM[2] <= H_i) ||
        throw(ArgumentError("CORNER_INOCULUM $CORNER_INOCULUM outside ($W_i, $H_i)"))
    (1.0 <= CORNER_TARGET[1] <= W_i && 1.0 <= CORNER_TARGET[2] <= H_i) ||
        throw(ArgumentError("CORNER_TARGET $CORNER_TARGET outside ($W_i, $H_i)"))
    return FVLayout(trues(W_i, H_i), CORNER_INOCULUM, INOC_RADIUS, CORNER_TARGET, "corner")
end

"""
    layout_ucorridor(; width = 25, W = 300, H = 300)

U-shaped corridor of constant lane width `width` inside a `W × H` grid with at least
`U_MARGIN` (20) cells of margin on every side.

Geometry (all constants in `Layouts.jl`):
- Outer height `U_OUTER_HEIGHT = 88`, vertically centred (`y ∈ 107:194` for `H = 300`,
  106-cell margin bottom and top).
- Two vertical arms of width `width`, separated by an inner wall of `U_ARM_GAP = 100` cells
  (outer width `2 * width + U_ARM_GAP = 150`, horizontally centred at `x ∈ 76:225` for
  `W = 300`, left arm `x ∈ 76:100`, right arm `x ∈ 201:225`, 75-cell margin left and right).
- Bottom horizontal bar of height `width` (`y ∈ 107:131`, `x ∈ 76:225`) joining the two arms.
- Inoculum at the top of the left arm centred in the lane: `(cx_left, y_top_1 - (width - 1)/2)`
  (`(88.0, 182.0)` for defaults); target symmetrically at the top of the right arm
  (`(213.0, 182.0)` for defaults).
- Default centre-line length `251.0`, shortest geodesic path `179 + 24√2 ≈ 212.94`,
  ratio `≈ 1.1787` (matching Schenz's 1.18).
"""
function layout_ucorridor(;
    width::Integer = U_DEFAULT_WIDTH,
    W::Integer = DEFAULT_W,
    H::Integer = DEFAULT_H,
)::FVLayout
    w, W_i, H_i = Int(width), Int(W), Int(H)
    w > 0 || throw(ArgumentError("width must be positive; got $w"))
    outer_w = 2 * w + U_ARM_GAP
    W_i >= outer_w + 2 * U_MARGIN ||
        throw(ArgumentError("W=$W_i too small for U corridor outer width $outer_w with margin $U_MARGIN"))
    H_i >= U_OUTER_HEIGHT + 2 * U_MARGIN ||
        throw(ArgumentError("H=$H_i too small for U corridor outer height $U_OUTER_HEIGHT with margin $U_MARGIN"))
    U_OUTER_HEIGHT > w ||
        throw(ArgumentError("width=$w must be smaller than U_OUTER_HEIGHT=$U_OUTER_HEIGHT"))

    x_left_0  = div(W_i - outer_w, 2) + 1
    x_left_1  = x_left_0 + w - 1
    x_right_0 = x_left_1 + U_ARM_GAP + 1
    x_right_1 = x_right_0 + w - 1

    y_bot_0 = div(H_i - U_OUTER_HEIGHT, 2) + 1
    y_bot_1 = y_bot_0 + w - 1
    y_top_1 = y_bot_0 + U_OUTER_HEIGHT - 1

    hab = falses(W_i, H_i)
    hab[x_left_0:x_left_1, y_bot_0:y_top_1]   .= true
    hab[x_right_0:x_right_1, y_bot_0:y_top_1] .= true
    hab[x_left_0:x_right_1, y_bot_0:y_bot_1]  .= true

    half_span = (w - 1) / 2.0
    cx_left   = x_left_0 + half_span
    cx_right  = x_right_0 + half_span
    cy_top    = y_top_1 - half_span

    return FVLayout(hab, (cx_left, cy_top), INOC_RADIUS, (cx_right, cy_top), "ucorridor")
end

"""
    layout_snake(; width = 25, W = 300, H = 300)

Serpentine corridor of constant lane width `width` with 4 right-angle turns inside a `W × H`
grid with margin `SNAKE_MARGIN = 30` on every side (`x ∈ 31:270`, `y ∈ 31:270` for `300 × 300`).

Geometry: three horizontal arms (bottom, middle, top) connected by a right vertical leg
(bottom → middle) and a left vertical leg (middle → top). Inoculum sits at the left end of the
bottom arm centred in the lane (`(43.0, 43.0)` for defaults); target sits at the right end of
the top arm (`(258.0, 258.0)` for defaults).
"""
function layout_snake(;
    width::Integer = SNAKE_DEFAULT_WIDTH,
    W::Integer = DEFAULT_W,
    H::Integer = DEFAULT_H,
)::FVLayout
    w, W_i, H_i = Int(width), Int(W), Int(H)
    w > 0 || throw(ArgumentError("width must be positive; got $w"))
    W_i >= 2 * w + 2 * SNAKE_MARGIN + 1 ||
        throw(ArgumentError("W=$W_i too small for snake corridor with width=$w and margin=$SNAKE_MARGIN"))
    H_i >= 3 * w + 2 * SNAKE_MARGIN + 2 ||
        throw(ArgumentError("H=$H_i too small for snake corridor with width=$w and margin=$SNAKE_MARGIN"))

    x_0 = SNAKE_MARGIN + 1
    x_1 = W_i - SNAKE_MARGIN
    y_0 = SNAKE_MARGIN + 1
    y_1 = H_i - SNAKE_MARGIN

    y_bot_0 = y_0
    y_bot_1 = y_bot_0 + w - 1
    y_top_1 = y_1
    y_top_0 = y_top_1 - w + 1
    y_mid_0 = div(y_bot_0 + y_top_0, 2)
    y_mid_1 = y_mid_0 + w - 1

    hab = falses(W_i, H_i)
    hab[x_0:x_1, y_bot_0:y_bot_1]               .= true  # bottom horizontal arm
    hab[(x_1 - w + 1):x_1, y_bot_0:y_mid_1]     .= true  # right vertical connector
    hab[x_0:x_1, y_mid_0:y_mid_1]               .= true  # middle horizontal arm
    hab[x_0:(x_0 + w - 1), y_mid_0:y_top_1]     .= true  # left vertical connector
    hab[x_0:x_1, y_top_0:y_top_1]               .= true  # top horizontal arm

    half_span = (w - 1) / 2.0
    inoc      = (x_0 + half_span, y_bot_0 + half_span)
    target    = (x_1 - half_span, y_top_1 - half_span)

    return FVLayout(hab, inoc, INOC_RADIUS, target, "snake")
end

"""
    snell_layout(; k = 2.0, w = 4.0, side = :A, x0 = 80, Δ = 140, fill1 = 308.0, W = 300, H = 300)
        -> (layout::FVLayout, fill_field::Matrix{Float64})

Open `W × H` arena with a horizontal speed boundary at `y = 150` for the Snell refraction
test (ADR-013). Because `FVLayout` carries only geometry and habitat, this function returns
a tuple `(layout, fill_field)` where `fill_field` is a `W × H` `Matrix{Float64}` to pass as
`FrontVeinParams(fill = fill_field)`.

Coordinate convention (matching all `FrontVein` grids): arrays have size `(W, H)` and are
indexed `[x, y]` with `x ∈ 1:W` (first index, horizontal) and `y ∈ 1:H` (second index,
vertical).

Geometry and fill field:
- Habitat: all cells habitable (`trues(W, H)`).
- Inoculum at `(x0, 50.0)`, radius `INOC_RADIUS` (5 cells); target at `(x0 + Δ, 250.0)`.
- Boundary at `y = 150`, with `f_lo = fill1 / k` and `f_hi = fill1`:
  - `side = :A` (lower half slow): `fill(y) = f_lo + (f_hi - f_lo) * (1 + tanh((y - 150) / w)) / 2`
  - `side = :B` (upper half slow): `fill(y) = f_hi + (f_lo - f_hi) * (1 + tanh((y - 150) / w)) / 2`
  - `side = :C` (uniform control): `fill(y) = fill1` everywhere
  - `w = 0`: sharp step with lower-half value for `y < 150` and upper-half value for `y ≥ 150`.

Throws `ArgumentError` if `k <= 0`, `w < 0`, `fill1 <= 0`, `side ∉ (:A, :B, :C)`,
non-finite parameters, non-positive `(W, H)`, or if inoculum or target lies outside the arena.
"""
function snell_layout(;
    k::Real = SNELL_DEFAULT_K,
    w::Real = SNELL_DEFAULT_W,
    side::Symbol = :A,
    x0::Real = SNELL_DEFAULT_X0,
    Δ::Real = SNELL_DEFAULT_DELTA,
    fill1::Real = SNELL_DEFAULT_FILL1,
    W::Integer = DEFAULT_W,
    H::Integer = DEFAULT_H,
)::Tuple{FVLayout,Matrix{Float64}}
    W_i, H_i = Int(W), Int(H)
    (W_i > 0 && H_i > 0) || throw(ArgumentError("W and H must be positive; got ($W_i, $H_i)"))

    k_f     = Float64(k)
    w_f     = Float64(w)
    fill1_f = Float64(fill1)
    x0_f    = Float64(x0)
    Δ_f     = Float64(Δ)

    (isfinite(k_f) && k_f > 0.0) ||
        throw(ArgumentError("k must be finite and positive; got $k"))
    (isfinite(w_f) && w_f >= 0.0) ||
        throw(ArgumentError("w must be finite and non-negative; got $w"))
    (isfinite(fill1_f) && fill1_f > 0.0) ||
        throw(ArgumentError("fill1 must be finite and positive; got $fill1"))
    side in SNELL_ALLOWED_SIDES ||
        throw(ArgumentError("side must be one of $SNELL_ALLOWED_SIDES; got :$side"))

    inoc   = (x0_f, SNELL_Y_INOC)
    target = (x0_f + Δ_f, SNELL_Y_TARGET)
    (isfinite(inoc[1]) && 1.0 <= inoc[1] <= W_i && 1.0 <= inoc[2] <= H_i) ||
        throw(ArgumentError("inoculum $inoc outside arena ($W_i, $H_i)"))
    (isfinite(target[1]) && 1.0 <= target[1] <= W_i && 1.0 <= target[2] <= H_i) ||
        throw(ArgumentError("target $target outside arena ($W_i, $H_i)"))

    f_lo = fill1_f / k_f
    f_hi = fill1_f
    fill_field = Matrix{Float64}(undef, W_i, H_i)
    if side == :C
        fill!(fill_field, fill1_f)
    else
        y_lo, y_hi = (side == :A) ? (f_lo, f_hi) : (f_hi, f_lo)
        @inbounds for j in 1:H_i
            val = if w_f == 0.0
                j < SNELL_Y_BOUNDARY ? y_lo : y_hi
            else
                y_lo + (y_hi - y_lo) * (1.0 + tanh((Float64(j) - SNELL_Y_BOUNDARY) / w_f)) / 2.0
            end
            for i in 1:W_i
                fill_field[i, j] = val
            end
        end
    end

    layout = FVLayout(trues(W_i, H_i), inoc, INOC_RADIUS, target, "snell")
    return (layout, fill_field)
end

const LIGHT_ALLOWED_SIDES  = (:A, :B)
const LIGHT_DEFAULT_W      = 4.0
const LIGHT_DEFAULT_R_DARK = 0.15

"""
    light_field(ρ, side; w = 4.0, r_dark = 0.15, W = 300, H = 300, yb = 150.0) -> Matrix{Float64}

Construct a `W × H` spatial vein-decay field `r(x, y)` (indexed `[x, y]` with `x ∈ 1:W`,
`y ∈ 1:H`, matching `snell_layout`) representing a lit half-plane where vein decay is
multiplied by `ρ` (ADR-014):

- `side = :A` (lower half lit, `y < yb`): `s(y) = 0.5 * (1 - tanh((y - yb) / w))`
- `side = :B` (upper half lit, `y > yb`): `s(y) = 0.5 * (1 + tanh((y - yb) / w))`
- `r(x, y) = r_dark * (1 + (ρ - 1) * s(y))`

Throws `ArgumentError` unless `ρ > 0`, `w > 0`, `r_dark > 0`, `W > 0`, `H > 0`, `yb` is
finite, and `side ∈ (:A, :B)`.
"""
function light_field(
    ρ::Real,
    side::Symbol;
    w::Real = LIGHT_DEFAULT_W,
    r_dark::Real = LIGHT_DEFAULT_R_DARK,
    W::Integer = DEFAULT_W,
    H::Integer = DEFAULT_H,
    yb::Real = SNELL_Y_BOUNDARY,
)::Matrix{Float64}
    W_i, H_i = Int(W), Int(H)
    (W_i > 0 && H_i > 0) || throw(ArgumentError("W and H must be positive; got ($W_i, $H_i)"))

    ρ_f      = Float64(ρ)
    w_f      = Float64(w)
    r_dark_f = Float64(r_dark)
    yb_f     = Float64(yb)

    (isfinite(ρ_f) && ρ_f > 0.0) ||
        throw(ArgumentError("ρ must be finite and positive; got $ρ"))
    (isfinite(w_f) && w_f > 0.0) ||
        throw(ArgumentError("w must be finite and positive; got $w"))
    (isfinite(r_dark_f) && r_dark_f > 0.0) ||
        throw(ArgumentError("r_dark must be finite and positive; got $r_dark"))
    isfinite(yb_f) ||
        throw(ArgumentError("yb must be finite; got $yb"))
    side in LIGHT_ALLOWED_SIDES ||
        throw(ArgumentError("side must be one of $LIGHT_ALLOWED_SIDES; got :$side"))

    field = Matrix{Float64}(undef, W_i, H_i)
    if ρ_f == 1.0
        fill!(field, r_dark_f)
        return field
    end

    sign_s = (side == :B) ? 1.0 : -1.0
    @inbounds for j in 1:H_i
        s = 0.5 * (1.0 + sign_s * tanh((Float64(j) - yb_f) / w_f))
        val = r_dark_f * (1.0 + (ρ_f - 1.0) * s)
        for i in 1:W_i
            field[i, j] = val
        end
    end
    return field
end

# ── Shared grid-index & binary-heap helpers ──────────────────────────────────

@inline _cell_idx(x::Int, y::Int, W::Int)::Int = x + (y - 1) * W
@inline _idx_to_xy(idx::Int, W::Int)::Tuple{Int,Int} = (mod1(idx, W), div(idx - 1, W) + 1)
@inline _in_bounds(x::Int, y::Int, W::Int, H::Int)::Bool = (1 <= x <= W && 1 <= y <= H)
@inline _can_step_diag(hab::AbstractMatrix{Bool}, x::Int, y::Int, dx::Int, dy::Int)::Bool =
    (dx == 0 || dy == 0 || (hab[x + dx, y] && hab[x, y + dy]))

@inline _min_key_less(k1::Float64, ::Int, k2::Float64, ::Int)::Bool = k1 < k2
@inline _max_key_less(k1::Float64, ::Int, k2::Float64, ::Int)::Bool = k1 > k2
@inline _tie_key_less(k1::Float64, v1::Int, k2::Float64, v2::Int)::Bool =
    k1 < k2 || (k1 == k2 && v1 < v2)

@inline function _heap_push!(
    less_fn::F,
    keys::Vector{Float64},
    vals::Vector{Int},
    k::Float64,
    v::Int,
) where {F}
    push!(keys, k)
    push!(vals, v)
    i = length(keys)
    @inbounds while i > 1
        p = i >> 1
        if less_fn(keys[i], vals[i], keys[p], vals[p])
            keys[i], keys[p] = keys[p], keys[i]
            vals[i], vals[p] = vals[p], vals[i]
            i = p
        else
            break
        end
    end
end

@inline function _heap_pop!(
    less_fn::F,
    keys::Vector{Float64},
    vals::Vector{Int},
)::Tuple{Float64,Int} where {F}
    @inbounds begin
        rk, rv = keys[1], vals[1]
        lk, lv = pop!(keys), pop!(vals)
        n = length(keys)
        if n > 0
            keys[1], vals[1] = lk, lv
            i = 1
            while true
                l = i << 1
                l > n && break
                r = l + 1
                s = (r <= n && less_fn(keys[r], vals[r], keys[l], vals[l])) ? r : l
                if less_fn(keys[s], vals[s], keys[i], vals[i])
                    keys[i], keys[s] = keys[s], keys[i]
                    vals[i], vals[s] = vals[s], vals[i]
                    i = s
                else
                    break
                end
            end
        end
        return (rk, rv)
    end
end

@inline _heap_push!(keys::Vector{Float64}, vals::Vector{Int}, k::Float64, v::Int) =
    _heap_push!(_min_key_less, keys, vals, k, v)
@inline _heap_pop!(keys::Vector{Float64}, vals::Vector{Int})::Tuple{Float64,Int} =
    _heap_pop!(_min_key_less, keys, vals)

"""
    shortest_path_length(layout::FVLayout) -> Float64

Geodesic distance from `layout.inoculum` to `layout.target` inside `layout.habitat`,
computed with 8-connected Dijkstra on cell centres (axial cost 1, diagonal cost √2).
A diagonal step is permitted only when both adjacent axial cells lie inside the habitat
(preventing corner cutting). Throws `ArgumentError` if `layout.target === nothing` or
if the inoculum/target cell lies outside the habitat.
"""
function shortest_path_length(layout::FVLayout)::Float64
    layout.target === nothing &&
        throw(ArgumentError("shortest_path_length requires a target; layout '$(layout.name)' has target === nothing"))

    hab = layout.habitat
    W, H = size(hab)
    sx, sy = round(Int, layout.inoculum[1]), round(Int, layout.inoculum[2])
    tx, ty = round(Int, layout.target[1]),   round(Int, layout.target[2])

    (_in_bounds(sx, sy, W, H) && hab[sx, sy]) ||
        throw(ArgumentError("inoculum cell ($sx, $sy) is outside habitat"))
    (_in_bounds(tx, ty, W, H) && hab[tx, ty]) ||
        throw(ArgumentError("target cell ($tx, $ty) is outside habitat"))
    (sx == tx && sy == ty) && return 0.0

    dist = fill(Inf, W, H)
    dist[sx, sy] = 0.0
    src_idx = _cell_idx(sx, sy, W)
    tgt_idx = _cell_idx(tx, ty, W)
    heap_d = Float64[0.0]
    heap_u = Int[src_idx]

    @inbounds while !isempty(heap_d)
        d, u = _heap_pop!(heap_d, heap_u)
        u == tgt_idx && return d
        x, y = _idx_to_xy(u, W)
        d > dist[x, y] && continue

        for (dx, dy, step_cost) in OFFSETS_8
            nx, ny = x + dx, y + dy
            (_in_bounds(nx, ny, W, H) && hab[nx, ny] && _can_step_diag(hab, x, y, dx, dy)) || continue
            nd = d + step_cost
            if nd < dist[nx, ny]
                dist[nx, ny] = nd
                _heap_push!(heap_d, heap_u, nd, _cell_idx(nx, ny, W))
            end
        end
    end

    return Inf
end

"""
    centre_line_length(layout::FVLayout) -> Float64

Piecewise-straight centre-line length from inoculum to target for corridor layouts
(`"ucorridor"` and `"snake"`), computed analytically from the corridor geometry constants.
"""
function centre_line_length(layout::FVLayout)::Float64
    layout.target === nothing &&
        throw(ArgumentError("centre_line_length requires a target; layout '$(layout.name)' has target === nothing"))
    _, H = size(layout.habitat)
    if layout.name == "ucorridor"
        y_bot_0 = div(H - U_OUTER_HEIGHT, 2) + 1
        y_top_1 = y_bot_0 + U_OUTER_HEIGHT - 1
        cy_top  = layout.inoculum[2]
        cy_bot  = (y_bot_0 + y_top_1) - cy_top
        arm_drop = cy_top - cy_bot
        bar_span = abs(layout.target[1] - layout.inoculum[1])
        return 2.0 * arm_drop + bar_span
    elseif layout.name == "snake"
        dx = abs(layout.target[1] - layout.inoculum[1])
        dy = abs(layout.target[2] - layout.inoculum[2])
        return 3.0 * dx + dy
    else
        throw(ArgumentError("centre_line_length is only defined for \"ucorridor\" and \"snake\"; got \"$(layout.name)\""))
    end
end
