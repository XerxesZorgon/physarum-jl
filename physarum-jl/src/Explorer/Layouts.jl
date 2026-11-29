# src/Explorer/Layouts.jl

export Layout, open_layout, foods_polygon, foods_random, foods_list, nakagaki_layout, init_agents

const DEFAULT_INOCULUM_R  = 5.0
const MAX_FOOD_REJECTIONS = 10_000

struct Layout
    W::Int
    H::Int
    habitat::BitMatrix
    foods::Vector{Food}
    regions::Vector{Region}
    inoculum::Union{Nothing,NTuple{2,Float64}}
    inoculum_r::Float64
end

function open_layout(
    W::Integer,
    H::Integer;
    foods::Vector{Food} = Food[],
    regions::Vector{Region} = Region[],
    inoculum::Union{Nothing,NTuple{2,Real}} = nothing,
    inoculum_r::Real = DEFAULT_INOCULUM_R,
)::Layout
    W_int, H_int = Int(W), Int(H)
    inoc = inoculum === nothing ? nothing : (Float64(inoculum[1]), Float64(inoculum[2]))
    return Layout(W_int, H_int, trues(W_int, H_int), foods, regions, inoc, Float64(inoculum_r))
end

# ── Food generators ──────────────────────────────────────────────────────────

function foods_polygon(
    n::Integer,
    r::Real,
    centre::NTuple{2,Real};
    φ0::Real = π / 2,
    radius::Real = 3.0,
    strength::Real = 1.0,
)::Vector{Food}
    n_int = Int(n)
    cx0, cy0, rf, φ0f = Float64(centre[1]), Float64(centre[2]), Float64(r), Float64(φ0)
    return [
        Food(cx0 + rf * cos(φ0f + 2π * (k - 1) / n_int),
             cy0 + rf * sin(φ0f + 2π * (k - 1) / n_int),
             radius, strength)
        for k in 1:n_int
    ]
end

function foods_random(
    n::Integer,
    rng::AbstractRNG,
    W::Real,
    H::Real;
    margin::Real = 10.0,
    min_sep::Real = 20.0,
    radius::Real = 3.0,
    strength::Real = 1.0,
)::Vector{Food}
    n_int = Int(n)
    x_lo, x_hi = Float64(margin), Float64(W) - Float64(margin)
    y_lo, y_hi = Float64(margin), Float64(H) - Float64(margin)
    (x_lo <= x_hi && y_lo <= y_hi) || throw(ArgumentError("Invalid margin $margin for arena ($W, $H)"))
    min_sep_f = Float64(min_sep)

    foods = sizehint!(Food[], n_int)
    failed = 0
    while length(foods) < n_int
        cx = x_lo + (x_hi - x_lo) * rand(rng)
        cy = y_lo + (y_hi - y_lo) * rand(rng)
        if all(hypot(cx - f.cx, cy - f.cy) >= min_sep_f for f in foods)
            push!(foods, Food(cx, cy, radius, strength))
        else
            failed += 1
            failed >= MAX_FOOD_REJECTIONS &&
                throw(ArgumentError("Failed to place $n_int foods with min_sep=$min_sep after $MAX_FOOD_REJECTIONS failed draws"))
        end
    end
    return foods
end

foods_list(
    centres::AbstractVector{<:NTuple{2,Real}};
    radius::Real = 3.0,
    strength::Real = 1.0,
)::Vector{Food} = [Food(c[1], c[2], radius, strength) for c in centres]

# ── Nakagaki (2007) layout ───────────────────────────────────────────────────

function nakagaki_layout(;
    W::Integer = 200,
    H::Integer = 100,
    arm_kind::Symbol = :light,
    lit_fraction::Real = 0.5,
    food_radius::Real = 8.0,
    strength::Real = 1.0,
    s::Real = 0.5,
    w::Real = 0.2,
    λ::Real = 2.0,
)::Layout
    lf = Float64(lit_fraction)
    (0.0 < lf < 1.0) || throw(ArgumentError("lit_fraction must satisfy 0 < lit_fraction < 1; got $lit_fraction"))

    W_int, H_int, fr = Int(W), Int(H), Float64(food_radius)
    foods = [Food(fr, H_int - fr, fr, strength), Food(W_int - fr, fr, fr, strength)]
    lit_shape = RegionHalfPlane((0.0, H_int * (1.0 - lf)), (0.0, 1.0))
    regions = arm(arm_kind; shape = lit_shape, s = s, w = w, λ = λ)
    return open_layout(W_int, H_int; foods = foods, regions = regions)
end

# ── Agent initialisation ─────────────────────────────────────────────────────

function init_agents(
    p::ExplorerParams,
    layout::Layout,
    rng::AbstractRNG,
)::Tuple{Vector{ExplorerAgent},Matrix{Int32},Base.RefValue{Int32}}
    if p.init_mode == :condensation || p.init_mode == :shrinkage
        hab_cells = findall(layout.habitat)
        n = round(Int, p.pct_pop / 100 * length(hab_cells))
        chosen = shuffle(rng, hab_cells)[1:n]
        agents = [
            ExplorerAgent(k, idx[1] - 1 + rand(rng), idx[2] - 1 + rand(rng), 2π * rand(rng), false)
            for (k, idx) in enumerate(chosen)
        ]
    else
        layout.inoculum === nothing &&
            throw(ArgumentError("init_mode == :inoculum requires layout.inoculum !== nothing"))
        cx, cy = layout.inoculum
        cells = findall(shape_mask(RegionDisc(cx, cy, layout.inoculum_r), layout.W, layout.H) .& layout.habitat)
        agents = [
            ExplorerAgent(k, idx[1] - 0.5, idx[2] - 0.5, 2π * rand(rng), false)
            for (k, idx) in enumerate(cells)
        ]
    end

    owner = zeros(Int32, layout.W, layout.H)
    place_agents!(owner, agents)
    return (agents, owner, Ref(Int32(length(agents) + 1)))
end
