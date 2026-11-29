# src/Explorer/Layouts.jl

using Random

export Layout, open_layout, foods_polygon, foods_random, foods_list, nakagaki_layout, init_agents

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
    inoculum_r::Real = 5.0,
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
    cx0, cy0 = Float64(centre[1]), Float64(centre[2])
    rf = Float64(r)
    φ0f = Float64(φ0)
    foods = Vector{Food}(undef, n_int)
    for k in 1:n_int
        θ = φ0f + 2π * (k - 1) / n_int
        foods[k] = Food(cx0 + rf * cos(θ), cy0 + rf * sin(θ), radius, strength)
    end
    return foods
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

    foods = Food[]
    sizehint!(foods, n_int)
    failed = 0
    while length(foods) < n_int
        cx = x_lo + (x_hi - x_lo) * rand(rng)
        cy = y_lo + (y_hi - y_lo) * rand(rng)
        if all(hypot(cx - f.cx, cy - f.cy) >= min_sep_f for f in foods)
            push!(foods, Food(cx, cy, radius, strength))
        else
            failed += 1
            if failed >= 10_000
                throw(ArgumentError("Failed to place $n_int foods with min_sep=$min_sep after 10,000 failed draws"))
            end
        end
    end
    return foods
end

function foods_list(
    centres::AbstractVector{<:NTuple{2,Real}};
    radius::Real = 3.0,
    strength::Real = 1.0,
)::Vector{Food}
    return [Food(c[1], c[2], radius, strength) for c in centres]
end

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

    W_int, H_int = Int(W), Int(H)
    fr = Float64(food_radius)
    foods = [
        Food(fr, H_int - fr, fr, strength),
        Food(W_int - fr, fr, fr, strength),
    ]
    lit_shape = RegionHalfPlane((0.0, H_int * (1.0 - lf)), (0.0, 1.0))
    regions = arm(arm_kind; shape = lit_shape, s = s, w = w, λ = λ)

    return Layout(W_int, H_int, trues(W_int, H_int), foods, regions, nothing, 5.0)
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
        agents = Vector{ExplorerAgent}(undef, n)
        for (k, idx) in enumerate(chosen)
            i, j = idx[1], idx[2]
            agents[k] = ExplorerAgent(k, i - 1 + rand(rng), j - 1 + rand(rng), 2π * rand(rng), false)
        end
    elseif p.init_mode == :inoculum
        if layout.inoculum === nothing
            throw(ArgumentError("init_mode == :inoculum requires layout.inoculum !== nothing"))
        end
        cx, cy = layout.inoculum
        mask = shape_mask(RegionDisc(cx, cy, layout.inoculum_r), layout.W, layout.H) .& layout.habitat
        cells = findall(mask)
        n = length(cells)
        agents = Vector{ExplorerAgent}(undef, n)
        for (k, idx) in enumerate(cells)
            i, j = idx[1], idx[2]
            agents[k] = ExplorerAgent(k, i - 0.5, j - 0.5, 2π * rand(rng), false)
        end
    end

    owner = zeros(Int32, layout.W, layout.H)
    place_agents!(owner, agents)
    next_id = Ref(Int32(length(agents) + 1))
    return (agents, owner, next_id)
end
