# src/Explorer/Rules.jl

using Random

export ExplorerAgent, place_agents!, motor_pass!, sensory_pass!

mutable struct ExplorerAgent
    id::Int32
    x::Float64
    y::Float64
    θ::Float64
    moved::Bool
end

ExplorerAgent(id::Integer, x::Real, y::Real, θ::Real, moved::Bool = false) =
    ExplorerAgent(Int32(id), Float64(x), Float64(y), Float64(θ), moved)

function place_agents!(owner::Matrix{Int32}, agents::AbstractVector{ExplorerAgent})
    fill!(owner, Int32(0))
    W, H = size(owner)
    for a in agents
        if !(0.0 <= a.x < W && 0.0 <= a.y < H)
            throw(ArgumentError("Agent $(a.id) at ($(a.x), $(a.y)) is outside the arena [0, $W) × [0, $H)"))
        end
        ci = floor(Int, a.x) + 1
        cj = floor(Int, a.y) + 1
        if owner[ci, cj] != Int32(0)
            throw(ArgumentError("Cell ($ci, $cj) is already occupied by agent $(owner[ci, cj]); cannot place agent $(a.id)"))
        end
        owner[ci, cj] = a.id
    end
    return owner
end

function motor_pass!(
    agents::AbstractVector{ExplorerAgent},
    owner::Matrix{Int32},
    trail::Matrix{Float64},
    habitat::AbstractMatrix{Bool},
    S::Union{Matrix{Float64},Nothing},
    p::ExplorerParams,
    rng::AbstractRNG,
)
    W, H = size(owner)
    order = shuffle(rng, 1:length(agents))
    @inbounds for idx in order
        a = agents[idx]
        ci = floor(Int, a.x) + 1
        cj = floor(Int, a.y) + 1

        s = S === nothing ? 1.0 : S[ci, cj]
        if s < 1.0
            if rand(rng) >= s
                a.moved = false
                continue
            end
        end

        nx = a.x + p.SS * cos(a.θ)
        ny = a.y + p.SS * sin(a.θ)

        if !(0.0 <= nx < W && 0.0 <= ny < H)
            a.θ = 2π * rand(rng)
            a.moved = false
            continue
        end

        ni = floor(Int, nx) + 1
        nj = floor(Int, ny) + 1
        occ = owner[ni, nj]
        if !habitat[ni, nj] || (occ != Int32(0) && occ != a.id)
            a.θ = 2π * rand(rng)
            a.moved = false
            continue
        end

        owner[ci, cj] = Int32(0)
        owner[ni, nj] = a.id
        a.x = nx
        a.y = ny
        trail[ni, nj] += p.depT * s^p.deposit_speed_exponent
        a.moved = true
    end
    return agents
end

@inline function sense(a::ExplorerAgent, offset, trail, habitat, Wt, p, W, H)::Float64
    ang = a.θ + offset
    sx = a.x + p.SO * cos(ang)
    sy = a.y + p.SO * sin(ang)
    if !(0.0 <= sx < W && 0.0 <= sy < H)
        return 0.0
    end
    si = floor(Int, sx) + 1
    sj = floor(Int, sy) + 1
    @inbounds if !habitat[si, sj]
        return 0.0
    end
    @inbounds t = trail[si, sj]
    t < p.sMin && (t = 0.0)
    w = Wt === nothing ? 1.0 : @inbounds Wt[si, sj]
    return t * w
end

function sensory_pass!(
    agents::AbstractVector{ExplorerAgent},
    trail::Matrix{Float64},
    habitat::AbstractMatrix{Bool},
    Wt::Union{Matrix{Float64},Nothing},
    p::ExplorerParams,
    rng::AbstractRNG,
)
    W, H = size(trail)
    SA = deg2rad(p.SA_deg)
    RA = deg2rad(p.RA_deg)
    order = shuffle(rng, 1:length(agents))
    @inbounds for idx in order
        a = agents[idx]
        F  = sense(a, 0.0, trail, habitat, Wt, p, W, H)
        FL = sense(a,  SA, trail, habitat, Wt, p, W, H)
        FR = sense(a, -SA, trail, habitat, Wt, p, W, H)

        if F > FL && F > FR
            # keep heading
        elseif F < FL && F < FR
            a.θ += (rand(rng) < 0.5 ? RA : -RA)
        elseif FL < FR
            a.θ -= RA
        elseif FR < FL
            a.θ += RA
        end

        if p.pCD > 0.0 && rand(rng) < p.pCD
            a.θ = 2π * rand(rng)
        end
    end
    return agents
end
