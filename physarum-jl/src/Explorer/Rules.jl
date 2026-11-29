# src/Explorer/Rules.jl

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

@inline cell_of(x::Float64, y::Float64) = (floor(Int, x) + 1, floor(Int, y) + 1)
@inline in_arena(x::Float64, y::Float64, W::Int, H::Int) = 0.0 <= x < W && 0.0 <= y < H

function place_agents!(owner::Matrix{Int32}, agents::AbstractVector{ExplorerAgent})
    fill!(owner, Int32(0))
    W, H = size(owner)
    for a in agents
        in_arena(a.x, a.y, W, H) ||
            throw(ArgumentError("Agent $(a.id) at ($(a.x), $(a.y)) is outside the arena [0, $W) × [0, $H)"))
        ci, cj = cell_of(a.x, a.y)
        owner[ci, cj] == Int32(0) ||
            throw(ArgumentError("Cell ($ci, $cj) is already occupied by agent $(owner[ci, cj]); cannot place agent $(a.id)"))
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
        ci, cj = cell_of(a.x, a.y)

        s = S === nothing ? 1.0 : S[ci, cj]
        if s < 1.0 && rand(rng) >= s
            a.moved = false
            continue
        end

        nx = a.x + p.SS * cos(a.θ)
        ny = a.y + p.SS * sin(a.θ)

        blocked = !in_arena(nx, ny, W, H)
        ni, nj = 0, 0
        if !blocked
            ni, nj = cell_of(nx, ny)
            occ = owner[ni, nj]
            blocked = !habitat[ni, nj] || (occ != Int32(0) && occ != a.id)
        end
        if blocked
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
    in_arena(sx, sy, W, H) || return 0.0
    si, sj = cell_of(sx, sy)
    @inbounds habitat[si, sj] || return 0.0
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
    SA, RA = deg2rad(p.SA_deg), deg2rad(p.RA_deg)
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
