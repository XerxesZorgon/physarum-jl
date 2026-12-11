# src/Explorer/Population.jl

export population_step!, window_count

function window_count(owner::AbstractMatrix{<:Integer}, i::Integer, j::Integer, n::Integer)::Int
    W, H = size(owner)
    r = Int(n) ÷ 2
    i_lo, i_hi = max(1, Int(i) - r), min(W, Int(i) + r)
    j_lo, j_hi = max(1, Int(j) - r), min(H, Int(j) + r)
    c = 0
    @inbounds for jj in j_lo:j_hi, ii in i_lo:i_hi
        c += (owner[ii, jj] != 0)
    end
    return c
end

function _shrinkage_step!(agents::Vector{ExplorerAgent}, owner::Matrix{Int32}, p::ExplorerParams, rng::AbstractRNG)
    n = length(agents)
    keep = trues(n)
    @inbounds for idx in shuffle(rng, 1:n)
        if rand(rng) < p.p_remove
            ci, cj = cell_of(agents[idx].x, agents[idx].y)
            owner[ci, cj] = Int32(0)
            keep[idx] = false
        end
    end
    keepat!(agents, keep)
end

function _tag_adaptive_events(agents::Vector{ExplorerAgent}, owner::Matrix{Int32}, p::ExplorerParams)
    events = Tuple{Int,Bool}[]  # (agent_index, is_remove)
    @inbounds for idx in eachindex(agents)
        a = agents[idx]
        ci, cj = cell_of(a.x, a.y)
        if window_count(owner, ci, cj, p.shrink_window) > p.shrink_max
            push!(events, (idx, true))
        elseif a.moved && p.grow_min <= window_count(owner, ci, cj, p.grow_window) <= p.grow_max
            push!(events, (idx, false))
        end
    end
    return events
end

function _apply_adaptive_events!(
    agents::Vector{ExplorerAgent},
    owner::Matrix{Int32},
    habitat::AbstractMatrix{Bool},
    events::Vector{Tuple{Int,Bool}},
    rng::AbstractRNG,
    next_id::Base.RefValue{Int32},
)
    W, H = size(owner)
    shuffle!(rng, events)
    alive = trues(length(agents))
    daughters = ExplorerAgent[]
    empty_cells = sizehint!(Tuple{Int,Int}[], 8)

    @inbounds for (idx, is_remove) in events
        alive[idx] || continue
        ci, cj = cell_of(agents[idx].x, agents[idx].y)
        if is_remove
            owner[ci, cj] = Int32(0)
            alive[idx] = false
        else
            empty!(empty_cells)
            for jj in max(1, cj - 1):min(H, cj + 1), ii in max(1, ci - 1):min(W, ci + 1)
                if (ii != ci || jj != cj) && habitat[ii, jj] && owner[ii, jj] == Int32(0)
                    push!(empty_cells, (ii, jj))
                end
            end
            if !isempty(empty_cells)
                di, dj = rand(rng, empty_cells)
                new_id = next_id[]
                next_id[] = new_id + Int32(1)
                owner[di, dj] = new_id
                push!(daughters, ExplorerAgent(new_id, di - 0.5, dj - 0.5, 2π * rand(rng), false))
            end
        end
    end

    keepat!(agents, alive)
    append!(agents, daughters)
end

function population_step!(
    agents::Vector{ExplorerAgent},
    owner::Matrix{Int32},
    habitat::AbstractMatrix{Bool},
    p::ExplorerParams,
    rng::AbstractRNG,
    step::Int,
    next_id::Base.RefValue{Int32},
)
    if p.pop_mode == :shrinkage
        _shrinkage_step!(agents, owner, p, rng)
    elseif p.pop_mode == :adaptive && step % p.pop_every == 0
        events = _tag_adaptive_events(agents, owner, p)
        _apply_adaptive_events!(agents, owner, habitat, events, rng, next_id)
    end
    return agents
end
