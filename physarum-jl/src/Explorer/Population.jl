# src/Explorer/Population.jl

using Random

export population_step!, window_count

function window_count(owner::AbstractMatrix{<:Integer}, i::Integer, j::Integer, n::Integer)::Int
    W, H = size(owner)
    r = Int(n) ÷ 2
    i_lo = max(1, Int(i) - r)
    i_hi = min(W, Int(i) + r)
    j_lo = max(1, Int(j) - r)
    j_hi = min(H, Int(j) + r)
    c = 0
    @inbounds for jj in j_lo:j_hi, ii in i_lo:i_hi
        c += (owner[ii, jj] != 0)
    end
    return c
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
    if p.pop_mode == :fixed
        return agents
    elseif p.pop_mode == :shrinkage
        n = length(agents)
        keep = trues(n)
        order = shuffle(rng, 1:n)
        @inbounds for idx in order
            if rand(rng) < p.p_remove
                a = agents[idx]
                ci = floor(Int, a.x) + 1
                cj = floor(Int, a.y) + 1
                owner[ci, cj] = Int32(0)
                keep[idx] = false
            end
        end
        keepat!(agents, keep)
        return agents
    elseif p.pop_mode == :adaptive
        if step % p.pop_every != 0
            return agents
        end

        n = length(agents)
        W, H = size(owner)

        # Phase 1: tag on the current owner snapshot (true = REMOVE, false = GROW)
        events = Tuple{Int,Bool}[]
        @inbounds for idx in 1:n
            a = agents[idx]
            ci = floor(Int, a.x) + 1
            cj = floor(Int, a.y) + 1
            k = window_count(owner, ci, cj, p.shrink_window)
            if k > p.shrink_max
                push!(events, (idx, true))
            elseif a.moved
                g = window_count(owner, ci, cj, p.grow_window)
                if p.grow_min <= g <= p.grow_max
                    push!(events, (idx, false))
                end
            end
        end

        # Phase 2: apply tagged events in shuffled order
        shuffle!(rng, events)
        alive = trues(n)
        daughters = ExplorerAgent[]
        empty_cells = Tuple{Int,Int}[]
        sizehint!(empty_cells, 8)

        @inbounds for (idx, is_remove) in events
            a = agents[idx]
            ci = floor(Int, a.x) + 1
            cj = floor(Int, a.y) + 1
            if is_remove
                if alive[idx]
                    owner[ci, cj] = Int32(0)
                    alive[idx] = false
                end
            else
                if alive[idx]
                    empty!(empty_cells)
                    i_lo = max(1, ci - 1)
                    i_hi = min(W, ci + 1)
                    j_lo = max(1, cj - 1)
                    j_hi = min(H, cj + 1)
                    for jj in j_lo:j_hi, ii in i_lo:i_hi
                        if (ii != ci || jj != cj) && habitat[ii, jj] && owner[ii, jj] == Int32(0)
                            push!(empty_cells, (ii, jj))
                        end
                    end
                    if !isempty(empty_cells)
                        di, dj = rand(rng, empty_cells)
                        new_id = next_id[]
                        next_id[] = new_id + Int32(1)
                        daughter = ExplorerAgent(new_id, di - 0.5, dj - 0.5, 2π * rand(rng), false)
                        owner[di, dj] = new_id
                        push!(daughters, daughter)
                    end
                end
            end
        end

        keepat!(agents, alive)
        append!(agents, daughters)
        return agents
    end
    return agents
end
