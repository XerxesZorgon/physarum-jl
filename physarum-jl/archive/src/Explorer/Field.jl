# src/Explorer/Field.jl

export Food, food_mask, food_cells, mean_filter!, decay!, project_foods!

struct Food
    cx::Float64
    cy::Float64
    r::Float64
    strength::Float64
end
Food(cx::Real, cy::Real, r::Real, strength::Real) =
    Food(Float64(cx), Float64(cy), Float64(r), Float64(strength))

function food_mask(f::Food, W::Integer, H::Integer)::BitMatrix
    return shape_mask(RegionDisc(f.cx, f.cy, f.r), Int(W), Int(H))
end

function food_cells(foods::Vector{Food}, W::Integer, H::Integer)::Vector{Vector{CartesianIndex{2}}}
    return [findall(food_mask(f, Int(W), Int(H))) for f in foods]
end

function _mean_filter_zeroflux!(trail::Matrix{Float64}, buf::Matrix{Float64}, habitat::BitMatrix)
    copy!(buf, trail)
    W, H = size(trail)
    @inbounds for j in 1:H, i in 1:W
        if !habitat[i, j]
            trail[i, j] = 0.0
            continue
        end
        s = 0.0
        n = 0
        for dj in -1:1, di in -1:1
            ni, nj = i + di, j + dj
            if 1 <= ni <= W && 1 <= nj <= H && habitat[ni, nj]
                s += buf[ni, nj]
                n += 1
            end
        end
        trail[i, j] = s / n
    end
    return trail
end

function _mean_filter_absorbing!(trail::Matrix{Float64}, buf::Matrix{Float64}, habitat::BitMatrix)
    copy!(buf, trail)
    W, H = size(trail)
    @inbounds for j in 1:H, i in 1:W
        if !habitat[i, j]
            trail[i, j] = 0.0
            continue
        end
        s = 0.0
        for dj in -1:1, di in -1:1
            ni, nj = i + di, j + dj
            if 1 <= ni <= W && 1 <= nj <= H && habitat[ni, nj]
                s += buf[ni, nj]
            end
        end
        trail[i, j] = s / 9.0
    end
    return trail
end

function mean_filter!(trail::Matrix{Float64}, buf::Matrix{Float64}, habitat::BitMatrix, boundary::Symbol = :zeroflux)
    if boundary == :zeroflux
        return _mean_filter_zeroflux!(trail, buf, habitat)
    elseif boundary == :absorbing
        return _mean_filter_absorbing!(trail, buf, habitat)
    else
        throw(ArgumentError("boundary must be :zeroflux or :absorbing; got :$boundary"))
    end
end

function decay!(trail::Matrix{Float64}, Λ::Matrix{Float64}, decayT::Real)
    W, H = size(trail)
    dT = Float64(decayT)
    @inbounds for j in 1:H, i in 1:W
        trail[i, j] *= max(0.0, 1.0 - Λ[i, j] * dT)
    end
    return trail
end

function project_foods!(trail::Matrix{Float64}, foods::Vector{Food}, cells::Vector{Vector{CartesianIndex{2}}}, wProj::Real)
    wP = Float64(wProj)
    @inbounds for (k, f) in enumerate(foods)
        inc = f.strength * wP
        for idx in cells[k]
            trail[idx] += inc
        end
    end
    return trail
end

function project_foods!(trail::Matrix{Float64}, foods::Vector{Food}, wProj::Real, W::Integer, H::Integer)
    cells = food_cells(foods, W, H)
    return project_foods!(trail, foods, cells, wProj)
end
