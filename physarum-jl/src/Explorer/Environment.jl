# src/Explorer/Environment.jl

export RegionShape, RegionHalfPlane, RegionRect, RegionDisc, RegionPolygon,
       shape_mask, Region, factor_maps, arm

abstract type RegionShape end

struct RegionHalfPlane <: RegionShape
    point::NTuple{2,Float64}
    normal::NTuple{2,Float64}
end
RegionHalfPlane(point::NTuple{2,Real}, normal::NTuple{2,Real}) =
    RegionHalfPlane((Float64(point[1]), Float64(point[2])),
                    (Float64(normal[1]), Float64(normal[2])))

struct RegionRect <: RegionShape
    xmin::Float64
    ymin::Float64
    xmax::Float64
    ymax::Float64
end
RegionRect(xmin::Real, ymin::Real, xmax::Real, ymax::Real) =
    RegionRect(Float64(xmin), Float64(ymin), Float64(xmax), Float64(ymax))

struct RegionDisc <: RegionShape
    cx::Float64
    cy::Float64
    r::Float64
end
RegionDisc(cx::Real, cy::Real, r::Real) =
    RegionDisc(Float64(cx), Float64(cy), Float64(r))

struct RegionPolygon <: RegionShape
    vertices::Vector{NTuple{2,Float64}}
end
RegionPolygon(vertices::Vector{<:NTuple{2,Real}}) =
    RegionPolygon([ (Float64(v[1]), Float64(v[2])) for v in vertices ])

# ── Shape containment predicates ─────────────────────────────────────────────

function contains_point(s::RegionHalfPlane, c::NTuple{2,Float64})
    return (c[1] - s.point[1]) * s.normal[1] + (c[2] - s.point[2]) * s.normal[2] >= 0.0
end

function contains_point(s::RegionRect, c::NTuple{2,Float64})
    return s.xmin <= c[1] < s.xmax && s.ymin <= c[2] < s.ymax
end

function contains_point(s::RegionDisc, c::NTuple{2,Float64})
    return hypot(c[1] - s.cx, c[2] - s.cy) <= s.r
end

function contains_point(s::RegionPolygon, c::NTuple{2,Float64})
    x, y = c
    inside = false
    n = length(s.vertices)
    j = n
    for i in 1:n
        xi, yi = s.vertices[i]
        xj, yj = s.vertices[j]
        if ((yi > y) != (yj > y)) && (x < (xj - xi) * (y - yi) / (yj - yi) + xi)
            inside = !inside
        end
        j = i
    end
    return inside
end

# ── Mask generator ───────────────────────────────────────────────────────────

function shape_mask(shape::RegionShape, W::Integer, H::Integer)::BitMatrix
    mask = falses(Int(W), Int(H))
    for j in 1:Int(H), i in 1:Int(W)
        c = (i - 0.5, j - 0.5)
        if contains_point(shape, c)
            mask[i, j] = true
        end
    end
    return mask
end

# ── Region ───────────────────────────────────────────────────────────────────

struct Region
    shape::RegionShape
    s::Float64
    w::Float64
    λ::Float64

    function Region(shape::RegionShape, s::Real, w::Real, λ::Real)
        s_f = Float64(s)
        w_f = Float64(w)
        λ_f = Float64(λ)
        (0.0 < s_f <= 1.0)   || throw(ArgumentError("s must satisfy 0 < s <= 1; got $s"))
        (-1.0 <= w_f <= 1.0) || throw(ArgumentError("w must satisfy -1 <= w <= 1; got $w"))
        (λ_f >= 0.0)         || throw(ArgumentError("λ must satisfy λ >= 0; got $λ"))
        new(shape, s_f, w_f, λ_f)
    end
end

# ── Factor maps ──────────────────────────────────────────────────────────────

function factor_maps(regions::Vector{Region}, W::Integer, H::Integer)
    W_int, H_int = Int(W), Int(H)
    S  = fill(1.0, W_int, H_int)
    Wt = fill(1.0, W_int, H_int)
    Λ  = fill(1.0, W_int, H_int)

    for reg in regions
        mask = shape_mask(reg.shape, W_int, H_int)
        for j in 1:H_int, i in 1:W_int
            if mask[i, j]
                S[i, j]  = reg.s
                Wt[i, j] = reg.w
                Λ[i, j]  = reg.λ
            end
        end
    end
    return (S, Wt, Λ)
end

# ── Arm constructors ─────────────────────────────────────────────────────────

function arm(kind::Symbol; shape::RegionShape, s::Real = 0.5, w::Real = 0.2, λ::Real = 2.0)::Vector{Region}
    if kind == :control
        return Region[]
    elseif kind == :speed
        return [Region(shape, s, 1.0, 1.0)]
    elseif kind == :light
        return [Region(shape, 1.0, w, 1.0)]
    elseif kind == :both
        return [Region(shape, s, w, 1.0)]
    elseif kind == :decay
        return [Region(shape, 1.0, 1.0, λ)]
    else
        throw(ArgumentError("Unknown arm kind: $kind. Allowed: :control, :speed, :light, :both, :decay"))
    end
end
