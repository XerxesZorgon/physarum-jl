# src/Explorer/Observe.jl

export boundary_crossing, path_angles, Recorder, write_outputs

const CrossingRow = NamedTuple{
    (:step, :region, :tw_mean, :tw_argmax, :occ_mean, :n_occ),
    Tuple{Int,Int,Float64,Float64,Float64,Int},
}

const OUTPUT_FILES = Dict{String,String}(
    "summary"         => "summary.json",
    "population"      => "population.csv",
    "crossings"       => "crossings.csv",
    "connectivity"    => "connectivity.csv",
    "snapshots_trail" => "snapshots_trail.bin",
    "snapshots_occ"   => "snapshots_occ.bin",
)

# ── Boundary crossing ────────────────────────────────────────────────────────

boundary_crossing(
    trail::Matrix{Float64},
    owner::Matrix{Int32},
    habitat::AbstractMatrix{Bool},
    shape::RegionShape,
)::NamedTuple{(:tw_mean, :tw_argmax, :occ_mean, :n_occ),Tuple{Float64,Float64,Float64,Int}} =
    (tw_mean = NaN, tw_argmax = NaN, occ_mean = NaN, n_occ = 0)

function boundary_crossing(
    trail::Matrix{Float64},
    owner::Matrix{Int32},
    habitat::AbstractMatrix{Bool},
    shape::RegionHalfPlane,
)::NamedTuple{(:tw_mean, :tw_argmax, :occ_mean, :n_occ),Tuple{Float64,Float64,Float64,Int}}
    W, H = size(trail)
    px, py = shape.point
    nx_raw, ny_raw = shape.normal
    n_len = hypot(nx_raw, ny_raw)
    n̂x, n̂y = nx_raw / n_len, ny_raw / n_len
    t̂x, t̂y = n̂y, -n̂x

    tw_sum = w_sum = best_t = occ_sum = 0.0
    tw_argmax = NaN
    n_occ = 0

    @inbounds for j in 1:H, i in 1:W
        habitat[i, j] || continue
        dx, dy = (i - 0.5) - px, (j - 0.5) - py
        if -1.0 <= dx * n̂x + dy * n̂y < 1.0
            pos = dx * t̂x + dy * t̂y
            t = trail[i, j]
            if t > 0.0
                tw_sum += t * pos
                w_sum += t
                if t > best_t
                    best_t = t
                    tw_argmax = pos
                end
            end
            if owner[i, j] != Int32(0)
                occ_sum += pos
                n_occ += 1
            end
        end
    end

    return (
        tw_mean   = w_sum > 0.0 ? tw_sum / w_sum : NaN,
        tw_argmax = tw_argmax,
        occ_mean  = n_occ > 0 ? occ_sum / n_occ : NaN,
        n_occ     = n_occ,
    )
end

# ── Path angle measurement ───────────────────────────────────────────────────

function _ols_line(ys::Vector{Float64}, xs::Vector{Float64})
    n = length(ys)
    ym = sum(ys) / n
    xm = sum(xs) / n
    num = 0.0
    den = 0.0
    for k in 1:n
        dy = ys[k] - ym
        num += dy * (xs[k] - xm)
        den += dy * dy
    end
    b = num / den
    return (xm - b * ym, b)
end

function _is_excluded(x::Float64, y::Float64, exclude)::Bool
    for (c, r) in exclude
        hypot(x - Float64(c[1]), y - Float64(c[2])) <= Float64(r) && return true
    end
    return false
end

function _strip_rows(yc::Float64, H::Int, half::Int)
    j0 = round(Int, yc + 0.5)
    return max(1, j0 - half):min(H, j0 + half)
end

function _strip_max(trail::AbstractMatrix{<:Real}, rows::UnitRange{Int}, exclude)::Float64
    W = size(trail, 1)
    m = 0.0
    @inbounds for j in rows
        y = j - 0.5
        for i in 1:W
            _is_excluded(i - 0.5, y, exclude) && continue
            t = Float64(trail[i, j])
            t > m && (m = t)
        end
    end
    return m
end

function _sample_side(
    trail::AbstractMatrix{<:Real},
    strips::Vector{UnitRange{Int}},
    T::Float64,
    max_width::Float64,
    exclude,
)
    W = size(trail, 1)
    ys = Float64[]
    xs = Float64[]
    for rows in strips
        isempty(rows) && continue
        w_sum = 0.0
        xw_sum = 0.0
        @inbounds for j in rows
            y = j - 0.5
            for i in 1:W
                _is_excluded(i - 0.5, y, exclude) && continue
                t = Float64(trail[i, j])
                if t >= T && t > 0.0
                    w_sum += t
                    xw_sum += t * (i - 0.5)
                end
            end
        end
        w_sum > 0.0 || continue

        x_mean = xw_sum / w_sum
        var_sum = 0.0
        @inbounds for j in rows
            y = j - 0.5
            for i in 1:W
                _is_excluded(i - 0.5, y, exclude) && continue
                t = Float64(trail[i, j])
                if t >= T && t > 0.0
                    dx = (i - 0.5) - x_mean
                    var_sum += t * dx * dx
                end
            end
        end
        sd = sqrt(max(0.0, var_sum / w_sum))
        sd <= max_width || continue

        push!(ys, 0.5 * ((first(rows) - 0.5) + (last(rows) - 0.5)))
        push!(xs, x_mean)
    end
    return (ys, xs)
end

function path_angles(
    trail::AbstractMatrix{<:Real},
    boundary_y::Real;
    offsets = (20, 40, 60),
    band::Int = 3,
    rel_threshold::Real = 0.05,
    exclude = Tuple{NTuple{2,Float64},Float64}[],
    max_width::Real = 10.0,
    min_sin::Real = 0.05,
)::NamedTuple{
    (:θ_below, :θ_above, :x_cross, :ok, :n_levels_below, :n_levels_above, :reason),
    Tuple{Float64,Float64,Float64,Bool,Int,Int,String},
}
    H = size(trail, 2)
    by = Float64(boundary_y)
    half = band ÷ 2

    below_strips = UnitRange{Int}[_strip_rows(by - Float64(o), H, half) for o in offsets]
    above_strips = UnitRange{Int}[_strip_rows(by + Float64(o), H, half) for o in offsets]
    bnd_strip    = _strip_rows(by, H, half)

    M = _strip_max(trail, bnd_strip, exclude)
    for rows in below_strips
        m = _strip_max(trail, rows, exclude)
        m > M && (M = m)
    end
    for rows in above_strips
        m = _strip_max(trail, rows, exclude)
        m > M && (M = m)
    end

    if M <= 0.0
        return (θ_below = NaN, θ_above = NaN, x_cross = NaN, ok = false,
                n_levels_below = 0, n_levels_above = 0,
                reason = "no trail in measurement strips")
    end

    T = Float64(rel_threshold) * M
    mw = Float64(max_width)
    yb, xb = _sample_side(trail, below_strips, T, mw, exclude)
    ya, xa = _sample_side(trail, above_strips, T, mw, exclude)
    nb, na = length(yb), length(ya)

    if _strip_max(trail, bnd_strip, exclude) < T
        return (θ_below = NaN, θ_above = NaN, x_cross = NaN, ok = false,
                n_levels_below = nb, n_levels_above = na,
                reason = "no above-threshold trail at the boundary (path has not crossed)")
    end

    if nb < 2
        return (θ_below = NaN, θ_above = NaN, x_cross = NaN, ok = false,
                n_levels_below = nb, n_levels_above = na,
                reason = "fewer than 2 valid levels below")
    end
    if na < 2
        return (θ_below = NaN, θ_above = NaN, x_cross = NaN, ok = false,
                n_levels_below = nb, n_levels_above = na,
                reason = "fewer than 2 valid levels above")
    end

    a_b, b_b = _ols_line(yb, xb)
    a_a, b_a = _ols_line(ya, xa)
    θ_b = atan(b_b)
    θ_a = atan(b_a)

    ms = Float64(min_sin)
    if abs(sin(θ_b)) < ms || abs(sin(θ_a)) < ms
        return (θ_below = NaN, θ_above = NaN, x_cross = NaN, ok = false,
                n_levels_below = nb, n_levels_above = na,
                reason = "near-normal angle (|sin θ| < min_sin)")
    end

    x_cross = 0.5 * ((a_b + b_b * by) + (a_a + b_a * by))
    return (θ_below = θ_b, θ_above = θ_a, x_cross = x_cross, ok = true,
            n_levels_below = nb, n_levels_above = na, reason = "")
end

# ── Recorder ─────────────────────────────────────────────────────────────────

mutable struct Recorder
    snapshot_every::Int
    snap_steps::Vector{Int}
    snap_trail::Vector{Matrix{Float32}}
    snap_occ::Vector{BitMatrix}
    population::Vector{Int}
    first_contact::Vector{Int}
    crossings::Vector{CrossingRow}
    connectivity::Matrix{Float64}
    source::Dict{Int32,Int}
end

function Recorder(m::ExplorerModel; snapshot_every::Integer = m.p.snapshot_every)
    n_foods = length(m.layout.foods)
    return Recorder(
        Int(snapshot_every), Int[], Matrix{Float32}[], BitMatrix[], Int[],
        fill(-1, n_foods), CrossingRow[], zeros(Float64, n_foods, n_foods), Dict{Int32,Int}(),
    )
end

function _update_first_contact!(r::Recorder, m::ExplorerModel)
    @inbounds for k in eachindex(r.first_contact)
        r.first_contact[k] == -1 || continue
        for idx in m.cells[k]
            if m.owner[idx] != Int32(0)
                r.first_contact[k] = m.step
                break
            end
        end
    end
end

function _update_connectivity!(r::Recorder, m::ExplorerModel)
    foods = m.layout.foods
    isempty(foods) && return
    nr, ni = m.p.node_radius, m.p.node_inc
    @inbounds for a in m.agents
        hit = 0
        for k in eachindex(foods)
            f = foods[k]
            if hypot(a.x - f.cx, a.y - f.cy) <= nr
                hit = k
                break
            end
        end
        if hit != 0
            prev = get(r.source, a.id, 0)
            prev != 0 && prev != hit && (r.connectivity[prev, hit] += ni)
            r.source[a.id] = hit
        end
    end
end

function _record_snapshot!(r::Recorder, m::ExplorerModel)
    push!(r.snap_steps, m.step)
    push!(r.snap_trail, Float32.(m.trail))
    push!(r.snap_occ, m.owner .!= Int32(0))
    for (q, reg) in enumerate(m.layout.regions)
        bc = boundary_crossing(m.trail, m.owner, m.layout.habitat, reg.shape)
        push!(r.crossings, (
            step = m.step, region = q,
            tw_mean = bc.tw_mean, tw_argmax = bc.tw_argmax,
            occ_mean = bc.occ_mean, n_occ = bc.n_occ,
        ))
    end
end

function (r::Recorder)(m::ExplorerModel)
    push!(r.population, length(m.agents))
    _update_first_contact!(r, m)
    _update_connectivity!(r, m)
    if r.snapshot_every > 0 && m.step % r.snapshot_every == 0
        _record_snapshot!(r, m)
    end
    return r
end

# ── Output serialisation ─────────────────────────────────────────────────────

_shape_dict(s::RegionHalfPlane) = Dict{String,Any}("type" => "RegionHalfPlane", "point" => [s.point[1], s.point[2]], "normal" => [s.normal[1], s.normal[2]])
_shape_dict(s::RegionRect)      = Dict{String,Any}("type" => "RegionRect", "xmin" => s.xmin, "ymin" => s.ymin, "xmax" => s.xmax, "ymax" => s.ymax)
_shape_dict(s::RegionDisc)      = Dict{String,Any}("type" => "RegionDisc", "cx" => s.cx, "cy" => s.cy, "r" => s.r)
_shape_dict(s::RegionPolygon)   = Dict{String,Any}("type" => "RegionPolygon", "vertices" => [[v[1], v[2]] for v in s.vertices])

function _build_summary(r::Recorder, m::ExplorerModel, seed::Integer)
    W, H = m.layout.W, m.layout.H
    params_dict = Dict{String,Any}(
        String(f) => (v = getfield(m.p, f); v isa Symbol ? String(v) : v)
        for f in fieldnames(ExplorerParams)
    )
    foods_out = [
        Dict{String,Any}("cx" => f.cx, "cy" => f.cy, "r" => f.r, "strength" => f.strength)
        for f in m.layout.foods
    ]
    regions_out = [
        merge(_shape_dict(reg.shape), Dict{String,Any}("s" => reg.s, "w" => reg.w, "λ" => reg.λ))
        for reg in m.layout.regions
    ]
    return Dict{String,Any}(
        "seed"             => Int(seed),
        "steps"            => m.step,
        "W"                => W,
        "H"                => H,
        "params"           => params_dict,
        "foods"            => foods_out,
        "regions"          => regions_out,
        "first_contact"    => r.first_contact,
        "final_population" => length(m.agents),
        "snapshot_steps"   => r.snap_steps,
        "snapshot_shape"   => [W, H, length(r.snap_steps)],
        "files"            => OUTPUT_FILES,
    )
end

function _write_csvs(r::Recorder, dir::AbstractString)
    CSV.write(joinpath(dir, OUTPUT_FILES["population"]),
              (step = collect(1:length(r.population)), n = r.population))
    CSV.write(joinpath(dir, OUTPUT_FILES["crossings"]), (
        step      = Int[c.step for c in r.crossings],
        region    = Int[c.region for c in r.crossings],
        tw_mean   = Float64[c.tw_mean for c in r.crossings],
        tw_argmax = Float64[c.tw_argmax for c in r.crossings],
        occ_mean  = Float64[c.occ_mean for c in r.crossings],
        n_occ     = Int[c.n_occ for c in r.crossings],
    ))

    from_col, to_col, weight_col = Int[], Int[], Float64[]
    n_foods = size(r.connectivity, 1)
    for i in 1:n_foods, j in 1:n_foods
        w = r.connectivity[i, j]
        w == 0.0 && continue
        push!(from_col, i); push!(to_col, j); push!(weight_col, w)
    end
    CSV.write(joinpath(dir, OUTPUT_FILES["connectivity"]),
              (from = from_col, to = to_col, weight = weight_col))
end

function _write_snapshots(r::Recorder, dir::AbstractString)
    open(joinpath(dir, OUTPUT_FILES["snapshots_trail"]), "w") do io
        for A in r.snap_trail; write(io, A); end
    end
    open(joinpath(dir, OUTPUT_FILES["snapshots_occ"]), "w") do io
        for B in r.snap_occ; write(io, UInt8.(B)); end
    end
end

function write_outputs(r::Recorder, m::ExplorerModel, dir::AbstractString; seed::Integer)
    mkpath(dir)
    open(joinpath(dir, OUTPUT_FILES["summary"]), "w") do io
        JSON3.pretty(io, _build_summary(r, m, seed))
    end
    _write_csvs(r, dir)
    _write_snapshots(r, dir)
    return dir
end
