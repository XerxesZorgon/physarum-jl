# src/Explorer/Observe.jl

export boundary_crossing, Recorder, write_outputs

const CrossingRow = NamedTuple{
    (:step, :region, :tw_mean, :tw_argmax, :occ_mean, :n_occ),
    Tuple{Int,Int,Float64,Float64,Float64,Int},
}

# ── Boundary crossing ────────────────────────────────────────────────────────

function boundary_crossing(
    trail::Matrix{Float64},
    owner::Matrix{Int32},
    habitat::AbstractMatrix{Bool},
    shape::RegionShape,
)::NamedTuple{(:tw_mean, :tw_argmax, :occ_mean, :n_occ),Tuple{Float64,Float64,Float64,Int}}
    return (tw_mean = NaN, tw_argmax = NaN, occ_mean = NaN, n_occ = 0)
end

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

    tw_sum = 0.0
    w_sum = 0.0
    best_t = 0.0
    tw_argmax = NaN
    occ_sum = 0.0
    n_occ = 0

    @inbounds for j in 1:H, i in 1:W
        habitat[i, j] || continue
        dx = (i - 0.5) - px
        dy = (j - 0.5) - py
        d = dx * n̂x + dy * n̂y
        if -1.0 <= d < 1.0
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

    tw_mean = w_sum > 0.0 ? tw_sum / w_sum : NaN
    occ_mean = n_occ > 0 ? occ_sum / n_occ : NaN
    return (tw_mean = tw_mean, tw_argmax = tw_argmax, occ_mean = occ_mean, n_occ = n_occ)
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
        Int(snapshot_every),
        Int[],
        Matrix{Float32}[],
        BitMatrix[],
        Int[],
        fill(-1, n_foods),
        CrossingRow[],
        zeros(Float64, n_foods, n_foods),
        Dict{Int32,Int}(),
    )
end

function (r::Recorder)(m::ExplorerModel)
    push!(r.population, length(m.agents))

    @inbounds for k in eachindex(r.first_contact)
        if r.first_contact[k] == -1
            for idx in m.cells[k]
                if m.owner[idx] != Int32(0)
                    r.first_contact[k] = m.step
                    break
                end
            end
        end
    end

    foods = m.layout.foods
    if !isempty(foods)
        nr = m.p.node_radius
        ni = m.p.node_inc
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
                if prev != 0 && prev != hit
                    r.connectivity[prev, hit] += ni
                end
                r.source[a.id] = hit
            end
        end
    end

    if r.snapshot_every > 0 && m.step % r.snapshot_every == 0
        push!(r.snap_steps, m.step)
        push!(r.snap_trail, Float32.(m.trail))
        push!(r.snap_occ, m.owner .!= Int32(0))
        for (q, reg) in enumerate(m.layout.regions)
            bc = boundary_crossing(m.trail, m.owner, m.layout.habitat, reg.shape)
            push!(r.crossings, (
                step = m.step,
                region = q,
                tw_mean = bc.tw_mean,
                tw_argmax = bc.tw_argmax,
                occ_mean = bc.occ_mean,
                n_occ = bc.n_occ,
            ))
        end
    end

    return r
end

# ── Output serialisation ─────────────────────────────────────────────────────

function _shape_dict(s::RegionHalfPlane)
    return Dict{String,Any}(
        "type" => "RegionHalfPlane",
        "point" => [s.point[1], s.point[2]],
        "normal" => [s.normal[1], s.normal[2]],
    )
end

function _shape_dict(s::RegionRect)
    return Dict{String,Any}(
        "type" => "RegionRect",
        "xmin" => s.xmin,
        "ymin" => s.ymin,
        "xmax" => s.xmax,
        "ymax" => s.ymax,
    )
end

function _shape_dict(s::RegionDisc)
    return Dict{String,Any}(
        "type" => "RegionDisc",
        "cx" => s.cx,
        "cy" => s.cy,
        "r" => s.r,
    )
end

function _shape_dict(s::RegionPolygon)
    return Dict{String,Any}(
        "type" => "RegionPolygon",
        "vertices" => [[v[1], v[2]] for v in s.vertices],
    )
end

function write_outputs(r::Recorder, m::ExplorerModel, dir::AbstractString; seed::Integer)
    mkpath(dir)

    W, H = m.layout.W, m.layout.H
    K = length(r.snap_steps)

    params_dict = Dict{String,Any}()
    for fname in fieldnames(ExplorerParams)
        val = getfield(m.p, fname)
        params_dict[String(fname)] = val isa Symbol ? String(val) : val
    end

    foods_list_out = [
        Dict{String,Any}("cx" => f.cx, "cy" => f.cy, "r" => f.r, "strength" => f.strength)
        for f in m.layout.foods
    ]

    regions_list_out = [
        merge(_shape_dict(reg.shape), Dict{String,Any}("s" => reg.s, "w" => reg.w, "λ" => reg.λ))
        for reg in m.layout.regions
    ]

    files_dict = Dict{String,String}(
        "summary" => "summary.json",
        "population" => "population.csv",
        "crossings" => "crossings.csv",
        "connectivity" => "connectivity.csv",
        "snapshots_trail" => "snapshots_trail.bin",
        "snapshots_occ" => "snapshots_occ.bin",
    )

    summary = Dict{String,Any}(
        "seed" => Int(seed),
        "steps" => m.step,
        "W" => W,
        "H" => H,
        "params" => params_dict,
        "foods" => foods_list_out,
        "regions" => regions_list_out,
        "first_contact" => r.first_contact,
        "final_population" => length(m.agents),
        "snapshot_steps" => r.snap_steps,
        "snapshot_shape" => [W, H, K],
        "files" => files_dict,
    )

    open(joinpath(dir, "summary.json"), "w") do io
        JSON3.pretty(io, summary)
    end

    CSV.write(
        joinpath(dir, "population.csv"),
        (step = collect(1:length(r.population)), n = r.population),
    )

    CSV.write(
        joinpath(dir, "crossings.csv"),
        (
            step = Int[c.step for c in r.crossings],
            region = Int[c.region for c in r.crossings],
            tw_mean = Float64[c.tw_mean for c in r.crossings],
            tw_argmax = Float64[c.tw_argmax for c in r.crossings],
            occ_mean = Float64[c.occ_mean for c in r.crossings],
            n_occ = Int[c.n_occ for c in r.crossings],
        ),
    )

    from_col = Int[]
    to_col = Int[]
    weight_col = Float64[]
    n_foods = size(r.connectivity, 1)
    for i in 1:n_foods, j in 1:n_foods
        w = r.connectivity[i, j]
        if w != 0.0
            push!(from_col, i)
            push!(to_col, j)
            push!(weight_col, w)
        end
    end
    CSV.write(
        joinpath(dir, "connectivity.csv"),
        (from = from_col, to = to_col, weight = weight_col),
    )

    open(joinpath(dir, "snapshots_trail.bin"), "w") do io
        for A in r.snap_trail
            write(io, A)
        end
    end

    open(joinpath(dir, "snapshots_occ.bin"), "w") do io
        for B in r.snap_occ
            write(io, UInt8.(B))
        end
    end

    return dir
end
