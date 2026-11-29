# scripts/cli_common.jl
#
# Shared CLI parsing and path helpers for Explorer scripts.

const PROJECT_ROOT  = normpath(joinpath(@__DIR__, ".."))
const EXPLORER_ARMS = (:control, :speed, :light, :both, :decay)

resolve_project_path(p::AbstractString) = isabspath(p) ? String(p) : joinpath(PROJECT_ROOT, p)

function cli_error(msg::AbstractString, usage::Function)
    println(stderr, "Error: $msg")
    usage()
    exit(2)
end

function require_flag_val(args::Vector{String}, i::Int, flag::AbstractString, usage::Function)::String
    i < length(args) || cli_error("$flag requires a value.", usage)
    return args[i + 1]
end

function parse_pos_int(raw::AbstractString, flag::AbstractString, usage::Function)::Int
    val = tryparse(Int, raw)
    (val === nothing || val < 1) && cli_error("$flag must be a positive integer; got $raw.", usage)
    return val
end
