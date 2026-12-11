"""
    point_from_polar(model::POPModel, v_mag::AbstractVector{<:Real}, v_angle::AbstractVector{<:Real};
                     consistent_slacks::Bool = false) -> Point

Build a `Point` for `model` from per-unit voltage magnitudes `v_mag` and angles `v_angle`
(in radians). When `consistent_slacks = true`, mismatch and L1 epigraph variables are
populated via `fill_consistent_slacks!`; otherwise they are initialized to `0.0`.
"""
function point_from_polar(
    model::POPModel,
    v_mag::AbstractVector{<:Real},
    v_angle::AbstractVector{<:Real};
    consistent_slacks::Bool = false,
)::Point
    n = model.var_map.n_buses
    length(v_mag) == n && length(v_angle) == n ||
        throw(DimensionMismatch("Expected polar vectors of length $n, got $(length(v_mag)) and $(length(v_angle))."))
    vals = zeros(Float64, length(model.variables))
    @inbounds for i in 1:n
        v = Float64(v_mag[i])
        θ = Float64(v_angle[i])
        vals[i] = v * cos(θ)
        vals[n + i] = v * sin(θ)
    end
    pt = Point(model, vals)
    consistent_slacks && fill_consistent_slacks!(pt)
    return pt
end

include("flat.jl")

"""
    starting_point(model::POPModel, mode::Symbol = :flat; kwargs...) -> Point

Construct an initial `Point` for `model` according to `mode`.
Currently supports `:flat` (forwards `kwargs` to `flat_start`).
"""
function starting_point(model::POPModel, mode::Symbol = :flat; kwargs...)::Point
    if mode === :flat
        return flat_start(model; kwargs...)
    else
        throw(ArgumentError("Unsupported starting point mode :$mode; expected :flat."))
    end
end
