"""
    flat_start(model::POPModel; VR::Real = 1.0, VI::Real = 0.0, consistent_slacks::Bool = false) -> Point

Construct a standard power-flow flat-start `Point` with `VR_i = VR` (default `1.0` p.u.) and
`VI_i = VI` (default `0.0` p.u.). When `consistent_slacks = true`, mismatch and L1 epigraph
variables are populated via `fill_consistent_slacks!`; otherwise they are initialized to `0.0`.
"""
function flat_start(
    model::POPModel;
    VR::Real = 1.0,
    VI::Real = 0.0,
    consistent_slacks::Bool = false,
)::Point
    n = model.var_map.n_buses
    vals = zeros(Float64, length(model.variables))
    vals[1:n] .= Float64(VR)
    VI != 0.0 && (vals[(n + 1):(2n)] .= Float64(VI))
    pt = Point(model, vals)
    consistent_slacks && fill_consistent_slacks!(pt)
    return pt
end
