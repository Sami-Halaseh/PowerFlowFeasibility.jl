"""
    BranchData

Per-unit π-model representation of a connected, non-merged AC line or two-winding
transformer between model buses `i` (side 1) and `k` (side 2).
"""
struct BranchData
    i::Int
    k::Int
    r::Float64
    x::Float64
    g1::Float64
    b1::Float64
    g2::Float64
    b2::Float64
    rho::Float64
    alpha::Float64
    is_transformer::Bool
end

"""
    GeneratorData

Per-unit record for a connected generator attached to model bus `bus_idx`.
`regulated_bus_idx` is `0` when the generator does not regulate voltage or its regulated
bus is outside the main network component.
"""
struct GeneratorData
    bus_idx::Int
    target_p::Float64
    target_q::Float64
    min_p::Float64
    max_p::Float64
    target_v::Float64
    voltage_regulator_on::Bool
    regulated_bus_idx::Int
end

"""
    NetworkData

Canonical per-unit network representation extracted once from a PowSyBl network (after any
low-impedance branch contraction). Shared by `build_pop_model`, starting-point initializers,
fast AC residual evaluation, and downstream solver bridges.
"""
struct NetworkData
    n_buses::Int
    slack_idx::Int
    v_idxs::Vector{Int}
    nonslack_idxs::Vector{Int}
    pq_idxs::Vector{Int}
    P_sp::Vector{Float64}
    Q_sp::Vector{Float64}
    V_sp::Vector{Float64}
    Y_diag::Vector{ComplexF64}
    Y_off::Dict{Tuple{Int, Int}, ComplexF64}
    neighbours::Vector{Vector{Int}}
    branches::Vector{BranchData}
    generators::Vector{GeneratorData}
    bus_to_idx::Dict{String, Int}
    idx_to_buses::Vector{Vector{String}}
    s_base::Float64
    low_impedance_threshold::Float64
end

"""
    VariableMap

Compact bidirectional mapping between physical PowSyBl `BusView` bus IDs and variable
indices `1:length(pop.variables)` in a `POPModel`. Supports merged super-buses produced
by `low_impedance_mode = :merge` (multiple physical bus IDs map to the same model bus index `i`).

Voltage variables always occupy `VR[i] => i` and `VI[i] => n_buses + i`.
Per-bus delta and L1 slack index vectors store `0` when that variable is absent on bus `i`.
"""
struct VariableMap
    n_buses::Int
    slack_idx::Int
    loss::Symbol
    bus_to_idx::Dict{String, Int}
    idx_to_buses::Vector{Vector{String}}
    dV_idx::Vector{Int}
    dP_idx::Vector{Int}
    dQ_idx::Vector{Int}
    tV_idx::Vector{Int}
    tP_idx::Vector{Int}
    tQ_idx::Vector{Int}
end

"""
    var_index(m::VariableMap, bus_id::AbstractString, kind::Symbol) -> Union{Int, Nothing}

Return the 1-based index into `pop.variables` for `(bus_id, kind)` where
`kind ∈ (:VR, :VI, :dV, :dP, :dQ, :tV, :tP, :tQ)`, or `nothing` if that variable does not
exist on `bus_id` (e.g., `:dQ` on a PV/slack bus or `:t*` under `:l2`).
Throws `KeyError` if `bus_id` is not in the network, or `ArgumentError` for an unknown `kind`.
"""
function var_index(m::VariableMap, bus_id::AbstractString, kind::Symbol)::Union{Int, Nothing}
    i = m.bus_to_idx[bus_id]
    idx = if kind === :VR
        i
    elseif kind === :VI
        m.n_buses + i
    elseif kind === :dV
        m.dV_idx[i]
    elseif kind === :dP
        m.dP_idx[i]
    elseif kind === :dQ
        m.dQ_idx[i]
    elseif kind === :tV
        m.tV_idx[i]
    elseif kind === :tP
        m.tP_idx[i]
    elseif kind === :tQ
        m.tQ_idx[i]
    else
        throw(ArgumentError("Unknown variable kind :$kind; expected one of :VR, :VI, :dV, :dP, :dQ, :tV, :tP, :tQ."))
    end
    return idx == 0 ? nothing : idx
end

Base.getindex(m::VariableMap, bus_id::AbstractString, kind::Symbol) = var_index(m, bus_id, kind)

"""
    POPModel{P <: AbstractPolynomialLike, V <: AbstractVariable}

Container for an AC Power Flow Feasibility Polynomial Optimization Problem (POP):
```math
\\min_{x \\in \\mathbb{R}^N} \\; f(x) \\quad \\text{s.t.} \\quad g_j(x) \\ge 0, \\quad h_k(x) = 0.
```

# Fields
- `objective::P`: Polynomial objective function `f(x)` to minimize.
- `equality_constraints::Vector{P}`: Core physical equality constraints `h_k(x) = 0` used by
  both local NLP solvers (e.g. Ipopt) and global polynomial solvers (e.g. TSSOS).
- `inequality_constraints::Vector{P}`: Core inequality constraints `g_j(x) >= 0`.
- `relaxation_equality_constraints::Vector{P}`: Redundant equality constraints that tighten
  global/Moment-SOS relaxations (e.g. `t_r^2 - d_r^2 = 0` for `:l1`) but should be omitted
  by local NLP solvers to avoid LICQ degeneracy.
- `relaxation_inequality_constraints::Vector{P}`: Redundant valid inequalities intended only
  for global/Moment-SOS relaxations.
- `variables::Vector{V}`: Ordered vector of all polynomial decision variables `x`.
- `var_map::VariableMap`: Bidirectional map between PowSyBl bus IDs and `variables` indices.
- `data::NetworkData`: Extracted per-unit network data used to construct this model.
"""
struct POPModel{P <: AbstractPolynomialLike, V <: AbstractVariable}
    objective::P
    equality_constraints::Vector{P}
    inequality_constraints::Vector{P}
    relaxation_equality_constraints::Vector{P}
    relaxation_inequality_constraints::Vector{P}
    variables::Vector{V}
    var_map::VariableMap
    data::NetworkData
end

"""
    all_equality_constraints(m::POPModel) -> Vector

Return `vcat(m.equality_constraints, m.relaxation_equality_constraints)` for global
relaxation solvers such as TSSOS.
"""
all_equality_constraints(m::POPModel) = vcat(m.equality_constraints, m.relaxation_equality_constraints)

"""
    all_inequality_constraints(m::POPModel) -> Vector

Return `vcat(m.inequality_constraints, m.relaxation_inequality_constraints)` for global
relaxation solvers such as TSSOS.
"""
all_inequality_constraints(m::POPModel) = vcat(m.inequality_constraints, m.relaxation_inequality_constraints)

"""
    Point{M <: POPModel}

A full numerical assignment `values::Vector{Float64}` to all decision variables of `model::M`,
supporting O(1) semantic lookup and mutation by PowSyBl bus ID and variable kind.
"""
struct Point{M <: POPModel}
    model::M
    values::Vector{Float64}
    function Point(model::M, values::Vector{Float64}) where {M <: POPModel}
        length(values) == length(model.variables) ||
            throw(DimensionMismatch("Expected $(length(model.variables)) values, got $(length(values))."))
        return new{M}(model, values)
    end
end

Point(model::POPModel, values::AbstractVector{<:Real}) = Point(model, Float64.(values))

function Base.getindex(pt::Point, bus_id::AbstractString, kind::Symbol)::Union{Float64, Nothing}
    idx = var_index(pt.model.var_map, bus_id, kind)
    return idx === nothing ? nothing : pt.values[idx]
end

function Base.setindex!(pt::Point, val::Real, bus_id::AbstractString, kind::Symbol)
    idx = var_index(pt.model.var_map, bus_id, kind)
    idx === nothing && throw(KeyError((bus_id, kind)))
    pt.values[idx] = Float64(val)
    return pt
end

"""
    voltage(pt::Point, bus_id::AbstractString) -> ComplexF64

Return the complex per-unit voltage `VR + im * VI` at `bus_id` in `pt`.
"""
function voltage(pt::Point, bus_id::AbstractString)::ComplexF64
    m = pt.model.var_map
    i = m.bus_to_idx[bus_id]
    return ComplexF64(pt.values[i], pt.values[m.n_buses + i])
end

Base.Vector(pt::Point) = pt.values
