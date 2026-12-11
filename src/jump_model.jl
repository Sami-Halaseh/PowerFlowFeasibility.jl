# Convert a sparse degree-<= 2 DynamicPolynomials polynomial into a JuMP AffExpr or QuadExpr.
function _poly_to_jump_expr(
    p::AbstractPolynomialLike,
    x::Vector{JuMP.VariableRef},
    var_to_idx::Dict{V, Int},
) where {V <: AbstractVariable}
    dmax = DynamicPolynomials.maxdegree(p)
    dmax <= 2 || throw(ArgumentError("build_jump_model only supports polynomials of degree <= 2 (got degree $dmax)."))

    if dmax <= 1
        expr = JuMP.AffExpr(0.0)
        for t in DynamicPolynomials.terms(p)
            c = Float64(DynamicPolynomials.coefficient(t))
            iszero(c) && continue
            m = DynamicPolynomials.monomial(t)
            if DynamicPolynomials.degree(m) == 0
                JuMP.add_to_expression!(expr, c)
            else
                for (v, e) in DynamicPolynomials.powers(m)
                    e == 1 && JuMP.add_to_expression!(expr, c, x[var_to_idx[v]])
                end
            end
        end
        return expr
    end

    expr = JuMP.QuadExpr()
    for t in DynamicPolynomials.terms(p)
        c = Float64(DynamicPolynomials.coefficient(t))
        iszero(c) && continue
        m = DynamicPolynomials.monomial(t)
        d = DynamicPolynomials.degree(m)
        if d == 0
            JuMP.add_to_expression!(expr, c)
        elseif d == 1
            for (v, e) in DynamicPolynomials.powers(m)
                e == 1 && JuMP.add_to_expression!(expr, c, x[var_to_idx[v]])
            end
        else
            i1, i2 = 0, 0
            for (v, e) in DynamicPolynomials.powers(m)
                e == 0 && continue
                idx = var_to_idx[v]
                if e == 2
                    i1 = idx
                    i2 = idx
                    break
                elseif i1 == 0
                    i1 = idx
                else
                    i2 = idx
                    break
                end
            end
            JuMP.add_to_expression!(expr, c, x[i1], x[i2])
        end
    end
    return expr
end

"""
    set_start_point!(jm::JuMP.Model, pt::Point) -> JuMP.Model

Set the primal starting values of `jm[:x]` in-place from `pt.values` (`MOI.VariablePrimalStart`).
Use this to run multiple starting points sequentially on the same `JuMP.Model` without
rebuilding constraints.
"""
function set_start_point!(jm::JuMP.Model, pt::Point)::JuMP.Model
    x = jm[:x]::Vector{JuMP.VariableRef}
    length(x) == length(pt.values) ||
        throw(DimensionMismatch("Expected Point of length $(length(x)), got $(length(pt.values))."))
    @inbounds for i in eachindex(x)
        JuMP.set_start_value(x[i], pt.values[i])
    end
    return jm
end

"""
    extract_point(pop::POPModel, jm::JuMP.Model) -> Point

Extract the primal solution `JuMP.value.(jm[:x])` from a solved `JuMP.Model` into a `Point`
for `pop`.
"""
function extract_point(pop::POPModel, jm::JuMP.Model)::Point
    x = jm[:x]::Vector{JuMP.VariableRef}
    length(x) == length(pop.variables) ||
        throw(DimensionMismatch("Expected JuMP model with $(length(pop.variables)) variables, got $(length(x))."))
    return Point(pop, Float64[JuMP.value(xi) for xi in x])
end

"""
    build_jump_model(pop::POPModel, optimizer = nothing;
                     start::Union{Nothing, Point} = nothing,
                     include_relaxation_constraints::Bool = false) -> JuMP.Model

Instantiate `pop` as a quadratic `JuMP.Model` with decision vector `jm[:x]` ordered
identically to `pop.variables`.

By default (`include_relaxation_constraints = false`), `pop.relaxation_equality_constraints`
and `pop.relaxation_inequality_constraints` are omitted so local NLP solvers such as Ipopt
do not encounter LICQ degeneracy (e.g. from L1 `t_r^2 - d_r^2 = 0`).

For multi-start workflows, build `jm` once without `start` and call `set_start_point!(jm, pt)`
before each `JuMP.optimize!(jm)`.
"""
function build_jump_model(
    pop::POPModel{P, V},
    optimizer = nothing;
    start::Union{Nothing, Point} = nothing,
    include_relaxation_constraints::Bool = false,
)::JuMP.Model where {P, V}
    jm = optimizer === nothing ? JuMP.Model() : JuMP.Model(optimizer)
    nvars = length(pop.variables)
    JuMP.@variable(jm, x[1:nvars])

    var_to_idx = Dict{V, Int}(pop.variables[i] => i for i in 1:nvars)

    JuMP.@objective(jm, Min, _poly_to_jump_expr(pop.objective, x, var_to_idx))

    eqs = include_relaxation_constraints ? all_equality_constraints(pop) : pop.equality_constraints
    ineqs = include_relaxation_constraints ? all_inequality_constraints(pop) : pop.inequality_constraints

    JuMP.@constraint(jm, eq[k = eachindex(eqs)], _poly_to_jump_expr(eqs[k], x, var_to_idx) == 0.0)
    JuMP.@constraint(jm, ineq[k = eachindex(ineqs)], _poly_to_jump_expr(ineqs[k], x, var_to_idx) >= 0.0)

    start !== nothing && set_start_point!(jm, start)
    return jm
end
