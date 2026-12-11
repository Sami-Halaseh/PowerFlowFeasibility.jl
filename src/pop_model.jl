const _MP = DynamicPolynomials.MP
const _SA = DynamicPolynomials.SA

# Construct a separable sum `∑_k weights[k] * vars[k]^deg` directly in pre-sorted Graded{LexOrder}
# without O(N^2) variable-ring merging in DynamicPolynomials v0.7 (`vars` must be in CreationOrder).
function _separable_polynomial(vars::Vector{V}, weights::Vector{Float64}, deg::Int, fallback_var::V) where {V <: AbstractVariable}
    keep = findall(!iszero, weights)
    isempty(keep) && return polynomial(0.0 * fallback_var, Float64)
    active_vars = vars[keep]
    active_w = weights[keep]
    m = length(active_vars)
    exps = Vector{Vector{Int}}(undef, m)
    vals = Vector{Float64}(undef, m)
    for k in 1:m
        idx = m - k + 1
        e = zeros(Int, m)
        e[idx] = deg
        exps[k] = e
        vals[k] = active_w[idx]
    end
    alg = _MP.algebra(_MP.FullBasis{_MP.Monomial}(active_vars))
    sc = _SA.SparseCoefficients(exps, vals, _MP.Graded{_MP.LexOrder}())
    return _SA.AlgebraElement(sc, alg)
end

"""
    build_pop_model(data::NetworkData;
                    loss::Union{Symbol, AbstractString} = :l2,
                    ωP::Real = 1.0, ωQ::Real = 1.0, ωV::Real = 1.0,
                    lV::Real = 0.5, uV::Real = 0.5) -> POPModel

    build_pop_model(network::Powsybl.Network.NetworkHandle;
                    loss::Union{Symbol, AbstractString} = :l2,
                    ωP::Real = 1.0, ωQ::Real = 1.0, ωV::Real = 1.0,
                    lV::Real = 0.5, uV::Real = 0.5,
                    s_base::Real = 100.0,
                    slack_bus_id::Union{Nothing, AbstractString} = nothing,
                    low_impedance_mode::Union{Symbol, AbstractString} = :error,
                    low_impedance_threshold::Real = 1e-8) -> POPModel

Build the AC Power Flow Feasibility (PFF) Polynomial Optimization Problem in rectangular
voltage coordinates `V_i = VR_i + im * VI_i`.

For `loss = :l1`, the redundant squared epigraph complementarity equalities `t_r^2 - d_r^2 = 0`
are stored in `model.relaxation_equality_constraints` (so global Moment-SOS solvers like TSSOS
can include them via `all_equality_constraints(model)`, while local NLP solvers like Ipopt
can use `model.equality_constraints` without LICQ degeneracy).
"""
function build_pop_model(
    data::NetworkData;
    loss::Union{Symbol, AbstractString} = :l2,
    ωP::Real = 1.0,
    ωQ::Real = 1.0,
    ωV::Real = 1.0,
    lV::Real = 0.5,
    uV::Real = 0.5,
)::POPModel
    loss_sym = Symbol(lowercase(String(loss)))
    loss_sym in (:l1, :l2) || throw(ArgumentError("Unsupported loss '$loss'; expected :l1 or :l2."))

    n = data.n_buses
    slack_idx = data.slack_idx
    v_idxs = data.v_idxs
    nonslack_idxs = data.nonslack_idxs
    pq_idxs = data.pq_idxs
    Pspec, Qspec, Vsp = data.P_sp, data.Q_sp, data.V_sp
    Y_diag, Y_off, neighbours = data.Y_diag, data.Y_off, data.neighbours

    # 1. Decision variables (DynamicPolynomials).
    @polyvar VR[1:n] VI[1:n]
    @polyvar dV[1:length(v_idxs)]
    @polyvar dP[1:length(nonslack_idxs)]
    @polyvar dQ[1:length(pq_idxs)]

    if loss_sym == :l1
        @polyvar tV[1:length(v_idxs)]
        @polyvar tP[1:length(nonslack_idxs)]
        @polyvar tQ[1:length(pq_idxs)]
        variables = vcat(VR, VI, dV, dP, dQ, tV, tP, tQ)
    else
        variables = vcat(VR, VI, dV, dP, dQ)
    end

    # 2. Objective function.
    Poly = DynamicPolynomials.Polynomial{Float64}
    Term = typeof(1.0 * VR[1]^2)
    weights = vcat(
        fill(Float64(ωV), length(v_idxs)),
        fill(Float64(ωP), length(nonslack_idxs)),
        fill(Float64(ωQ), length(pq_idxs)),
    )
    objective::Poly = if loss_sym == :l2
        _separable_polynomial(vcat(dV, dP, dQ), weights, 2, VR[1])
    else
        _separable_polynomial(vcat(tV, tP, tQ), weights, 1, VR[1])
    end

    # 3. Core equality constraints: h(x) = 0.
    n_deltas = length(v_idxs) + length(nonslack_idxs) + length(pq_idxs)
    eqs = Poly[]
    sizehint!(eqs, 1 + n_deltas)
    terms_buf = Term[]
    const_one = one(VR[1]^2)

    # (a) Slack bus phase angle reference: VI[slack] = 0.
    push!(eqs, polynomial(1.0 * VI[slack_idx], Float64))

    # (b) Squared voltage-magnitude setpoint equations for all regulated buses i ∈ v_idxs.
    for (k, i) in enumerate(v_idxs)
        push!(eqs, polynomial([-Vsp[i]^2 * const_one, 1.0 * VR[i]^2, 1.0 * VI[i]^2, 1.0 * dV[k]]))
    end

    # (c) Active power balance equations for all non-slack buses i ∈ nonslack_idxs.
    for (k, i) in enumerate(nonslack_idxs)
        empty!(terms_buf)
        Pspec[i] != 0.0 && push!(terms_buf, Pspec[i] * const_one)
        push!(terms_buf, 1.0 * dP[k])
        g_ii = real(Y_diag[i])
        if g_ii != 0.0
            push!(terms_buf, -g_ii * VR[i]^2)
            push!(terms_buf, -g_ii * VI[i]^2)
        end
        vr_i, vi_i = VR[i], VI[i]
        for m in neighbours[i]
            y_im = Y_off[(i, m)]
            g_im, b_im = real(y_im), imag(y_im)
            if g_im != 0.0
                push!(terms_buf, -g_im * vr_i * VR[m])
                push!(terms_buf, -g_im * vi_i * VI[m])
            end
            if b_im != 0.0
                push!(terms_buf,  b_im * vr_i * VI[m])
                push!(terms_buf, -b_im * vi_i * VR[m])
            end
        end
        push!(eqs, polynomial(terms_buf))
    end

    # (d) Reactive power balance equations for all PQ buses i ∈ pq_idxs.
    for (k, i) in enumerate(pq_idxs)
        empty!(terms_buf)
        Qspec[i] != 0.0 && push!(terms_buf, Qspec[i] * const_one)
        push!(terms_buf, 1.0 * dQ[k])
        b_ii = imag(Y_diag[i])
        if b_ii != 0.0
            push!(terms_buf, b_ii * VR[i]^2)
            push!(terms_buf, b_ii * VI[i]^2)
        end
        vr_i, vi_i = VR[i], VI[i]
        for m in neighbours[i]
            y_im = Y_off[(i, m)]
            g_im, b_im = real(y_im), imag(y_im)
            if b_im != 0.0
                push!(terms_buf, b_im * vr_i * VR[m])
                push!(terms_buf, b_im * vi_i * VI[m])
            end
            if g_im != 0.0
                push!(terms_buf,  g_im * vr_i * VI[m])
                push!(terms_buf, -g_im * vi_i * VR[m])
            end
        end
        push!(eqs, polynomial(terms_buf))
    end

    # 4. Relaxation-only equality constraints (global/Moment-SOS tightening, omitted by local NLP).
    relax_eqs = Poly[]
    if loss_sym == :l1
        sizehint!(relax_eqs, n_deltas)
        for k in eachindex(v_idxs); push!(relax_eqs, polynomial([1.0 * tV[k]^2, -1.0 * dV[k]^2])); end
        for k in eachindex(nonslack_idxs); push!(relax_eqs, polynomial([1.0 * tP[k]^2, -1.0 * dP[k]^2])); end
        for k in eachindex(pq_idxs); push!(relax_eqs, polynomial([1.0 * tQ[k]^2, -1.0 * dQ[k]^2])); end
    end
    relax_ineqs = Poly[]

    # 5. Core inequality constraints: g(x) >= 0.
    ineqs = Poly[]
    sizehint!(ineqs, 1 + 2n + (loss_sym == :l1 ? 2 * n_deltas : 0))

    # (a) Slack bus real-axis half-space pin: VR[slack] >= 0.
    push!(ineqs, polynomial(1.0 * VR[slack_idx], Float64))

    # (b) Operational squared voltage-magnitude box bounds for every bus i = 1..n.
    vmin2 = (1.0 - Float64(lV))^2
    vmax2 = (1.0 + Float64(uV))^2
    for i in 1:n
        push!(ineqs, polynomial([-vmin2 * const_one,  1.0 * VR[i]^2,  1.0 * VI[i]^2]))
        push!(ineqs, polynomial([ vmax2 * const_one, -1.0 * VR[i]^2, -1.0 * VI[i]^2]))
    end

    # (c) Decoupled linear L1 epigraph inequalities (`loss = :l1` only): t_r >= |d_r|.
    if loss_sym == :l1
        for k in eachindex(v_idxs)
            push!(ineqs, polynomial([1.0 * tV[k], -1.0 * dV[k]]))
            push!(ineqs, polynomial([1.0 * tV[k],  1.0 * dV[k]]))
        end
        for k in eachindex(nonslack_idxs)
            push!(ineqs, polynomial([1.0 * tP[k], -1.0 * dP[k]]))
            push!(ineqs, polynomial([1.0 * tP[k],  1.0 * dP[k]]))
        end
        for k in eachindex(pq_idxs)
            push!(ineqs, polynomial([1.0 * tQ[k], -1.0 * dQ[k]]))
            push!(ineqs, polynomial([1.0 * tQ[k],  1.0 * dQ[k]]))
        end
    end

    # 6. Build bidirectional VariableMap directly from the contiguous variable block offsets.
    nv, np, nq = length(v_idxs), length(nonslack_idxs), length(pq_idxs)
    off_dV, off_dP, off_dQ = 2n, 2n + nv, 2n + nv + np
    dV_idx, dP_idx, dQ_idx = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    tV_idx, tP_idx, tQ_idx = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    for (k, i) in enumerate(v_idxs); dV_idx[i] = off_dV + k; end
    for (k, i) in enumerate(nonslack_idxs); dP_idx[i] = off_dP + k; end
    for (k, i) in enumerate(pq_idxs); dQ_idx[i] = off_dQ + k; end
    if loss_sym == :l1
        off_tV = off_dQ + nq
        off_tP, off_tQ = off_tV + nv, off_tV + nv + np
        for (k, i) in enumerate(v_idxs); tV_idx[i] = off_tV + k; end
        for (k, i) in enumerate(nonslack_idxs); tP_idx[i] = off_tP + k; end
        for (k, i) in enumerate(pq_idxs); tQ_idx[i] = off_tQ + k; end
    end
    var_map = VariableMap(n, slack_idx, loss_sym, data.bus_to_idx, data.idx_to_buses, dV_idx, dP_idx, dQ_idx, tV_idx, tP_idx, tQ_idx)

    return POPModel(objective, eqs, ineqs, relax_eqs, relax_ineqs, variables, var_map, data)
end

function build_pop_model(
    network::Powsybl.Network.NetworkHandle;
    loss::Union{Symbol, AbstractString} = :l2,
    ωP::Real = 1.0,
    ωQ::Real = 1.0,
    ωV::Real = 1.0,
    lV::Real = 0.5,
    uV::Real = 0.5,
    s_base::Real = 100.0,
    slack_bus_id::Union{Nothing, AbstractString} = nothing,
    low_impedance_mode::Union{Symbol, AbstractString} = :error,
    low_impedance_threshold::Real = 1e-8,
)::POPModel
    data = extract_network_data(
        network;
        s_base,
        slack_bus_id,
        low_impedance_mode,
        low_impedance_threshold,
    )
    return build_pop_model(data; loss, ωP, ωQ, ωV, lV, uV)
end
