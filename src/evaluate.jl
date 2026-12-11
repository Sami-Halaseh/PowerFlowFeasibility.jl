"""
    power_injections(data::NetworkData, VR::AbstractVector{<:Real}, VI::AbstractVector{<:Real}) -> (P, Q)

Compute exact per-unit AC net active (`P`) and reactive (`Q`) power injections at all `n`
buses directly from `data`'s sparse bus admittance structure in `O(nnz(Y))` time.
"""
function power_injections(
    data::NetworkData,
    VR::AbstractVector{<:Real},
    VI::AbstractVector{<:Real},
)
    n = data.n_buses
    length(VR) == n && length(VI) == n ||
        throw(DimensionMismatch("Expected voltage vectors of length $n, got $(length(VR)) and $(length(VI))."))
    P = Vector{Float64}(undef, n)
    Q = Vector{Float64}(undef, n)
    Y_diag, Y_off, nbrs = data.Y_diag, data.Y_off, data.neighbours
    @inbounds for i in 1:n
        vr_i = Float64(VR[i])
        vi_i = Float64(VI[i])
        y_ii = Y_diag[i]
        # Accumulate current injection I_i = (Y * V)_i = ir + im * ii
        ir = real(y_ii) * vr_i - imag(y_ii) * vi_i
        ii = imag(y_ii) * vr_i + real(y_ii) * vi_i
        for m in nbrs[i]
            y_im = Y_off[(i, m)]
            vr_m = Float64(VR[m])
            vi_m = Float64(VI[m])
            g_im, b_im = real(y_im), imag(y_im)
            ir += g_im * vr_m - b_im * vi_m
            ii += b_im * vr_m + g_im * vi_m
        end
        # S_i = V_i * conj(I_i) = (vr_i * ir + vi_i * ii) + im * (vi_i * ir - vr_i * ii)
        P[i] = vr_i * ir + vi_i * ii
        Q[i] = vi_i * ir - vr_i * ii
    end
    return P, Q
end

"""
    fill_consistent_slacks!(pt::Point) -> Point

Populate all mismatch variables (`dV`, `dP`, `dQ`) — and L1 epigraph variables (`tV`, `tP`,
`tQ` when `loss == :l1`) — in `pt` so that `pt` satisfies every voltage-setpoint, active-power,
and reactive-power equality constraint of `pt.model` at its current `(VR, VI)` coordinates.
"""
function fill_consistent_slacks!(pt::Point)
    m = pt.model.var_map
    data = pt.model.data
    n = m.n_buses
    vals = pt.values
    VR = @view vals[1:n]
    VI = @view vals[(n + 1):(2n)]
    P, Q = power_injections(data, VR, VI)
    is_l1 = (m.loss === :l1)

    @inbounds for i in data.v_idxs
        dv = data.V_sp[i]^2 - (VR[i]^2 + VI[i]^2)
        vals[m.dV_idx[i]] = dv
        is_l1 && (vals[m.tV_idx[i]] = abs(dv))
    end
    @inbounds for i in data.nonslack_idxs
        dp = P[i] - data.P_sp[i]
        vals[m.dP_idx[i]] = dp
        is_l1 && (vals[m.tP_idx[i]] = abs(dp))
    end
    @inbounds for i in data.pq_idxs
        dq = Q[i] - data.Q_sp[i]
        vals[m.dQ_idx[i]] = dq
        is_l1 && (vals[m.tQ_idx[i]] = abs(dq))
    end
    return pt
end
