# Effective no-load voltage magnitude ratio |V2| / |V1| of a π-model branch,
# matching PowSyBl OpenLoadFlow's `PiModel.getEffectiveRatio()`.
function _effective_ratio(br::BranchData)::Float64
    m1 = hypot(1.0 + br.g1 * br.r - br.b1 * br.x, br.g1 * br.x + br.b1 * br.r)
    m2 = hypot(1.0 + br.g2 * br.r - br.b2 * br.x, br.g2 * br.x + br.b2 * br.r)
    ratio = m1 / m2
    if ratio > 0.0 && isfinite(ratio)
        return br.rho * sqrt(ratio)
    end
    return br.rho
end

# Solve the sparse n × n harmonic linear system `M * v = c` for bus voltage magnitudes,
# matching PowSyBl OpenLoadFlow's `VoltageMagnitudeInitializer`.
# - `effective_ratio = false` (default): matches OpenLoadFlow shipped with `Powsybl v0.3.0`
#   (`b = 1 / max(|x|, tol)`, ratio `rho`).
# - `effective_ratio = true`: matches newer OpenLoadFlow `main`
#   (`b = rho / max(|x|, tol)`, ratio `PiModel.getEffectiveRatio()`).
function voltage_magnitudes(
    data::NetworkData;
    low_impedance_threshold::Real = data.low_impedance_threshold,
    effective_ratio::Bool = false,
)::Vector{Float64}
    tol = Float64(low_impedance_threshold)
    tol >= 0.0 || throw(ArgumentError("low_impedance_threshold must be non-negative (got $low_impedance_threshold)."))

    n = data.n_buses
    nbr_branches = [Dict{Int, Vector{Tuple{BranchData, Bool}}}() for _ in 1:n]
    for br in data.branches
        push!(get!(nbr_branches[br.i], br.k, Tuple{BranchData, Bool}[]), (br, true))
        push!(get!(nbr_branches[br.k], br.i, Tuple{BranchData, Bool}[]), (br, false))
    end

    I_idx = Int[]
    J_idx = Int[]
    V_val = Float64[]
    c_rhs = zeros(Float64, n)

    for i in 1:n
        if !isnan(data.V_sp[i])
            push!(I_idx, i); push!(J_idx, i); push!(V_val, 1.0)
            c_rhs[i] = data.V_sp[i]
        else
            isempty(nbr_branches[i]) && throw(ArgumentError("Isolated unregulated bus index $i in voltage_magnitudes."))
            push!(I_idx, i); push!(J_idx, i); push!(V_val, -1.0)
            bs = 0.0
            entries = Tuple{Int, Float64}[]
            sizehint!(entries, length(nbr_branches[i]))
            for (j, blist) in nbr_branches[i]
                b_ij = 0.0
                r_ij = 0.0
                for (br, is_side1) in blist
                    x_eff = max(abs(br.x), tol)
                    if effective_ratio
                        b_ij += br.rho / x_eff
                        rho = _effective_ratio(br)
                    else
                        b_ij += 1.0 / x_eff
                        rho = br.rho
                    end
                    r_ij += is_side1 ? (1.0 / rho) : rho
                end
                r_ij /= length(blist)
                bs += b_ij
                push!(entries, (j, b_ij * r_ij))
            end
            bs == 0.0 && throw(ArgumentError("Zero susceptance sum at bus index $i in voltage_magnitudes."))
            for (j, val) in entries
                push!(I_idx, i); push!(J_idx, j); push!(V_val, val / bs)
            end
        end
    end

    M = sparse(I_idx, J_idx, V_val, n, n)
    return M \ c_rhs
end

"""
    voltage_magnitude_start(model::POPModel;
                            low_impedance_threshold::Real = model.data.low_impedance_threshold,
                            effective_ratio::Bool = false,
                            consistent_slacks::Bool = false) -> Point

Compute a magnitudes-only starting `Point` with zero angles (`θ_i = 0`, so `VR_i = v_i`,
`VI_i = 0.0`) by solving a sparse linear harmonic interpolation system `M * v = c`.

# Approach
- Pins every voltage-regulated bus (`!isnan(V_sp[i])`) to its voltage setpoint `v_i = V_sp[i]`.
- Interpolates every unregulated bus as a susceptance-weighted average of its neighbors'
  voltages scaled by each branch's voltage ratio, using clamped reactance
  `max(|x|, low_impedance_threshold)` and averaging directional ratios across parallel branches.
- Set `effective_ratio = false` (default) to match OpenLoadFlow in `Powsybl v0.3.0`
  (`b = 1/x`, tap ratio `rho`), or `effective_ratio = true` to include the shunt-corrected
  `PiModel.getEffectiveRatio()` refinement from newer OpenLoadFlow releases.

# PowSyBl Correspondence
Matches OpenLoadFlow `VoltageMagnitudeInitializer`:
`params.provider_parameters = Dict("voltageInitModeOverride" => "VOLTAGE_MAGNITUDE")`.
Verified against PowSyBl using `scripts/extract_powsybl_starting_points.jl`.
"""
function voltage_magnitude_start(
    model::POPModel;
    low_impedance_threshold::Real = model.data.low_impedance_threshold,
    effective_ratio::Bool = false,
    consistent_slacks::Bool = false,
)::Point
    v = voltage_magnitudes(model.data; low_impedance_threshold, effective_ratio)
    return point_from_polar(model, v, zeros(Float64, model.var_map.n_buses); consistent_slacks)
end
