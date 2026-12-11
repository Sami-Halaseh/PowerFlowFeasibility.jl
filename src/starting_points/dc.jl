# Distribute net active power mismatch `ΔP = -∑ P_sp` across participating generators,
# matching OpenLoadFlow's `ActivePowerDistribution` + `GenerationActivePowerDistributionStep`
# (clamping at `[min_p, max_p]` without crossing zero).
function _distribute_slack!(
    P_spec::Vector{Float64},
    generators::Vector{GeneratorData},
    balance_type::Symbol,
    p_residue_eps::Float64,
)
    balance_type in (:proportional_to_generation_p_max, :proportional_to_generation_p) ||
        throw(ArgumentError(
            "Unsupported balance_type :$balance_type; expected :proportional_to_generation_p_max or :proportional_to_generation_p."
        ))

    ΔP = -sum(P_spec)
    abs(ΔP) <= p_residue_eps && return P_spec

    ng = length(generators)
    gen_p = Float64[g.target_p for g in generators]
    gen_w = Float64[
        balance_type === :proportional_to_generation_p_max ?
            (isfinite(g.max_p) && g.max_p > 0.0 ? g.max_p : 0.0) :
            abs(g.target_p)
        for g in generators
    ]
    active = [idx for idx in 1:ng if gen_w[idx] > 0.0]

    while abs(ΔP) > p_residue_eps && !isempty(active)
        wsum = sum(gen_w[idx] for idx in active)
        wsum > 0.0 || break
        next_active = Int[]
        done = 0.0
        for idx in active
            g = generators[idx]
            p_cur = gen_p[idx]
            lo = isfinite(g.min_p) ? g.min_p : -Inf
            hi = isfinite(g.max_p) ? g.max_p : Inf
            # OpenLoadFlow forbids crossing zero during slack distribution
            if p_cur < 0.0
                hi = min(hi, 0.0)
            else
                lo = max(lo, 0.0)
            end
            p_new = p_cur + ΔP * (gen_w[idx] / wsum)
            if ΔP > 0.0 && p_new > hi
                p_new = hi
            elseif ΔP < 0.0 && p_new < lo
                p_new = lo
            else
                push!(next_active, idx)
            end
            dp = p_new - p_cur
            gen_p[idx] = p_new
            P_spec[g.bus_idx] += dp
            done += dp
        end
        ΔP -= done
        done == 0.0 && break
        active = next_active
    end
    return P_spec
end

# Solve the sparse linear DC power-flow system `B_dc * θ = P_spec - P_shift` with `θ[slack] = 0`.
function dc_angles(
    data::NetworkData;
    use_transformer_ratio::Bool = true,
    dc_approx::Symbol = :ignore_r,
    distributed_slack::Bool = true,
    balance_type::Symbol = :proportional_to_generation_p_max,
    p_residue_eps::Real = 1e-5,
)::Vector{Float64}
    dc_approx in (:ignore_r, :ignore_g) ||
        throw(ArgumentError("Unsupported dc_approx :$dc_approx; expected :ignore_r or :ignore_g."))

    n = data.n_buses
    n == 1 && return zeros(Float64, 1)

    P_spec = copy(data.P_sp)
    if distributed_slack
        _distribute_slack!(P_spec, data.generators, balance_type, Float64(p_residue_eps))
    end

    nb = length(data.branches)
    I_idx = Vector{Int}(undef, 4 * nb)
    J_idx = Vector{Int}(undef, 4 * nb)
    V_val = Vector{Float64}(undef, 4 * nb)
    P_shift = zeros(Float64, n)

    pos = 0
    for br in data.branches
        br.x == 0.0 && throw(ArgumentError("Branch ($(br.i), $(br.k)) has zero reactance (x = 0) in DC solve."))
        b = if dc_approx === :ignore_r
            1.0 / br.x
        else
            br.x / (br.r * br.r + br.x * br.x)
        end
        p = b * (use_transformer_ratio && br.is_transformer ? br.rho : 1.0)
        I_idx[pos + 1] = br.i; J_idx[pos + 1] = br.i; V_val[pos + 1] =  p
        I_idx[pos + 2] = br.k; J_idx[pos + 2] = br.k; V_val[pos + 2] =  p
        I_idx[pos + 3] = br.i; J_idx[pos + 3] = br.k; V_val[pos + 3] = -p
        I_idx[pos + 4] = br.k; J_idx[pos + 4] = br.i; V_val[pos + 4] = -p
        pos += 4
        if br.alpha != 0.0
            P_shift[br.i] += p * br.alpha
            P_shift[br.k] -= p * br.alpha
        end
    end

    B_dc = sparse(I_idx, J_idx, V_val, n, n)
    keep = data.nonslack_idxs
    rhs = P_spec[keep] .- P_shift[keep]

    θ = zeros(Float64, n)
    θ[keep] = B_dc[keep, keep] \ rhs
    return θ
end

"""
    dc_start(model::POPModel;
             use_transformer_ratio::Bool = true,
             dc_approx::Symbol = :ignore_r,
             distributed_slack::Bool = true,
             balance_type::Symbol = :proportional_to_generation_p_max,
             consistent_slacks::Bool = false) -> Point

Compute an angles-only DC starting `Point` with uniform magnitudes `V_i = 1.0` p.u. and
voltage angles `θ_i` obtained by solving the sparse linear DC power-flow system
`B_dc * θ = P_spec - P_shift` (with `θ[slack] = 0`), converted to rectangular coordinates
`VR_i = cos(θ_i)`, `VI_i = sin(θ_i)`.

# Approach
- Optionally redistributes total active power mismatch across generators
  (`distributed_slack = true`, default `balance_type = :proportional_to_generation_p_max`).
- Assembles branch DC weights `p_e = b_e * (use_transformer_ratio ? rho_e : 1)` with
  `b_e = 1 / x_e` (`:ignore_r`) or `x_e / (r_e^2 + x_e^2)` (`:ignore_g`) and phase-shift
  injections `±p_e * alpha_e`, then solves the reduced `(n-1) × (n-1)` system via sparse LU.

# PowSyBl Correspondence
Matches OpenLoadFlow `DcValueVoltageInitializer`:
`params.voltage_init_mode = Powsybl.LoadFlow.DC_VALUES` with default `provider_parameters`
(`dc_use_transformer_ratio = true`, `dcApproximationType = IGNORE_R`,
`distributed_slack = true`, `balance_type = PROPORTIONAL_TO_GENERATION_P_MAX`).
Verified against PowSyBl using `scripts/extract_powsybl_starting_points.jl`.
"""
function dc_start(
    model::POPModel;
    use_transformer_ratio::Bool = true,
    dc_approx::Symbol = :ignore_r,
    distributed_slack::Bool = true,
    balance_type::Symbol = :proportional_to_generation_p_max,
    consistent_slacks::Bool = false,
)::Point
    θ = dc_angles(
        model.data;
        use_transformer_ratio,
        dc_approx,
        distributed_slack,
        balance_type,
    )
    return point_from_polar(model, ones(Float64, model.var_map.n_buses), θ; consistent_slacks)
end
