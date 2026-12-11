"""
    full_voltage_start(model::POPModel;
                       low_impedance_threshold::Real = model.data.low_impedance_threshold,
                       effective_ratio::Bool = false,
                       use_transformer_ratio::Bool = true,
                       dc_approx::Symbol = :ignore_r,
                       distributed_slack::Bool = true,
                       balance_type::Symbol = :proportional_to_generation_p_max,
                       consistent_slacks::Bool = false) -> Point

Compute a full-voltage starting `Point` combining linearly interpolated voltage magnitudes
and DC power-flow angles in rectangular coordinates `VR_i = v_i * cos(θ_i)`,
`VI_i = v_i * sin(θ_i)`.

# Approach
Decouples magnitude and angle initialization by independently running the harmonic linear
V-initializer (`voltage_magnitude_start`) for `v` and the sparse DC power-flow solve
(`dc_start`) for `θ`, then combining them via `point_from_polar`.

# PowSyBl Correspondence
Matches OpenLoadFlow `FullVoltageInitializer`:
`params.provider_parameters = Dict("voltageInitModeOverride" => "FULL_VOLTAGE")`.
Verified against PowSyBl using `scripts/extract_powsybl_starting_points.jl`.
"""
function full_voltage_start(
    model::POPModel;
    low_impedance_threshold::Real = model.data.low_impedance_threshold,
    effective_ratio::Bool = false,
    use_transformer_ratio::Bool = true,
    dc_approx::Symbol = :ignore_r,
    distributed_slack::Bool = true,
    balance_type::Symbol = :proportional_to_generation_p_max,
    consistent_slacks::Bool = false,
)::Point
    v = voltage_magnitudes(model.data; low_impedance_threshold, effective_ratio)
    θ = dc_angles(
        model.data;
        use_transformer_ratio,
        dc_approx,
        distributed_slack,
        balance_type,
    )
    return point_from_polar(model, v, θ; consistent_slacks)
end
