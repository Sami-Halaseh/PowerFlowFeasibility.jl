# Reference script to extract exact pre-Newton-Raphson starting points directly from
# PowSyBl OpenLoadFlow for any built-in network (default: IEEE 9-bus).
#
# How it works:
#   OpenLoadFlow requires `maxNewtonRaphsonIterations >= 1`. To extract the exact
#   `VoltageInitializer` output x0 without running a Newton step, we enable
#   `stateVectorScalingMode = MAX_VOLTAGE_CHANGE` with `maxDv = maxDphi = 1e-300`,
#   which clamps Δx to <= 1e-300 (underflowing to 0.0 when subtracted from O(1) voltages),
#   and set `alwaysUpdateNetwork = true` so x0 is written back to the IIDM buses.
#
# Usage:
#   julia --project=. scripts/extract_powsybl_starting_points.jl

using Powsybl

const POWSYBL_STARTING_POINT_MODES = (
    (:flat,              Powsybl.LoadFlow.UNIFORM_VALUES, nothing),
    (:dc,                Powsybl.LoadFlow.DC_VALUES,      nothing),
    (:voltage_magnitude, Powsybl.LoadFlow.UNIFORM_VALUES, "VOLTAGE_MAGNITUDE"),
    (:full_voltage,      Powsybl.LoadFlow.UNIFORM_VALUES, "FULL_VOLTAGE"),
)

_snap_zero(x::Float64) = abs(x) < 1e-100 ? 0.0 : x

"""
    extract_powsybl_starting_point(net_fn, voltage_init_mode, override_str = nothing; s_base = 100.0)

Run PowSyBl OpenLoadFlow on a fresh network from `net_fn()` with a frozen NR step to
extract the exact pre-iteration bus voltage profile `(id, v_mag, v_angle, vr, vi)` in p.u.
and radians.
"""
function extract_powsybl_starting_point(
    net_fn::Function,
    voltage_init_mode::Powsybl.LoadFlow.VoltageInitMode,
    override_str::Union{Nothing, String} = nothing;
    s_base::Real = 100.0,
    slack_bus_id::Union{Nothing, String} = nothing,
)
    net = net_fn()
    params = Powsybl.LoadFlow.load_flow_parameters()
    params.voltage_init_mode = voltage_init_mode
    pp = Dict{String, String}(
        "maxNewtonRaphsonIterations" => "1",
        "alwaysUpdateNetwork" => "true",
        "stateVectorScalingMode" => "MAX_VOLTAGE_CHANGE",
        "maxVoltageChangeStateVectorScalingMaxDv" => "1e-300",
        "maxVoltageChangeStateVectorScalingMaxDphi" => "1e-300",
    )
    if override_str !== nothing
        pp["voltageInitModeOverride"] = override_str
    end
    if slack_bus_id !== nothing
        params.read_slack_bus = false
        pp["slackBusSelectionMode"] = "NAME"
        pp["slackBusesIds"] = slack_bus_id
    end
    params.provider_parameters = pp
    Powsybl.LoadFlow.run_ac(net, params)

    prev_pu = Powsybl.Network.per_unit
    prev_sn = Powsybl.Network.nominal_apparent_power
    Powsybl.Network.per_unit = true
    Powsybl.Network.nominal_apparent_power = Float64(s_base)
    buses = try
        Powsybl.Network.get_buses(net, false, ["v_mag", "v_angle", "connected_component", "synchronous_component"])
    finally
        Powsybl.Network.per_unit = prev_pu
        Powsybl.Network.nominal_apparent_power = prev_sn
    end

    vmag = _snap_zero.(Float64.(buses.v_mag))
    vang = _snap_zero.(Float64.(buses.v_angle))
    vr = _snap_zero.(vmag .* cos.(vang))
    vi = _snap_zero.(vmag .* sin.(vang))
    return (id = String.(buses.id), v_mag = vmag, v_angle = vang, vr = vr, vi = vi)
end

function extract_all_powsybl_starting_points(
    net_fn::Function = Powsybl.Network.create_ieee9;
    s_base::Real = 100.0,
    slack_bus_id::Union{Nothing, String} = nothing,
)
    return Dict(
        mode => extract_powsybl_starting_point(net_fn, vim, ov; s_base, slack_bus_id)
        for (mode, vim, ov) in POWSYBL_STARTING_POINT_MODES
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    Powsybl.LibPowsybl.set_config_read(false)
    res = extract_all_powsybl_starting_points(Powsybl.Network.create_ieee9)
    for (mode, _, _) in POWSYBL_STARTING_POINT_MODES
        d = res[mode]
        println("\n=== IEEE 9-bus: :$mode ===")
        for i in eachindex(d.id)
            println("  ", rpad(d.id[i], 8),
                "  V = ", round(d.v_mag[i]; digits = 8), " pu",
                "   θ = ", round(d.v_angle[i]; digits = 8), " rad",
                "   VR = ", round(d.vr[i]; digits = 8),
                "   VI = ", round(d.vi[i]; digits = 8))
        end
    end
end
