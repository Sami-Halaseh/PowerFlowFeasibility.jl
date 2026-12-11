using PowerFlowFeasibility
using Powsybl
using Test

Powsybl.LibPowsybl.set_config_read(false)

include(joinpath(@__DIR__, "..", "scripts", "extract_powsybl_starting_points.jl"))

# Inject a `Point`'s (V, θ) into a PowSyBl network via XIIDM export/reload so it can be
# passed into `Powsybl.LoadFlow.run_ac` with `voltage_init_mode = PREVIOUS_VALUES`.
function _load_network_with_custom_start(net::Powsybl.Network.NetworkHandle, pt::Point)
    bb = Powsybl.Network.get_bus_breaker_view_buses(net, false, ["voltage_level_id", "bus_id"])
    vls = Powsybl.Network.get_voltage_levels(net, false, ["nominal_v"])
    vl_nom = Dict(String(vls.id[r]) => Float64(vls.nominal_v[r]) for r in 1:size(vls, 1))

    bb_targets = Dict{String, Tuple{Float64, Float64}}()
    for r in 1:size(bb, 1)
        bid = String(bb.bus_id[r])
        haskey(pt.model.var_map.bus_to_idx, bid) || continue
        vc = voltage(pt, bid)
        v_kv = abs(vc) * vl_nom[String(bb.voltage_level_id[r])]
        ang_deg = rad2deg(angle(vc))
        bb_targets[String(bb.id[r])] = (v_kv, ang_deg)
    end

    tmp = tempname() * ".xiidm"
    try
        Powsybl.Network.save(net, tmp, "XIIDM")
        xml = read(tmp, String)
        xml_patched = replace(xml, r"<iidm:bus\b[^>]*/>" => function (tag)
            m = match(r"id=\"([^\"]+)\"", tag)
            m === nothing && return tag
            bb_id = m.captures[1]
            haskey(bb_targets, bb_id) || return tag
            v_kv, ang_deg = bb_targets[bb_id]
            s = replace(tag, r"v=\"[^\"]*\"" => "v=\"$(repr(v_kv))\"")
            s = replace(s, r"angle=\"[^\"]*\"" => "angle=\"$(repr(ang_deg))\"")
            return s
        end)
        write(tmp, xml_patched)
        return Powsybl.Network.load(tmp)
    finally
        isfile(tmp) && rm(tmp)
    end
end

@testset "starting_points" begin
    @testset "Exact parity with PowSyBl extraction script (IEEE9, IEEE14, Eurostag)" begin
        for (name, net_fn, pin_slack) in (
            ("IEEE9", Powsybl.Network.create_ieee9, false),
            ("IEEE14", Powsybl.Network.create_ieee14, false),
            ("Eurostag", Powsybl.Network.create_eurostag_tutorial_example1, true),
        )
            pop = build_pop_model(net_fn(); loss = :l2)
            slack_id = pin_slack ? pop.var_map.idx_to_buses[pop.var_map.slack_idx][1] : nothing
            ref = extract_all_powsybl_starting_points(net_fn; slack_bus_id = slack_id)

            starts = Dict(
                :flat              => flat_start(pop),
                :dc                => dc_start(pop),
                :voltage_magnitude => voltage_magnitude_start(pop),
                :full_voltage      => full_voltage_start(pop),
            )

            @testset "$name" begin
                for mode in (:flat, :dc, :voltage_magnitude, :full_voltage)
                    pt = starts[mode]
                    pt_disp = starting_point(pop, mode)
                    @test Vector(pt) == Vector(pt_disp)

                    r = ref[mode]
                    max_dvr = 0.0
                    max_dvi = 0.0
                    for k in eachindex(r.id)
                        vc = voltage(pt, r.id[k])
                        max_dvr = max(max_dvr, abs(real(vc) - r.vr[k]))
                        max_dvi = max(max_dvi, abs(imag(vc) - r.vi[k]))
                    end
                    @test max_dvr <= 1e-12
                    @test max_dvi <= 1e-12
                end
            end
        end
    end

    @testset "PowSyBl AC LoadFlow convergence from custom starting points (IEEE9)" begin
        pop = build_pop_model(Powsybl.Network.create_ieee9(); loss = :l2)
        for mode in (:flat, :dc, :voltage_magnitude, :full_voltage)
            pt = starting_point(pop, mode)
            net_custom = _load_network_with_custom_start(Powsybl.Network.create_ieee9(), pt)

            # Confirm the custom starting point was actually loaded into PowSyBl buses
            prev_pu = Powsybl.Network.per_unit
            Powsybl.Network.per_unit = true
            buses_before = try
                Powsybl.Network.get_buses(net_custom, false, ["v_mag", "v_angle"])
            finally
                Powsybl.Network.per_unit = prev_pu
            end
            for r in 1:size(buses_before, 1)
                vc = voltage(pt, buses_before.id[r])
                @test buses_before.v_mag[r] ≈ abs(vc) atol = 1e-12
                @test buses_before.v_angle[r] ≈ angle(vc) atol = 1e-12
            end

            # Run AC load flow starting from our custom point (PREVIOUS_VALUES)
            params = Powsybl.LoadFlow.load_flow_parameters()
            params.voltage_init_mode = Powsybl.LoadFlow.PREVIOUS_VALUES
            params.provider_parameters = Dict{String, String}()
            res = Powsybl.LoadFlow.run_ac(net_custom, params)
            @test res.component_results.status[1] == Powsybl.LoadFlow.CONVERGED
        end
    end

    @testset "Consistent slacks & option variants" begin
        for loss in (:l2, :l1)
            pop = build_pop_model(Powsybl.Network.create_ieee9(); loss)
            for mode in (:flat, :dc, :voltage_magnitude, :full_voltage)
                pt = starting_point(pop, mode; consistent_slacks = true)
                sub = pop.variables => Vector(pt)
                @test maximum(abs(h(sub)) for h in all_equality_constraints(pop)) <= 1e-13
            end
        end

        pop9 = build_pop_model(Powsybl.Network.create_ieee9(); loss = :l2)
        pt_ig = dc_start(pop9; dc_approx = :ignore_g, distributed_slack = false)
        @test pt_ig.values[pop9.var_map.n_buses + pop9.var_map.slack_idx] == 0.0

        pt_tp = full_voltage_start(pop9; balance_type = :proportional_to_generation_p, use_transformer_ratio = false)
        @test pt_tp.values[pop9.var_map.n_buses + pop9.var_map.slack_idx] == 0.0

        pt_eff = voltage_magnitude_start(pop9; effective_ratio = true)
        @test all(isfinite, Vector(pt_eff))

        @test_throws ArgumentError starting_point(pop9, :bogus)
        @test_throws ArgumentError dc_start(pop9; dc_approx = :bad)
        @test_throws ArgumentError dc_start(pop9; balance_type = :bad)
        @test_throws ArgumentError voltage_magnitude_start(pop9; low_impedance_threshold = -1.0)
    end
end
