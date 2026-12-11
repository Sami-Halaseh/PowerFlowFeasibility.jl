using Ipopt
using JuMP
using PowerFlowFeasibility
using Powsybl
using Test

@testset "jump_model.jl" begin
    @testset "Multi-start Ipopt on IEEE9 across all starting points (L2 & L1)" begin
        net = Powsybl.Network.create_ieee9()

        # Reference AC load flow solution from PowSyBl (single-slack, no reactive limits)
        ref_net = Powsybl.Network.create_ieee9()
        params = Powsybl.LoadFlow.load_flow_parameters()
        params.use_reactive_limits = false
        params.distributed_slack = false
        params.transformer_voltage_control_on = false
        params.phase_shifter_regulation_on = false
        params.shunt_compensator_voltage_control_on = false
        params.twt_split_shunt_admittance = false
        @test Powsybl.LoadFlow.run_ac(ref_net, params).component_results.status[1] == Powsybl.LoadFlow.CONVERGED

        prev_pu = Powsybl.Network.per_unit
        Powsybl.Network.per_unit = true
        ref_buses = Powsybl.Network.get_buses(ref_net)
        Powsybl.Network.per_unit = prev_pu
        ref_v = Dict{String, ComplexF64}(
            r.id => r.v_mag * cis(r.v_angle) for r in eachrow(ref_buses)
        )

        modes = (:flat, :dc, :voltage_magnitude, :full_voltage)

        for (loss, obj_tol) in ((:l2, 1e-10), (:l1, 1e-6))
            pop = build_pop_model(net; loss)
            jm = build_jump_model(pop, Ipopt.Optimizer)
            set_silent(jm)
            # This suppresses the annoying Ipopt banner - for some reason it ignores set_silent
            set_attribute(jm, "sb", "yes")

            for mode in modes
                pt0 = starting_point(pop, mode; consistent_slacks = true)
                set_start_point!(jm, pt0)
                @test start_value.(jm[:x]) == pt0.values

                optimize!(jm)
                @test termination_status(jm) in (MOI.LOCALLY_SOLVED, MOI.ALMOST_LOCALLY_SOLVED)
                @test objective_value(jm) <= obj_tol

                sol = extract_point(pop, jm)
                sub = pop.variables => sol.values
                @test maximum(abs(h(sub)) for h in pop.equality_constraints) <= 1e-6
                @test minimum(g(sub) for g in pop.inequality_constraints) >= -1e-6
                @test maximum(abs(voltage(sol, bid) - v) for (bid, v) in ref_v) <= 1e-5
            end
        end
    end

    @testset "Relaxation constraint toggle, start kwarg & guards" begin
        net9 = Powsybl.Network.create_ieee9()
        pop_l1 = build_pop_model(net9; loss = :l1)
        pt0 = full_voltage_start(pop_l1; consistent_slacks = true)

        jm_local = build_jump_model(pop_l1; start = pt0)
        @test length(jm_local[:eq]) == length(pop_l1.equality_constraints)
        @test length(jm_local[:ineq]) == length(pop_l1.inequality_constraints)
        @test start_value.(jm_local[:x]) == pt0.values

        jm_all = build_jump_model(pop_l1; include_relaxation_constraints = true)
        @test length(jm_all[:eq]) == length(all_equality_constraints(pop_l1))
        @test length(jm_all[:ineq]) == length(all_inequality_constraints(pop_l1))

        pop_l2 = build_pop_model(net9; loss = :l2)
        @test_throws DimensionMismatch set_start_point!(jm_local, flat_start(pop_l2))
        @test_throws DimensionMismatch extract_point(pop_l2, jm_local)
    end
end
