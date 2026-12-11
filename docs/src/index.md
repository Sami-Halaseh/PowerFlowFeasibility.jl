# PowerFlowFeasibility.jl

Documentation for `PowerFlowFeasibility.jl` — a global optimization pipeline for AC load flow analysis built on `Powsybl.jl`.

## Quick Start: Newton-Raphson vs. Multi-Start NLP (IEEE 14-Bus)

```julia
using PowerFlowFeasibility
using Powsybl
using JuMP
using Ipopt

# Load a benchmark grid and run load flow via standard Newton-Raphson in Powsybl
net = Powsybl.Network.create_ieee14()
_ = Powsybl.LoadFlow.run_ac(net, Powsybl.LoadFlow.load_flow_parameters())

# Build the load flow model as polynomial optimization problem
pop = build_pop_model(net; loss = :l2)

# Instantiate the quadratic JuMP NLP model once and solve with Ipopt from each starting point
jm = build_jump_model(pop, Ipopt.Optimizer)
set_silent(jm)
set_attribute(jm, "sb", "yes") # suppress Ipopt's C++ startup banner

for mode in (:flat, :dc, :voltage_magnitude, :full_voltage)
    pt0 = starting_point(pop, mode; consistent_slacks = true)
    set_start_point!(jm, pt0)
    optimize!(jm)

    sol = extract_point(pop, jm)
    println(rpad(mode, 18), " | status = ", termination_status(jm),
            " | obj = ", round(objective_value(jm); sigdigits = 3),
            " | V(VL14_0) = ", round(voltage(sol, "VL14_0"); digits = 4))
end
```

See the [API Reference](@ref) for full function and type documentation.
