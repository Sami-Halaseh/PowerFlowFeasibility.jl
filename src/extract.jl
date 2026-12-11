# Execute `f()` with `Powsybl.Network` temporarily configured for `s_base` MVA per-unit queries,
# restoring previous module globals afterwards.
function _with_per_unit(f::Function; s_base::Real = 100.0)
    prev_pu = Powsybl.Network.per_unit
    prev_sn = Powsybl.Network.nominal_apparent_power
    Powsybl.Network.per_unit = true
    Powsybl.Network.nominal_apparent_power = Float64(s_base)
    try
        return f()
    finally
        Powsybl.Network.per_unit = prev_pu
        Powsybl.Network.nominal_apparent_power = prev_sn
    end
end

# Union-Find helper used when merging buses connected by low-impedance branches.
function _uf_find!(parent::Vector{Int}, x::Int)
    while parent[x] != x
        parent[x] = parent[parent[x]]
        x = parent[x]
    end
    return x
end

# Resolve the slack bus index in `bus_to_idx` (main connected/synchronous component):
# 1. Explicit `slack_bus_id` override if provided by the caller.
# 2. PowSyBl `slackTerminal` network extension (standard in IEEE & XIIDM exports).
# 3. Fallback: bus of a connected voltage-regulating generator with highest nominal voltage
#    (ties broken by `max_p`), so `V_sp[slack_idx]` is guaranteed to be defined.
function _resolve_slack_idx(
    network::Powsybl.Network.NetworkHandle,
    bus_to_idx::Dict{String, Int},
    gens,
    slack_bus_id::Union{Nothing, AbstractString},
)
    if slack_bus_id !== nothing
        haskey(bus_to_idx, slack_bus_id) ||
            throw(ArgumentError("Specified slack_bus_id '$slack_bus_id' is not in the main network component."))
        return bus_to_idx[slack_bus_id]
    end

    st = Powsybl.Network.get_extensions(network, "slackTerminal")
    for bus_id in (st.bus_id::Vector{String})
        idx = get(bus_to_idx, bus_id, 0)
        idx > 0 && return idx
    end

    vls = Powsybl.Network.get_voltage_levels(network, false, ["nominal_v"])
    vl_ids = vls.id::Vector{String}
    vl_nom = Dict{String, Float64}(vl_ids[i] => vls.nominal_v[i] for i in eachindex(vl_ids))

    g_conn = gens.connected::Vector{Bool}
    g_reg = gens.voltage_regulator_on::Vector{Bool}
    g_bus = gens.bus_id::Vector{String}
    g_vl = gens.voltage_level_id::Vector{String}
    g_maxp = gens.max_p

    best_idx, best_key = 0, (-Inf, -Inf)
    for r in eachindex(g_conn)
        (g_conn[r] && g_reg[r]) || continue
        idx = get(bus_to_idx, g_bus[r], 0)
        idx == 0 && continue
        mp = g_maxp[r]
        key = (get(vl_nom, g_vl[r], 0.0), isfinite(mp) ? mp : 0.0)
        if best_idx == 0 || key > best_key
            best_idx, best_key = idx, key
        end
    end
    best_idx > 0 && return best_idx
    throw(ArgumentError("Could not determine a slack bus with a voltage setpoint; pass `slack_bus_id` explicitly."))
end

"""
    extract_network_data(network::Powsybl.Network.NetworkHandle;
                         s_base::Real = 100.0,
                         slack_bus_id::Union{Nothing, AbstractString} = nothing,
                         low_impedance_mode::Union{Symbol, AbstractString} = :error,
                         low_impedance_threshold::Real = 1e-8) -> NetworkData

Extract per-unit sparse bus admittances (`Y_diag`, `Y_off`), branch π-models, generator
records, neighbor lists, and bus setpoints from a PowSyBl network.
"""
function extract_network_data(
    network::Powsybl.Network.NetworkHandle;
    s_base::Real = 100.0,
    slack_bus_id::Union{Nothing, AbstractString} = nothing,
    low_impedance_mode::Union{Symbol, AbstractString} = :error,
    low_impedance_threshold::Real = 1e-8,
)::NetworkData
    low_imp_sym = Symbol(lowercase(String(low_impedance_mode)))
    low_imp_sym in (:ignore, :error, :merge) ||
        throw(ArgumentError("Unsupported low_impedance_mode '$low_impedance_mode'; expected :ignore, :error, or :merge."))
    low_imp_tol = Float64(low_impedance_threshold)
    low_imp_tol >= 0.0 || throw(ArgumentError("low_impedance_threshold must be non-negative (got $low_impedance_threshold)."))
    s_base_f = Float64(s_base)

    return _with_per_unit(; s_base = s_base_f) do
        # 1. Energized BusView buses in the main connected & synchronous component (0, 0).
        buses_df = Powsybl.Network.get_buses(
            network, false, ["v_mag", "connected_component", "synchronous_component"]
        )
        b_ids = buses_df.id::Vector{String}
        b_vmag, b_cc, b_sc = buses_df.v_mag, buses_df.connected_component, buses_df.synchronous_component
        keep = [i for i in eachindex(b_ids) if b_cc[i] == 0 && b_sc[i] == 0]
        n_raw = length(keep)
        n_raw > 0 || throw(ArgumentError("Network contains no energized buses in main component (0, 0)."))
        bus_to_idx = Dict{String, Int}(b_ids[keep[idx]] => idx for idx in 1:n_raw)
        v_mag_init_raw = Float64[b_vmag[keep[idx]] for idx in 1:n_raw]

        # Fetch branch tables early so `:error` / `:merge` low-impedance handling runs before
        # building `Y_diag`, `Y_off`, and bus injections.
        lines = Powsybl.Network.get_lines(
            network, false, ["r", "x", "g1", "b1", "g2", "b2", "bus1_id", "bus2_id", "connected1", "connected2"]
        )
        l_ids = lines.id::Vector{String}
        l_c1, l_c2 = lines.connected1::Vector{Bool}, lines.connected2::Vector{Bool}
        l_b1, l_b2 = lines.bus1_id::Vector{String}, lines.bus2_id::Vector{String}
        l_r, l_x, l_g1, l_sh_b1, l_g2, l_sh_b2 = lines.r, lines.x, lines.g1, lines.b1, lines.g2, lines.b2

        twts = Powsybl.Network.get_2_windings_transformers(
            network, false,
            ["rho", "alpha", "r_at_current_tap", "x_at_current_tap", "g_at_current_tap", "b_at_current_tap",
             "bus1_id", "bus2_id", "connected1", "connected2"],
        )
        t_ids = twts.id::Vector{String}
        t_c1, t_c2 = twts.connected1::Vector{Bool}, twts.connected2::Vector{Bool}
        t_b1, t_b2 = twts.bus1_id::Vector{String}, twts.bus2_id::Vector{String}
        t_rho, t_alpha = twts.rho, twts.alpha
        t_r, t_x, t_g, t_b = twts.r_at_current_tap, twts.x_at_current_tap, twts.g_at_current_tap, twts.b_at_current_tap

        # 2. Low-impedance branch handling (`|z| <= low_impedance_threshold`).
        line_merged = falses(length(l_c1))
        twt_merged = falses(length(t_c1))
        n = n_raw
        v_mag_init = v_mag_init_raw

        if low_imp_sym == :error || low_imp_sym == :merge
            parent = collect(1:n_raw)
            any_merged = false

            for r in eachindex(l_c1)
                (l_c1[r] && l_c2[r]) || continue
                i, k = get(bus_to_idx, l_b1[r], 0), get(bus_to_idx, l_b2[r], 0)
                (i == 0 || k == 0) && continue
                z = hypot(l_r[r], l_x[r])
                if z <= low_imp_tol
                    if low_imp_sym == :error
                        throw(ArgumentError(
                            "Line '$(l_ids[r])' has |z| = $z <= low_impedance_threshold ($low_imp_tol). " *
                            "Use `low_impedance_mode = :merge` or `:ignore`."
                        ))
                    else
                        ri, rk = _uf_find!(parent, i), _uf_find!(parent, k)
                        ri != rk && (parent[max(ri, rk)] = min(ri, rk); any_merged = true)
                        line_merged[r] = true
                    end
                end
            end

            for r in eachindex(t_c1)
                (t_c1[r] && t_c2[r]) || continue
                i, k = get(bus_to_idx, t_b1[r], 0), get(bus_to_idx, t_b2[r], 0)
                (i == 0 || k == 0) && continue
                z = hypot(t_r[r], t_x[r])
                if z <= low_imp_tol
                    if low_imp_sym == :error
                        throw(ArgumentError(
                            "2WT '$(t_ids[r])' has |z| = $z <= low_impedance_threshold ($low_imp_tol). " *
                            "Use `low_impedance_mode = :merge` or `:ignore`."
                        ))
                    else
                        if !(isapprox(t_rho[r], 1.0; atol = 1e-6) && isapprox(t_alpha[r], 0.0; atol = 1e-6))
                            throw(ArgumentError(
                                "Cannot merge low-impedance 2WT '$(t_ids[r])' with non-unit complex tap " *
                                "(rho=$(t_rho[r]), alpha=$(t_alpha[r]) rad)."
                            ))
                        end
                        ri, rk = _uf_find!(parent, i), _uf_find!(parent, k)
                        ri != rk && (parent[max(ri, rk)] = min(ri, rk); any_merged = true)
                        twt_merged[r] = true
                    end
                end
            end

            if any_merged
                root_to_new = Dict{Int, Int}()
                v_mag_merged = Float64[]
                for raw_i in 1:n_raw
                    root = _uf_find!(parent, raw_i)
                    new_i = get!(root_to_new, root) do
                        push!(v_mag_merged, v_mag_init_raw[root])
                        return length(v_mag_merged)
                    end
                    if !isfinite(v_mag_merged[new_i]) && isfinite(v_mag_init_raw[raw_i])
                        v_mag_merged[new_i] = v_mag_init_raw[raw_i]
                    end
                end
                for (bid, raw_i) in bus_to_idx
                    bus_to_idx[bid] = root_to_new[_uf_find!(parent, raw_i)]
                end
                n = length(v_mag_merged)
                v_mag_init = v_mag_merged
            end
        end

        Y_diag = zeros(ComplexF64, n)
        Y_off = Dict{Tuple{Int, Int}, ComplexF64}()
        nbrs = [Int[] for _ in 1:n]
        branches = BranchData[]
        sizehint!(branches, length(l_c1) + length(t_c1))

        # 3. Fixed bus shunts.
        shunts = Powsybl.Network.get_shunt_compensators(network, false, ["g", "b", "bus_id", "connected"])
        sh_conn, sh_bus = shunts.connected::Vector{Bool}, shunts.bus_id::Vector{String}
        sh_g, sh_b = shunts.g, shunts.b
        for r in eachindex(sh_conn)
            sh_conn[r] || continue
            i = get(bus_to_idx, sh_bus[r], 0)
            i > 0 && (Y_diag[i] += ComplexF64(sh_g[r], sh_b[r]))
        end

        # 4. AC transmission lines.
        sizehint!(Y_off, 2 * (length(l_c1) + 512))
        for r in eachindex(l_c1)
            (l_c1[r] && l_c2[r]) || continue
            i, k = get(bus_to_idx, l_b1[r], 0), get(bus_to_idx, l_b2[r], 0)
            (i == 0 || k == 0) && continue
            if line_merged[r]
                Y_diag[i] += ComplexF64(l_g1[r] + l_g2[r], l_sh_b1[r] + l_sh_b2[r])
                continue
            end
            z_c = ComplexF64(l_r[r], l_x[r])
            iszero(z_c) && throw(ArgumentError("Line '$(l_ids[r])' has exact zero impedance (r = x = 0)."))
            y = inv(z_c)
            Y_diag[i] += y + ComplexF64(l_g1[r], l_sh_b1[r])
            Y_diag[k] += y + ComplexF64(l_g2[r], l_sh_b2[r])
            if i != k
                Y_off[(i, k)] = get(Y_off, (i, k), zero(ComplexF64)) - y
                Y_off[(k, i)] = get(Y_off, (k, i), zero(ComplexF64)) - y
                push!(nbrs[i], k); push!(nbrs[k], i)
                push!(branches, BranchData(
                    i, k, Float64(l_r[r]), Float64(l_x[r]),
                    Float64(l_g1[r]), Float64(l_sh_b1[r]), Float64(l_g2[r]), Float64(l_sh_b2[r]),
                    1.0, 0.0, false,
                ))
            else
                Y_diag[i] -= 2y
            end
        end

        # 5. Two-winding transformers.
        for r in eachindex(t_c1)
            (t_c1[r] && t_c2[r]) || continue
            i, k = get(bus_to_idx, t_b1[r], 0), get(bus_to_idx, t_b2[r], 0)
            (i == 0 || k == 0) && continue
            y_sh = ComplexF64(t_g[r], t_b[r])
            if twt_merged[r]
                Y_diag[i] += y_sh
                continue
            end
            z_c = ComplexF64(t_r[r], t_x[r])
            iszero(z_c) && throw(ArgumentError("2WT '$(t_ids[r])' has exact zero impedance (r = x = 0)."))
            y = inv(z_c)
            tap = t_rho[r] * cis(t_alpha[r])
            Y_diag[i] += (y + y_sh) * abs2(tap)
            Y_diag[k] += y
            if i != k
                Y_off[(i, k)] = get(Y_off, (i, k), zero(ComplexF64)) - y * conj(tap)
                Y_off[(k, i)] = get(Y_off, (k, i), zero(ComplexF64)) - y * tap
                push!(nbrs[i], k); push!(nbrs[k], i)
                push!(branches, BranchData(
                    i, k, Float64(t_r[r]), Float64(t_x[r]),
                    Float64(t_g[r]), Float64(t_b[r]), 0.0, 0.0,
                    Float64(t_rho[r]), Float64(t_alpha[r]), true,
                ))
            else
                Y_diag[i] -= y * (tap + conj(tap))
            end
        end

        for i in 1:n; sort!(unique!(nbrs[i])); end

        # 6. Loads & generators -> net bus active/reactive injections and voltage setpoints.
        P_sp, Q_sp, V_sp = zeros(Float64, n), zeros(Float64, n), fill(NaN, n)
        has_local_v_reg = falses(n)

        loads = Powsybl.Network.get_loads(network, false, ["p0", "q0", "bus_id", "connected"])
        ld_conn, ld_bus, ld_p0, ld_q0 = loads.connected::Vector{Bool}, loads.bus_id::Vector{String}, loads.p0, loads.q0
        for r in eachindex(ld_conn)
            ld_conn[r] || continue
            i = get(bus_to_idx, ld_bus[r], 0)
            if i > 0
                P_sp[i] -= ld_p0[r]
                Q_sp[i] -= ld_q0[r]
            end
        end

        gens = Powsybl.Network.get_generators(
            network, false,
            ["target_p", "target_q", "target_v", "min_p", "max_p", "voltage_regulator_on",
             "regulated_bus_id", "voltage_level_id", "bus_id", "connected"],
        )
        g_conn, g_reg = gens.connected::Vector{Bool}, gens.voltage_regulator_on::Vector{Bool}
        g_bus, g_reg_bus = gens.bus_id::Vector{String}, gens.regulated_bus_id::Vector{String}
        g_tp, g_tq, g_tv = gens.target_p, gens.target_q, gens.target_v
        g_minp, g_maxp = gens.min_p, gens.max_p

        generators = GeneratorData[]
        sizehint!(generators, length(g_conn))
        for r in eachindex(g_conn)
            g_conn[r] || continue
            i = get(bus_to_idx, g_bus[r], 0)
            i == 0 && continue
            P_sp[i] += g_tp[r]
            reg_j = 0
            if g_reg[r]
                has_local_v_reg[i] = true
                reg_id = isempty(g_reg_bus[r]) ? g_bus[r] : g_reg_bus[r]
                reg_j = get(bus_to_idx, reg_id, 0)
                if reg_j > 0
                    tv = g_tv[r]
                    if !isnan(V_sp[reg_j]) && !isapprox(V_sp[reg_j], tv; atol = 1e-6)
                        throw(ArgumentError("Conflicting voltage setpoints at bus '$reg_id': $(V_sp[reg_j]) vs $tv p.u."))
                    end
                    V_sp[reg_j] = tv
                end
            else
                tq = g_tq[r]
                isfinite(tq) && (Q_sp[i] += tq)
            end
            push!(generators, GeneratorData(
                i, Float64(g_tp[r]), Float64(g_tq[r]),
                Float64(g_minp[r]), Float64(g_maxp[r]), Float64(g_tv[r]),
                g_reg[r], reg_j,
            ))
        end

        s_idx = _resolve_slack_idx(network, bus_to_idx, gens, slack_bus_id)
        if isnan(V_sp[s_idx])
            v_init = v_mag_init[s_idx]
            V_sp[s_idx] = (isfinite(v_init) && v_init > 0.0) ? v_init : 1.0
        end

        v_idxs = findall(!isnan, V_sp)
        nonslack_idxs = [i for i in 1:n if i != s_idx]
        pq_idxs = [i for i in 1:n if i != s_idx && !has_local_v_reg[i]]

        # Build reverse mapping `idx_to_buses[i]` in original PowSyBl BusView order.
        idx_to_buses = [String[] for _ in 1:n]
        for raw_i in 1:n_raw
            bid = b_ids[keep[raw_i]]
            push!(idx_to_buses[bus_to_idx[bid]], bid)
        end

        return NetworkData(
            n, s_idx, v_idxs, nonslack_idxs, pq_idxs,
            P_sp, Q_sp, V_sp, Y_diag, Y_off, nbrs,
            branches, generators, bus_to_idx, idx_to_buses,
            s_base_f, low_imp_tol,
        )
    end
end
