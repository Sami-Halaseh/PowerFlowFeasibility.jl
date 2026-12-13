# Correlative- and term-sparsity pattern analysis for POPModel.
# Adapted from TSSOS (all_sparsity.jl, term_sparsity.jl, chordal_extension.jl, clique_merge.jl)
# following Magron & Wang, "Sparse Polynomial Optimization: Theory and Practice" (Ch. 3, 7, 8).

const _VALID_CS_MODES = (:MF, :MD, :NC, :none)
const _VALID_TS_MODES = (:block, :MF, :MD, :none)

function _add_clique!(G::Graphs.SimpleGraph, nodes::AbstractVector{<:Integer})
    k = length(nodes)
    @inbounds for i in 1:(k - 1), j in (i + 1):k
        Graphs.add_edge!(G, Int(nodes[i]), Int(nodes[j]))
    end
    return G
end

function _chordal_cliques!(G::Graphs.SimpleGraph; method::Symbol = :MF, minimize::Bool = false)
    alg = if method === :MF && minimize
        CliqueTrees.MinimalChordal(CliqueTrees.MF())
    elseif method === :MD && minimize
        CliqueTrees.MinimalChordal(CliqueTrees.MMD())
    elseif method === :MF && !minimize
        CliqueTrees.MF()
    elseif method === :MD && !minimize
        CliqueTrees.MMD()
    else
        throw(ArgumentError("Unsupported chordal extension method :$method; expected :MF or :MD."))
    end

    label, tree = CliqueTrees.cliquetree(G; alg)
    cliques = Vector{Vector{Int}}(undef, length(tree))
    for (i, clique) in enumerate(tree)
        cliques[i] = sort!(Int.(label[clique]))
    end
    # CliqueTrees enumerates tree bags in post-order (children before parents);
    # reversing produces a pre-order satisfying the Running Intersection Property (Eq. 1.8).
    reverse!(cliques)
    return cliques
end

function _max_cliques(G::Graphs.SimpleGraph)
    cliques = [sort!(Int.(c)) for c in Graphs.maximal_cliques(G)]
    sort!(cliques)
    return cliques
end

# MetaGraphs-free greedy block merging (TSSOS clique_merge.jl, Magron & Wang Appendix B.1).
# Merges overlapping blocks (C_i, C_j) maximizing |C_i|^d + |C_j|^d - |C_i ∪ C_j|^d > 0.
function _merge_blocks!(blocks::Vector{Vector{Int}}; d::Int = 3)
    b = [copy(c) for c in blocks]
    while true
        best_w = 0
        best_i = 0
        best_j = 0
        nb = length(b)
        for i in 1:(nb - 1), j in (i + 1):nb
            # Check overlap (both vectors are sorted ascending)
            has_overlap = false
            p, q = 1, 1
            ci, cj = b[i], b[j]
            while p <= length(ci) && q <= length(cj)
                if ci[p] == cj[q]
                    has_overlap = true
                    break
                elseif ci[p] < cj[q]
                    p += 1
                else
                    q += 1
                end
            end
            has_overlap || continue
            u_len = length(union(ci, cj))
            w = length(ci)^d + length(cj)^d - u_len^d
            if w > best_w
                best_w = w
                best_i = i
                best_j = j
            end
        end
        best_w > 0 || break
        b[best_i] = sort!(union(b[best_i], b[best_j]))
        deleteat!(b, best_j)
    end
    return b
end

# Correlative sparsity pattern (csp) graph G^csp and clique decomposition
# (Magron & Wang Ch. 3.1 p. 48; TSSOS all_sparsity.jl:clique_decomp).
function _clique_decomp(
    obj::CompactPoly,
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    n::Int,
    order::Int,
    cs::Symbol,
    scalar_ineq_set::Set{Int},
)::Vector{Vector{Int}}
    cs === :none && return [collect(1:n)]

    G = Graphs.SimpleGraph(n)

    # Objective f: connect variables co-occurring in the same monomial (Condition (i), p. 48)
    for mon in obj.supp
        _add_clique!(G, unique(mon))
    end

    # Inequality constraints g_j (j ∈ [m]):
    # Condition (i): if j ∈ scalar_ineq_set, OR (deg(g_j) > 1 and ceil(deg(g_j)/2) == order),
    #   multiplier is a degree-0 scalar -> term-wise edges only.
    # Condition (ii): otherwise connect all variables appearing in g_j into a single clique.
    for (j, p) in enumerate(ineq_cons)
        deg = maxdeg(p)
        if j in scalar_ineq_set || (deg > 1 && cld(deg, 2) == order)
            for mon in p.supp
                _add_clique!(G, unique(mon))
            end
        else
            _add_clique!(G, poly_vars(p))
        end
    end

    # Equality constraints h_k (k ∈ [l]):
    # Condition (i): if deg(h_k) > 1 and deg(h_k) == 2*order, multiplier is degree-0 scalar -> term-wise edges.
    # Condition (ii): otherwise connect all variables appearing in h_k into a single clique.
    for p in eq_cons
        deg = maxdeg(p)
        if deg > 1 && deg == 2 * order
            for mon in p.supp
                _add_clique!(G, unique(mon))
            end
        else
            _add_clique!(G, poly_vars(p))
        end
    end

    if cs === :NC
        return _max_cliques(G)
    else
        return _chordal_cliques!(G; method = cs, minimize = true)
    end
end

# Partition constraints across cliques, picking the smallest containing clique for each
# constraint; constraints not contained in any clique (or tagged in scalar_ineq_set) go to
# Iprime / Jprime (degree-0 scalar multipliers).
function _assign_constraints(
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    cliques::Vector{Vector{Int}},
    cliquesize::Vector{Int},
    scalar_ineq_set::Set{Int},
)
    cql = length(cliques)
    I = [Int[] for _ in 1:cql]
    J = [Int[] for _ in 1:cql]
    Iprime = Int[]
    Jprime = Int[]

    for (j, p) in enumerate(ineq_cons)
        if j in scalar_ineq_set
            push!(Iprime, j)
            continue
        end
        vars_p = poly_vars(p)
        if isempty(vars_p)
            push!(Iprime, j)
            continue
        end
        best_k = 0
        best_sz = typemax(Int)
        for k in 1:cql
            if cliquesize[k] < best_sz && _is_sorted_subset(vars_p, cliques[k])
                best_k = k
                best_sz = cliquesize[k]
            end
        end
        if best_k == 0
            push!(Iprime, j)
        else
            push!(I[best_k], j)
        end
    end

    for (j, p) in enumerate(eq_cons)
        vars_p = poly_vars(p)
        if isempty(vars_p)
            push!(Jprime, j)
            continue
        end
        best_k = 0
        best_sz = typemax(Int)
        for k in 1:cql
            if cliquesize[k] < best_sz && _is_sorted_subset(vars_p, cliques[k])
                best_k = k
                best_sz = cliquesize[k]
            end
        end
        if best_k == 0
            push!(Jprime, j)
        else
            push!(J[best_k], j)
        end
    end

    return I, J, Iprime, Jprime
end

function _compute_bases(
    cliques::Vector{Vector{Int}},
    I::Vector{Vector{Int}},
    J::Vector{Vector{Int}},
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    order::Int,
)
    cql = length(cliques)
    moment_basis = Vector{Vector{Vector{VarIdx}}}(undef, cql)
    ineq_basis = Vector{Vector{Vector{Vector{VarIdx}}}}(undef, cql)
    eq_basis = Vector{Vector{Vector{Vector{VarIdx}}}}(undef, cql)

    Base.Threads.@threads for k in 1:cql
        cache = Dict{Int, Vector{Vector{VarIdx}}}()
        moment_basis[k] = get!(cache, order) do
            get_basis(cliques[k], order)
        end
        ineq_basis[k] = Vector{Vector{Vector{VarIdx}}}(undef, length(I[k]))
        for (s, j) in enumerate(I[k])
            deg = order - cld(maxdeg(ineq_cons[j]), 2)
            ineq_basis[k][s] = get!(cache, deg) do
                get_basis(cliques[k], deg)
            end
        end
        eq_basis[k] = Vector{Vector{Vector{VarIdx}}}(undef, length(J[k]))
        for (s, j) in enumerate(J[k])
            deg = 2 * order - maxdeg(eq_cons[j])
            eq_basis[k][s] = get!(cache, deg) do
                get_basis(cliques[k], deg)
            end
        end
    end

    return moment_basis, ineq_basis, eq_basis
end

# Initial support C_r^(0) = A ∪ ⋃_k 2 B_{k,0} (Magron & Wang Eq. 7.13 / Eq. 8.1).
function _initial_support(
    obj::CompactPoly,
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    moment_basis::Vector{Vector{Vector{VarIdx}}},
    scalar_ineq_set::Set{Int},
)::Vector{Vector{VarIdx}}
    ksupp = Vector{VarIdx}[]
    append!(ksupp, obj.supp)
    for (j, p) in enumerate(ineq_cons)
        if j in scalar_ineq_set
            for mon in p.supp
                length(mon) > 2 && push!(ksupp, mon)
            end
        else
            append!(ksupp, p.supp)
        end
    end
    for p in eq_cons
        append!(ksupp, p.supp)
    end
    for k in eachindex(moment_basis), mon in moment_basis[k]
        push!(ksupp, sadd(mon, mon))
    end
    return _sort_unique!(ksupp)
end

function _build_moment_ts_graph(
    ksupp_k::Vector{Vector{VarIdx}},
    basis::Vector{Vector{VarIdx}},
)::Graphs.SimpleGraph
    lb = length(basis)
    G = Graphs.SimpleGraph(lb)
    @inbounds for u in 1:(lb - 1), v in (u + 1):lb
        if bfind(ksupp_k, sadd(basis[u], basis[v])) !== nothing
            Graphs.add_edge!(G, u, v)
        end
    end
    return G
end

function _build_ineq_ts_graph(
    ksupp_k::Vector{Vector{VarIdx}},
    cons_supp::Vector{Vector{VarIdx}},
    basis::Vector{Vector{VarIdx}},
)::Graphs.SimpleGraph
    lb = length(basis)
    G = Graphs.SimpleGraph(lb)
    @inbounds for u in 1:(lb - 1), v in (u + 1):lb
        for α in cons_supp
            if bfind(ksupp_k, sadd(basis[u], α, basis[v])) !== nothing
                Graphs.add_edge!(G, u, v)
                break
            end
        end
    end
    return G
end

function _extract_ts_blocks(
    G::Graphs.SimpleGraph,
    ts::Symbol,
    merge_blocks::Bool,
    merge_d::Int,
)::Vector{Vector{Int}}
    if ts === :block
        comps = Graphs.connected_components(G)
        foreach(sort!, comps)
        return comps
    else
        blks = _chordal_cliques!(G; method = ts, minimize = false)
        if merge_blocks
            blks = _merge_blocks!(blks; d = merge_d)
        end
        return blks
    end
end

function _build_eq_block(
    ksupp_k::Vector{Vector{VarIdx}},
    eq_supp::Vector{Vector{VarIdx}},
    ebasis::Vector{Vector{VarIdx}},
)::Vector{Int}
    eblock = Int[]
    @inbounds for (u, mon) in enumerate(ebasis)
        for α in eq_supp
            if bfind(ksupp_k, sadd(mon, α)) !== nothing
                push!(eblock, u)
                break
            end
        end
    end
    return eblock
end

function _compute_ts_step(
    cliques::Vector{Vector{Int}},
    I::Vector{Vector{Int}},
    J::Vector{Vector{Int}},
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    moment_basis::Vector{Vector{Vector{VarIdx}}},
    ineq_basis::Vector{Vector{Vector{Vector{VarIdx}}}},
    eq_basis::Vector{Vector{Vector{Vector{VarIdx}}}},
    ksupp::Union{Nothing, Vector{Vector{VarIdx}}},
    ts::Symbol,
    eq_ts::Symbol,
    merge_blocks::Bool,
    merge_d::Int,
)
    cql = length(cliques)
    moment_blocks = Vector{Vector{Vector{Int}}}(undef, cql)
    ineq_blocks = Vector{Vector{Vector{Vector{Int}}}}(undef, cql)
    eq_blocks = Vector{Vector{Vector{Int}}}(undef, cql)

    Base.Threads.@threads for k in 1:cql
        ksupp_k = (ts === :none && eq_ts === :none) ? nothing :
            Vector{VarIdx}[mon for mon in ksupp if _is_sorted_subset(mon, cliques[k])]

        if ts === :none
            moment_blocks[k] = [collect(1:length(moment_basis[k]))]
            ineq_blocks[k] = [[collect(1:length(ineq_basis[k][s]))] for s in eachindex(I[k])]
        else
            Gm = _build_moment_ts_graph(ksupp_k, moment_basis[k])
            moment_blocks[k] = _extract_ts_blocks(Gm, ts, merge_blocks, merge_d)
            ineq_blocks[k] = Vector{Vector{Vector{Int}}}(undef, length(I[k]))
            for (s, j) in enumerate(I[k])
                Gi = _build_ineq_ts_graph(ksupp_k, ineq_cons[j].supp, ineq_basis[k][s])
                ineq_blocks[k][s] = _extract_ts_blocks(Gi, ts, merge_blocks, merge_d)
            end
        end

        if eq_ts === :none
            eq_blocks[k] = [collect(1:length(eq_basis[k][s])) for s in eachindex(J[k])]
        else
            eq_blocks[k] = [
                _build_eq_block(ksupp_k, eq_cons[j].supp, eq_basis[k][s])
                for (s, j) in enumerate(J[k])
            ]
        end
    end

    return moment_blocks, ineq_blocks, eq_blocks
end

# Activated support C_r^(s) (Magron & Wang Eq. 8.3; TSSOS all_sparsity.jl:solvesdp).
function _collect_activated_support(
    moment_basis::Vector{Vector{Vector{VarIdx}}},
    ineq_basis::Vector{Vector{Vector{Vector{VarIdx}}}},
    eq_basis::Vector{Vector{Vector{Vector{VarIdx}}}},
    moment_blocks::Vector{Vector{Vector{Int}}},
    ineq_blocks::Vector{Vector{Vector{Vector{Int}}}},
    eq_blocks::Vector{Vector{Vector{Int}}},
    ineq_cons::Vector{CompactPoly},
    eq_cons::Vector{CompactPoly},
    I::Vector{Vector{Int}},
    J::Vector{Vector{Int}},
    Iprime::Vector{Int},
    Jprime::Vector{Int},
)::Vector{Vector{VarIdx}}
    supp = Vector{VarIdx}[]
    compact_threshold = 500_000

    for k in eachindex(moment_basis)
        mb = moment_basis[k]
        for blk in moment_blocks[k]
            nb = length(blk)
            @inbounds for u in 1:nb, v in u:nb
                push!(supp, sadd(mb[blk[u]], mb[blk[v]]))
            end
        end
        for (s, j) in enumerate(I[k])
            ib = ineq_basis[k][s]
            csupp = ineq_cons[j].supp
            for blk in ineq_blocks[k][s]
                nb = length(blk)
                @inbounds for u in 1:nb, v in u:nb, α in csupp
                    push!(supp, sadd(ib[blk[u]], α, ib[blk[v]]))
                end
            end
        end
        for (s, j) in enumerate(J[k])
            eb = eq_basis[k][s]
            hsupp = eq_cons[j].supp
            @inbounds for u in eq_blocks[k][s], α in hsupp
                push!(supp, sadd(eb[u], α))
            end
        end
        if length(supp) > compact_threshold
            _sort_unique!(supp)
            compact_threshold = length(supp) + 500_000
        end
    end

    for j in Iprime
        append!(supp, ineq_cons[j].supp)
    end
    for j in Jprime
        append!(supp, eq_cons[j].supp)
    end

    return _sort_unique!(supp)
end

"""
    analyze_sparsity(pop::POPModel, order::Int = 1;
                     cs::Symbol = :MF,
                     ts::Symbol = :block,
                     eq_ts::Symbol = ts,
                     sparse_order::Int = 1,
                     cliques = nothing,
                     scalar_ineqs = Int[],
                     moment_one::Bool = true,
                     merge_blocks::Bool = false,
                     merge_d::Int = 3,
                     include_relaxation_constraints::Bool = true) -> SparsityPattern

Analyze the correlative sparsity (CS) and/or term sparsity (TS) structure of `pop` at
Moment-SOS relaxation order `order` (Magron & Wang, Chapters 3, 7, 8).

# Keyword Arguments
- `cs::Symbol = :MF`: Correlative sparsity mode:
  - `:MF` — minimum fill-in minimal chordal extension of `G^csp` (recommended default)
  - `:MD` — minimum degree minimal chordal extension of `G^csp`
  - `:NC` — non-chordal maximal cliques of `G^csp`
  - `:none` — no correlative sparsity (single clique `1:n`, giving pure TS or dense)
- `ts::Symbol = :block`: Term sparsity mode:
  - `:block` — maximal chordal extension (connected components of `F_{r,k,j}^{(s)}`)
  - `:MF` — approximate smallest chordal extension via minimum fill-in
  - `:MD` — approximate smallest chordal extension via minimum degree
  - `:none` — no term sparsity (single dense PSD block per clique/constraint)
- `eq_ts::Symbol = ts`: Term sparsity mode for equality multipliers (`:none` keeps the full
  equality multiplier basis; any other valid TS symbol prunes inactive basis monomials).
- `sparse_order::Int = 1`: Number of TS support+chordal extension iterations `s >= 1`
  (stops early if the block structure stabilizes; ignored when `ts === :none`).
- `cliques = nothing`: Optional custom variable cliques `Vector{Vector{Int}}` (overrides `cs`
  and records `pattern.cs === :custom`).
- `scalar_ineqs = Int[]`: 1-based indices into the active inequality list to route directly to
  `Iprime` (degree-0 nonnegative scalar multipliers `λ_j >= 0`).
- `moment_one::Bool = true`: Enforce an order-1 dense moment matrix `M_1(y, I_k) ⪰ 0` per
  clique when `ts !== :none` (Eq. 8.10; ensures all first-order moments exist for extraction).
  At `order == 1`, `moment_blocks[k]` is deduplicated directly to the dense order-1 block.
- `merge_blocks::Bool = false`, `merge_d::Int = 3`: Optional greedy PSD block merging for
  chordal TS modes (`:MF`, `:MD`).
- `include_relaxation_constraints::Bool = true`: Include `pop.relaxation_equality_constraints`
  and `pop.relaxation_inequality_constraints`.
"""
function analyze_sparsity(
    pop::POPModel{P, V},
    order::Int = 1;
    cs::Symbol = :MF,
    ts::Symbol = :block,
    eq_ts::Symbol = ts,
    sparse_order::Int = 1,
    cliques::Union{Nothing, AbstractVector{<:AbstractVector{<:Integer}}} = nothing,
    scalar_ineqs::AbstractVector{<:Integer} = Int[],
    moment_one::Bool = true,
    merge_blocks::Bool = false,
    merge_d::Int = 3,
    include_relaxation_constraints::Bool = true,
)::SparsityPattern{POPModel{P, V}} where {P, V}
    cs in _VALID_CS_MODES || throw(ArgumentError("Unsupported cs mode :$cs; expected one of $_VALID_CS_MODES."))
    ts in _VALID_TS_MODES || throw(ArgumentError("Unsupported ts mode :$ts; expected one of $_VALID_TS_MODES."))
    eq_ts in _VALID_TS_MODES || throw(ArgumentError("Unsupported eq_ts mode :$eq_ts; expected one of $_VALID_TS_MODES."))
    order >= 1 || throw(ArgumentError("Relaxation order must be >= 1, got $order."))
    sparse_order >= 1 || throw(ArgumentError("sparse_order must be >= 1, got $sparse_order."))
    merge_d >= 1 || throw(ArgumentError("merge_d must be >= 1, got $merge_d."))

    n = length(pop.variables)
    var_to_idx = Dict{V, VarIdx}(pop.variables[i] => VarIdx(i) for i in 1:n)

    obj = to_compact_poly(pop.objective, var_to_idx)
    raw_ineqs = include_relaxation_constraints ? all_inequality_constraints(pop) : pop.inequality_constraints
    raw_eqs = include_relaxation_constraints ? all_equality_constraints(pop) : pop.equality_constraints
    ineq_cons = CompactPoly[to_compact_poly(g, var_to_idx) for g in raw_ineqs]
    eq_cons = CompactPoly[to_compact_poly(h, var_to_idx) for h in raw_eqs]

    # Minimum relaxation order r_min = max(1, ceil(deg(f)/2), ceil(deg(g_j)/2), ceil(deg(h_k)/2))
    r_min = max(1, cld(maxdeg(obj), 2))
    for g in ineq_cons
        r_min = max(r_min, cld(maxdeg(g), 2))
    end
    for h in eq_cons
        r_min = max(r_min, cld(maxdeg(h), 2))
    end
    order >= r_min || throw(ArgumentError(
        "Relaxation order $order is below minimum required order $r_min for this POPModel."
    ))

    m = length(ineq_cons)
    scalar_ineq_set = Set{Int}()
    for idx in scalar_ineqs
        1 <= idx <= m || throw(ArgumentError("scalar_ineqs index $idx out of range 1:$m."))
        push!(scalar_ineq_set, Int(idx))
    end

    # 1. Correlative sparsity: variable cliques I_1, ..., I_p
    cs_mode = cliques === nothing ? cs : :custom
    resolved_cliques = if cliques !== nothing
        isempty(cliques) && throw(ArgumentError("Custom `cliques` must be non-empty."))
        out = Vector{Vector{Int}}(undef, length(cliques))
        for (k, c) in enumerate(cliques)
            isempty(c) && throw(ArgumentError("Custom clique $k must be non-empty."))
            ci = _sort_unique!(Int[Int(v) for v in c])
            (first(ci) >= 1 && last(ci) <= n) ||
                throw(ArgumentError("Custom clique $k contains variable index outside 1:$n."))
            out[k] = ci
        end
        out
    else
        _clique_decomp(obj, ineq_cons, eq_cons, n, order, cs, scalar_ineq_set)
    end
    cliquesize = length.(resolved_cliques)

    # 2. Constraint assignment to cliques (I, J) and global scalar sets (Iprime, Jprime)
    I, J, Iprime, Jprime = _assign_constraints(ineq_cons, eq_cons, resolved_cliques, cliquesize, scalar_ineq_set)

    # 3. Monomial bases B_{k,0}, B_{k,j}, E_{k,j}
    moment_basis, ineq_basis, eq_basis = _compute_bases(resolved_cliques, I, J, ineq_cons, eq_cons, order)

    # 4. Term sparsity iterations (s = 1..sparse_order, or single dense pass when ts == :none)
    if ts === :none && eq_ts === :none
        moment_blocks, ineq_blocks, eq_blocks = _compute_ts_step(
            resolved_cliques, I, J, ineq_cons, eq_cons,
            moment_basis, ineq_basis, eq_basis,
            nothing, :none, :none, false, merge_d,
        )
        ksupp = _collect_activated_support(
            moment_basis, ineq_basis, eq_basis,
            moment_blocks, ineq_blocks, eq_blocks,
            ineq_cons, eq_cons, I, J, Iprime, Jprime,
        )
        eff_sparse_order = 0
    else
        ksupp = _initial_support(obj, ineq_cons, eq_cons, moment_basis, scalar_ineq_set)
        moment_blocks = Vector{Vector{Vector{Int}}}()
        ineq_blocks = Vector{Vector{Vector{Vector{Int}}}}()
        eq_blocks = Vector{Vector{Vector{Int}}}()
        eff_sparse_order = 0
        max_steps = (ts === :none) ? 1 : sparse_order
        for step in 1:max_steps
            new_mb, new_ib, new_eb = _compute_ts_step(
                resolved_cliques, I, J, ineq_cons, eq_cons,
                moment_basis, ineq_basis, eq_basis,
                ksupp, ts, eq_ts, merge_blocks, merge_d,
            )
            if step > 1 && new_mb == moment_blocks && new_ib == ineq_blocks && new_eb == eq_blocks
                break
            end
            moment_blocks, ineq_blocks, eq_blocks = new_mb, new_ib, new_eb
            eff_sparse_order = step
            ksupp = _collect_activated_support(
                moment_basis, ineq_basis, eq_basis,
                moment_blocks, ineq_blocks, eq_blocks,
                ineq_cons, eq_cons, I, J, Iprime, Jprime,
            )
        end
    end

    # 5. Final SDP affine-constraint support `tsupp` + order-1 `moment_one` deduplication
    if moment_one && ts !== :none
        if order == 1
            # At order 1, moment_basis[k] == [1; cliques[k]] is identical to the order-1
            # moment matrix basis; deduplicate directly into a single dense block per clique.
            for k in eachindex(resolved_cliques)
                moment_blocks[k] = [collect(1:length(moment_basis[k]))]
            end
        end
        tsupp = copy(ksupp)
        for k in eachindex(resolved_cliques)
            append!(tsupp, get_basis(resolved_cliques[k], 2))
        end
        _sort_unique!(tsupp)
    else
        tsupp = ksupp
    end

    return SparsityPattern(
        pop,
        order,
        eff_sparse_order,
        cs_mode,
        ts,
        eq_ts,
        moment_one,
        include_relaxation_constraints,
        obj,
        ineq_cons,
        eq_cons,
        resolved_cliques,
        cliquesize,
        I,
        J,
        Iprime,
        Jprime,
        moment_basis,
        ineq_basis,
        eq_basis,
        moment_blocks,
        ineq_blocks,
        eq_blocks,
        ksupp,
        tsupp,
    )
end
