# Internal polynomial conversion, monomial support arithmetic, and basis utilities
# adapted from TSSOS (polynomial.jl, utils.jl, all_sparsity.jl) and bound directly to POPModel.

function to_compact_poly(
    p::AbstractPolynomialLike,
    var_to_idx::Dict{V, VarIdx},
)::CompactPoly where {V <: AbstractVariable}
    supp = Vector{VarIdx}[]
    coe = Float64[]
    for t in DynamicPolynomials.terms(p)
        c = Float64(DynamicPolynomials.coefficient(t))
        iszero(c) && continue
        m = DynamicPolynomials.monomial(t)
        exps = VarIdx[]
        for (v, e) in DynamicPolynomials.powers(m)
            e == 0 && continue
            idx = var_to_idx[v]
            for _ in 1:e
                push!(exps, idx)
            end
        end
        sort!(exps)
        push!(supp, exps)
        push!(coe, c)
    end
    if length(supp) > 1
        perm = sortperm(supp)
        supp = supp[perm]
        coe = coe[perm]
    end
    return CompactPoly(supp, coe)
end

maxdeg(p::CompactPoly)::Int = isempty(p.supp) ? 0 : maximum(length, p.supp)

function poly_vars(p::CompactPoly)::Vector{Int}
    vars = Int[]
    for mon in p.supp
        for v in mon
            push!(vars, Int(v))
        end
    end
    return _sort_unique!(vars)
end

function eval_poly(p::CompactPoly, x::AbstractVector{<:Real})::Float64
    acc = 0.0
    @inbounds for i in eachindex(p.supp)
        term = p.coe[i]
        for idx in p.supp[i]
            term *= x[idx]
        end
        acc += term
    end
    return acc
end

# Binary search in an ascending sorted vector; returns index or nothing.
@inline function bfind(A::AbstractVector{T}, a::T)::Union{Int, Nothing} where {T}
    idx = searchsortedfirst(A, a)
    return (idx <= length(A) && @inbounds(A[idx] == a)) ? idx : nothing
end

# Degree-first lexicographic comparison used by GNS moment-matrix shift lookups.
@inline function comp(a::AbstractVector, b::AbstractVector)::Int
    la, lb = length(a), length(b)
    if la < lb
        return -1
    elseif la > lb
        return 1
    elseif a < b
        return -1
    elseif a > b
        return 1
    else
        return 0
    end
end

function nbfind(A::AbstractVector, a)::Union{Int, Nothing}
    low = 1
    high = length(A)
    while low <= high
        mid = (low + high + 1) >>> 1
        ord = comp(@inbounds(A[mid]), a)
        if ord == 0
            return mid
        elseif ord == -1
            low = mid + 1
        else
            high = mid - 1
        end
    end
    return nothing
end

# Sorted-vector monomial multiplication (continuous variables, nb = 0):
# merges two ascending VarIdx vectors in O(|a| + |b|).
function sadd(a::Vector{VarIdx}, b::Vector{VarIdx})::Vector{VarIdx}
    na, nb = length(a), length(b)
    na == 0 && return copy(b)
    nb == 0 && return copy(a)
    out = Vector{VarIdx}(undef, na + nb)
    ia = 1
    ib = 1
    io = 1
    @inbounds while ia <= na && ib <= nb
        va = a[ia]
        vb = b[ib]
        if va <= vb
            out[io] = va
            ia += 1
        else
            out[io] = vb
            ib += 1
        end
        io += 1
    end
    @inbounds while ia <= na
        out[io] = a[ia]
        ia += 1
        io += 1
    end
    @inbounds while ib <= nb
        out[io] = b[ib]
        ib += 1
        io += 1
    end
    return out
end

function sadd(a::Vector{VarIdx}, b::Vector{VarIdx}, c::Vector{VarIdx})::Vector{VarIdx}
    isempty(b) && return sadd(a, c)
    isempty(a) && return sadd(b, c)
    isempty(c) && return sadd(a, b)
    return sadd(sadd(a, b), c)
end

# Standard degree-graded monomial basis of degree <= d on sorted variable indices `var`.
# Ordering matches TSSOS.get_basis: [1, x_{var[1]}, ..., x_{var[m]}, x_{var[1]}^2, ...].
function get_basis(var::Vector{Int}, d::Int)::Vector{Vector{VarIdx}}
    d < 0 && return Vector{VarIdx}[]
    m = length(var)
    if m == 0 || d == 0
        return [VarIdx[]]
    end
    vidx = VarIdx.(var)
    lb = binomial(m + d, d)
    basis = Vector{Vector{VarIdx}}(undef, lb)
    basis[1] = VarIdx[]
    t = 1
    # Generate all sorted multisets of length k = 1..d from vidx in TSSOS graded order.
    # TSSOS order for fixed degree k advances the leftmost non-maximal slot after resetting
    # preceding slots to vidx[1], i.e., colexicographic order on non-decreasing k-tuples.
    @inbounds for k in 1:d
        cur = fill(vidx[1], k)
        pos = fill(1, k)
        while true
            t += 1
            basis[t] = copy(cur)
            # Advance leftmost slot i with pos[i] < m (matching TSSOS.get_basis ordering)
            i = 1
            while i < k && pos[i] == pos[i + 1]
                i += 1
            end
            if pos[i] == m
                break
            end
            new_p = pos[i] + 1
            pos[i] = new_p
            cur[i] = vidx[new_p]
            for j in 1:(i - 1)
                pos[j] = 1
                cur[j] = vidx[1]
            end
        end
    end
    return basis
end

get_basis(n::Int, d::Int)::Vector{Vector{VarIdx}} = get_basis(collect(1:n), d)

function _sort_unique!(v::Vector)
    sort!(v)
    isempty(v) && return v
    write_idx = 1
    @inbounds for read_idx in 2:length(v)
        if v[read_idx] != v[write_idx]
            write_idx += 1
            if write_idx != read_idx
                v[write_idx] = v[read_idx]
            end
        end
    end
    resize!(v, write_idx)
    return v
end

@inline function _is_sorted_subset(a::AbstractVector, b::AbstractVector)::Bool
    j = 1
    nb = length(b)
    @inbounds for ai in a
        while j <= nb && b[j] < ai
            j += 1
        end
        if j > nb || b[j] != ai
            return false
        end
    end
    return true
end
