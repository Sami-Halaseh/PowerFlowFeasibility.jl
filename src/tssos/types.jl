const VarIdx = UInt32

"""
    CompactPoly

Internal sparse polynomial representation used by the Moment-SOS sparsity analyzer
and SDP builder.

Each monomial in `supp` is stored as a sorted vector of 1-based variable indices
(`VarIdx[]` denotes the constant `1`, `[i, j]` with `i <= j` denotes `x_i * x_j`),
paired with its nonzero floating-point coefficient in `coe`.
"""
struct CompactPoly
    supp::Vector{Vector{VarIdx}}
    coe::Vector{Float64}
end

"""
    SparsityPattern{M <: POPModel}

Result of correlative- and/or term-sparsity analysis for a `POPModel` at relaxation
order `order` (Magron & Wang, *Sparse Polynomial Optimization*, Chapters 3, 7, 8).

All constraint index sets (`I`, `J`, `Iprime`, `Jprime`) are 1-based indices directly
into `ineq_cons` and `eq_cons` (no internal dummy `1` constraint).

# Fields
- `pop::M`: Bound `POPModel`.
- `order::Int`: Relaxation order `r >= r_min`.
- `sparse_order::Int`: Effective term-sparsity iteration step `s` (`0` when `ts === :none`).
- `cs::Symbol`: Correlative sparsity mode (`:MF`, `:MD`, `:NC`, `:none`, or `:custom`).
- `ts::Symbol`: Term sparsity mode (`:block`, `:MF`, `:MD`, or `:none`).
- `eq_ts::Symbol`: Term sparsity mode applied to equality multipliers.
- `moment_one::Bool`: Whether an order-1 dense moment matrix `M_1(y, I_k) ⪰ 0` is enforced
  per clique (Eq. 8.10). At `order == 1` with `ts !== :none`, this deduplicates directly into
  a dense order-1 `moment_blocks[k]`.
- `include_relaxation_constraints::Bool`: Whether `pop`'s relaxation-only constraints were included.
- `obj::CompactPoly`, `ineq_cons::Vector{CompactPoly}`, `eq_cons::Vector{CompactPoly}`:
  Compact polynomial data for objective, inequalities, and equalities.
- `cliques::Vector{Vector{Int}}`, `cliquesize::Vector{Int}`: Variable cliques `I_1, ..., I_p`
  (sorted ascending per clique; ordered in running-intersection order for chordal CS modes).
- `I::Vector{Vector{Int}}`, `J::Vector{Vector{Int}}`: Per-clique inequality and equality assignments.
- `Iprime::Vector{Int}`, `Jprime::Vector{Int}`: Global/scalar inequality and equality indices
  receiving degree-0 multipliers (`λ_j >= 0` for `Iprime`, `μ_j ∈ R` for `Jprime`).
- `moment_basis`, `ineq_basis`, `eq_basis`: Monomial bases `B_{k,0}`, `B_{k,j}`, `E_{k,j}` per clique.
- `moment_blocks`, `ineq_blocks`: PSD block index lists into `moment_basis` and `ineq_basis`.
- `eq_blocks`: Retained multiplier basis indices into `eq_basis` per assigned equality.
- `ksupp::Vector{Vector{VarIdx}}`: Activated term-sparsity monomial support `C_r^(s)`.
- `tsupp::Vector{Vector{VarIdx}}`: Final deduplicated SDP affine-constraint monomial support
  (1-to-1 with SDP equality constraints; includes all degree-<= 2 clique monomials when
  `moment_one && ts !== :none`).
"""
struct SparsityPattern{M <: POPModel}
    pop::M
    order::Int
    sparse_order::Int
    cs::Symbol
    ts::Symbol
    eq_ts::Symbol
    moment_one::Bool
    include_relaxation_constraints::Bool
    obj::CompactPoly
    ineq_cons::Vector{CompactPoly}
    eq_cons::Vector{CompactPoly}
    cliques::Vector{Vector{Int}}
    cliquesize::Vector{Int}
    I::Vector{Vector{Int}}
    J::Vector{Vector{Int}}
    Iprime::Vector{Int}
    Jprime::Vector{Int}
    moment_basis::Vector{Vector{Vector{VarIdx}}}
    ineq_basis::Vector{Vector{Vector{Vector{VarIdx}}}}
    eq_basis::Vector{Vector{Vector{Vector{VarIdx}}}}
    moment_blocks::Vector{Vector{Vector{Int}}}
    ineq_blocks::Vector{Vector{Vector{Vector{Int}}}}
    eq_blocks::Vector{Vector{Vector{Int}}}
    ksupp::Vector{Vector{VarIdx}}
    tsupp::Vector{Vector{VarIdx}}
end

"""
    sdp_summary(pattern::SparsityPattern) -> NamedTuple

Return structural SDP size metrics implied by `pattern`:
- `n_vars`: number of POP variables
- `n_cliques`, `max_clique_size`: correlative sparsity clique statistics
- `n_psd_blocks`, `max_block_size`, `block_size_histogram`: PSD block counts and sizes
  (including separate order-1 `moment_one` blocks when `order >= 2 && moment_one && ts !== :none`)
- `n_affine_constraints`: `length(pattern.tsupp)`
- `n_nonneg_scalars`: `length(pattern.Iprime)`
- `n_free_scalars`: total equality multiplier coefficients across `J` and `Jprime` (excluding objective `lower`)
"""
function sdp_summary(pat::SparsityPattern)
    psd_sizes = Int[]
    add_separate_m1 = pat.moment_one && pat.ts !== :none && pat.order >= 2
    for k in eachindex(pat.cliques)
        if add_separate_m1
            push!(psd_sizes, pat.cliquesize[k] + 1)
        end
        for blk in pat.moment_blocks[k]
            push!(psd_sizes, length(blk))
        end
        for cblks in pat.ineq_blocks[k]
            for blk in cblks
                push!(psd_sizes, length(blk))
            end
        end
    end

    hist = Dict{Int, Int}()
    for sz in psd_sizes
        hist[sz] = get(hist, sz, 0) + 1
    end

    n_free = length(pat.Jprime)
    for k in eachindex(pat.eq_blocks)
        for eb in pat.eq_blocks[k]
            n_free += length(eb)
        end
    end

    return (;
        n_vars = length(pat.pop.variables),
        n_cliques = length(pat.cliques),
        max_clique_size = isempty(pat.cliquesize) ? 0 : maximum(pat.cliquesize),
        n_psd_blocks = length(psd_sizes),
        max_block_size = isempty(psd_sizes) ? 0 : maximum(psd_sizes),
        block_size_histogram = hist,
        n_affine_constraints = length(pat.tsupp),
        n_nonneg_scalars = length(pat.Iprime),
        n_free_scalars = n_free,
    )
end

function Base.show(io::IO, pat::SparsityPattern)
    s = sdp_summary(pat)
    print(
        io,
        "SparsityPattern(order=", pat.order,
        ", cs=:", pat.cs,
        ", ts=:", pat.ts,
        ", sparse_order=", pat.sparse_order,
        ", moment_one=", pat.moment_one,
        " | cliques=", s.n_cliques, " (max=", s.max_clique_size, ")",
        ", psd_blocks=", s.n_psd_blocks, " (max=", s.max_block_size, ")",
        ", affine_cons=", s.n_affine_constraints, ")",
    )
end
