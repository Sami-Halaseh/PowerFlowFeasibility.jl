using PowerFlowFeasibility
using Powsybl
using Test

Powsybl.LibPowsybl.set_config_read(false)

# Check the Running Intersection Property (RIP), Magron & Wang Eq. (1.8) & Theorem 1.2:
# for every k ∈ {1, ..., p - 1}, (I_{k+1} ∩ ⋃_{j ≤ k} I_j) ⊆ I_i for some i ≤ k.
function _satisfies_rip(cliques::Vector{Vector{Int}})::Bool
    for k in 1:(length(cliques) - 1)
        prev_union = reduce(union, cliques[1:k]; init = Int[])
        inter = intersect(cliques[k + 1], prev_union)
        any(i -> issubset(inter, cliques[i]), 1:k) || return false
    end
    return true
end

# Universal structural invariants for any SparsityPattern (Magron & Wang Ch. 3, 7, 8).
function _check_structural_invariants(pat::SparsityPattern; expect_full_cover::Bool = true)
    n = length(pat.pop.variables)
    p = length(pat.cliques)
    @test p >= 1
    @test pat.cliquesize == length.(pat.cliques)
    @test all(issorted, pat.cliques)

    if expect_full_cover
        covered = sort!(unique(reduce(vcat, pat.cliques)))
        @test covered == collect(1:n)
    end

    # Disjoint complete partition of inequality indices [m] and equality indices [l]
    all_I = vcat(pat.Iprime, reduce(vcat, pat.I; init = Int[]))
    all_J = vcat(pat.Jprime, reduce(vcat, pat.J; init = Int[]))
    @test sort(all_I) == collect(1:length(pat.ineq_cons))
    @test sort(all_J) == collect(1:length(pat.eq_cons))

    # Every assigned constraint must be supported inside its assigned clique,
    # and every basis must have the exact combinatorial dimension binomial(|I_k| + deg, deg).
    r = pat.order
    for k in 1:p
        ck = pat.cliques[k]
        nk = pat.cliquesize[k]
        @test length(pat.moment_basis[k]) == binomial(nk + r, r)
        for blk in pat.moment_blocks[k]
            @test !isempty(blk)
            @test issorted(blk)
            @test first(blk) >= 1 && last(blk) <= length(pat.moment_basis[k])
        end

        @test length(pat.ineq_basis[k]) == length(pat.I[k])
        @test length(pat.ineq_blocks[k]) == length(pat.I[k])
        for (s, j) in enumerate(pat.I[k])
            g = pat.ineq_cons[j]
            @test issubset(PowerFlowFeasibility.poly_vars(g), ck)
            dg = cld(PowerFlowFeasibility.maxdeg(g), 2)
            @test length(pat.ineq_basis[k][s]) == binomial(nk + r - dg, r - dg)
            for blk in pat.ineq_blocks[k][s]
                @test !isempty(blk) && issorted(blk)
                @test first(blk) >= 1 && last(blk) <= length(pat.ineq_basis[k][s])
            end
        end

        @test length(pat.eq_basis[k]) == length(pat.J[k])
        @test length(pat.eq_blocks[k]) == length(pat.J[k])
        for (s, j) in enumerate(pat.J[k])
            h = pat.eq_cons[j]
            @test issubset(PowerFlowFeasibility.poly_vars(h), ck)
            dh = PowerFlowFeasibility.maxdeg(h)
            @test length(pat.eq_basis[k][s]) == binomial(nk + 2 * r - dh, 2 * r - dh)
            @test issorted(pat.eq_blocks[k][s])
        end
    end

    # tsupp must be strictly sorted, start with constant 1 ([]), contain ksupp, and cover obj/Iprime/Jprime
    @test issorted(pat.tsupp; lt = <)
    @test !isempty(pat.tsupp) && isempty(pat.tsupp[1])
    @test all(m -> PowerFlowFeasibility.bfind(pat.tsupp, m) !== nothing, pat.ksupp)
    if expect_full_cover
        @test all(m -> PowerFlowFeasibility.bfind(pat.tsupp, m) !== nothing, pat.obj.supp)
    end
    for j in pat.Iprime
        @test all(m -> PowerFlowFeasibility.bfind(pat.tsupp, m) !== nothing, pat.ineq_cons[j].supp)
    end
    for j in pat.Jprime
        @test all(m -> PowerFlowFeasibility.bfind(pat.tsupp, m) !== nothing, pat.eq_cons[j].supp)
    end
end

@testset "tssos/sparsity.jl" begin
    #=
    ========================================================================================
    THEORETICAL DERIVATION 1: Eurostag Tutorial Example 1 (4-bus chain, loss = :l2)
    ========================================================================================
    Network topology (`Powsybl.Network.create_eurostag_tutorial_example1()`):
      4-bus path graph (tree):  1 (VLGEN, slack+PV) — 2 (VLHV1, PQ) — 3 (VLHV2, PQ) — 4 (VLLOAD, PQ)
      Every branch (1,2), (2,3), (3,4) has BOTH g_im != 0 and b_im != 0.

    Variables (N = 15, contiguous POPModel ordering):
      1..4   : VR[1..4]
      5..8   : VI[1..4]
      9      : dV[1]            (regulated bus 1)
      10..12 : dP[1..3]         (non-slack buses 2, 3, 4)
      13..15 : dQ[1..3]         (PQ buses 2, 3, 4)

    Polynomials:
      Objective f (deg 2):   sum of 7 pure squares dV[1]^2, dP[1..3]^2, dQ[1..3]^2.
      Inequalities (m = 9):
        g[1]         : VR[1] >= 0                                   (deg 1, var {1})
        g[2i], g[2i+1] (i=1..4): ±(VR[i]^2 + VI[i]^2) + c >= 0     (deg 2, vars {i, 4+i}, no VR[i]*VI[i] term)
      Equalities (l = 8):
        h[1]         : VI[1] = 0                                    (deg 1, var {5})
        h[2]         : VR[1]^2 + VI[1]^2 + dV[1] - Vsp[1]^2 = 0     (deg 2, vars {1, 5, 9})
        h[3..5]      : P_2, P_3, P_4 power balance = 0              (deg 2; branch bilinear terms + dP)
        h[6..8]      : Q_2, Q_3, Q_4 power balance = 0              (deg 2; branch bilinear terms + dQ)

    --- ORDER r = 1 (Magron & Wang Ch. 3.1 p. 48, Ch. 7.3 pp. 123-126, Ch. 8.1-8.3) ---

    1. Correlative Sparsity Graph G^csp at r = 1:
       - f, g[2..9], h[2..8] all have deg = 2 (= 2r for eqs, cld(2,2) = 1 = r for ineqs), so
         Condition (i) (p. 48) adds ONLY edges between variables co-occurring in the SAME monomial.
       - g[1] (var {1}) and h[1] (var {5}) are univariate -> 0 edges.
       - Thus variables 9..15 (dV, dP, dQ) are 7 ISOLATED vertices!
       - On voltages 1..8, each branch (i, m) ∈ {(1,2),(2,3),(3,4)} contributes the 4 bilinear
         monomials {VR_i*VR_m, VI_i*VI_m, VR_i*VI_m, VI_i*VR_m}, forming a complete bipartite K_{2,2}
         between {VR_i, VI_i} and {VR_m, VI_m}, with NO direct (VR_i, VI_i) edge!
       - Hence G^csp on {1..8} is a bipartite 3-stage K_{2,2} chain (12 edges, triangle-free, NON-CHORDAL!).
       - Non-chordal cliques (`cs = :NC`): 12 edges (size 2) + 7 isolated slacks (size 1) = 19 cliques.
         Fails RIP (4-cycles have no chord).
         Every voltage bound g[2..9] (vars {i, 4+i}) misses all cliques -> Iprime = [2..9],
         and all 7 quadratic equalities miss all cliques -> Jprime = [2..8].
         Affine constraints = 1 (const) + 15 (deg-1) + 15 (squares) + 12 (branch edges) = 43.
       - Minimal chordal extension (`cs = :MF` / `:MD`): eliminating degree-2 end vertices {1, 5}
         and {4, 8} adds ONLY TWO fill edges: (2, 6) = (VR2, VI2) and (3, 7) = (VR3, VI3),
         triangulating all three K_{2,2} 4-cycles simultaneously!
         Exact maximal cliques (12 total, max size 4, SATISFIES RIP in pre-order):
           {1, 2, 6}, {2, 5, 6}, {2, 3, 6, 7}, {3, 4, 7}, {3, 7, 8}, plus [9], [10], [11], [12], [13], [14], [15].
         Constraint assignment:
           - Bus 2 & 3 voltage bounds ({2,6}, {3,7}) fit into size-3 cliques -> assigned to I.
           - Bus 1 & 4 voltage bounds ({1,5}, {4,8}) are NOT in any clique -> Iprime = [2, 3, 8, 9].
           - h[1] (VI[1]) goes to {2,5,6} (multiplier deg 1 -> 4 free vars); h[2..8] -> Jprime = [2..8].
           - Pure CS (`ts = :none`) affine constraints = 43 + 2 (fill edges (2,6),(3,7)) = 45.

    2. Term Sparsity at r = 1 (`moment_one = false` vs `true`):
       - POP support A contains linear terms ONLY for {VR[1], VI[1], dV[1], dP[1..3], dQ[1..3]};
         VR[2..4] and VI[2..4] NEVER appear linearly in any polynomial!
       - Pure TS (`cs = :none, ts = :block, moment_one = false`):
         In F^(1) on all 16 monomials {1, x_1..x_15}, `1` connects to VR[1], VI[1], and all 7 slacks;
         the 12 branch edges connect {VR[1..4], VI[1..4]} -> ONE connected component of size 16.
         However, `eq_ts = :block` prunes h[1] (VI[1] = 0)'s degree-1 multiplier basis from 16 to 4
         ({1, VI[1], VR[2], VI[2]}), because only {VI[1], VI[1]^2, VR[2]*VI[1], VI[2]*VI[1]} ∈ C_1^(0),
         reducing free scalars from 16 + 7 = 23 (dense) to 4 + 7 = 11!
       - Pure TS chordal (`cs = :none, ts = :MF/:MD, moment_one = false`):
         The 7 pendant edges `1 — d_k` become seven 2x2 blocks, and the sparse voltage+`1` subgraph
         triangulates into max block size 4 (moment block sizes [2×7, 3×3, 4×2], affine_cons = 40).
       - CS + TS (`cs = :MF, ts = :block, moment_one = false`):
         In cliques {2,3,6,7}, {3,4,7}, {3,7,8}, vertex `1` has NO edges to any clique variable ->
         the moment matrices split into [1, 4], [1, 3], [1, 3] respectively!
         Cliques {1,2,6} and {2,5,6} contain linear VR[1]/VI[1], so they stay single 4x4 blocks.
         The 4 linear monomials VR[3], VR[4], VI[3], VI[4] are disconnected from `1` everywhere ->
         affine_cons = 45 - 4 = 41.
       - CS + TS with `moment_one = true` (Eq. 8.10, order-1 deduplication):
         Adding M_1(y, I_k) ⪰ 0 merges each clique's order-1 moment block back to dense [5], [4], [4]
         and restores the 4 missing linear moments VR[3..4], VI[3..4] -> affine_cons = 45.
       - CS + TS chordal (`cs = :MF, ts = :MD/:MF, moment_one = false`):
         Inside {2,3,6,7}, the K_{2,2} 4-cycle triangulates into two 3x3 blocks -> [1, 3, 3];
         the star {1,2,6} and {2,5,6} split into trees [2, 2, 2]; {3,4,7} and {3,7,8} split into [1, 2, 2].
         Drops one of the two fill edges + VR[2], VI[2] linear terms -> affine_cons = 41 - 3 = 38.
    =#
    @testset "Eurostag Tutorial Example 1 (4-bus chain, L2) — Order 1 exact derivation" begin
        pop = build_pop_model(Powsybl.Network.create_eurostag_tutorial_example1(); loss = :l2)
        @test length(pop.variables) == 15
        @test length(all_inequality_constraints(pop)) == 9
        @test length(all_equality_constraints(pop)) == 8

        # 1. Dense (cs = :none, ts = :none)
        p_dense = analyze_sparsity(pop, 1; cs = :none, ts = :none, moment_one = false)
        _check_structural_invariants(p_dense)
        s_dense = sdp_summary(p_dense)
        @test p_dense.cliques == [collect(1:15)]
        @test p_dense.sparse_order == 0
        @test isempty(p_dense.Iprime) && isempty(p_dense.Jprime)
        @test s_dense.max_block_size == 16
        @test s_dense.n_psd_blocks == 10                 # 1 moment (16x16) + 9 ineqs (1x1)
        @test s_dense.n_affine_constraints == binomial(15 + 2, 2)  # 136
        @test s_dense.n_free_scalars == 16 + 7           # h[1] deg-1 mult (16) + 7 deg-0 mults

        # 2. Pure TS (cs = :none, ts = :block vs :MF/:MD)
        p_ts_blk = analyze_sparsity(pop, 1; cs = :none, ts = :block, moment_one = false)
        _check_structural_invariants(p_ts_blk)
        s_ts_blk = sdp_summary(p_ts_blk)
        @test p_ts_blk.cliques == [collect(1:15)]
        @test p_ts_blk.moment_blocks == [[collect(1:16)]] # 1 connected component
        @test s_ts_blk.n_affine_constraints == 136
        @test s_ts_blk.n_free_scalars == 4 + 7            # eq_ts prunes h[1] basis 16 -> 4 ({1, VI1, VR2, VI2})

        for ts_mode in (:MF, :MD)
            p_ts_ch = analyze_sparsity(pop, 1; cs = :none, ts = ts_mode, moment_one = false)
            _check_structural_invariants(p_ts_ch)
            s_ts_ch = sdp_summary(p_ts_ch)
            @test sort(length.(p_ts_ch.moment_blocks[1])) == [2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 4, 4]
            @test s_ts_ch.max_block_size == 4
            @test s_ts_ch.n_affine_constraints == 40
            @test s_ts_ch.n_free_scalars == 11
        end

        # 3. Pure CS (cs = :MF, :MD, :NC; ts = :none)
        expected_mf_cliques = sort([
            [1, 2, 6], [2, 5, 6], [2, 3, 6, 7], [3, 4, 7], [3, 7, 8],
            [9], [10], [11], [12], [13], [14], [15],
        ])
        for cs_mode in (:MF, :MD)
            p_cs = analyze_sparsity(pop, 1; cs = cs_mode, ts = :none, moment_one = false)
            _check_structural_invariants(p_cs)
            s_cs = sdp_summary(p_cs)
            @test sort(p_cs.cliques) == expected_mf_cliques
            @test _satisfies_rip(p_cs.cliques)
            @test p_cs.Iprime == [2, 3, 8, 9]             # bus 1 & 4 voltage bounds
            @test p_cs.Jprime == collect(2:8)             # all 7 deg-2 equalities
            @test s_cs.max_block_size == 5                # clique [2,3,6,7] -> 5x5
            @test s_cs.n_affine_constraints == 45         # 1 + 15 + 15 + 12 + 2 fill edges
            @test s_cs.n_free_scalars == 4 + 7
        end

        p_nc = analyze_sparsity(pop, 1; cs = :NC, ts = :none, moment_one = false)
        _check_structural_invariants(p_nc)
        s_nc = sdp_summary(p_nc)
        @test length(p_nc.cliques) == 12 + 7              # 12 branch edges + 7 isolated slacks
        @test maximum(p_nc.cliquesize) == 2
        @test !_satisfies_rip(p_nc.cliques)               # K_{2,2} 4-cycles violate RIP
        @test p_nc.Iprime == collect(2:9)                 # all 8 voltage bounds span non-edges
        @test p_nc.Jprime == collect(2:8)
        @test s_nc.n_affine_constraints == 43             # no fill edges (45 - 2)
        @test s_nc.n_free_scalars == 3 + 7

        # 4. CS + TS (cs = :MF, ts = :block with moment_one = false vs true, and ts = :MD/:MF)
        p_csts_f = analyze_sparsity(pop, 1; cs = :MF, ts = :block, moment_one = false)
        _check_structural_invariants(p_csts_f)
        s_csts_f = sdp_summary(p_csts_f)
        @test _satisfies_rip(p_csts_f.cliques)
        # Map each clique to its sorted moment block sizes for order-independent verification
        blk_by_clique = Dict(p_csts_f.cliques[k] => sort(length.(p_csts_f.moment_blocks[k])) for k in eachindex(p_csts_f.cliques))
        @test blk_by_clique[[2, 3, 6, 7]] == [1, 4]       # `1` isolated from non-linear voltages
        @test blk_by_clique[[3, 4, 7]]    == [1, 3]
        @test blk_by_clique[[3, 7, 8]]    == [1, 3]
        @test blk_by_clique[[1, 2, 6]]    == [4]          # connected via linear VR[1]
        @test blk_by_clique[[2, 5, 6]]    == [4]          # connected via linear VI[1]
        for v in 9:15
            @test blk_by_clique[[v]] == [2]
        end
        @test s_csts_f.max_block_size == 4
        @test s_csts_f.n_affine_constraints == 41         # VR[3], VR[4], VI[3], VI[4] absent linearly
        for v in (3, 4, 7, 8)
            @test PowerFlowFeasibility.bfind(p_csts_f.tsupp, PowerFlowFeasibility.VarIdx[v]) === nothing
        end

        p_csts_t = analyze_sparsity(pop, 1; cs = :MF, ts = :block, moment_one = true)
        _check_structural_invariants(p_csts_t)
        s_csts_t = sdp_summary(p_csts_t)
        # Order-1 moment_one deduplicates into dense order-1 moment blocks and restores all 15 linear moments
        @test all(k -> p_csts_t.moment_blocks[k] == [collect(1:p_csts_t.cliquesize[k] + 1)], eachindex(p_csts_t.cliques))
        @test s_csts_t.max_block_size == 5
        @test s_csts_t.n_affine_constraints == 45
        for v in 1:15
            @test PowerFlowFeasibility.bfind(p_csts_t.tsupp, PowerFlowFeasibility.VarIdx[v]) !== nothing
        end

        for ts_mode in (:MF, :MD)
            p_csts_ch = analyze_sparsity(pop, 1; cs = :MF, ts = ts_mode, moment_one = false)
            _check_structural_invariants(p_csts_ch)
            s_csts_ch = sdp_summary(p_csts_ch)
            ch_by_clique = Dict(p_csts_ch.cliques[k] => sort(length.(p_csts_ch.moment_blocks[k])) for k in eachindex(p_csts_ch.cliques))
            @test ch_by_clique[[2, 3, 6, 7]] == [1, 3, 3] # K_{2,2} triangulated into two 3x3 blocks
            @test ch_by_clique[[1, 2, 6]]    == [2, 2, 2]
            @test ch_by_clique[[2, 5, 6]]    == [2, 2, 2]
            @test ch_by_clique[[3, 4, 7]]    == [1, 2, 2]
            @test ch_by_clique[[3, 7, 8]]    == [1, 2, 2]
            @test s_csts_ch.max_block_size == 3
            @test s_csts_ch.n_affine_constraints == 38

            # Merging with merge_d = 1 (weight = |C_i ∩ C_j| > 0) merges every connected component,
            # reproducing the exact maximal chordal extension (ts = :block)!
            p_merged_d1 = analyze_sparsity(pop, 1; cs = :MF, ts = ts_mode, moment_one = false, merge_blocks = true, merge_d = 1)
            @test sort.(p_merged_d1.moment_blocks) == sort.(p_csts_f.moment_blocks)
            @test p_merged_d1.tsupp == p_csts_f.tsupp
        end
    end

    #=
    ========================================================================================
    THEORETICAL DERIVATION 2: Eurostag Tutorial Example 1 (L2) — Order r = 2
    ========================================================================================
    At r = 2, EVERY constraint has deg <= 2, so cld(deg(g_j)/2) = 1 < 2 = r and
    deg(h_k) <= 2 < 4 = 2r. By Condition (ii) of Magron & Wang Ch. 3.1 (p. 48), EVERY
    constraint forms a full clique over ALL its variables in G^csp:
      - h[2] (V_1 setpoint)         -> {1, 5, 9}                       (size 3)
      - h[3], h[6] (P_2, Q_2)       -> {1,2,3,5,6,7,10}, {1,2,3,5,6,7,13}  (size 7 each)
      - h[4], h[7] (P_3, Q_3)       -> {2,3,4,6,7,8,11}, {2,3,4,6,7,8,14}  (size 7 each)
      - h[5], h[8] (P_4, Q_4)       -> {3,4,7,8,12},     {3,4,7,8,15}      (size 5 each)
    Because {1,2,3,5,6,7} ∩ {2,3,4,6,7,8} = {2,3,6,7} is already a clique, G^csp is ALREADY
    CHORDAL! Hence :NC, :MF, and :MD produce the EXACT SAME 7 maximal cliques, ALL satisfy
    RIP, and Iprime = Jprime = [] (every constraint fits inside a clique).

    Basis & hierarchy properties:
      - Dense: moment basis = binomial(15+2, 2) = 136, affine_cons = binomial(15+4, 4) = 3876.
      - Pure CS: max moment basis = binomial(7+2, 2) = 36, affine_cons = 962.
      - CS+TS (:block): s = 1 reduces max block 36 -> 23, free scalars 216 -> 102, affine 962 -> 468;
        s = 2 expands moment/ineq blocks to full CS (max block 36, affine 962) and free scalars to 185;
        s = 3 reads the full s = 2 support to expand equality multipliers to all 216 free scalars (Theorem 8.5);
        s = 4 stops early at effective `sparse_order == 3`.
      - moment_one = true at r = 2 (Eq. 8.10): adds 7 separate dense M_1(y, I_k) blocks
        (sizes 4, 6, 6, 8, 8, 8, 8) without altering the order-2 TS blocks (n_psd_blocks +7).
      - scalar_ineqs = [2, 3]: routes bus-1 voltage bounds directly to Iprime.
    =#
    @testset "Eurostag Tutorial Example 1 (4-bus chain, L2) — Order 2 exact derivation" begin
        pop = build_pop_model(Powsybl.Network.create_eurostag_tutorial_example1(); loss = :l2)

        expected_r2_cliques = sort([
            [1, 5, 9],
            [1, 2, 3, 5, 6, 7, 10],
            [1, 2, 3, 5, 6, 7, 13],
            [2, 3, 4, 6, 7, 8, 11],
            [2, 3, 4, 6, 7, 8, 14],
            [3, 4, 7, 8, 12],
            [3, 4, 7, 8, 15],
        ])

        p_dense = analyze_sparsity(pop, 2; cs = :none, ts = :none, moment_one = false)
        _check_structural_invariants(p_dense)
        @test sdp_summary(p_dense).max_block_size == binomial(15 + 2, 2)       # 136
        @test sdp_summary(p_dense).n_affine_constraints == binomial(15 + 4, 4) # 3876

        for cs_mode in (:MF, :MD, :NC)
            p_cs = analyze_sparsity(pop, 2; cs = cs_mode, ts = :none, moment_one = false)
            _check_structural_invariants(p_cs)
            @test sort(p_cs.cliques) == expected_r2_cliques
            @test isempty(p_cs.Iprime) && isempty(p_cs.Jprime)
            @test sdp_summary(p_cs).max_block_size == binomial(7 + 2, 2)       # 36
            @test sdp_summary(p_cs).n_affine_constraints == 962
            if cs_mode !== :NC
                @test _satisfies_rip(p_cs.cliques)
            end
        end

        # Theorem 8.3 & 8.5: sparse_order s=1 -> s=2 -> s=3 monotone growth & stabilization at s=3
        p_s1 = analyze_sparsity(pop, 2; cs = :MF, ts = :block, sparse_order = 1, moment_one = false)
        p_s2 = analyze_sparsity(pop, 2; cs = :MF, ts = :block, sparse_order = 2, moment_one = false)
        p_s3 = analyze_sparsity(pop, 2; cs = :MF, ts = :block, sparse_order = 3, moment_one = false)
        p_s4 = analyze_sparsity(pop, 2; cs = :MF, ts = :block, sparse_order = 4, moment_one = false)
        _check_structural_invariants(p_s1)
        _check_structural_invariants(p_s2)
        _check_structural_invariants(p_s3)
        @test p_s1.sparse_order == 1
        @test p_s2.sparse_order == 2
        @test p_s3.sparse_order == 3
        @test p_s4.sparse_order == 3                      # stabilized at s = 3 (no extra step)
        @test sdp_summary(p_s1).max_block_size == 23
        @test sdp_summary(p_s1).n_affine_constraints == 468
        @test sdp_summary(p_s1).n_free_scalars == 102
        @test sdp_summary(p_s2).max_block_size == 36      # moment/ineq blocks reach CSSOS
        @test sdp_summary(p_s2).n_affine_constraints == 962
        @test sdp_summary(p_s2).n_free_scalars == 185
        @test sdp_summary(p_s3).n_free_scalars == 216     # eq multipliers reach full CSSOS
        @test issubset(Set(p_s1.ksupp), Set(p_s2.ksupp))

        # Eq. 8.10: moment_one = true at r = 2 preserves TS moment_blocks & adds 7 order-1 PSD blocks
        p_s1_m1 = analyze_sparsity(pop, 2; cs = :MF, ts = :block, sparse_order = 1, moment_one = true)
        _check_structural_invariants(p_s1_m1)
        @test p_s1_m1.moment_blocks == p_s1.moment_blocks
        @test sdp_summary(p_s1_m1).n_psd_blocks == sdp_summary(p_s1).n_psd_blocks + 7
        @test sdp_summary(p_s1_m1).n_affine_constraints == 490 > sdp_summary(p_s1).n_affine_constraints

        # Chordal TS (:MD) further slashes max block size 23 -> 8 and affine_cons 468 -> 362
        p_md = analyze_sparsity(pop, 2; cs = :MF, ts = :MD, sparse_order = 1, moment_one = false)
        _check_structural_invariants(p_md)
        @test sdp_summary(p_md).max_block_size == 8
        @test sdp_summary(p_md).n_affine_constraints == 362

        # eq_ts = :none keeps full equality multiplier bases (free scalars 102 -> 216)
        p_eq_none = analyze_sparsity(pop, 2; cs = :MF, ts = :block, eq_ts = :none, moment_one = false)
        _check_structural_invariants(p_eq_none)
        @test sdp_summary(p_eq_none).n_free_scalars == 216 > sdp_summary(p_s1).n_free_scalars

        # scalar_ineqs routes specified inequalities directly to Iprime (degree-0 nonnegative scalars)
        p_sc = analyze_sparsity(pop, 2; cs = :MF, ts = :block, scalar_ineqs = [2, 3], moment_one = false)
        _check_structural_invariants(p_sc)
        @test p_sc.Iprime == [2, 3]
        @test sdp_summary(p_sc).n_nonneg_scalars == 2
    end

    #=
    ========================================================================================
    THEORETICAL DERIVATION 3: Eurostag Tutorial Example 1 (loss = :l1)
    ========================================================================================
    Adding L1 epigraph variables tV[1], tP[1..3], tQ[1..3] (indices 16..22, N = 22) introduces:
      - 14 linear epigraph inequalities t_r ± d_r >= 0 (deg 1 -> Condition (ii) even at r = 1!),
        which link each mismatch d_r (9..15) with its epigraph variable t_r (16..22) into a
        size-2 clique {9, 16}, ..., {15, 22}. Total cliques remain 12 (5 voltage + 7 (d,t) pairs).
      - 7 relaxation-only complementarity equalities t_r^2 - d_r^2 = 0 (deg 2), each contained
        inside its {d_r, t_r} clique. Toggling `include_relaxation_constraints` therefore changes
        total equalities from 8 to 15 and free scalars from 11 to 18 without altering cliques!
    =#
    @testset "Eurostag Tutorial Example 1 (L1 loss & relaxation constraint toggle)" begin
        pop_l1 = build_pop_model(Powsybl.Network.create_eurostag_tutorial_example1(); loss = :l1)
        @test length(pop_l1.variables) == 22

        p_rel = analyze_sparsity(pop_l1, 1; cs = :MF, ts = :block, moment_one = false, include_relaxation_constraints = true)
        p_core = analyze_sparsity(pop_l1, 1; cs = :MF, ts = :block, moment_one = false, include_relaxation_constraints = false)
        _check_structural_invariants(p_rel)
        _check_structural_invariants(p_core)

        expected_l1_cliques = sort([
            [1, 2, 6], [2, 5, 6], [2, 3, 6, 7], [3, 4, 7], [3, 7, 8],
            [9, 16], [10, 17], [11, 18], [12, 19], [13, 20], [14, 21], [15, 22],
        ])
        @test sort(p_rel.cliques) == expected_l1_cliques
        @test sort(p_core.cliques) == expected_l1_cliques
        @test _satisfies_rip(p_rel.cliques)
        @test length(p_rel.eq_cons) == 15 && length(p_core.eq_cons) == 8
        @test sdp_summary(p_rel).n_free_scalars == 18
        @test sdp_summary(p_core).n_free_scalars == 11
    end

    #=
    ========================================================================================
    THEORETICAL DERIVATION 4: IEEE 9-bus (6-cycle + 3 radial generator stubs, loss = :l2)
    ========================================================================================
    Network topology (`Powsybl.Network.create_ieee9()`):
      9 buses, 9 branches: a 6-cycle 2 — 7 — 4 — 9 — 6 — 8 — 2 plus 3 radial generator-transformer
      stubs 1 — 2, 3 — 4, 5 — 6. Every branch activates all 4 rectangular voltage cross-terms
      (the 3 transformers have g = 0, b != 0, so P activates VR_i*VI_m, VI_i*VR_m and Q at PQ
      buses 2, 4, 6 activates VR_i*VR_m, VI_i*VI_m).
      N = 35 variables (18 voltages + 3 dV + 8 dP + 6 dQ), m = 19 inequalities, l = 18 equalities.

    1. Order r = 1:
       - Dense: 1 clique (35), max block 36, affine_cons = binomial(35+2, 2) = 666.
       - Non-chordal (`cs = :NC`): 9 branches * 4 bipartite edges = 36 size-2 cliques + 17 isolated
         mismatch singletons = 53 cliques (max size 2). Violates RIP (both K_{2,2} 4-cycles AND
         the 6-cycle 2-7-4-9-6-8-2!).
       - Minimal chordal (`cs = :MF` / `:MD`): triangulating the 6-cycle of bus voltage pairs
         produces a central 6-variable fill clique {VR_2, VR_4, VR_6, VI_2, VI_4, VI_6} =
         {2, 4, 6, 11, 13, 15}, 30 cliques total, max clique size 6, SATISFIES RIP!
       - Remarkable CS+TS effect on that central fill clique {2, 4, 6, 11, 13, 15}:
         Because buses 2, 4, 6 have NO direct branch between them, NONE of the 15 pairs among
         {2, 4, 6, 11, 13, 15} nor any linear term of them appears in A! Hence `ts = :block`
         with `moment_one = false` decomposes its 7x7 moment matrix into SEVEN 1x1 diagonal
         blocks [1, 1, 1, 1, 1, 1, 1], whereas `moment_one = true` enforces the dense 7x7 block!
       - Strict affine-constraint hierarchy: Dense (666) > PureCS :MF (122) > CS+TS :block (108) > CS+TS :MD (91).

    2. Order r = 2:
       - :MF and :MD both produce 19 cliques (max size 10), empty Iprime & Jprime, and satisfy RIP.
       - CS+TS monotonicity (Theorem 8.3):
         :MD s=1 (max_block=11, affine=1211) < :block s=1 (max_block=31, affine=1600)
         < :block s=2 (max_block=66, affine=4342) <= PureCS (max_block=66, affine=4574).
    =#
    @testset "IEEE 9-bus (6-cycle + 3 stubs, L2) — Non-chordal CS, RIP & hierarchy" begin
        pop9 = build_pop_model(Powsybl.Network.create_ieee9(); loss = :l2)
        @test length(pop9.variables) == 35
        @test length(all_inequality_constraints(pop9)) == 19
        @test length(all_equality_constraints(pop9)) == 18

        # Order 1 comparisons
        p9_dense = analyze_sparsity(pop9, 1; cs = :none, ts = :none, moment_one = false)
        p9_nc    = analyze_sparsity(pop9, 1; cs = :NC,   ts = :none, moment_one = false)
        p9_mf    = analyze_sparsity(pop9, 1; cs = :MF,   ts = :none, moment_one = false)
        p9_md    = analyze_sparsity(pop9, 1; cs = :MD,   ts = :none, moment_one = false)
        p9_blk_f = analyze_sparsity(pop9, 1; cs = :MF,   ts = :block, moment_one = false)
        p9_blk_t = analyze_sparsity(pop9, 1; cs = :MF,   ts = :block, moment_one = true)
        p9_tsmd  = analyze_sparsity(pop9, 1; cs = :MF,   ts = :MD,    moment_one = false)

        for pat in (p9_dense, p9_nc, p9_mf, p9_md, p9_blk_f, p9_blk_t, p9_tsmd)
            _check_structural_invariants(pat)
        end

        @test sdp_summary(p9_dense).n_affine_constraints == binomial(35 + 2, 2) # 666
        @test length(p9_nc.cliques) == 36 + 17            # 53 cliques, max size 2
        @test maximum(p9_nc.cliquesize) == 2
        @test !_satisfies_rip(p9_nc.cliques)

        @test length(p9_mf.cliques) == 30 && maximum(p9_mf.cliquesize) == 6
        @test length(p9_md.cliques) == 30 && maximum(p9_md.cliquesize) == 6
        @test _satisfies_rip(p9_mf.cliques)
        @test _satisfies_rip(p9_md.cliques)

        # Central fill clique [2, 4, 6, 11, 13, 15] splits into seven 1x1 blocks under ts=:block, m1=false
        center_idx = findfirst(==([2, 4, 6, 11, 13, 15]), p9_blk_f.cliques)
        @test center_idx !== nothing
        @test sort(length.(p9_blk_f.moment_blocks[center_idx])) == fill(1, 7)
        @test sort(length.(p9_blk_t.moment_blocks[center_idx])) == [7]

        @test sdp_summary(p9_dense).n_affine_constraints >
              sdp_summary(p9_mf).n_affine_constraints >
              sdp_summary(p9_blk_f).n_affine_constraints >
              sdp_summary(p9_tsmd).n_affine_constraints
        @test sdp_summary(p9_mf).n_affine_constraints == 122
        @test sdp_summary(p9_blk_f).n_affine_constraints == 108
        @test sdp_summary(p9_tsmd).n_affine_constraints == 91
        @test sdp_summary(p9_tsmd).max_block_size == 2

        # Order 2 hierarchy & RIP
        p9_r2_cs = analyze_sparsity(pop9, 2; cs = :MF, ts = :none, moment_one = false)
        p9_r2_s1 = analyze_sparsity(pop9, 2; cs = :MF, ts = :block, sparse_order = 1, moment_one = false)
        p9_r2_s2 = analyze_sparsity(pop9, 2; cs = :MF, ts = :block, sparse_order = 2, moment_one = false)
        p9_r2_md = analyze_sparsity(pop9, 2; cs = :MF, ts = :MD,    sparse_order = 1, moment_one = false)
        for pat in (p9_r2_cs, p9_r2_s1, p9_r2_s2, p9_r2_md)
            _check_structural_invariants(pat)
            @test _satisfies_rip(pat.cliques)
            @test isempty(pat.Iprime) && isempty(pat.Jprime)
        end
        @test sdp_summary(p9_r2_md).max_block_size < sdp_summary(p9_r2_s1).max_block_size <
              sdp_summary(p9_r2_s2).max_block_size == sdp_summary(p9_r2_cs).max_block_size
        @test sdp_summary(p9_r2_md).n_affine_constraints < sdp_summary(p9_r2_s1).n_affine_constraints <
              sdp_summary(p9_r2_s2).n_affine_constraints <= sdp_summary(p9_r2_cs).n_affine_constraints
        @test issubset(Set(p9_r2_s1.ksupp), Set(p9_r2_s2.ksupp))
    end

    @testset "Block merging (Appendix B.1 Fig. B.1), custom cliques, show & guards" begin
        # Magron & Wang Appendix B.1 Fig. B.1 (p. 214): two 4x4 blocks sharing 3 vertices
        # satisfy 4^3 + 4^3 - 5^3 = 128 - 125 = +3 > 0 and merge into one 5x5 block.
        merged = PowerFlowFeasibility._merge_blocks!([[1, 2, 3, 4], [2, 3, 4, 5]]; d = 3)
        @test merged == [[1, 2, 3, 4, 5]]
        # Two 3x3 blocks sharing 2 vertices: 3^3 + 3^3 - 4^3 = 54 - 64 = -10 <= 0 -> do NOT merge at d = 3
        unmerged = PowerFlowFeasibility._merge_blocks!([[1, 2, 3], [2, 3, 4]]; d = 3)
        @test length(unmerged) == 2

        # Custom cliques on Eurostag1 (branch cliques + mismatch singletons)
        pop = build_pop_model(Powsybl.Network.create_eurostag_tutorial_example1(); loss = :l2)
        custom_cliques = [
            [1, 2, 5, 6], [2, 3, 6, 7], [3, 4, 7, 8],
            [9], [10], [11], [12], [13], [14], [15],
        ]
        p_cust = analyze_sparsity(pop, 1; cliques = custom_cliques, ts = :block, moment_one = true)
        _check_structural_invariants(p_cust)
        @test p_cust.cs === :custom
        @test length(p_cust.cliques) == 10
        @test isempty(p_cust.Iprime)              # every bus voltage pair {i, 4+i} now sits in a branch clique!
        @test p_cust.Jprime == collect(2:8)
        @test occursin("SparsityPattern(order=1, cs=:custom", sprint(show, p_cust))

        # Validation guards
        @test_throws ArgumentError analyze_sparsity(pop, 0)
        @test_throws ArgumentError analyze_sparsity(pop, 1; cs = :bad)
        @test_throws ArgumentError analyze_sparsity(pop, 1; ts = :bad)
        @test_throws ArgumentError analyze_sparsity(pop, 1; eq_ts = :bad)
        @test_throws ArgumentError analyze_sparsity(pop, 1; sparse_order = 0)
        @test_throws ArgumentError analyze_sparsity(pop, 1; merge_d = 0)
        @test_throws ArgumentError analyze_sparsity(pop, 1; cliques = Vector{Int}[])
        @test_throws ArgumentError analyze_sparsity(pop, 1; cliques = [Int[]])
        @test_throws ArgumentError analyze_sparsity(pop, 1; cliques = [[1, 999]])
        @test_throws ArgumentError analyze_sparsity(pop, 1; scalar_ineqs = [0])
        @test_throws ArgumentError analyze_sparsity(pop, 1; scalar_ineqs = [99])
    end
end
