# Erdős #142 · U4 · Midpoint-closure sampling and exposed singleton cuts

**Partial, k=3 only.** Start from [SpectralLocalization](SpectralLocalization.md) and main at 6684142fcb0be5da265a5ff061a60ede669aa902. Keep the odd cyclic group Z/N, actual convex phase carrier K, nonempty modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M, actual midpoint graph G, radius Lambda>0 and normalized reserve sigma=Lambda/M. All children retain the actual intersection with A. We explicitly use the expanded convex graph with no rank or heavy-signature cap. A mixed cut below may append two phases simultaneously; this is an additional permitted macro, not an assertion about the original ordinary binary graph. No external Roth bound is used.

## 1. Decompose the next forcing problem

| Observable | Retains | Does not retain |
|---|---|---|
| Singleton exposing score | Exact realizability of a deletion as a convex restriction | Bounded axis count or bounded number of thresholds |
| Midpoint closure of sampled endpoints | All surviving original edges and their midpoint sites | Edges with endpoints outside the sample |
| Midpoint multiplicity k_m | Number of independent matching edges sharing the same midpoint | Weighted concentration of their endpoints |
| Perron incident mass h_m | Squared endpoint-vector mass on that matching | Independence between different midpoint labels |
| Weighted sampled volume V(tau) | Exact expectation of carrier volume under endpoint-mass size bias | Concentration around the expectation |
| Tilted spectral price score | One sample's Rayleigh gain and cost jointly | Universal availability of a positive score |

We develop actual convex realization and a same-child probabilistic selector. The latter has a structural counterexample: independent sampling fails on a ternary clique for all fixed sampling fractions at large dimension, while an old-axis digit cut succeeds.

## 2. Every desired carrier subset is geometrically realizable in the expanded graph

**Singleton exposure theorem.** For any nonzero x in Z/N let g=gcd(x,N), n=N/g, k=x/g. Choose r in [1,n-1] with rk=-1 mod n (exists by coprimality). Let y_s(t)=st mod N denote the fixed least nonnegative phase lift. The mixed functional

    F_x(t)=y_r(t)-N y_n(t)

has its unique maximum over the entire group at x, of value N-g. Indeed y_n(t)=n(t mod g). If g does not divide t, F_x(t)<=N-1-N<0. If g divides t, write t=g j with 0<=j<n; then y_r(t)=g(rj mod n), and multiplication by r permutes Z/n. Its unique maximum occurs at j=k. For g=1 the y_n term is identically zero and the single ordinary phase r exposes x. If x=0, use -y_1 instead. The proof does not require N prime or x invertible modulo N.

Consequently deleting x alone from any current carrier is an actual convex threshold, F_x<N-g. In prime ambient order every nonzero deletion is an ordinary phase threshold. For composite order the mixed realization can introduce two new coordinates at once; they are retained thereafter. Applying this to every point outside any prescribed nonempty S subset K realizes S by at most M-|S| such restrictions. Every intermediate contains S. In particular if S contains an actual edge triple then every intermediate has positive spectral reserve. These are finite macros, not efficient edge-count or axis-count bounds. The cost is measured at completed macro endpoints as in SpectralLocalization, not as the sum of positive reciprocal variations of all intervening cuts. For prime order the ordinary graph suffices for realization, but neither a heavy-signature nor a fixed-rank claim follows.

## 3. An exact weighted sampling criterion for self-financing repair

For B subset A define its *midpoint closure* S_B=B union all modular midpoints in K of distinct pairs in B. AP-freeness implies S_B intersect A=B. The actual graph on S_B is precisely the induced subgraph G[B], since all parent edges with both endpoints retained keep their midpoints, and nested restriction creates no new edge. Thus no independent selection of a favorable endpoint subgraph and a favorable geometric child is needed. Section 2 realizes that same S_B whenever it contains an edge.

Fix a nonnegative nonzero rational endpoint vector v with Z=v^T G v>0, R=Z/||v||², and certified U>=Lambda. Define w_x=v_x²/||v||². Independently retain each endpoint with probability 0<tau<1; let B be the resulting sample, S=S_B, t=sum_(x in B) w_x, e=sum_(x,z in B) v_x G_xz v_z/Z, and p=|S|/M. The graph has zero diagonal, so

    E t=tau,      E e=tau².

For each distinct midpoint m of an edge, its unordered incident edges form a matching of size k_m>=1, because x determines the unique partner 2m-x. Write h_m=sum w_x over the 2k_m endpoints of that matching. Define

    V(tau) = 1+(a-1)tau
       + sum_m [1-(1-tau²)^k_m
            + h_m tau(1-tau)(1-tau²)^(k_m-1)].             (1)

Then the exact weighted volume identity is

    E(t p)=tau V(tau)/M.                                 (2)

Proof. E[t |B|]=tau+(a-1)tau² by expanding over the endpoint contributing w_x and the endpoint count. For a midpoint m, if a fixed endpoint x is retained and is outside its matching, the conditional probability m is present is 1-(1-tau²)^k_m. If x is in its matching, the conditional probability is 1-(1-tau)(1-tau²)^(k_m-1), because its partner must be absent and all other disjoint pairs must fail for m to be absent. The difference of these probabilities is tau(1-tau)(1-tau²)^(k_m-1). Weight the conditional probabilities by w_x and multiply by tau. Summing over m and using disjointness of A and the midpoint set yields (2). Independence is only of endpoint sampling: no assumption of independence of different midpoint labels is made.

**Priced sample theorem.** Fix L>0. If

    (L+U/M)(R/U) tau > U/M + L V(tau)/M,                 (3)

then some sample B gives an actual proper positive-reserve macro S_B that is self-financing at price L in the sense of SpectralMidpointDebt. This is a static sufficient rational test for rational tau,L,R,U.

Proof. Consider the same-sample signed score

    X=(L+U/M)(R/U)e - (U/M)t - L t p.

Its expectation is tau times the left-minus-right of (3), hence positive. Some sample has X>0. Such a sample has t>0 and e>0, since e>0 requires positive weights on both endpoints. Set s=(R/U)e/t. The actual graph Rayleigh bound gives Lambda_S/Lambda>=s and s<=1. Dividing X>0 by t yields

    (U/M)(1-s) < L(s-p).

This is the rational self-financing test of SpectralMidpointDebt; it also forces s>p and p<1. The same S_B therefore has positive reserve, is proper, and pays its actual spectral-size toll log(Lambda/Lambda_S) by the reciprocal-reserve drop. Section 2 realizes it with all intermediate reserves positive. No assertion that individual elementary cuts in the macro are self-financing is made.

For exact Perron weights, R=U=Lambda and (3) simplifies to

    V(tau) < tau M - (Lambda/L)(1-tau).                  (4)

This replaces a fixed retention fraction by a directly computable statistic of the actual midpoint matching multiplicities and endpoint mass. It can be combined with the earlier shifted-grid selector and positive spectral-small exit. A successful sample may be selected by finite exhaustive search for positive X; the theorem is not a polynomial-time sampling guarantee. In a path of completed positive-reserve states, every accepted macro pays itself under the same spectral budget. If no candidate passes, do not infer absence of all other admissible cuts.

A weaker unpriced implication follows from E e=tau² and E(t p)=tau V/M: some positive sample has e/(t p)>=tau M/V (take the maximum over t p>0; e=0 when t p=0). Thus sigma_S/sigma >=(R/U)tau M/V. This can be neutral or decreasing. The stronger priced condition (3) is the useful one for the global budget.

## 4. Two families and a structural obstruction

**Unique-midpoint clique.** Take a=8, N=521, A={2,4,8,16,32,64,128,256}, and K=A union its ordinary distinct-pair midpoints. All A-points are even; every pair has its midpoint in K, every unordered pair sum is distinct by binary uniqueness, and no midpoint is in A. Padding prevents modular wrap in the AP equation. Thus M=36, Lambda=7, k_m=1, h_m=1/4 and K is already a midpoint closure. At tau=1/2,

    V=53/4,  (L+U/M)(R/U)tau-U/M-LV/M=5/144

for L=1, R=U=7. Therefore the priced test passes without unused carrier points. A concrete child of four endpoints has M'=10 and Lambda'=3; its spectral fraction 3/7 and p=5/18 satisfy the rational price-one inequality. The exhaustive score verifier in fact chooses a six-endpoint child with M'=21. Both are actual closures, realizable by ordinary singleton exclusions because N is prime. This is a proof of the selector on this family, not a new extremal construction scale.

**Ternary clique defeats independent sampling but not structured cuts.** Let d>=2, M=3^d, N=2M+1, T={sum epsilon_j 3^j: epsilon_j in {0,1}, j<d}, A=1+2T, K=[1,M]. The modular AP equation is ordinary by padding; the usual no-carry digit proof for T shows AP-freeness. All endpoints have odd parity, so G is the complete graph on a=2^d vertices, Lambda=a-1, with uniform Perron weights. Every carrier point is either an endpoint or the midpoint of a distinct pair: T+T gives all ternary strings with digits 0,1,2. A midpoint whose ternary sum string has k>=1 digits equal to one has

    k_m=2^(k-1), h_m=2^k/a,
    number of such midpoint labels = binom(d,k) 2^(d-k).

These are exact counts: each digit one allows two ordered assignments, while zero/two allow one each. For any fixed tau in (0,1),

    V(tau)/M -> 1 as d -> infinity.

To prove the lower bound, fix an integer K0>=1. The fraction of ternary strings with fewer than K0 ones is sum_(k<K0) binom(d,k) 2^(d-k)/3^d, which tends to zero (bounded by a fixed polynomial in d times (2/3)^d). On all remaining labels the main term in (1) is at least 1-(1-tau²)^(2^(K0-1)). Choose K0 arbitrarily large. All other terms in V are nonnegative. The upper bound V<=M follows from (2) and p<=1. This proves the limit, uniformly when tau stays in a compact subinterval of (0,1). Thus eventually V(tau)>tau M and even the unpriced average certificate no longer forces gain. In particular (4) fails for every fixed L and tau in such a compact subinterval. This is a failure of the expectation test for independent sampling, not a proof that no good realization exists among samples.

Indeed keep the old-axis prefix [1,3^(d-1)], fixing the highest ternary digit of T to zero. The actual child has a'=2^(d-1), M'=M/3, Lambda'=a/2-1, p=1/3 and s=(a/2-1)/(a-1). For d>=4 the cut satisfies sigma(1-s)<=s-p at L=1: at d=4 the two sides are 8/81 and 2/15; as d increases sigma decreases, 1-s decreases and s-p increases. Hence one structured cut is self-financing while the independent-sampling test fails in large dimensions. This identifies midpoint multiplicity, rather than mere availability of a geometrically realizable subset, as a real obstruction to this particular selection proof.

## 5. Correlated block selector and midpoint closure defect

Fix any partition A into nonempty blocks B_j. Use the same parent v,R,U and define t_j as the squared-norm fraction on B_j, e_j as the weighted ordered-edge fraction having both endpoints in B_j, and S_j=S_(B_j), p_j=|S_j|/M. Put

    W=sum_j e_j,
    V_block=sum_j t_j |S_j|.

The first statistic is one minus weighted cross-block edge mass. The second is a volume weighted by the endpoint norm, not a sum of unrelated best child volumes. It has an explicit midpoint-incidence decomposition:

    V_block = sum_j t_j |B_j|
        + sum_m sum_{j: at least one edge of midpoint m is internal to B_j} t_j.

**Correlated block theorem.** If

    (L+U/M)(R/U) W > U/M + L V_block/M,                  (5)

one of the actual midpoint closures S_j is a proper positive-reserve self-financing macro at price L. Indeed sum the signed scores X_j from section 3; the t_j sum to one. The sum is strictly positive by (5). One row has positive score and the same-child argument of section 3 applies. This uses no independence of the endpoints. For exact Perron weights the condition is

    V_block/M < W - (sigma/L)(1-W).

In the ternary clique partition by the highest digit gives W=(a/2-1)/(a-1), V_block=M/3. Thus (5) passes for every d>=4 at L=1, even though independent sampling fails for all fixed fractions in large dimensions. The partition theorem is a certificate for a supplied partition, not a proof that a universally useful partition can be found.

**Equal-block closure defect.** At a padded interval root let B be a largest parity clique of size b, so Lambda=b-1>0. Suppose b is divisible by k>=2 and partition B into k equal consecutive blocks of b/k points in the axis-1 order. Use the Perron vector uniform on B and zero elsewhere; the remaining A-points can be in zero-weight blocks. The closures S_j of the k positive-weight blocks are disjoint, because each contains only sites between its own minimum and maximum endpoints. Write

    D_closure=M-sum_(j=1)^k |S_j|.

Then (5) follows exactly when

    D_closure > (k-1)(M/(b-1)+b/L).                       (6)

Indeed W=(b/k-1)/(b-1) and V_block=(M-D_closure)/k; substitute these in (5) and multiply by kM. The defect includes internal sites that are not any retained midpoint or endpoint as well as gaps between blocks. Thus (6) is not merely the largest-gap test. It still does not force such a defect or bound it independently of the extremal problem. In the expanded graph section 2 realizes the actual closure; restricting only to its enclosing old-axis interval can lose the volume gain.

## 6. Verification and pending dependency

Run from repository root:

    python3 research/142/verify_midpoint_sampling.py

The local run passed 2550 singleton-exposure rows across odd N=3,...,101 (444 nonunit x), 206 exact sampling-state rows (121 passing the price-one criterion), the unique-midpoint clique, and the ternary multiplicity formula for d=2,...,8 (materialized and exhaustively sampled for d=2,3). The checker enumerates every sample of the small A, computes rational probabilities and the actual child closure, and checks both expectation identities and the same-child inequality. The asymptotic limit is a written proof, not inferred from the small computations. The printed decimals in the ternary example are descriptive; the tests are exact fractions. The extended verifier additionally passed 170 exact correlated partition rows, 74 with a positive price-one certificate, and the highest-digit partition for d=4,5,6. For the latter the exact score is respectively 14/405, 638/7533, 586/5103.

[MidpointSampling.lean](MidpointSampling.lean) is the associated Lean development for the modular exposure arithmetic (given explicit inverse certificates) and finite positive-row selection. The corrected module compiled in [GitHub Actions run 49004439124](https://github.com/luiscnoguera/erdos-bounty-problems/actions/runs/49004439124), at head `c60f3bd573e649a4011f103953d994a88dad4c46` on pinned Lean 4.19.0, with warnings as errors. All five declarations (scaled_phase, kernel_phase, inverse_cancel, expose_nonzero, positive_sample) were checked; the full audit compiled 24 modules and printed 133 axiom reports, with only propext, Quot.sound, Classical.choice across the reports and no sorryAx. Earlier attempts failed on an unsupported tactic and an unnormalized congruence rewrite; the corrected revision is the certified one. The expose_nonzero statement proves uniqueness of the actual two-phase score on all residues given explicit inverse identities; existence of the inverse certificate via coprimality remains a written argument. The full probability identity, graph Rayleigh step, and asymptotic obstruction remain written proofs unless separately formalized.

**Pending U4:** force a correlated partition satisfying (5), for example a sufficiently large closure defect in (6), or combine the priced sampling and partition tests with adaptive phase localization and bounded preparations. The expanded graph's unpriced viability was already proved; arbitrary carrier realization makes the geometric part of sampling exact but does not bound its price or the number of elementary cuts. The ternary obstruction shows why merely increasing the sample search or replacing one uniform retention parameter does not supply a universal expectation criterion. The target O_H(1/alpha) spectral preparation budget remains unresolved. No new general bound or asymptotic equivalent is claimed. Status Partial, exclusively k=3.
