# Erdős #142 · U4 · Spectral localization, exact triple exit, and a priced dictionary obstruction

**Partial, k=3 only.** Continue [SpectralMidpointDebt](SpectralMidpointDebt.md) at 88f0032524b866c65b8d547bd25a2433fa68bd09; main was identical before editing. Keep its odd cyclic group, convex carrier K in fixed integer phase lifts (axis 1 active), modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M, actual midpoint adjacency G, spectral radius Lambda>0, sigma=Lambda/M, and u=1/sigma. Unless stated otherwise K excludes zero, as at padded interval roots. H>=2 remains the spectral-small threshold. The expanded positive-reserve graph is distinct from the original fixed-heavy-signature graph. All selected sets are actual convex restrictions; no arbitrary thinning of A or deletion of old phase lifts. No external Roth estimate is used.

Three results separate availability from price. Shifted rank grids give a static weighted localization certificate. Every positive graph state excluding zero admits an exact three-point terminal macro of at most four ordinary phase thresholds, for composite as well as prime ambient order. Thus unpriced viability of the expanded graph is settled. The macro price may still be too high. Finally the previous affine scrambling is strengthened to a spectral-price obstruction for parity-balanced dictionary boxes, including all boxes built from sufficiently small positive integer frequencies. Bounded spectral retention cannot cross the obstructed horizon without a quadratic-logarithmic preparation bill.

## 1. Decomposition

| Observable | Measures / retains | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Triple rank span d_r(x,z) | Entire actual edge, including its midpoint in a fixed phase order | Positions across other phase axes | Exact shifted-grid survival probability |
| Weighted localization profile F_r(b) | Fraction of Perron edge mass retained on average by a b-rank grid | Which particular grid cell wins | Same-cell Rayleigh certificate |
| Spectral localization price | Lower spectral retention bound versus a carrier-size cap | Future availability | Static self-financing macro criterion |
| Minimum triple span | Shortest actual internal edge interval, no spectral approximation | Whether its spectral loss is cheap | Positive spectral-small terminal macro |
| Coset and unit step of a triple | Arithmetic of its modular half-difference | Geometry of the parent outside that coset | Exact three-point terminal macro for all odd moduli |
| Parity-refined box discrepancy | Actual counts in both original axis-1 parity classes | Arbitrary new axes with severely unbalanced parity | Upper bound on spectral reserve at every large dictionary descendant |

The developed mechanisms are localization/terminal macros (sections 2–3) and the spectral dictionary obstruction (section 4). The effective toll is still the actual logarithmic loss of Lambda. No assertion that a rank order or a Fourier witness automatically localizes is made.

## 2. Shifted rank localization

Fix a phase order r that is injective on K (axis 1 always qualifies). Number its attained sites by ranks 0,...,M-1. For an ordered graph edge (x,z) with midpoint m define

    d_r(x,z)=max(rank(x),rank(z),rank(m))-min(rank(x),rank(z),rank(m)).

In particular d_r>=2. Use any nonnegative rational endpoint vector v with Z=v^T G v>0, Rayleigh quotient R=Z/||v||², and certified upper bound U>=Lambda as in SpectralMidpointDebt. Give the ordered graph edge mass v_x v_z/Z. Let nu denote this probability law. For an integer 1<=b<M set

    F_r(b)=E_nu (1-d_r/b)_+.

For each h=0,...,b-1 partition K by floor((rank+h)/b). The nonempty cells are ordinary phase intervals, each containing at most b carrier points. For a fixed triple of span d the number of shifts putting all three sites in a single cell is exactly max(0,b-d). This counts possible grid boundaries between the minimum and maximum rank; truncation at the ends of K does not alter the count. Thus the average total surviving weighted edge mass of the b partitions equals F_r(b).

**Localization theorem.** If F_r(b)>0, some actual grid cell I has

    p=|I|/M <= b/M,
    Lambda_I/Lambda >= s := (R/U) F_r(b)>0,
    sigma_I/sigma >= s/p >= s M/b.                      (1)

Proof. Some partition has total surviving edge mass >=F_r(b). In each cell let e be its weighted triple mass and t the fraction of the squared v-norm there. The t's sum to one, and t=0 implies e=0. Hence some cell with t>0 has e/t>=F_r(b). The restricted vector's Rayleigh quotient is R e/t, yielding (1). In particular the midpoint is in that very cell; there is no separate endpoint-only optimization. The cell can be isolated by at most two ordinary phase thresholds, appending r if fresh. Each intermediate contains I, so its Lambda is positive. Treat the two-threshold operation as one completed macro for pricing; no individual self-financing inequality at the intermediate is asserted.

**Static price.** For a fixed price L>0, if s>b/M and

    (U/M)(1-s) <= L(s-b/M),                              (2)

then the completed macro is self-financing by the rational test (11) of SpectralMidpointDebt, with its actual p<=b/M. If s>=1-kappa(1-b/M) for 0<=kappa<1, it is a strong compression at the actual p only when the same inequality holds with p itself; (2) still follows for L>=kappa (U/M)/(1-kappa) by using the cap b/M in both sides. This is sufficient, not necessary. For example r=1, N=1009, K=[1,504], A={1,3,7,9}, the graph is K4, R=U=3, and b=32 gives F=41/48, while p<=4/63. The exact profile is already a strong certificate at the cap; the verifier finds a cell containing all four endpoints and all their midpoints, with actual spectral retention one. This is an illustrative concentrated example, not a claim that arbitrary reached states are localized.

For several injective phase orders with independent shifts and chosen block sizes b_i, the same proof applies to intersections of grid cells: the survival probability is the product of (1-d_i/b_i)_+, and the squared-norm fractions of all nonempty intersections sum to one. Replace F by the expectation of the product and use any valid upper bound on actual cell masses (in particular min_i b_i/M). Such a cell is reachable by at most two thresholds per order. Independence is of the shifts only; no assertion of independent phase values on K is made.

**Anti-localization consequence.** If every proper phase interval in the order has sigma_I<=sigma, use an exact unit Perron vector (so R/U=1) to obtain F_r(b)<=b/M at every b<M. In particular nu(d_r<=b/2)<=2b/M. More generally if none of the grid cells is self-financing at price L, the exact-Perron version of (2) implies

    F_r(b) <= (L b/M+sigma)/(L+sigma).

These are necessary conditions for the specified failure, not sufficient ones. They expose the precise weighted spread that a proof of forced localization would need to contradict. A lack of concentration cannot be inferred solely from the number of occupied signatures.

## 3. Exact spectral-small exits, including composite moduli

**Minimum-span lemma.** In any injective phase order of a state with positive graph reserve, let d be the smallest span of any actual graph edge. The interval of ranks between the extreme sites of one minimizing triple contains exactly one unordered midpoint edge. Indeed any other internal triple must have span at least d, hence exactly d, and must contain both extreme sites. The extreme sites cannot both be midpoints of a single edge, since a triple has one midpoint outside A and two distinct endpoints in A. If both extremes belong to A, they determine the unique modular midpoint. If one is an endpoint and the other a midpoint, they determine the unique other endpoint by z=2m-x. In either case the edge is unique. Thus the actual interval child has Lambda'=1, M'=d+1, sigma'=1/(d+1). It is reachable in at most two thresholds; all intermediate states retain the edge. Its spectral toll is log Lambda and its completed reciprocal debt is (d+1-u)_+. The child may have more than two A-points, but is a positive spectral-small state for H>=2.

At a padded interval root [1,n] in Z/(2n+1), the largest parity clique has size B and Lambda=B-1. The B-1 consecutive gaps in that clique sum to at most n-1; their midpoint sites are internal. Thus d<=(n-1)/(B-1) and the completed reciprocal debt of the minimum-span macro is <=1. This proves a positive small-spectral exit in the OLD axis, though not a bound on its spectral toll log(B-1). In the previous Z/19 obstruction A={1,3,7,9}, d=2, M'=3, sigma'=1/3=sigma, giving the neutral exit without a strict gain.

### Exact three-point exit with at most four ordinary thresholds

**Theorem.** Let N be odd, 0 not in K, and let x,z be distinct endpoints of an actual graph edge, m=(x+z)/2 in K. There is a nested macro of at most four ordinary phase thresholds, with at most two new phase axes, whose final carrier is exactly {x,m,z}. All intermediate states retain all three sites. No rank or label condition is used. The theorem belongs to the expanded positive-reserve graph, not the original heavy-signature graph.

Proof. Write d=(z-x)/2 modulo N using its nonzero representative, g=gcd(d,N), n=N/g>=3 (odd), d0=d/g. The triple is m-d,m,m+d modulo N. First restrict to the coset x'=m modulo g. If g=1 this is unnecessary. Otherwise the phase axis n has residue n(x' mod g), so one phase band isolates this coset in at most two thresholds. On this coset any integer r with r d0=1 modulo n gives an injective phase order: differences of two coset points are g times integers, and multiplication by r is invertible modulo n. In particular r d=g modulo N. We will choose r so that the middle site's phase y=r m mod N lies in [g,N-g-1].

Let r0 be the inverse of d0 modulo n in [1,n-1]. All r=r0+k n, k=0,...,g-1, are nonzero representatives with the required inverse condition. If g divides m, the value y is independent of k and a multiple of g. It cannot be 0,g or N-g: because r is injective on the subgroup of multiples of g, these would mean respectively m=0,d,-d modulo N, forcing one of the three sites to be zero. Hence y is in the desired interval. If g does not divide m, the attainable y's are equally spaced around the residue circle with spacing n gcd(m,g)=N/L0, where L0=g/gcd(m,g)>=3 (odd). The ordinary interval [g,N-g-1] contains N-2g>=N/3 consecutive integer sites, so it contains at least one member of that equally spaced set. Choose the first successful k. No global invertibility of r modulo N is needed.

The phases of the triple are now y-g,y,y+g with no wrap. On the chosen coset all attained r-sites belong to one residue class modulo g, and the phase map is injective there. The closed interval [y-g,y+g] therefore contains exactly the three triple preimages. At most two additional ordinary thresholds isolate this interval. The first coset and then phase-band restrictions are convex in the enlarged fixed lifts. All intermediates contain the triple and hence have a positive graph edge. AP-freeness makes m outside A; the two endpoints are in A. Thus the terminal carrier is exactly three sites, its A has size two, and its spectral radius is one. This proves the theorem.

If g=1, only the second band is needed; this covers prime N. The proof handles nonunit half-differences and the possible phase seam without assuming a cyclic shift of the fixed lift. If K contains zero, the same proof applies to any edge triple avoiding zero, but we do not claim that such an edge always exists.

**Exact price and its limit.** The entire macro has

    p=3/M, Lambda'=1, sigma'=1/3, u'=3,
    ell=log Lambda, C=log(M/3), (u'-u)_+<=1,

using sigma<=1/2 from SpectralMidpointDebt. Therefore unpriced viability in the expanded positive-reserve graph is universal for positive-representative states, and it does not require the earlier strict selector. However the reciprocal bound is NET over the completed macro, not a bound on the sum of the individual threshold debts. Intermediate reciprocals may rise. A macro-level budget is legitimate if no new witness is demanded mid-macro and its actual endpoint toll is charged once; all intermediates are proved positive. The terminal macro is self-financing at price L precisely when log Lambda<=L(u-3) (for Lambda>1 this needs u>3). We have not proved this inequality. Inserting an arbitrary terminal macro as a preparation gives T_s=log Lambda and does not yield an independent upper bound on log M. The exact exit removes the viability obstruction, not the quantitative one.

## 4. Spectral-price obstruction on parity-balanced dictionaries

A simple density-only dictionary obstruction does not directly bound the spectral reserve: an initial interval graph consists of two parity cliques, and a phase restriction can bias the carrier parity. In particular doubling a scrambled set and restricting to even carrier sites does NOT preserve all its midpoints; the proposed complete-graph reached-carrier shortcut is invalid. The following proof retains both parity counts and explicitly bounds the carrier imbalance instead.

### Uniform parity-refined box counts

Use the explicit coded-color seed of AffineEscape with parameter t, a=2^(t²), length n=L_t a, log L_t=Theta(t), and choose a prime 2n<P<4n. The seed is modular AP-free in Z/P. Affinely scramble it in Z/P, represent zero by P, and pad into Z/(2P+1), K0=[1,P], exactly as in ResidueFolding. Put alpha=a/P, so alpha^(-1)=a^(o(1)) and log a=Theta(log²(1/alpha)).

Fix a dictionary D of B nonzero frequencies modulo N=2P+1 before choosing the affine image, and a fixed interval constraint cap k>=1. A box is an intersection of at most k phase intervals in D. The quantile-net lemma of AffineRankFolding extends to simultaneous tests of S intersect {x parity j}, j=0,1, for every such box S: if

    8(k+1) B^k (36k/epsilon)^(2k) < epsilon² a,           (3)

some affine image A satisfies

    ||A intersect S intersect parity j|-alpha |S intersect parity j||
         <= epsilon a                                    (4)

for both parities and every box. To see this, use the same prefix brackets as that lemma, intersect both brackets with the fixed parity class (the difference only shrinks), and double the finite net-query count. The exact two-point affine-group variance is <=a for each fixed test; Chebyshev at epsilon a/2 and the union bound give (3). Monotone interpolation incurs at most epsilon a/4, so (4) holds. This is not an independence assumption about higher moments.

At the padded root every actual graph edge has both endpoints of the same parity, since the opposite-parity modular midpoint is outside [1,P]. The root graph is the union of its two parity cliques, so Lambda0=max(a_even,a_odd)-1>=a/2-1. Every descendant graph is a subgraph of the two original parity cliques restricted to its actual A. If S is a box of size M' and parity imbalance |M'_even-M'_odd|<=h(S), (4) implies

    sigma_S <= max(|A_S,even|,|A_S,odd|)/M'
             <= (alpha/2)(1+h(S)/M'+2 epsilon P/M').     (5)

This uses only the maximum possible clique size; no actual edge-survival lower bound is assumed. It applies also to nonprogression boxes. It applies to arbitrary dictionaries on those boxes satisfying the specified carrier imbalance bound, but does not assert that all such dictionaries have balanced parity.

**A concrete simultaneous horizon.** Fix k and take kappa=1/[12(k+1)], B<=floor(a^kappa), all dictionary frequencies positive integers r<=floor(a^kappa) (including 1), lambda=a^(-kappa), epsilon=alpha² lambda/100. A phase interval of r in [1,P] is a union of at most r+1 integer intervals: on each nonwrapping segment the phase is affine increasing. The intersection of finite unions of integer intervals has at most the sum of their component counts (each component begins at a component beginning of one of the inputs). Each interval has parity imbalance at most one. Thus h(S)<=k(floor(a^kappa)+1) for every box. The same proof works for any fixed dictionary with this component-count bound, not just small integer frequencies.

For these parameters (3) holds for sufficiently large t: the failure probability is O_k(a^((3k+2)kappa-1) alpha^(-4k-4))=o(1). Every box with M'>=lambda P satisfies

    sigma_S <= (alpha/2)(1+eta),
    eta=k(floor(a^kappa)+1)/(lambda P)+2 epsilon/lambda
       =O_k(alpha²).

The first term is a^(-1+2kappa+o(1))=o(alpha²). Also sigma0>= (alpha/2)(1-2/a). Consequently at every positive large box

    log(sigma_S/sigma0) <= O_k(alpha²),
    u0-u_S <= (2/alpha)(4/a+eta)=O_k(alpha).             (6)

For the latter use a>=4 and 1/(1-2/a)<=1+4/a and 1/(1+eta)>=1-eta. All boxes obey this bound for the SAME affine image. The size and reciprocal-volume horizons are superpolynomial in 1/alpha.

### Price of crossing the horizon

Consider any path of positive-reserve completed states starting at K0, all of them dictionary boxes with at most k constraints (the actual path may choose frequencies adaptively from the fixed dictionary). Use the actual self-financing test at a fixed price L>0, marking other macros as preparations with the actual D_s,T_s of SpectralMidpointDebt. At every prefix ending in a large box, summing reciprocal drops and spectral tolls gives

    sum ell <= L(u0-u_S+D_s)+T_s
             <= L D_s+T_s+O_(k,L)(alpha).
    log(M0/M_S) <= L D_s+T_s+O_(k,L)(alpha).             (7)

The latter is (9) of SpectralMidpointDebt plus (6). This is more restrictive than a density discrepancy statement: even with arbitrary density-decreasing self-financing cuts, the total shrinkage of large boxes is negligible if there are no preparation charges. It allows any spectral retention until a horizon-crossing move.

Suppose every completed macro has actual spectral retention Lambda'/Lambda>=alpha^C for some fixed C>=0 (alpha is the ROOT density). If a first state has M'<lambda P, the preceding prefix is large. Its accumulated spectral toll is bounded by (7), and the crossing toll is <=C log(1/alpha). Since Lambda'<=M'/2<lambda P/2 and Lambda0>=a/2-1, the total toll through that crossing is at least

    log((a-2)/(lambda P))
        = kappa log a - log(1/alpha)+log(1-2/a).

Combining gives the necessary preparation charge, measured already before the crossing,

    L D_s+T_s >= kappa log a -(C+1) log(1/alpha)-O_(k,L)(1)
               = Omega_k(log²(1/alpha)).                (8)

A path reaching spectral-small with no such crossing and with L D_s+T_s=o(log a) is also impossible: since Lambda>=1, u<=u0+D_s=O(1/alpha+log a), spectral-small implies M<=H u=O_H(1/alpha+log a)<<lambda P. Hence no entirely self-financing path with polynomially bounded spectral retention reaches spectral-small within this dictionary and cap. Allowing neutral terminal exits with the same retention bound does not cure this obstruction; a tiny last jump can evade it only if its spectral retention is superpolynomially small in alpha (or adequate preparation charges have already been paid).

This is a genuine price obstruction for a specific geometric class, not a universal failure of spectral viability. Frequencies chosen outside the dictionary, parity-unbalanced carriers not covered by (5), larger constraint caps, or the exact terminal macro of section 3 with very small spectral retention may escape. The lower bound in (8) is only quadratic-logarithmic, and is much smaller than the sought O_H(1/alpha) preparation budget. No new extremal construction or upper bound is claimed.

## 5. Verification and remaining dependency

Run from repository root:

    python3 research/142/verify_spectral_localization.py

The command was executed locally, using the preceding exact verifier's graph and Rayleigh/Collatz functions. It checks 1554 small AP-free interval/reached-state rows, 10298 shifted-grid profile rows (4252 positive, 6 passing the conservative price-one profile test, zero strong profiles in this small suite), 3108 minimum-span checks in two injective orders, and 1057 order/state rows exhibiting midpoint wrap. The explicit large localized clique supplies a strong profile outside the small suite. No fresh-phase priced nonterminal example meeting the extra search filter was found in that suite. It also checks 42640 distinct triple rows across odd N=5,...,81 (7638 with nonunit differences), including the coset and seam handling, and 663 parity-box transfer rows with the actual measured discrepancy on one small scrambled seed. The last experiment tests the transfer inequality, not the asymptotic existence theorem. All checks use exact integers and Fraction arithmetic. No Lean/Lake executable was available; no new formalization is claimed.

**Pending U4:** the expanded positive-reserve graph now has an unconditional unpriced terminal path for all positive-representative states. Prove that actual macro-level spectral preparation charges D_s,T_s can be globally bounded by O_H(1/alpha), or force the terminal macro to be self-financing, or find sufficiently inexpensive localization/other productive moves before the last jump. If the old per-threshold budget is used rather than macro endpoints, control intermediate reciprocal debt separately. The original fixed-heavy-label graph is unchanged. The parity-balanced dictionary obstruction rules out small preparation costs with bounded spectral retention in that class, but does not refute the desired weak budget or general adaptive directions. The previous R/R_aff, carry-cover, weighted-contamination and original hybrid alternatives remain available. Status Partial; exclusively k=3.

### Lean certificate added after the written proof

[SpectralLocalization.lean](SpectralLocalization.lean) formalizes the abstract rank-order minimum-span uniqueness theorem, using the midpoint and partner maps as explicit hypotheses, and the natural-number reciprocal debt lemma. GitHub Actions run [49003373269](https://github.com/luiscnoguera/erdos-bounty-problems/actions/runs/49003373269), head `df0580a27633c7caf4b5c16a50d135fa6d1614ef`, compiled it with the repository's pinned Lean 4.19.0 and warnings as errors. All five printed dependency reports contain only standard Lean axioms (propext, Quot.sound, and in two cases Classical.choice), not sorryAx. The full modular construction of the coset and seam, the Rayleigh localization theorem, and the asymptotic dictionary obstruction remain written proofs, not Lean-certified statements. The repository workflow [Lean 142](../../.github/workflows/lean-142.yml) has subsequently been extended to compile every top-level research/142 Lean module on relevant pushes and pull requests.
