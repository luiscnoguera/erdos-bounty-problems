# Erdős #142 · Transversal mechanism: two proved bridges and an eligibility audit

**Partial.** This extracts the mechanism of [EntryTransversal](EntryTransversal.md) and [ClusteredEntry](ClusteredEntry.md), without assuming that an interval argument applies to arbitrary geometry. The two developed destinations are U2/U3 (transport a relative spectral witness through a priced entry) and T2/T3 (progression length k>3). Neither gives an unconditional improved asymptotic bound.

## 1. Abstract ingredients and destination check

The interval mechanism uses five pieces, all of which must be supplied in a destination:

1. A finite ordered carrier K, with a distinguished subset A and normalized mass laws P,Q (or specified replacements).
2. An interval family of defects in consecutive A-ranks, stable as internal defects under the chosen restrictions. A boundary through a defect prevents its being wholly inside any cell.
3. The interval piercing equality: greedy right endpoints give disjoint interval witnesses and a matching hitting set. Alternatively cap cell sizes, hit only short defects and discard the mass of cells crossing the marked edges. This is an interval fact, not a theorem for arbitrary geometric sets or hypergraphs. For example on three possible boundary positions, the noninterval family {1,2},{2,3},{1,3} has packing number one but hitting number two.
4. One cell must retain enough A and K, and must be reachable by valid cuts. Summing masses of the same candidate family gives a density ratio; it does not combine independently optimized witnesses.
5. The new local certificate must survive or be recoverable after restriction, and must yield a witness for the destination's original statement. A finite path ending at a small set is not itself an asymptotic equivalent.

| Destination | Defect and cut | Mass and hereditary property | Recovery / first missing ingredient |
|---|---|---|---|
| U2/U3, three terms | Internal rank defects from R; old-axis convex cells; additional centered-character cancellation measured separately | Q/P on the same partition; R is stable within clean cells, but a centered coefficient is NOT hereditary | Local spectral witness or density gain under explicit contamination and redistribution alternatives (§2); regular-Bohr form is not preserved in general |
| T2/T3, k>3 | Replace parity label by lifted residues modulo k-1; gap and heavy-label defects in the same rank order | Original P,Q; compatible convex lifts; new labels unchanged by old-axis cuts | All interpolated points are actual k-AP terms; a missing interior point replaces the midpoint (§3); signed Fourier midpoint argument does not automatically transfer |
| Another indexed open problem | No eligible distinct open problem at the checkpoint | See eligibility audit below | Do not invent a research node or reopen a resolved problem |

**External destination audit (December 12, 2026).** The repository's [open research index at the starting SHA](https://github.com/luiscnoguera/erdos-bounty-problems/blob/5d0cbb5593f54fc9daec89e867ae5cc39818b1fc/research/README.md) contains only #142. Its [project solutions index](https://github.com/luiscnoguera/erdos-bounty-problems/blob/5d0cbb5593f54fc9daec89e867ae5cc39818b1fc/solved/README.md) is empty. The only other numbered problem indexed is #707, in the [literature resolutions](https://github.com/luiscnoguera/erdos-bounty-problems/blob/5d0cbb5593f54fc9daec89e867ae5cc39818b1fc/literature/README.md). The primary paper of Alexeev and Mixon, [Forbidden Sidon subsets of perfect difference sets, arXiv:2510.19804v2](https://arxiv.org/abs/2510.19804), revised January 16, 2026, proves that {1,2,4,8,13} is a finite Sidon set that cannot extend to a finite perfect difference set and documents Hall's earlier counterexample. This answers the original extension conjecture negatively, with Lean reproducibility. Consequently it is not an open candidate. There is no third eligible indexed destination; the two internal transfers below are the only ones developed here. No external problem is added or marked open.

## 2. U2/U3: priced transport of a centered witness or density gain

In the exact convex carrier model, let a fixed partition K_i of K into m nonempty old-axis cells be obtained by rank cuts, with q_i=Q(K_i), p_i=P(K_i). Let B be any fixed set of unavailable cells, chosen from parent data, with sum_(i in B) q_i<=zeta. For example, for the clustered grid one can discard marked and inaccessible cells, with zeta<=omega+eta; then every remaining cell is accessible, convex, and in R. More generally any verified hereditary cell property can be used, not necessarily R. We use the same partition and never change weights after examining a favorable cell.

For a nonzero frequency r put chi(x)=exp(2 pi i r x/N) and delta=|E_Q chi-E_P chi|>0. For q_i>0 define P_i,Q_i by conditioning, and delta_i=|E_(Q_i) chi-E_(P_i) chi|. If q_i=0 interpret q_i delta_i as zero. Set

    T = (1/2) sum_i |q_i-p_i|,
    Drift = sum_i (q_i-p_i) E_(P_i) chi.

The exact identity is

    E_Q chi-E_P chi = sum_i q_i(E_(Q_i) chi-E_(P_i) chi) + Drift.

The between-cell term has modulus <=2T, while every delta_i<=2. A large global witness can be entirely in the between-cell term; treating the centered witness itself as a hereditary interval predicate is invalid. This identity supplies the extra accounting needed at U2/U3.

**Dichotomy theorem (one actual cell).** For every partition and fixed unavailable family above, if zeta<=delta/64, there is an available nonempty-A cell with

    q>=delta/(64m),  p>=alpha q>=alpha delta/(64m),

and the following alternative, determined by the parent's T:

- If T>=delta/16, the same cell has beta/alpha=q/p>=1+delta/32.
- If T<delta/16, the same cell has beta>=alpha/2 and delta_i>=delta/2.

Here beta is its actual density. If all available cells are accessible and certified, those properties hold for the selected cell in either alternative. In particular the volume cost is <=log(64m/(alpha delta)), without changing the old lifts.

Proof. Discard the unavailable cells and those with q_i<epsilon/m, epsilon=delta/64. Their combined q-mass is <=zeta+epsilon. If T>=delta/16, the total positive surplus sum_i(q_i-p_i)_+ equals T. Removed cells cost at most their q-mass in positive surplus. Remaining positive cells thus carry surplus at least T-zeta-epsilon>=delta/32, and their total p-mass is at most one. A maximal ratio among them is >=1+delta/32. It is available and has the stated q. If T<delta/16, discard in addition cells with q_i<p_i/2. Their q-mass is at most T because q_i<=p_i-q_i there and the negative surpluses sum to T. The exact identity and triangle inequality imply sum_i q_i delta_i>=delta-2T. Discarded cells contribute at most 2(zeta+epsilon+T). The remaining weighted local amplitude is therefore >=delta-4T-2(zeta+epsilon)>=(11/16)delta. Since their q-mass is <=1, one has delta_i>=delta/2, and meets q_i>=epsilon/m and q_i/p_i>=1/2. In both cases inclusion gives p>=alpha q. All inequalities apply to that one cell.

**Reassembly and limits.** With a centered witness delta>=alpha/(3H) as in EndpointGuard, a polynomial m in 1/alpha and the explicit hypothesis zeta<=delta/64 give an O_H(log(1/alpha)) entry cost (constants depend on the polynomial). The large-redistribution alternative is a genuine relative density gain on a certified child. The small-redistribution alternative retains an actual centered Fourier witness at the same frequency, with constant loss in density and amplitude; it is not asserted to be a density gain. If r has an old lifted linear representation with the bounded oscillation required in [RunningBudget §1](RunningBudget.md), its local witness can be used there with the parameter delta/2. Otherwise the representation or regular translated window must be supplied separately. In particular the new delta_i is not automatically at least beta/(3H) if beta increased. A general convex old-axis slab is not necessarily a symmetric regular Bohr window of [RegularChild](RegularChild.md). No general U3 selection or further spectral recurrence follows merely from this partition. The hypothesis on zeta is stronger than the constant retained-mass condition for entry into R; it remains to force a useful partition with this smaller unavailable mass.

**Two nontrivial exact examples.**

1. Let N=29, K=[1,14], A=1+T with T={0,1,3,4,9,10,12,13}, the three-digit ternary 0/1 set, H=2, axis 1. It is AP-free by digit reduction and padding. Split K into [1,7] and [8,14]. Each has four A points, both are nonterminal and in R, p_i=q_i=1/2, and T (total variation) is zero. At frequency r=1 the centered witness is nonzero: multiplying by aM gives a nonzero integer polynomial in a primitive 29th root of unity of degree <=14, less than deg Phi_29=28. The small-redistribution alternative therefore transfers a nonzero relative witness to a same-density certified child.
2. Witness erasure in the large-redistribution case is possible even for two nonterminal certified cells, not just singletons. Use N=303, axes=(1,101), H=4,
   
       K_1={3j: 0<=j<14}, K_2={3j+1: 20<=j<40},
       K=K_1 union K_2,
       A=3T union {3(20+j)+1: j in T}
   
   with the same ternary set T. This is a convex phase carrier: take the hull of the segments occupied at second phase 0 and 1/3. These are the only attained phase rows in the hull, and its two row ranges select exactly K_1,K_2. The two residues 0,1 modulo 3 force any 3-AP to be monochromatic modulo 3; no wrap of second differences is possible and each normalized fiber is AP-free. An old-axis threshold separates the two cells. Each has eight A points, at most four old labels and size <=18H in A, so it satisfies R. At r=101 the character is constant on each cell (1 and exp(2 pi i/3)), hence both local delta_i are zero. But q_1=q_2=1/2, p_1=14/34,p_2=20/34, T=3/34 and delta=3 sqrt(3)/34>0. All global centered signal is between-cell drift. The first alternative gains density on K_1; a theorem asserting simultaneous preservation of this witness would be false. This is the precise missing ingredient in a naive transversal transfer to spectral certificates.

## 3. T2/T3: lifted residue interpolation replaces midpoint parity

Let k>=3 be fixed, ell=k-1, and take an odd ambient modulus N coprime to ell. Use a convex carrier K in the original nonnegative phase lifts with axis 1 active. Let A⊆K have no nonconstant modular k-AP (in particular no k distinct equally spaced terms). Replace the old parity signature by

    label_ell(x) = ((r_i x mod N) mod ell)_i.

Choose fixed H>=2 and require a heavy label of at least a/H points at nonterminal states, as before. For an interval root take H>=ell; the single axis gives at most ell labels. In transferring back from an ordinary k-AP-free interval [1,n], choose any odd N>2(n-1) coprime to ell (there are arbitrarily large such N, for instance N=2 ell j+1). Modular k-APs in the interval have all successive integer second differences zero, since they vanish modulo N and have magnitude <N; thus they are ordinary, and nonzero step modulo N makes them nonconstant. This gives the needed qualitative embedding.

**Lifted interpolation lemma.** For any two distinct points x,z of K with the same new label, put d=(z-x)/ell in the cyclic group, using the inverse of ell. All k terms x+j d, 0<=j<=ell, belong to K and are distinct. In the axis-1 order they lie monotonically between the endpoints.

Proof. For each old coordinate r_i, let u and w be the integer residues of r_i x and r_i z in [0,N). Their equality modulo ell makes every ((ell-j)u+jw)/ell an integer in [0,N). Multiplying it by ell gives the congruence of ell r_i(x+j d) modulo N. Invertibility of ell identifies the exact least nonnegative residue, not just an unrelated real interpolation. Divide by N to obtain the convex combination of the old lifted phase vectors, so the term is in K. The axis-1 coordinate is strictly monotone when x and z are distinct (orient them increasingly); thus all terms are distinct and internal terms lie strictly between endpoints.

**Hereditary hole lemma.** For every consecutive block of b A-points, if a new label occurs h times, there are at least h-1 distinct K\A points strictly inside the block, provided A is modular k-AP-free. In particular if b>H and the block has a heavy label, at least one internal K-rank gap is nonempty.

Proof. Order the h points of that one label. Each adjacent pair in this class gives the k-term progression from the interpolation lemma. Its endpoints are in A, so at least one of the k-2 interior points is missing from A. The open axis-1 intervals between consecutive class points are disjoint; choosing a missing interior point from each gives h-1 distinct holes in K. We do NOT sum these hole counts over labels, where holes could coincide. If b>H the heavy count h>=b/H is at least two. A missing point inside the span of the consecutive A-block must be in one of its internal gaps. Conversely, if all these interpolated points belong to A, the lemma explicitly recovers a genuine nonconstant k-AP, not merely a residue collision.

Define R_k by the same inequalities as R, g_b>=b/(18H) and h_b>=b/H for every b>H, but use the new labels. The preceding lemma replaces the only midpoint-specific step in the small-block shortcut: for H<b<=18H the heavy condition suffices for the gap condition, since a nonempty integer gap is >=1. The gap and label defects are now internal rank intervals as before. Under an old-axis cut all new labels and internal carrier gaps are unchanged. Thus the transversal and clustered-entry theorems apply word for word with these changed labels, and the already proved rank-gap continuation gives a complete branch under R_k. The median and fault-depth proof only uses ordered counts, the heavy condition and the convexity of cuts; it applies with these labels too. With fixed H>=ell, all interval-root blocks have a heavy label, but there is NO proof of the large-block gap hypothesis, clustered contamination bound or median fault budget for arbitrary k-AP-free roots. The conditional volume/density formulae of ClusteredEntry apply unchanged once their hypotheses are met. They do not determine r_k(n), and for k>3 this is not a claim of a useful competitive bound without forcing the certificates.

**Nontrivial even-length example.** For k=4, N=23, K=[1,10], A={1,2,3,8}, axis 1 and H=3, there is no 4-AP (by the four-point set and padding), although {1,2,3} is a 3-AP. The modulo-3 label of {2,8} is heavy; its interpolation 2,4,6,8 has holes 4,6. R_4 holds by the small-block lemma. The old-axis prefix [1,3] retains q=3/4 and p=3/10, is terminal, and has positive surplus far above alpha/(36H). The example does not rely on A already being 3-AP-free.

**Obstructions to the incorrect transfer.** First, in the same 4-free example the parity-equal endpoints 1,3 have midpoint 2 in A. Hence the old midpoint-exclusion assertion fails. Second, even with the new compatible labels, not every interpolated interior point must be missing. Take k=4, N=25, K=[1,12], A={1,2,4,8}, H=3. It is 4-AP-free; the compatible heavy pair {1,4} has interiors 2 (in A) and 3 (outside A). For h=1_A-alpha 1_K, the sum h(2)+h(3)=1-2alpha=1/3>0. Thus the signed negative midpoint amplitude of SpectralTransport does not transfer simply by summing the new interior values. Finally coprimality is essential for the interpolation argument: N=9, ell=3, axes=(1,2), convex line segment in lifted integer coordinates from (0,0) to (6,3), so K={0,6}. Its two points have identical new labels, but the integer phase interpolation in the second coordinate at axis-1 position 2 equals 1, not the actual residue 4. With A=K there is no nonconstant modular 4-AP and there is no missing K point. This is a failure of the interpolation assertion without the gcd premise, not a counterexample under the proposed hypotheses.

## 4. Verification and pending nodes

The exact [verify_clustered_entry.py](verify_clustered_entry.py) run checks 12141 small convex state rows for k=4,5,6 (interval seeds and appended phase restrictions, repetitions and empty restrictions counted) and 3979 adjacent compatible pairs, including membership of each interpolated point and distinct missing interior witnesses within each class. It independently checks the two spectral examples and the coprimality/sign obstructions. The polynomial and spectral identities, interpolation lemma and extension of the conditional certificate are written proofs; the code checks finite instances, not the theorems for all moduli. No new Lean formalization is claimed (compiler not available).

U2/U3: proved the conditional redistribution/witness alternative; force small unavailable mass at the spectral scale and the next geometric certificate. T2/T3: proved the compatible-lift replacement of midpoint exclusion and the corresponding conditional entry/closure interface for every fixed k; force useful quantitative reserves and replace the signed spectral witness if that route is pursued. No external indexed open problem was eligible. #142 remains Partial.
