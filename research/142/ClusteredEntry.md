# Erdős #142 · U4 · Clustered defects and fault-tolerant median entry

**Partial, k=3.** Continuation of [EntryTransversal](EntryTransversal.md) at 5d0cbb5593f54fc9daec89e867ae5cc39818b1fc. The main branch was identical to that checkpoint before this work. Use exactly the odd cyclic, convex-lift model of [BranchReserve](BranchReserve.md): active injective axis 1, modular 3-AP-free A⊆K, a=|A|, M=|K|, alpha=a/M, integer H>=2 fixed, and a heavy old signature (a label of at least a/H points). Stop when a<=H. The rational surplus threshold alpha/(36H) is stronger than alpha/(12 pi H). Old-axis cuts preserve all old lifts and add no bit. The direct terminal escape is still independent of the following mechanisms.

## 1. Decomposition and new observables

There are separate obstructions: too many defects, concentration of those defects in low-value regions, loss of a heavy signature during entry, and weak median moves after entry. Counting all defects is unnecessary if we can discard a small part of A. The following definitions do not choose a successful branch.

| Observable | Measures / preserves | Loses | Lemma enabled |
|---|---|---|---|
| Scale cap L=ceil(a/m) at a fixed rank-cell count m | Largest A-block permitted after a balanced partition | Absolute phase widths and density of individual cells | Long defects are automatically cut by the partition |
| Short-defect transversals S_g(L), S_h(L) | Hit the separate gap/signature defect families of length <=L | Longer defects and multiplicities within each marked region | Static sufficient test for unmarked cells to satisfy R |
| Clustered contamination omega(L) | A-rank mass of the union of L-neighborhoods of short-defect marks | Precise distribution of defects inside a contaminated region | Discard marked cells instead of paying for every defect |
| Heavy-label slack sigma=H max_label count-a | Excess count over the initial heavy threshold | Local identity of the heavy label in each cell | Ensures accessibility for cells of size <=sigma |
| Fault depth D of the fixed median tree | Worst root-to-terminal count of insufficient-margin nodes, including losing children | Actual signs/gains and identities of those nodes | Price finite non-gaining preparation along the same branch |
| Between-cell drift (transferred in [TransversalTransfers](TransversalTransfers.md)) | Change in a centered character attributable to cell-mass redistribution | Internal geometry of the cells | Either gain density or transport an actual local witness |

Raw total packing tau and a first passing median margin are already insufficient as universal tests. Replacing them by 'the cost of a branch that succeeds' would be circular. Here the two developed mechanisms are a rank-grid selection using clustered contamination and a median reserve with explicit bad-step toll. The scale cap cannot simply be chosen equal to a at a defective root; too fine a grid can cost log a. Fault depth is not asserted to be universally bounded at a useful density-dependent scale.

## 2. A coarse transversal that need not hit all defects

For the old ordered A points x_1<...<x_a, keep the two exact defect definitions in EntryTransversal §2: an A-block [i,j] of b=j-i+1>H is a gap defect if 18H times its largest internal K-rank gap is <b, and a signature defect if H times its largest old-label count is <b. It corresponds to the edge interval [i,j-1]. Use the original tau_g,tau_h,tau for the full families.

Fix an integer 1<=m<=a before selecting a child; set L=ceil(a/m). Partition into m consecutive A-blocks of sizes floor(a/m) or ceil(a/m) (put the larger blocks first), cutting K just after the appropriate A points. Include the leading and trailing holes in the first and last cells. All cells are nonempty and have q_i>=1/(2m), since floor(a/m)>=a/(2m).

For each of the two tags, compute a transversal S_g(L) or S_h(L) of only the defects with b<=L by the right-endpoint algorithm of EntryTransversal. Define U_g and U_h as unions of rank neighborhoods [e-L+1,e+L] intersected with [1,a] over the respective marked edges e. Put omega_g=|U_g|/a, omega_h=|U_h|/a and omega=|U_g union U_h|/a<=omega_g+omega_h. A grid cell is called clean if it has no marked edge *internal* to its A-block. A mark on a cell boundary is harmless. All these tests depend only on the parent. This is a sufficient mask, not a minimum-cost optimization over successful children.

Accessibility is exactly as in EntryTransversal §2: a cell is accessible if one enclosing prefix or suffix has a heavy signature (terminal is automatic); end cells are accessible. Let eta be the sum of q_i of clean but inaccessible cells. It can be evaluated by old-label counts, not by trying a future branch.

**Clustered-entry theorem.** For every state and m above, if gamma=1-omega-eta>0, there is one accessible cell K' satisfying R (terminal allowed) such that, with A'=A∩K', beta=|A'|/|K'|,

    q=|A'|/a >= 1/(2m),
    beta >= gamma alpha,
    p=|K'|/M >= alpha q >= alpha/(2m),
    C=log(1/p) <= log(2m/alpha).

It can be isolated in at most two old-axis cuts, with the same compatible lifts, AP-freeness and heavy signature at all nonterminal intermediate states. Individual preparatory cuts need not increase density. The result controls log m, not tau.

Proof. If a cell contains a defective block, the block has b<=L and its edge interval meets the appropriate short transversal. The meeting edge is internal to the cell. Conversely a clean cell has no defect (a false positive is allowed for a marked cell), and all of its old internal gaps and signatures are inherited exactly; hence it satisfies R. Every cell with an internal mark lies entirely inside the corresponding rank neighborhood because its size is at most L. The total A-mass of contaminated cells is therefore at most omega, irrespective of how many marks overlap. The clean accessible cells together have q-mass at least gamma and p-mass at most one. Select one of maximum q_i/p_i in this family; it has q_i/p_i>=gamma and the uniform grid retention bound. Inclusion gives p>=alpha q. The accessibility condition allows a first enclosing prefix or suffix and a second isolating cut. Convexity follows by intersecting in the old lift, not by recoding phases. This is a single actual cell for all conclusions.

One can sharpen gamma by using the exact A-mass of contaminated grid cells instead of omega (the latter can overlap a clean cell). The proof is unchanged. The essential sufficient condition is small *mass of contaminated cells*, not small cardinality of the transversal. Neither test assumes that an already profitable certified child exists.

**Independent accessibility bound.** Let n_* be the count of a heaviest old label and sigma=H n_*-a>=0. Every cell of b<=sigma A points is accessible, whether or not it is clean. Indeed its enclosing prefix and suffix together cover A and overlap in precisely the cell. If both failed the heavy test, the sum of their counts of this label would be <(a+b)/H; the same sum is n_*+n_cell>=n_*, contradiction when b<=sigma. Thus eta=0 when L<=sigma. At interval roots (only axis 1) eta=omega_h=0 regardless of sigma, since every restriction has at most two labels. In general neither assertion follows just from a heavy root. Exact counterexample: Z/11, K=[1,5], A={1,2,4,5}, axes=(1,5) with the second axis unrestricted, H=2. The labels in order are (1,1),(0,0),(0,1),(1,1). All pair midpoints are outside A. The cell K'=[2,4] is terminal, but its enclosing prefix and suffix each contain three different labels on three A points. Neither passes the heavy intermediate test. This concerns the two-cut isolation interface, not other possible terminal moves.

**Why the mass relaxation matters.** There exist ordinary AP-free interval roots with arbitrarily many disjoint gap defects but the clustered certificate holds with m=10 and gamma>=0.7. Use the verified gap-defective seed A_0 from BranchReserve §5, with a_0=2^22 and K_0=[1,P]. Form a bad cluster B=A_0+L_0 T, where L_0>2P and T is an ordinary AP-free ternary 0/1 digit set of size 2^s. It is AP-free by reducing an AP equation modulo L_0 (the seed second difference has magnitude <L_0), then dividing. Let b=|B|=a_0 2^s. Each seed copy is a consecutive gap-defect block, with edge-disjoint intervals. Form a good cluster G of 4b points by the translated ternary 0/1 digit construction of BranchReserve §3. Translate G far to the right of B so the separating hole run exceeds both cluster diameters and (5b)/(36), and take the interval carrier spanning both. There is no crossing AP, because the adjacent pair in the same cluster has distance at most its diameter, smaller than the distance across the separation. Pad into Z/(2n+1) and take axis 1, H=2. The good cluster satisfies R internally; no gap defect crosses the separating hole run, and no signature defect exists. All defect marks are inside the first b A-ranks. With a=5b, m=10, L=b/2, their dilated union has at most b+L=1.5b ranks, so omega<=0.3 and eta=0. The theorem gives one cell of q=1/10 and beta>=0.7 alpha even though tau>=2^s. This is a written construction based on the finite seed verification, not a claim of fixed density as s increases.

There is also a limit: use only the bad cluster B with m=2^s. Every grid cell is a seed copy in A-rank and contains a full gap-defect block, so every cell is contaminated. A different scale or mechanism is needed. This refutes an automatic guarantee at that particular grid scale, not the existence of a branch. No density-dependent m for arbitrary roots is forced here.

## 3. Fault-tolerant median reserve

Keep exactly the deterministic full median tree from EntryTransversal §4. At a nonterminal node with b A-points and M_v carrier points, k=floor(b/2), compare the two thresholds immediately after the kth and immediately before the (k+1)st A point; choose the prefix size c maximizing |v|=|k M_v-bc|, left tie. Construct *both* subtrees to b<=H, whether or not the margin passes. A fault is a node with 36H |v|<b². Define D as the maximum number of faults on any root-to-terminal path; equivalently D=indicator_fault+max(D_left,D_right), with D=0 at leaves. Require every nonterminal node to have a heavy old signature, independently of its margin. This is automatic at axis-1-only roots. D=0 recovers the original median certificate; it is a static worst-path toll, not the count along an assumed successful branch.

**Fault-tolerant continuation theorem.** For every such state with all tree nodes heavy and fault depth D, choose the nonnegative-discrepancy side of the prescribed split (prefix if zero) at each step. This gives a complete old-axis branch with at most D preparatory faulty moves and at most (36H+1)/alpha_initial productive moves. It terminates at a<=H and satisfies

    log M_initial <= log(H/alpha_initial)
                     + ((36H+1)/alpha_initial+D) log 3.            (F)

All moves have q>=1/3, p>=alpha q and nondecreasing density. Productive moves have the originally required surplus. A faulty move is not claimed to satisfy that surplus; it is priced separately. No Fourier witness is invoked during a preparation.

Proof. The same median rule depends only on the restricted carrier and A, so its children have literally the predetermined subtrees and satisfy the label condition. The sign selects one side with q>=p and q>=floor(b/2)/b>=1/3; both are nonempty and the child has at most ceil(b/2) A-points. At nonfault nodes q-p=|v|/(b M_v)>=alpha/(36H), so alpha'/alpha=q/p>=1+alpha/(36H) and 1/alpha-1/alpha'>=1/(36H+alpha)>=1/(36H+1). At fault nodes the reciprocal density is nonincreasing (possibly unchanged). Summing these nonnegative drops bounds the number of productive moves. The static D bounds all faulty moves on the chosen branch, even though most nodes of the full tree are not visited. Termination follows also directly from the A-halving. With t moves, a_terminal>=a_initial 3^(-t); since a_terminal<=H, (F) follows. In RunningBudget notation each actual c_log=g+log(1/q)<=g+log 3. Telescoping g once gives the same formula. For a price rho in [0,1], the negative part of the score g-rho c_log of any fault is <=rho log 3. This is a distinct preparation toll, not another copy of the productive budget.

If D=O_H(1/alpha_initial), the conditional density bound is O_H(1/log M_initial), for fixed H and constants in that hypothesis. The trivial upper bound D<=ceil(log_2(a/H)) is not enough to yield it; no improved universal bound on D is proved. Fault depth <=1 is not automatic: K=[1,18], A={3,4,9,10,12,13}, Z/37, H=2, axis 1. The set is AP-free by pair checking and padding. The prescribed root split has c=9 and v=0; its left child [1,9] has A={3,4,9}, median c=3 and v=0. Thus D>=2 (the exact tree gives D=2). This is not an obstruction to R, which holds by the small-block shortcut.

## 4. One adversarial root failing BOTH original reserves

Take the same dilated ternary seed as before, but translate it by t=400000:

    P=3^22=31381059609, r=19612169989,
    A=1+t+(rT mod P), T=ternary 0/1 words of length 22.

Set n=31381519426, K=[1,n], N=2n+1, axis 1, H=2. It is ordinary AP-free by the seed argument and translation, hence modular AP-free by padding (all integer second differences have absolute value <N). Its size a=4194304 and largest point 31381458780<=n. The maximal internal gap is unchanged, 104361, so R fails at the full block.

Exact integer data from the verifier: the lower median x_k=15690759242, upper median x_(k+1)=15690760185, gap 942. By construction n=2 x_k+942. The two median endpoints give opposite margins of magnitude (a/2)*942. Since 36*942<a, the root fails Mcal. The chosen tie threshold is the lower median. Its prefix has

    q=1/2, p=7845379621/15690759713,
    q-p=471/31381519426,
    beta/alpha=15690759713/15690759242,
    C=log(15690759713/7845379621) ≈ 0.69314721058.

The discrepancy is positive but too small to pass the stronger rational median test (indeed also too small for alpha/(12 pi H)). The same actual prefix is an admissible preparatory entry with no density loss. It has beta=1048576/7845379621.

The exact maximum-gap tree check of EntryTransversal §3 visits 224859 nodes above size 36 and finds just one gap-failing node, the full root. Therefore every defective subblock must cross that node's split gap; its size is at least 36*104361+1=3756997. Conversely a block of that length exists and is defective because its largest gap is at most 104361. All smaller blocks have no signature defects (two labels). With m=2 and L=2097152 there are NO short defects, omega=eta=0. Both grid cells satisfy R and the theorem selects the displayed density-gaining prefix. This provides an entry on a root failing both previous certificates, rather than reusing the old example unchanged.

The full fixed median tree also has exactly one fault, the root, out of 2097151 nonterminal nodes. All nodes have at most two labels. D=1 and the next chosen child satisfies Mcal. The new deterministic branch takes 21 cuts and ends at |A|=2, |K|=2917. This independently tests the fault-tolerant theorem and the alternative cheap entry into R. The literal integer calculations do not prove initialization for every root.

## 5. Reassembly: pay the actual entry once

Let alpha be the density before any macro entry, beta the actual density in its selected child, and C its actual log-carrier cost. If the child is terminal, log M<=C+log(H/beta) directly. Otherwise the already proved R closure gives

    log M <= C + log(H/beta) + ((J+1)/beta) log(J/beta),   J=12 pi H.

For a child with fault-tolerant median certificate of depth D', (F) instead gives

    log M <= C + log(H/beta) + ((36H+1)/beta+D') log 3.

These are evaluated at the SAME child (no mixing of best costs and best densities). For the clustered-entry theorem beta>=gamma alpha and C<=log(2m/alpha). Equivalently C=log(beta/alpha)+log(1/q), so C+log(H/beta)=log(H/alpha)+log(1/q); the gain is not charged twice. For example, if gamma has a fixed positive lower bound and m<=alpha^(-d) for fixed d, the R continuation gives the previous conditional O_H,d,gamma(log log M/log M) density bound. More broadly log m can be as large as O(alpha^(-1) log(1/alpha)) without changing that scale. For a median entry with D'=O(1/beta), C=O(1/alpha), beta>=c alpha and fixed H, the conditional O(1/log M) scale survives. No uniform forcing of these hypotheses is established. Even uniform O_H(1/log N) would be weaker than the general bounds of Kelley–Meka, Bloom–Sisask, and the Raghavan preprint benchmark linked in [the tree](README.md). No conclusion about an asymptotic equivalent of r_3 or an improved general bound follows.

## 6. Verification and precise remaining gap

Run from the repository root:

    python3 research/142/verify_entry.py --large
    python3 research/142/verify_clustered_entry.py --large

Both were run in the execution environment; the previous large adversarial case and recorded counts reproduce. The new verifier checks 4057 small state/H rows (ordinary interval roots and unrestricted appended axes, repeated states counted), 14911 rank-grid choices, 14361 with positive gamma, and 4053 median branches whose full trees meet the label condition. All the asserted finite price and preservation inequalities pass. The large shifted case checks the maximum-gap and full median trees exactly; int64 products are bounded and the margin is tested against ceil(b²/72), not by overflow-prone multiplication. The additional transfer checks are described in [TransversalTransfers](TransversalTransfers.md). Finite checks are not proofs of universal estimates. No Lean compiler was available; no new formalized theorem is claimed.

**Pending U4:** outside the direct terminal case, force a rank scale m with log m at a useful density-dependent price and gamma bounded below, or bound the median fault depth by O_H(1/alpha) while preserving the heavy-label condition. The clustered theorem allows very large tau in discarded regions; neither dispersed short-defect mass nor worst-path faulty depth is yet controlled in arbitrary roots. The two new sufficient mechanisms close the shifted double-failure example, not the general case. Status Partial.
