# Erdős #142 · U4 · Actual midpoint graph and reciprocal compatibility debt

**Partial, k=3 only.** Continue [CarryLayers](CarryLayers.md) at 5f7b7af3e9a75aaf79c60e5a3d91047df1dbf527 (main was identical before editing). Use the same odd cyclic group, convex carrier K in fixed least-nonnegative phase lifts, active axis 1, nonempty modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M. Write P,Q for uniform probability on K,A. Every child below is the actual intersection with a specified convex cut; append a new phase when needed. No old phase is recoded or deleted. No external Roth bound is invoked.

We change the witness invariant, not the original problem. The new graph route is explicitly an extension of the old fixed-heavy-signature admissibility graph: it may visit states without a heavy label because it proves a different witness directly. H>=2 remains the prescribed terminal cardinality. We do not assert that such states pass the old admissibility rule, or that the old backward toll W has been bounded by this extension.

The principal advance is that the count of actual internal midpoint pairs, rather than a nominal rank or a heavy parity class, yields a centered Fourier witness. The exact price for losing that witness reserve is a reciprocal debt. A static same-child selector and its balanced variant give conditional stopping budgets using this debt. A CRT family verifies that arbitrarily many new axes can have zero debt, even when no heavy signature remains. A small reachable counterexample shows density gain alone cannot pay this debt.

## 1. Six distinct observables

| Observable | Measures / retains | Loses / limit | Lemma enabled |
|---|---|---|---|
| Actual midpoint graph G | Distinct endpoint pairs whose modular midpoint is in K | The location of the midpoint unless separately recorded | Centered witness without heavy labels |
| Normalized edge reserve rho=E/(aM) | Simultaneous density and actual compatible-pair abundance | Distribution of edges among vertices | Reciprocal stopping potential |
| Endpoint law nu on ordered graph edges | Dependence between compatible endpoints | Midpoint location after a phase cut | Separate endpoint selection from midpoint leakage |
| Midpoint protrusion W_r | How far actual internal midpoints lie outside their endpoints' phase interval | Which side has useful surplus | Exact integrated leakage formula |
| Positive-side compatibility debit L_r | On gaining candidates, loss relative to independent endpoint retention | Other frequencies and future geometry | Same-child gain in density and reserve |
| Reciprocal debt D and retained-mass toll T | Actual cumulative losses on one selected path | A priori forcing of inexpensive repairs | Amortized stopping without paying rank afresh |

The two developed mechanisms are the actual midpoint witness (§2) and its compatibility/debt selector (§§3–4). No quantity is defined as the cost of a successful future branch.

## 2. A centered witness from the actual graph

Let E be the number of ordered pairs (x,z) in A² with x!=z and m(x,z)=(x+z)/2 in K (division by two modulo N). Set

    g=E/a²,     rho=E/(a M)=alpha g.

Then 0<=g<=1-1/a, and rho<=alpha<=1. Equal old signatures still guarantee an edge by the compatible-lift midpoint argument, but different signatures need not prevent an edge. No rank cap is assumed.

**Graph witness theorem.** If E>0, there is a nonzero frequency with centered amplitude

    Delta=max_(r!=0)|E_Q chi_r-E_P chi_r| >= rho/2.        (1)

More precisely, for any disjoint B,D subset A of sizes b,d>0, if e_BD of their b d cross pairs have their midpoint in K, then Delta>=e_BD/(M sqrt(b d)).

Proof. Define h=1_A-alpha 1_K, which has mean zero. Every distinct-endpoint midpoint is outside A by AP-freeness. For a cross pair its h-value is -alpha if the midpoint belongs to K, and zero otherwise. Thus the sum of h over B×D is exactly -alpha e_BD, with no positive terms even when the endpoint labels differ. Expand by Fourier inversion with the 1/N normalization. Parseval and Cauchy–Schwarz bound the magnitude by

    N² (a/N) Delta sqrt(b/N) sqrt(d/N)=a Delta sqrt(b d).

Here the Fourier argument of h is twice the endpoint argument, and multiplication by two is invertible modulo odd N. Cancelling alpha=a/M proves the more precise inequality. To prove (1), choose uniformly a balanced partition A=B disjoint union D, b=floor(a/2), d=ceil(a/2). Each ordered graph edge lies in B×D with probability b d/[a(a-1)]. Hence some partition has e_BD>=E b d/[a(a-1)]. Since sqrt(b d)>=(a-1)/2 for a>=2,

    Delta >= E sqrt(b d)/(M a(a-1)) >= E/(2aM).

This is an arithmetic witness, not a conclusion from visual uniformity. In particular it does not rely on choosing a heavy class and then hoping the next cut keeps it. It strengthens the old disjoint compatible rectangle bound by allowing incomplete rectangles.

At the interval root [1,n] in Z/(2n+1), pairs of equal axis-1 parity are internal; others have midpoint outside. If a>=4, the two parity counts give E>=a²/2-a, so rho>=alpha/4. For an arbitrary heavy state with a>=2H, a class of size b>=a/H>=2 gives E>=b(b-1)>=a²/(2H²), so rho>=alpha/(2H²). Thus the old root initializes the new reserve with a controlled value. For arbitrary nonheavy states E can be zero despite a large A; §5 gives an example. No witness is claimed at zero reserve.

## 3. Exact loss ledger on a common cut

At a parent with E>0, let nu be uniform on its ordered graph edges, recording the corresponding midpoint as a third coordinate. For any nonempty child I, with a_I>0, define

    p=P(I), q=Q(I),
    f=nu(x,z in I), e=nu(x,z,m in I).

Since a child's actual midpoint edges are exactly the parent edges for which all three points survive,

    rho_I/rho=e/(p q).                                   (2)

This identity is exact, even when the phase rank increases or the previous heavy class disappears. It separates two possible failures: endpoint selection may retain a disproportionately small fraction of graph edges (f versus q²), and some retained endpoints may lose their midpoint (e versus f).

For a nonzero frequency r consider all prefixes/suffixes of y=r x mod N at integer thresholds j=1,...,N. Use the measure 1/N per threshold, summing the two orientations. At most one side at each threshold has positive discrepancy d_I=q-p. Define

    V_r=integral over positive sides (q-p),
    L_r=integral over positive sides (q²-e)_+/q.           (3)

Empty sides do not occur in this positive-side integral. L_r is computed from the parent graph and the full fixed candidate list before selecting a branch. It charges actual failure to retain pairs, not the number of appended coordinates. Write l_I=(q²-e)_+/q.

**Joint graph selector.** If the chosen frequency has amplitude delta>0 and L_r<=V_r/2, one and the same phase threshold child satisfies

    q-p >= delta/(4 pi),
    q>=delta/(4 pi), p>=alpha q,
    beta/alpha>=1+delta/(4 pi),
    rho_I/rho>=1+delta/(4 pi).                           (4)

Proof. The usual centered prefix integration gives delta<=2 pi V_r. On every positive side, e/q-p >= q-p-l_I. The integral of q-p-l_I is V_r-L_r>=V_r/2. There is at most one positively discrepant side per threshold, so some side has q-p-l_I>=V_r/2>=delta/(4 pi). It has the claimed surplus and retention. Because p<=1, dividing e/q-p by p in (2) proves the simultaneous reserve gain. Similarly dividing q-p by p proves the density gain. The child is a convex restriction in the old and appended phase. It has E_I>0; no heavy label test is needed for (1) there. This is a single actual child, not a separate optimizer of pair survival and density.

**Balanced version.** Fix 0<lambda<1 before selecting a side. Define V_(r,lambda), L_(r,lambda) exactly as in (3) but restrict the integral to positive sides with q>=lambda. If

    V_(r,lambda)-L_(r,lambda) >= rho/26,                  (5)

the same proof gives one child with q>=lambda, q-p>=rho/26, and both beta/alpha and rho_I/rho at least 1+rho/26. It requires no independent amplitude premise, since the positive surplus is already quantified by the test. The list is fixed by the parent counts, not by a successful future branch. This is a conditional balanced step, analogous in cost to the previous R continuation, but it does not assert R or fixed-heavy-label inheritance.

### A geometric sufficient test, and its exact limitation

For an edge let y_x,y_z,y_m be its three integer phase sites in [0,N-1]. Put

    w_r(x,z) = [max(0,y_m-max(y_x,y_z))
              + max(0,min(y_x,y_z)-y_m)]/N,
    W_r=E_nu w_r.

The integrated leakage f-e over both orientations and all thresholds equals W_r exactly. Indeed for a prefix, endpoints survive but midpoint does not precisely when the threshold lies above both endpoints and at or below the midpoint; the number of such thresholds is (y_m-max(y_x,y_z))_+. The suffix gives the other term. For equal parity of y_x,y_z the midpoint is their ordinary average and w_r=0; for opposite parity the modular average is shifted by +/-N/2, giving

    w_r=(N-|y_x-y_z|)/(2N)

in the latter case. This formula counts the actual edges, not all pairs of different labels.

The total variation between nu's endpoint law and Q×Q is exactly 1-g, because the former is the latter conditioned on the graph-edge event. Hence for each side q²-f<=1-g and

    (q²-e)_+ <= 1-g+(f-e).

On positive sides with q<t, l_I<=q<t. On sides with q>=t, integrate the preceding inequality divided by q. With at most one positive side per threshold this gives, for 0<t<=1,

    L_r <= t+(1-g+W_r)/t.

In particular, when V_r>0, the directly observable sufficient test

    1-g+W_r <= V_r²/16                                  (6)

implies L_r<=V_r/2 by taking t=V_r/4. This separates loss from endpoint dependence and actual modular wrap. It is conservative: it forgets signs, and charges leakage even on losing sides. In the finite tests below it never passes. It is neither claimed necessary nor relied on to infer universal initialization. The exact ledger (3) is materially less restrictive and passes many actual cases.

## 4. One reciprocal budget, including temporary rank growth

Consider a nested path in the expanded convex graph with rho>0 at every completed nonterminal state (and also at every state at which another graph move is to be evaluated). Ordinary productive steps are those from (4), using a witness from (1) at their parent. They satisfy

    rho_I >= rho(1+rho/(8 pi)),   q>=rho/(8 pi),
    1/rho-1/rho_I >= 1/(8 pi+1).                          (7)

The last inequality follows by direct reciprocal subtraction and rho<=1. Balanced productive steps from (5) instead have q>=lambda and reciprocal drop >=1/27. One may use the balanced family separately, or the common weaker drop 1/27 for a mixture.

All other moves are priced preparations; they may use mixed convex slabs from CarryLayers or ordinary phase thresholds. They must retain nonempty A and a positive graph reserve if another productive move is to follow. They need not preserve density individually; when that is required, simply restrict the allowed preparations to nondecreasing-density moves. No proof that such a restricted repair always exists is claimed. On the actual path let

    D=sum_preparations (1/rho_child-1/rho_parent)_+,
    T=sum_preparations log(1/q).

These are the reciprocal compatibility debt and the retained-A preparation toll, charged only on the moves actually used. If a final preparation lands directly at a<=H with zero reserve, omit its reciprocal debt (there is no next witness) and include its log(1/q) in T. All earlier states must have rho>0. Put R0=1/rho_initial+D.

**Amortized budget.** At every nonterminal state before the final move, 1/rho<=R0, since productive steps decrease the reciprocal reserve. The sum of productive reciprocal drops is at most R0 by telescoping and nonnegativity of the final reciprocal value (or the value before a final zero-reserve terminal preparation). Thus there are at most (8 pi+1)R0 ordinary productive steps if only (7) is used, each with q>=1/(8 pi R0). If the path reaches a<=H, multiplication of all actual retained fractions gives

    log M_initial <= log(H/alpha_initial)
                   +(8 pi+1)R0 log(8 pi R0)+T.            (8)

For balanced productive steps only, the corresponding result is

    log M_initial <= log(H/alpha_initial)
                   +27 R0 log(1/lambda)+T.               (9)

These are conditional bounds on an actual terminating path. If an admissible continuation is always available under a uniform finite bound for D,T, the count of productive steps is bounded, and the number of proper carrier reductions is finite in the finite ambient group. Thus one must reach the stated terminal zone rather than continue forever; exhausting a budget without a move is NOT a contradiction. In an interval root a>=4, R0<=4/alpha_initial+D. For D=O_H(1/alpha_initial), T=O_H(1/alpha_initial log(1/alpha_initial)), (8) gives the old conditional O_H(log log M/log M) density scale. For fixed lambda, D,T=O_H(1/alpha_initial), (9) yields conditional O_H(1/log M). Neither debt hypothesis is forced here, and neither estimate improves the known general extremal bounds.

If a preparation instead enters R or R_aff, stop the graph accounting at that actual state of density beta and carrier K'. Use the exact identity log(M_initial/|K'|)=log(beta/alpha_initial)+sum_all_steps log(1/q). Adding the balanced-reserve bound at beta, the combined size estimate is

    log M_initial <= log(H/alpha_initial)
      + (productive retained-mass budget) + T
      + ((37H+1)/beta) log max(100,2H).

For the ordinary graph steps insert (8)'s productive term; for balanced steps insert (9)'s productive term. The final beta is not replaced by the initial alpha unless a separate density floor is established. This preserves the same-child composition and avoids double charging the gain. The prior weighted-contamination entry and ordinary terminal escape remain alternative preparations. Original fixed-H backward saturation is unchanged.

## 5. Positive family, adversarial example, and limits

**Arbitrarily many genuine fresh axes with zero compatibility debt.** Choose distinct odd primes p_1,...,p_s>=7, let N=product p_i, K0=[1,N-1], and let A consist of the CRT tuples having each coordinate in {1,2}. This set has 2^s points and is modular AP-free: for each coordinate a 3-AP with all entries in {1,2} is constant (the distinct-endpoint midpoint is (p_i+3)/2, outside {1,2}); hence every coordinate is constant and so is the triple modulo N. Every midpoint of two A-points has coordinate in {1,2,(p_i+3)/2}, and is nonzero in the group, so all distinct ordered pairs are initially graph edges.

Successively append r_i=N/p_i, retaining the phase interval corresponding to 1<=x mod p_i<=(p_i+3)/2. It is a single ordinary phase prefix (the residue zero is also included by the prefix) except for the exclusion of zero-coordinate points; to make the precise binary route use the TWO cuts isolating this interval, first the upper prefix, then the lower suffix. Both retain every A-point and every graph midpoint, hence density and rho are nondecreasing throughout, and the whole preparation has no reciprocal debt or retained-A toll. At the completed states K_j the carrier size is the product of the imposed coordinate lengths times the unrestricted coordinate sizes. No point of the all-zero tuple survives the first completed constraint. All cuts are genuine, because at each new coordinate some values are excluded. The old phases remain fixed. Eventually all A-signatures are distinct: the phase residue on axis r_i is (N/p_i)(x mod p_i), with N/p_i odd, so the values 1 and 2 give different bits. Thus for 2^s>H the original heavy condition fails, although E=a(a-1) and rho=alpha(1-1/a) throughout. The rational affine rank on A is at least s since the CRT phase coordinates independently take two values. This example makes clear why a nominal rank penalty or a signature collision count can overcharge actual compatibility. It does not prove that the graph can always continue to a terminal after these cuts.

For the four primes 7,11,13,17, the verifier checks the upper prefixes alone, with residue zero allowed. Their sizes are 17016 -> 14585 -> 10607 -> 7343 -> 4751. All 16 A-points and all 240 ordered edges survive. The successive rho values are 3/2917,15/10607,15/7343,15/4751. This one-cut-per-axis variant is sufficient for the same phenomenon; it does not require excluding zero from the coordinate intervals. Its affine rank lower bound is the same.

**Exact ledger success.** N=13, K=[1,6], A={1,2,6}, axis 1. Direct midpoint checking gives AP-freeness. With r=6 the full positive-side ledger gives V=4/39, L=1/39. The winning child {1,2,4,6} retains q=1, p=2/3 and all parent graph edges (e=1). For H=2 this is nonterminal. It increases both density and rho by factor 3/2. The old axes remain fixed and the new phase is appended.

**Density gain does not pay compatibility debt automatically; both ledger tests can fail.** N=13, K=[1,6], A={1,2,5,6}, axis 1. It is AP-free. The cut r=3, phase residue <10 yields K'={1,2,3,5,6}, retains every A-point, p=5/6, and gains density by factor 6/5. But only half the actual edges survive; rho falls from 1/6 to 1/10. The reciprocal debt is exactly 4. The remaining ordered edges are (1,5),(5,1), both with midpoint 3. On this reachable state the full ledger satisfies L_r=5 V_r>0 for every nonzero r; the balanced test with lambda=1/3 fails too. Thus neither selector is automatic even in the expanded graph. One can recover rho=1/6 by taking the old-axis prefix {1,2,3,5}, retaining q=3/4, p=4/5; this is a density-losing preparation with zero additional reciprocal debt and toll log(4/3). It illustrates the distinction between recovering the reserve and recovering the density. It is not asserted to be a full productive continuation.

**Zero reserve is not terminal.** In the CRT construction take primes 7,11, then restrict both coordinates to {1,2} by actual phase intervals. The resulting convex carrier is K=A with four points and no internal midpoint edge. In general s gives arbitrary 2^s points. All these states are AP-free and have density one. They do not satisfy the heavy condition for fixed H once a>H. Hence a proof may not conclude a<=H from rho=0 or from exhausting the graph witness. The preceding graph-debt theorems explicitly require a positive reserve at every state that must continue.

## 6. Verification and pending dependency

Run from repository root:

    python3 research/142/verify_midpoint_budget.py

Executed in the local container with exact integers and Fraction arithmetic. The finite checker tests the CRT family instance, the actual debt and recovery examples and the zero-reserve example; 1554 small AP-free interval/reached-carrier rows and 26124 frequency rows; 937 passing full ledgers and 2360 passing balanced ledgers (lambda=1/3, rational score rho/26). It checks exact balanced-split averaging, graph survival identity, the integrated midpoint-protrusion formula, the selected child's simultaneous density/compatibility gains and reciprocal drop. The coarse sufficient test (6) passed zero rows; it is retained as a proved sufficient inequality, not a practical forcing claim. These are finite checks, not a proof of general availability of any ledger. The Fourier, CRT and budget statements above are written proofs. No Lean or Lake executable was available, so no new formalization is claimed.

**U4 pending:** force a useful balanced graph ledger, or a preparation that restores positive graph reserve with bounded total reciprocal debt and retained-mass toll. In particular on the previously forced rank-two nonprogression child, the graph invariant can replace the heavy-signature condition but does not guarantee that (3) or (5) passes or that a cheap repair exists. A proof using original binary saturation must still enforce its original labels; a proof in the expanded convex graph must explicitly prevent zero-reserve nonterminal states. No new general upper bound, no asymptotic equivalent, and no other progression length or problem is treated. Status Partial.
