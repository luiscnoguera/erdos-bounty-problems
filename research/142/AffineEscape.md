# Erdős #142 · U4 · Affine rank strips and a coded-color obstruction/escape

**Partial, k=3 only.** Continue [BalancedEscape](BalancedEscape.md) at 6e23ac22e5de429a435ba0d41c4727e159957f6d; main was identical before this work. Use exactly its odd cyclic group, convex carrier K in fixed least-nonnegative phase lifts, active injective axis 1, nonempty modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M, fixed H>=2, heavy old signature (at least a/H points), terminal a<=H. All old-axis cuts preserve the original lifts. Productive threshold alpha/(37H) is stronger than alpha/(12 pi H); the fixed median fault threshold remains alpha/(36H), and W is the minimum actual fault toll of BackwardSaturation. No external extremal estimate is used in the new proofs below.

The two new results address the precise pending entry question. A hereditary affine-width reserve strictly weakens R and has the same balanced continuation budget. A coded-color family proves that neither reserve admits uniformly polynomial-retention entry by the old axis, and forces a quadratic logarithmic lower bound on W on every admissible median branch. Nevertheless a single explicit fresh axis gives an inexpensive, density-nondecreasing entry into R on that same family. This is not a universal fresh-axis theorem.

## 1. Decompose and redefine

| Observable | Measures / preserves | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Affine strip width of an A-block | Cumulative K-rank displacement after removing any linear trend in A-rank | The location of the optimal slope and actual modular arithmetic | Hereditary continuation even when no individual gap is large |
| Pair-slope conflict | Two intervals of cuts whose required slopes disagree | Other cuts and the signature labels | Exact rational certificate for strip width, using at most four cuts |
| Affine-defect interval packing | Disjoint blocks failing the width or heavy-envelope requirement | Density and availability of fresh phase cuts | Old-axis transversal and clustered selection with fewer marked defects |
| Block-grid phase error | Discrepancy between carrier length and L times A-count in a one-point-per-L-cell set | Internal arithmetic explaining why the set is AP-free | Bound ALL old-axis gains on sufficiently large descendants |
| Old-axis entry debt floor | Minimum loss of retained A and K forced by a bound on the size of a certified contiguous block | Possible changes of phase axes | Lower bounds on log m, log tau and actual entry cost |
| Coded color fiber | Exact high-digit half-pattern and squared norm, recovered by one fresh phase slab | Other colors; not a universal structure theorem | A no-loss macro entry with an explicit hereditary gap witness |

The two developed mechanisms are affine strip width and the coded-color construction with its escape. Visual uniformity alone is not an arithmetic certificate. The latter construction specifically defeats that inference: it is very flat in rank and provably AP-free. No quantity is defined as the cost of a successful future branch.

## 2. A genuinely weaker hereditary rank reserve

Order A as x_1<...<x_a in axis 1. Let c_k^- be the K-prefix size just after x_k, and c_k^+ the K-prefix size just before x_(k+1), for 1<=k<a. Both prefixes have exactly k A-points, so c_k^+-c_k^- is their internal K-gap. For a consecutive block [i,j], b=j-i+1>=2, form the finite point cloud

    P_[i,j] = {(k,c_k^-),(k,c_k^+): i<=k<j}.

Define its affine width by

    w_[i,j] = inf over real s of (max_(k,c in P) (c-sk) - min_(k,c in P) (c-sk)).

It is invariant under translating either rank coordinate. In an old-axis interval restriction, internal prefix counts in both ranks change only by constants, so the width of every retained consecutive block is unchanged. It is at least its largest individual internal gap (two cuts at the same k). It is also at least every three-point chord deviation: if i0<j0<k0 are cut ranks and c,e,f their respective carrier counts, then

    w >= |(e-c)(k0-i0)-(f-c)(j0-i0)|/(k0-i0).

Indeed subtracting any slope cancels from this expression; the difference of one residual and a convex combination of two others has absolute value at most their oscillation.

**Exact pair-conflict formula.** For a finite cloud P, let G be the maximum vertical difference between cuts at equal rank (zero if none). For every pair of cuts of different ranks, order them increasingly and record (l,u)=(positive rank difference, signed carrier-count difference). Then

    w = max( G, max over two such pairs (l,u),(k,v) of |uk-vl|/(l+k) ),

with an empty maximum zero.

Proof. Oscillation <=w0 is equivalent to |u-sl|<=w0 for every different-rank pair and the equal-rank inequalities. Each pair gives a closed slope interval [(u-w0)/l,(u+w0)/l]. These finitely many intervals intersect iff each two intersect, which is equivalent to |uk-vl|<=w0(l+k). Together with w0>=G this is precisely the displayed formula. If there are no different-rank pairs any slope works. Thus the infimum is attained and the width has a witness of at most four cuts, independent of the current density. This also supplies an exact finite algorithm; no polynomial-time bound in the number of A-points is claimed for its naive implementation.

**Affine reserve R_aff.** For every consecutive block of b>H A-points require a label of multiplicity >=b/H, as in R, and w_[i,j]>=b/(18H). It is inherited under old-axis interval cuts, including all internal labels and width witnesses. R implies R_aff. The small-block shortcut for b<=18H still works under the label condition, by the compatible missing midpoint in a nonempty internal gap. Width defects are a subset of the old gap defects; signature defects are unchanged.

**Balanced affine continuation theorem.** Every nonterminal state in R_aff admits one old-axis convex cut retaining a terminal or R_aff child with

    q-p >= alpha/(37H),   q >= 1/B_H,   p>=alpha q,
    B_H=max(100,2H).

Consequently it has a productive path to a<=H and

    log M <= log(H/alpha) + ((37H+1)/alpha) log B_H.        (1)

Proof. Use exactly the protected central block of BalancedEscape: t=floor(a/100) if a>2H, t=0 otherwise, b=a-2t>=49a/50 and b>H. The candidate list is both orientations of all its internal endpoint thresholds; it is fixed before branch selection. One can instead use the at-most-four witness cuts of the pair-conflict formula for this block: their oscillation is >=b/(18H) for every slope. At the actual slope s=M/a, the prefix discrepancy is (sk-c)/M. Its oscillation over the list is at least b/(18HM), so one threshold with its gaining orientation has discrepancy >=b/(36HM)>alpha/(37H). Both orientations retain >=t+1 A points, giving q>=1/B_H. Every selected side is a contiguous restriction in the fixed lifts, p>=alpha q, and its internal labels and widths are unchanged. Thus the same gaining child is certified or terminal. Reciprocal density decreases by >=1/(37H+1) per productive move, which bounds their number by (37H+1)/alpha_initial. The product of the actual q's and a_terminal<=H give (1). No external Roth theorem or future-path hypothesis is used.

**Strictness on the previous adversarial seed.** Take exactly P=3^22=31381059609, r=19612169989, A=1+(rT mod P) for the ternary 0/1 set T, K=[1,P], N=2P+1, H=2. Here a=4194304 and the largest gap is g=104361. The exact maximum-gap partition tree of EntryTransversal has only its root failing the gap test (224859 nodes above size 36 checked). Every block of size b<=36g satisfies the old gap condition: if it crosses the root split it contains g, and otherwise its smallest containing tree node supplies the old gap bound (the small-block midpoint shortcut handles size <=36). Hence any potentially defective block has size >=L0=36g+1=3756997. Every such block contains the internal cut ranks

    i=437309, j=3671802, k=3756996.

At the thresholds immediately after these A-points, the carrier counts are respectively 3271020302, 27472165627, 28107992314. The chord deviation is exactly 5215406503359/3319687, greater than a/36. Thus all the remaining large blocks pass the affine width test, while all labels are heavy by the two axis-1 parities. R_aff holds, R fails at the root. The same certificate applies to the translated and differently padded double-failure seed of ClusteredEntry: internal counts merely translate. The literal integer data are reproduced by the verifier, while the width implication and continuation are written proofs.

**Entry recomposition.** Apply the same rank-interval piercing and clustered contamination proofs of EntryTransversal and ClusteredEntry, now defining a gap-type defect by w_[i,j]<b/(18H), retaining the separate signature tag. Defect status of internal blocks is unchanged on restriction, so the proofs apply verbatim. At a fixed m-cell grid scale the short affine-defect family is a subfamily of the old gap-defect family; its optimal hitting count cannot increase. Greedy marked neighborhoods need not themselves be nested between the two families; no monotonicity of that particular contamination mask is claimed. Any old hitting set is also a sufficient hitting set for the new family. Given a valid mask with gamma>0, entry into R_aff gives the same q>=1/(2m), beta>=gamma alpha, C<=log(2m/alpha), and accessibility checks. From (1),

    log M <= C+log(H/beta)+((37H+1)/beta) log B_H
          <= log(H/alpha)+log(2m)+((37H+1)/(gamma alpha)) log B_H.

No general cheap scale is forced. The next construction shows why even this less restrictive reserve cannot be initialized with polynomial old-axis retention in general.

## 3. An explicit affine-flat AP-free family

Fix an integer d>=2 and put m=2^d, h=m/2, a=m^d=2^(d^2). For each high index i=0,...,a-1, write its d base-m digits t_j. Color i by the pair

    (epsilon, n) = ((floor(t_j/h))_j, sum_j (t_j mod h)^2).

There are at most C0=2^d [d(h-1)^2+1] colors. Assign the integer id c=mask(epsilon)*[d(h-1)^2+1]+n in [0,C0-1]. This is a proper coloring for nonconstant ordinary 3-APs of the high indices: if three same-color indices form an AP, their corresponding digits lie in the same half-range. The magnitude of each digit second difference is <=2(h-1)<m. Reduce the integer AP relation modulo m, divide by m, and repeat; all digit second differences vanish. The residual digit vectors lie on the same Euclidean sphere, and a vector midpoint of two vectors of equal squared norm has that norm only when the endpoints coincide (expand the squared norm). Thus all three indices are equal.

Let s=ceil(log_2 C0). For a color id c with binary digits e_j define the even low code

    f(c)=2 sum_(j=0)^(s-1) e_j 3^j,     L=2*3^s+1.

These codes are distinct, even, and lie in [0,(L-3)/2]. They form an ordinary AP-free alphabet: divide the code equation by two, reduce modulo 3 and divide repeatedly for the 0/1 digits. Define

    A = {1+L i+f(c(i)): 0<=i<a},
    K=[1,L a], N=2 L a+1, axes=(1), alpha=1/L.             (2)

This set has exactly one point per consecutive L-cell. It is ordinary AP-free: the low-coordinate second difference has magnitude <=L-3<L, so an AP equation forces both the high and low equations separately. AP-freeness of the low alphabet makes all three codes equal; proper high coloring makes the high indices equal. The odd padding makes it modular AP-free because any integer second difference of points of K has magnitude <N. Both parity signatures together cover A, so every old-axis restriction is heavy for H>=2. This is a fully explicit construction, not a probabilistic existence assumption or an inference from a nearly uniform drawing.

### 3a. All old-axis reserve entries can be expensive

For the internal cuts at rank k in the root, c_k^- = L(k-1)+1+f(c(k-1)) and c_k^+ = Lk+f(c(k)). With slope L all residuals c-Lk lie between -L+1 and (L-3)/2. Their oscillation is <=3(L-1)/2. The same width upper bound holds in every consecutive block and every old-axis interval restriction, by translation invariance. Hence any such child satisfying R_aff, R, or the terminal condition contains at most

    B0=27H(L-1)

A-points (the terminal bound H is smaller). If the child has b>0 A-points its carrier interval meets at most b+2 original L-cells: at most two partial cells, and every complete cell contributes one A-point. Therefore the actual same-child q,p,C obey

    q<=B0/a,   p<= (B0+2)/a,   C>=log(a/(B0+2)).          (3)

The inequality is meaningful for large d. Every block of B0+1 consecutive A-points is an affine defect and a gap defect. Taking disjoint such blocks gives tau_aff>=floor(a/(B0+1)), and also tau>=that value. At any m_grid-cell equal-rank grid with floor(a/m_grid)>B0, every cell is contaminated for either reserve, regardless of the chosen valid transversal: each cell itself is defective and its edge interval must be hit internally. Thus gamma=0 in the clustered-entry mask, even with eta=0.

For fixed H,

    log L = 3d log 3 + O(log d),       log a=d² log 2.

Consequently log(a/(B0+2))=Theta((log(1/alpha))²), and both packing numbers grow faster than every fixed polynomial in 1/alpha. In particular a universal polynomial bound on tau, or polynomial old-axis retained-A entry into R or R_aff, is FALSE. This strengthens the previous refutation of constant tau. It does not refute log m_grid=O_H(1/alpha), since this quadratic logarithmic lower bound is much smaller. It also does not restrict new-axis cuts.

### 3b. A quadratic-logarithmic lower bound on the actual minimum median toll

Every integer subinterval I of K has ||I|-L|A∩I||<=2L, by the complete-cell argument (at most two partial cells). At any old-axis descendant of (2), let b be its A-size, M_v its K-size; for ANY old-axis prefix or suffix of sizes k,c,

    |c-(k/b)M_v| <= |c-Lk|+(k/b)|M_v-Lb| <=4L.
    |q-p| <=4L/M_v.

Therefore if b>148HL there is no productive old-axis cut at the alpha_v/(37H) threshold, even with arbitrarily unbalanced retention. In particular if b>144HL the original fixed median is necessarily faulty at its alpha_v/(36H) threshold. This is a constraint on *all* candidates, not just the most nearly neutral selected cut.

At the root and every descendant all labels are heavy. Every median has an admissible nondecreasing-density side, and until terminal the A-size is halved exactly (initial a is a power of two). Every branch must pay all its edges until b<=144HL, since all earlier nodes are faulty; the actual log(1/q) costs telescope on that initial segment. Taking the minimum over every admissible path, and using the trivial all-edge upper bound, gives

    log(a/(144HL)) <= W <= log a.

For sufficiently large d (fixed H) this implies

    W = log a - O_H(log L)
      ~ [log 2 / (9 (log 3)^2)] (log(1/alpha))².          (4)

The lower bound also applies with 148HL to the old-axis-only hybrid graph of BalancedEscape (no fresh terminal edges), because before that size it can use only faulty median moves. If it uses a final old-axis productive terminal escape later, the forced initial segment has already been paid. No claim about a graph with arbitrary extra nonproductive cuts charged zero is made.

This proves unavoidable growing median cost with the correct scale and verifies all admissible branches by a size-independent local inequality. It is NOT a counterexample to W=O_H(1/alpha); indeed alpha W tends to zero. It exposes an arithmetic obstruction to controlling faults by a constant, by O(log(1/alpha)), or by the existence of a large old-axis discrepancy. The weak budget target remains possible.

## 4. The same family has cheap fresh-axis entry into R

The coding supplies an explicit escape, not an independent maximizer of density and another of signatures. Add the nonzero phase axis r=2a in Z/N, where N=2La+1 as in (2). For every carrier point written uniquely as x=1+Li+f, 0<=i<a, 0<=f<L, one has

    r x mod N = 2a(1+f)-i.

Indeed rL=N-1, and the right side lies in [a+1,N-1]. For each f the phase interval [2a(1+f)-(a-1), 2a(1+f)] contains exactly the a carrier points with that low coordinate; the intervals for different f are disjoint and ordered. All A points have even f. Their old-axis parity is 1+i mod 2 (L odd), and their new-axis parity is i mod 2. Hence adding r creates at most two occupied signatures on A, even before choosing the low code. Every intermediate A-subset remains heavy for every H>=2.

Choose a most populous color c*, ties by least id, with b>=a/C0 points, and let f*=f(c*). Isolate its phase interval by at most two cuts along r (append the axis on the first nontrivial cut, keep it on the second). The resulting carrier K' has exactly a points, and A' is exactly that color class. The same child satisfies

    q=b/a >=1/C0,    p=1/L,    beta=b/a>=1/C0,
    beta/alpha=bL/a >= L/C0 >1,
    C=log L=log(1/alpha).                                (5)

The preparation can in fact be chosen density-nondecreasing at BOTH cuts. Let the enclosing prefix and suffix include the entire chosen f*-cell. Their q-masses sum to 1+q, their p-masses to 1+p. Since q>p, at least one of the enclosing sides has q_side>p_side. Choose that side first (a whole-carrier side cannot be the strict winner). The selected cell has maximal density among all equal-size f-cells, so its density is at least that of either enclosing side, which is a union of whole cells. The second cut is thus nondecreasing. If an enclosure is already the target, stop. This argument controls the actual same cell and both intermediate states, not the best side from a separate calculation. Both cuts are convex in the original axis and the new fixed phase lift. No arbitrary thinning of A or recoding of old axes occurs.

**The child is in R.** In the order of K' the carrier rank of index i is i+1. Fix a consecutive block of b0>H of its A-points. All high digits have the fixed half-pattern of c*, and the residual squared norm is fixed. Let j be the largest digit position at which the high indices in the block differ. Digits above j are fixed. The number of possible residual digit vectors of length j+1 is <=h^j: choose j entries, and the remaining nonnegative entry is uniquely determined if it exists by its square. In particular j>=1 for a block with distinct indices. There is a consecutive pair in the block across which digit j changes, and its high-index difference is at least

    m^j-(h-1)(1+m+...+m^(j-1)) > m^j/2.

Since m^j is even, its internal carrier gap (difference minus one) is >=m^j/2>=h^j>=b0. All points between these indices in K' not in the block are missing from A' because the pair is consecutive there. The gap criterion of R is therefore more than satisfied in every block. There are at most two labels, giving its heavy envelope. The balanced-R theorem of BalancedEscape supplies a productive continuation from this exact child, with no further phase additions.

For example the exact d=8 arithmetic gives a=18446744073709551616, L=1694577218887, C0=33032448. For H=2 the old-axis entry bound is b<=91507169819844; packing is at least 201587 and at least 16 median faults are unavoidable. A dynamic count of squared norms over the fixed digit half gives the largest color count b=2425666588128 (norm 42000, any half-pattern). Its entry retains q=75802080879/576460752303423488 and p=1/1694577218887. This count is computed by exact polynomial coefficient convolution, not by materializing 2^64 points. The written proof supplies the same-child gap and label certificates and does not depend on that computation. For small d the verifier also constructs the actual selected carrier and tests its gap tree.

**Budget recomposition.** Insert the actual entry cost and density of (5) in (1) (or the already proved balanced-R bound):

    log M <= log L+log(H/beta)+((37H+1)/beta) log B_H
           <= log L+log(H C0)+(37H+1) C0 log B_H.

Since C0<=L^(log_3 2) (in fact C0<=2^s< L^(log_3 2)), the continuation term on this structured family is O_H(alpha^(-log_3 2)), plus logarithms. This is a bound for this explicit family via an actual branch, not a general improved Roth estimate. It is much weaker than its exact log M=log L+d² log 2; the point is the cheap structural escape, not an extremal claim. The extra volume price is log(1/alpha), rather than the quadratic-logarithmic lower bound for any old-axis entry.

## 5. Verification, limitations, and exact next dependency

Run from repository root:

    python3 research/142/verify_affine_escape.py --large

This command was executed. Exact tests compare the width formula against independent breakpoint minimization on 200 deterministic point clouds; check the constructed families for d=2,3,4 (pairwise AP-freeness directly for d<=3, signatures, sampled interval counts, actual selected phase carrier and its max-gap tree); compute the d=8 largest color count by integer polynomial coefficients; and reproduce the 4,194,304-point prior seed and its exact chord certificate. NumPy is used for the coefficient convolution and the old seed, with integer bounds avoiding overflow. The proof of AP-freeness for all d, the lower bound on every branch, and the exact fresh-axis entry and preservation are written proofs, not extrapolated from the finite checks. No Lean compiler or Lake was available in the execution environment; no new Lean theorem is claimed.

**U4 status.** R_aff gives a strictly weaker closed certificate at the same conditional scale O_H(1/log M). Polynomial old-axis packing/retention is now refuted, even for the affine reserve and even for roots with only two labels. The independent pending target log m_grid=O_H(1/alpha), gamma bounded below, is not refuted. Neither is W=O_H(1/alpha). The coded-color escape identifies a concrete mechanism a general proof could exploit: a phase direction exposing a low-cardinality fiber partition, with controlled prospective signatures and a verifiable internal gap/width envelope in the same fiber. What is missing is a theorem forcing such a direction, or another affordable certificate, on arbitrary affine-flat AP-free blocks. In particular flat rank discrepancy does not itself imply coded-color structure, and the modular step r=2a in the example comes from its exact carrier length L a, not from an arbitrary near-affine fit. The earlier direct terminal and clustered entry alternatives remain in place. No general improvement or asymptotic equivalent for r_3 is asserted. #142 stays Partial.
