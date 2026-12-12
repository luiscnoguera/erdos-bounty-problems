# Erdős #142 · U4 · Spectral midpoint reserve and self-financing compatibility repair

**Partial, k=3 only.** Continue [MidpointDebt](MidpointDebt.md) at 174301f6f25ded0d083bd6cb038365e2ed440457; main was identical before editing. Keep its odd cyclic group Z/N, fixed integer phase lifts, axis 1, convex carrier K and nonempty modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M. All children are actual nested convex restrictions, with a new phase appended when appropriate. The expanded midpoint-graph interface (not the old fixed-heavy-signature graph) is used. Mixed linear slabs are explicitly allowed where indicated, as in CarryLayers; otherwise cuts are ordinary phase prefixes and suffixes. No external Roth estimate is imported.

The new potential distinguishes a dense useful component from the average degree of the midpoint graph. Its unnormalized spectral radius is monotone under every nested restriction. This allows a budget that pays the logarithmic loss of that radius rather than requiring a fixed fraction of A or increasing density at every step. A positive but spectrally small graph gives a direct volume certificate, even if its endpoint count is large. Neither universal availability of self-financing cuts nor a bound for the remaining repair debt is proved.

## 1. Decompose before selecting

| Observable | Measures / retains | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Spectral radius Lambda of the actual midpoint adjacency matrix | Largest weighted internal endpoint interaction | Actual positions of the midpoints | Stronger centered witness, monotone effective size |
| Normalized spectral reserve sigma=Lambda/M | Weighted compatibility per carrier point | Which cut preserves it | Reciprocal and logarithmic budget |
| Perron endpoint law t(x)=w_x² | Exact marginal of weighted graph edges | Midpoint leakage after a cut | Separation of boundary crossing from midpoint deletion |
| Weighted conductance debit b+l | Weighted edges exiting the endpoint set or losing the midpoint | Geometry of future cuts | Same-child reserve improvement without density gain |
| Certified spectral retention s | Rayleigh lower bound on the ratio Lambda_child/Lambda_parent | Equality may be lost by rational approximation | Exact integer/rational cut test, including unbalanced cuts |
| Self-financing test log(1/s) <= L times certified reciprocal drop | Whether the current cut pays its own spectral-size loss | Existence of a next affordable cut | One amortized budget ending at small spectral size |
| Spectral-small certificate 0<Lambda<=H | Actual carrier size at a positive reserve floor | Number of endpoints need not be <=H | Stop without conflating sparse graph with empty graph |

The two developed mechanisms are the weighted witness/repair certificate (§2) and its self-financing stopping budget (§3). Definitions are on present states and candidate cuts, not on the cost of a successful future path.

## 2. The spectral graph and an exact common-child test

Let G be the real symmetric zero-one matrix on A, with G_xz=1 precisely for x!=z and (x+z)/2 in K. Put E=sum_xz G_xz, rho=E/(aM) as in MidpointDebt, Lambda=lambda_max(G), and sigma=Lambda/M. All norms of endpoint vectors below are ordinary unnormalized Euclidean norms.

The spectral theorem (or the maximum of the quadratic form on the unit sphere) gives a nonnegative unit vector w with Gw=Lambda w: taking coordinatewise absolute values cannot decrease the quadratic form. The all-ones unit vector shows Lambda>=E/a. The row-sum bound gives Lambda<=a-1. Also the edges with a fixed midpoint form a matching, since each endpoint x has at most the unique partner 2m-x for that midpoint m. Each such adjacency matrix has operator norm <=1. Every midpoint of an edge is in K outside A. Summing these matching matrices gives Lambda<=M-a. Thus

    0 <= rho <= sigma <= min((a-1)/M, 1-alpha) < 1,
    sigma <= 1/2.                                        (1)

All edges are actual modular midpoint edges, including edges with different old signatures. If K' is a nested restriction, A'=A intersect K', its graph is a principal subgraph with possibly additional edge deletions caused by discarded midpoints. Extending its nonnegative maximizing vector by zero shows

    0 <= Lambda' <= Lambda.                             (2)

In particular a zero-edge nonterminal state can NEVER recover positive reserve by further nested restrictions. It is not a size certificate. Any continuation that intends to use a graph witness must prevent that state (or use a different, explicitly justified route).

### Weighted centered Fourier witness

Write h=1_A-alpha 1_K, and Delta=max_(r!=0)|E_Q chi_r-E_P chi_r| with the usual ambient characters. For any disjoint endpoint subsets B,D and nonnegative weights f,g supported on them,

    Delta >= (sum_xz f_x G_xz g_z)/(M ||f||_2 ||g||_2)     (3)

when the two norms are positive. Indeed the weighted sum of h at all cross midpoints is minus alpha times the numerator: AP-freeness excludes A, and midpoints outside K contribute zero. Fourier inversion, the invertibility of doubling, and Cauchy-Schwarz/Parseval bound its absolute value by a Delta ||f||_2 ||g||_2. For example with hats normalized by 1/N, the three factors have the bound N² (a Delta/N)(||f||_2/sqrt(N))(||g||_2/sqrt(N)). Cancel alpha=a/M. The usual unweighted compatible rectangle is a special case.

If Lambda>0, independently assign each endpoint to B or D with probability one half, and restrict the nonnegative unit Perron vector w to the two sets. The expected weighted ordered cross-edge sum is Lambda/4 (no diagonal edges). Some partition attains at least this, so both restricted norms are positive and their product is <=1/2. Apply (3):

    Delta >= Lambda/(2M) = sigma/2 >= rho/2.              (4)

There is also the supplementary diagonal estimate Delta>=|1-alpha-alpha Lambda|/a, obtained by using w at both endpoints instead of separating them: the weighted diagonal contribution of h is 1-alpha, and all off-diagonal contributions sum to -alpha Lambda. The same Fourier norm bound applies. The diagonal estimate is optional; (4) works without cancellation assumptions. No rank, heavy signature or phase coherence is needed for this witness.

### Weighted repair: exact conductance and midpoint leakage

At Lambda>0 use a fixed nonnegative unit Perron vector w at the parent (choose one supported on a maximal component if tied). Define a probability on ordered graph edges with masses w_x w_z/Lambda. The marginal on the first endpoint is exactly w_x(Gw)_x/Lambda=w_x²; the other is the same. Record the corresponding midpoint as a third coordinate.

For a candidate proper convex restriction I with retained carrier fraction p=|I|/M, write

    t=sum_(x in A intersect I) w_x²,
    b=Prob(x in I, z outside I),
    l=Prob(x,z in I, midpoint outside I),
    e=Prob(x,z,midpoint in I).

Then the EXACT identity is

    e=t-b-l.                                             (5)

Here b is a one-direction crossing probability, not the sum of both orientations. It accounts for endpoint crossing; l accounts for lost midpoint compatibility. This separation uses the same parent weighted edge law on all candidates. If t>0, the restricted vector's Rayleigh quotient in the actual child is Lambda e/t, hence

    Lambda'/Lambda >= e/t = 1-(b+l)/t,
    sigma'/sigma >= e/(p t).                              (6)

In particular the sufficient test (b+l)/t < 1-p forces sigma'>sigma, whether or not q=|A intersect I|/a is large and whether or not alpha increases. A choice of a low-degree endpoint cut alone is not a proof: lost midpoints are explicitly counted. The restriction must have e>0 to continue by the graph witness. At an ordinary phase cut, l can be nonzero due to modular wrap; for an old-axis interval inside the original padded root it vanishes because every internal modular midpoint is the ordinary midpoint between its endpoints.

**Strong compression subcase.** For fixed 0<=kappa<1 suppose (b+l)/t <= kappa(1-p). Then

    Lambda'/Lambda >= 1-kappa(1-p) >= p^kappa,
    log(sigma'/sigma) >= (1-kappa) log(1/p).               (7)

The second inequality in the first line is weighted arithmetic-geometric mean. Thus the actual volume price is paid by the log-reserve gain on this one cut. This applies, for example, if the full support of a Perron vector and its positive-weight edge midpoints fit inside a proper convex restriction: then t=e=1, so Lambda'=Lambda and sigma'/sigma=1/p. It does not assert that such a geometric enclosure always exists.

### Rational certificate without numerical eigenvalue comparisons

Exact Perron coordinates need not be rational. Fix any nonzero nonnegative rational vector v on A with Z=v^T G v>0. Let R=Z/||v||² be its Rayleigh quotient and U a certified upper bound for Lambda, for example the maximum row sum, or max_x (Gz)_x/z_x for any strictly positive vector z. The latter bound follows by comparing a nonnegative eigenvector with z at a coordinate maximizing their ratio. One may cap U by min(a-1,M-a). All these bounds are rational for rational inputs.

Define t as the retained fraction of squared v-norm, and e,b,l using the edge law v_x v_z/Z. Its endpoint marginal is mu_x=v_x(Gv)_x/Z, not generally v_x²/||v||². If epsilon=(1/2) sum_x |mu_x-v_x²/||v||²|, then

    e=mu(I)-b-l >= t-epsilon-b-l.

This allows a separate explicit charge for an approximate Perron vector. The direct certificate is sharper: when t>0 set

    s=(R/U)(e/t)
      = (sum_surviving_ordered_edges v_x v_z)
          /(U sum_(x in A intersect I) v_x²).

Then by the Rayleigh quotient and (2),

    0<=s<=Lambda'/Lambda<=1,
    sigma'/sigma>=s/p.                                    (8)

One may use the largest certified s from any predetermined finite list of rational vectors. It is not necessary to certify the exact eigenvalue or a convergence rate of a numerical eigensolver. For the finite checker below, v=z=(G+Id)^12 1 and U=max (Gz)_x/z_x are used for general small states; for the literal clique examples exact component vectors and upper bounds are used. The bound (8), not a rounded eigenvalue, is the branch certificate. No polynomial running-time claim for the whole cut search is made.

## 3. Pay loss of spectral size rather than loss of A-mass

Set u=1/sigma on positive-reserve states (this u is a potential, not the carry denominator). The monotone quantity Lambda is an effective size. For every proper nested cut with Lambda'>0 its actual spectral-size toll is

    ell=log(Lambda/Lambda')>=0,
    C=log(M/M')=log(sigma'/sigma)+ell.                    (9)

This identity is independent of density gains. In particular (unlike the previous q-based budget) it remains useful for cuts that decrease alpha or discard a very large fraction of A.

For a cut certified by (8) with s>p,

    u-u' >= (s-p)/(sigma s) >= (s-p)/((U/M)s),
    ell <= log(1/s).

Fix a price L>0, and call a cut self-financing when

    log(1/s) <= L (s-p)/((U/M)s).                         (10)

This is a sufficient test on the current parent and its actual child. It is rationally certified by the more conservative inequality

    (U/M)(1-s) <= L(s-p),                                (11)

since -log s <= (1-s)/s for 0<s<=1. Either test proves ell<=L(u-u'). It does not require q>=lambda or q>=p. A large gain in normalized reserve may pay for a small retained spectral fraction.

Two useful subclasses follow. First, a certified strong compression s>=1-kappa(1-p) pays for itself with L=kappa/(1-kappa) if U/M<=1; for kappa=0 its toll is zero. With the sharpened U/M<=1/2 from (1), L=kappa/[2(1-kappa)] suffices. This follows by bounding 1-s<=kappa(1-p) and s-p>=(1-kappa)(1-p). Second, if s>=tau>0 and s-p>=(U/M)/J for a fixed J>0, then u-u'>=1/J and ell<=log(1/tau), so L=J log(1/tau) suffices. The latter is a **balanced spectral** step, balanced in Lambda rather than in a. It can retain q as small as order sigma: since a'>=Lambda'+1, q>=s Lambda/a=s sigma/alpha. The stopping budget below does not charge another factor log(1/alpha) just because q need not be constant.

### A single amortized budget and a new stopping certificate

Consider any nested path of positive-reserve states. Mark self-financing moves with a fixed price L (or individual smaller prices) and charge every other move as a preparation. Define the actual cumulative quantities

    D_s=sum_preparations (u'-u)_+,
    T_s=sum_preparations log(Lambda/Lambda').

Preparations can be ordinary phase cuts or explicitly allowed mixed slabs. No positive reserve may be lost completely on this path. By telescoping, at every state u<=R0:=u0+D_s, and the total reciprocal drop on self-financing moves is <=R0. Their combined spectral toll is <=L R0. Thus (9) telescopes over the whole path with total spectral toll <=L R0+T_s, regardless of how often ranks change or density decreases.

**Spectral-small stopping theorem.** A positive state with Lambda<=H has M=Lambda/sigma<=H R0. This is already a carrier-volume certificate, even when a>H. If the path reaches such a state (in particular if it reaches a<=H with a positive edge), then

    log M0 <= log(H/sigma0) + L(1/sigma0+D_s)+T_s.        (12)

Indeed the exact identity is log M0=log(Lambda_final/sigma0)+sum ell over all moves. This is NOT a claim that small spectral radius implies a<=H, nor can one use Lambda=0 in (12). A final zero-reserve edge is not included in this formula; it must have its own independent terminal volume certificate and actual price. If an available proper self-financing or priced preparation can always be found until spectral-small, finiteness of strict nested carrier reductions ensures such a stop, but absence of a next move does not prove a contradiction.

At a padded interval root with a>=4, same-parity cliques give sigma0>=alpha0/4. For fixed H,L, D_s,T_s=O_H(1/alpha0) would therefore give the conditional O_H(1/log M0) scale, without any density-nondecrease assumption on the path or fixed rank bound. The cumulative hypotheses are still unproved. This scale is not a general improvement over known Roth bounds.

**Entry into R or R_aff instead.** If a positive-reserve state of actual density beta is reached that satisfies the old hereditary R or R_aff, add its balanced continuation estimate. Since sigma<=beta, and beta>=1/R0 by the reciprocal floor, the exact reassembly from (9) gives

    log M0 <= log(H/sigma0)+L R0+T_s
              + ((37H+1)/beta) log max(100,2H)
            <= log(H/sigma0)+[L+(37H+1)log max(100,2H)]R0+T_s.

Here the R/R_aff entry must satisfy its ORIGINAL signature and width/gap conditions, not merely the spectral condition. The log-gain term is paid once, and beta is the density of that same child. In contrast with a density-only preparation budget, a separate global density floor is not needed while the positive spectral floor is maintained.

## 4. Exact rescue and obstruction examples

**Both density and the uniform reserve can decline while the spectral reserve improves.** In Z/45 take K=[1,22], A={2,3,5,6,11,12,15}. The set is modular AP-free by direct pair checking (or ordinary checking and padding). The actual midpoint graph is the disjoint union of parity cliques of sizes three and four. Its Lambda is exactly three. Keep the old-axis suffix I=[3,22], with six A-points. Now the graph has cliques of sizes two and four, so Lambda'=3. All weighted edges of the Perron vector supported on the odd clique survive. Therefore

    alpha=7/22 -> 6/20,
    rho=9/77 -> 7/60 (strict decrease),
    sigma=3/22 -> 3/20 (strict increase),
    p=10/11, q=6/7, s=1, ell=0,
    1/sigma-1/sigma'=2/3.

This is an exact example where the previous joint graph selector cannot accept this same cut, but the new criterion is self-financing with zero spectral toll. It is not a claim that no other cut works at the root.

The previously blocked reached state in Z/13, K={1,2,3,5,6}, A={1,2,5,6}, has a single edge and Lambda=1. The suffix-removal preparation I={1,2,3,5} from MidpointDebt keeps that edge, so sigma increases 1/5 -> 1/4 with zero spectral toll despite lower density. This state is already spectral-small for H>=2, so the new size certificate does not require the repair in this literal example.

**Arbitrarily small q with unchanged Lambda in an actual convex macro.** Choose s0+d distinct odd primes p_i>=7, N their product, and use the original CRT phase axes r_i=N/p_i together with axis 1, restricting coordinates to

    x mod p_i in {1,2} for i<=s0,
    1<=x mod p_i<=(p_i+3)/2 for i>s0.

These are ordinary integer phase intervals (and axis 1 may exclude zero; no permitted tuple is zero). Let A consist of all tuples in {1,2}^(s0+d). It is modular AP-free coordinatewise. A pair has its midpoint in K iff its first s0 coordinates agree: if they disagree the midpoint residue (p_i+3)/2 lies outside {1,2}; all possible midpoints in the other coordinates are allowed. Thus the graph is exactly 2^s0 disjoint cliques of size 2^d, Lambda=2^d-1, a=2^(s0+d), M=2^s0 product_(i>s0) ((p_i+3)/2).

Restrict all first s0 coordinates to 1. This can be done by successive existing-phase prefixes, or as ONE mixed convex threshold sum_(i<=s0) y_i/r_i < s0+1, since the summands on K equal 1 or 2. The actual child contains a full maximal component and all its edge midpoints. Choosing the Perron vector supported there gives Lambda'=Lambda, s=1, ell=0, q=p=2^(-s0). Thus the retention of A in the macro can be arbitrarily small even with zero spectral toll and no compatibility debt. There is no claim that a single ordinary phase cut can always realize this mixed macro. For d=1 the parent itself has Lambda=1 but arbitrarily large a, demonstrating why the positive floor, rather than cardinality, is essential to the spectral-small stopping certificate.

The literal primes (7,11,13,17,19,23) with s0=d=3 give M=11440 ->1430, a=64 ->8, Lambda=7 ->7. All these values are reproduced exactly by the checker without enumerating the ambient group.

**Strict spectral gain is not automatic, even without a density condition.** In Z/19 take K=[1,9], A={1,3,7,9}. It is modular AP-free, and its graph is the four-vertex clique, with sigma=3/9=1/3. For every proper ordinary phase prefix/suffix with nonempty A-child, sigma'<=1/3. The supplied finite certificate checks all 450 such rows (with repetitions), using exact nonnegative principal minors of (|I|/3)Id-G_child. For a real symmetric matrix these minors are equivalent to positive semidefiniteness: necessity follows by restriction; sufficiency follows for example because all coefficients of det(t Id+B) are sums of principal minors, so a negative eigenvalue of B would give a positive zero of a polynomial with nonnegative coefficients and positive leading coefficient. This certificate bounds the largest child eigenvalue by |I|/3 exactly, without rounded eigenvalues.

The old-axis prefix [1,3] retains {1,3} and their midpoint 2. It has Lambda'=1, sigma'=1/3, so for H=2 it is a neutral direct spectral-small escape with toll log 3, not a self-financing strict step. Thus this example refutes universal strict spectral productivity, NOT the combined route that allows terminal preparations. It makes no assertion about all mixed convex slabs or all larger states.

## 5. Verification and the exact next dependency

Run from repository root:

    python3 research/142/verify_spectral_debt.py

Executed locally. The self-contained checker uses exact integers and Fraction arithmetic, including the principal-minor certificates in the strict-gain obstruction. It tests the three small literal examples and the CRT macro, then enumerates 631 small AP-free interval/reached-carrier state rows and 28583 actual child-set rows (deduplicated across phase directions and thresholds within each parent). There are 5685 positive spectral-retention certificates, 3606 strong compressions (kappa=1/2), 3833 exact rational self-financing certificates (L=1), and 3884 balanced spectral certificates (tau=1/3, J=26); categories overlap. The approximate Perron vectors are computed by integer power iteration and never interpreted as exact eigenvectors. Rayleigh and Collatz inequalities certify all claimed tests; the counts are not a search for the true optimal eigenvector. No Lean or Lake executable was available, so no new Lean formalization is claimed. The weighted Fourier, matching, monotonicity, conductance, pricing and stopping arguments are written proofs.

**Pending U4:** force a self-financing spectral cut, a positive spectral-small exit, or a preparation with globally bounded D_s,T_s, until an actual volume certificate or R/R_aff is reached. The present reduction removes fixed A-retention, monotonic density and heavy-label/rank assumptions from this particular graph budget, but still requires actual convex restrictions and positive reserve. In particular graph recovery after zero by nested cuts is impossible; a different route would need explicit additional information. The strict-gain obstruction is small and has a neutral terminal escape, so it does not settle viability in large states. The prior unweighted ledger, carry-cover, original hybrid, terminal and clustered-entry routes remain alternatives. No general extremal bound, asymptotic equivalent, or other progression length/problem is claimed. Status Partial.
