# Erdős #142: long blocks, relative carriers, and fixed-coordinate resonance

**Status: partial, three-term case.** This note follows [the two-axis Roth-order reconstruction](Residual.md). It separates retaining geometric size from finding a large Fourier coefficient. There are two conditional positive tools and a counterexample to a universal fixed-coordinate shortcut. No improved general upper bound is claimed.

## 1. Several modes in a common long block: use a Gram budget

Let I be an interval with uniform probability measure, h=1_A−alpha, and chi_1,...,chi_m characters (arbitrary real frequencies are allowed). Put E=sum_i |<h,chi_i>|² and let Lambda be the operator norm of their Gram matrix in L²(I). Partition I into complete arithmetic blocks of one step d and length K, and discard tails of relative mass tau. Write u for the average of h on complete blocks and zero on the tails. If every mode has |d theta_i| modulo 1 at most eta, freezing each mode at the first point of a complete block gives

    sqrt(E) ≤ sqrt(Lambda) ||u||₂ + sqrt(m) (4 pi K eta ||h||₁ + tau).

Indeed h−u sums to zero on each complete block, the phase oscillation there is at most 2 pi K eta, and its L1 norm on retained points is at most 2||h||₁. On tails |h|≤1. Apply the triangle inequality in coefficient space and the Gram/Bessel bound for the coefficients of u. In particular this estimate does not count repeated nearly identical modes as independent energy.

If Delta is the best nonnegative density gain among complete blocks, put a=alpha+u (fill the discarded sites at density alpha). Its mean mu satisfies |mu−alpha|≤tau and 0≤a≤alpha+Delta. Hence

    ||u||₂² ≤ Delta(alpha+tau)+alpha tau,
    Delta ≥ [((sqrt(E)−sqrt(m)(4 pi K eta ||h||₁+tau))_+)²/Lambda−alpha tau]/(alpha+tau)

whenever Lambda>0 and alpha>0. The second-moment step is audited in Lean. The affine block is a genuine AP-preserving region, and the size K enters explicitly. This is a conditional tool for shared (possibly multimode) resonance; it does not assert that the unconditional Fourier witness admits such a stride.

The argument uses normalized mass and works with a probability measure on a carrier if phase oscillations, tail mass and the Gram matrix are measured in that same measure. An ambient affine change of coordinates transports the carrier as well as the signal. Aligning a mode while reverting to the ambient uniform measure may replace a relative density alpha by an ambient density alpha beta, where beta is the carrier's ambient mass; this is not a relative density increment.

## 2. Convex phase carriers preserve relative density

Work in Z/N and use integer representatives for frequencies eta_1,...,eta_d. A carrier K is the set of sites whose vector of fractional phases u(x)=({eta_1 x/N},...,{eta_d x/N}) lies in a convex subset of [0,1)^d. Write beta=|K|/N, and let alpha=|A intersect K|/|K|. Write p(x) for the vector of integer parts of eta_i x/N reduced modulo two, and e for the vector of eta_i mod 2. A modular midpoint y=(x+z+mN)/2 is integral and stays inside K whenever x+z+mN is even and p(x)+p(z)+me=0. Then each lifted phase is the average of the two endpoint phases, so convexity applies. For odd N use m=x+z mod 2; grouping by p(x)+xe gives at most 2^d classes. For even N and e≠0 group by x parity and by p(x) modulo the span of e; there are again at most 2^d classes, and one can choose m. If N is even and e=0, use 2^(d+1) classes of (x parity,p(x)); both choices of m give distinct valid midpoints and compensate for the extra factor. Cauchy–Schwarz on within-class ordered pairs proves the sharp bound **T(1_K)≥beta²/2^d**. The lifted arithmetic is checked in Lean.

Sharpness: take N=4^d, modes eta_i=4^(i−1), and the convex box [0,1/2)^d. It selects exactly base-four digit words with digits 0 and 1. A modular midpoint congruence forces equality digit by digit (the digit defects have magnitude at most 2), so all progressions there are trivial. Its count is beta²/2^d exactly. This also shows why one cannot remove the rank factor under convexity alone.

For cyclic nonzero-step-AP-free A, take f=1_(A intersect K), g=alpha 1_K, h=f−g. The three-slot Fourier estimate is

    |T(f)−T(g)| ≤ (1+2 sqrt(2)) alpha beta ||hat h||_infinity.

This follows from telescoping and Cauchy–Schwarz; if N is even, doubling has fibers of size at most two. Since T(f)=alpha beta/N, a carrier of size |K|≥2^(d+1)/alpha² forces a relative witness

    |E_[x in K] [(1_A(x)−alpha) e(-xi x/N)]| = delta ≥ c alpha²/2^d.

The key is the beta² pair bound, rather than a beta³ estimate: the normalized witness does not pay another factor of carrier mass.

If xi is an integer combination of the existing generators with coefficient sum of absolute values ≤B, a shifted octant test of its phase detects a signed relative surplus at least cos(pi/8) delta. One way to see this is to average the correlation against all rotations of an octant-center approximation of the conjugate phase; the aligned average has real part at least cos(pi/8). Split those octants into their actual lifted strips in the phase cube. There are O(B+1) strips, convex even at the half-open boundaries. Refinement cannot lower the total absolute signed surplus, and its positive half is at least cos(pi/8)delta/2. Strips with gain less than cos(pi/8)delta/4 consume at most cos(pi/8)delta/4 of this positive surplus. Thus some remaining strip raises relative density by at least cos(pi/8)delta/4 and retains a fraction at least c' delta/(B+1) of the carrier. Intersecting with the one convex strip retains convex geometry; a new frequency may instead be appended as one more phase coordinate.

**Conditional iteration.** If all needed witnesses can always be chosen in one fixed d-generator span with integer coefficient bound B, after O(2^d/alpha_0) steps the reciprocal density would cross zero unless the carrier becomes too small. Each step keeps a fraction at least c alpha_0²/[2^d(B+1)], and size ≥2^(d+1)/alpha_0² suffices for all the tests. Consequently

    log |K_0| <= O(2^d/alpha_0) log(C·2^d(B+1)/alpha_0²)

is necessary for an AP-free set satisfying the selection hypothesis. For fixed d and polynomial B in 1/alpha_0 this gives the conditional order log log |K_0| / log |K_0| for alpha_0, not an improved general bound. We did not show bounded span; unrestricted repetition of the “append a frequency” move loses a factor 2^d in each subsequent witness. As a limitation, exact representation of a near-Behrend-size AP-free indicator by one convex carrier requires d≥log₂(N alpha²) by the same midpoint count.

## 3. Universal joint short resonance in fixed axes fails

Fix c,C>0 and kappa≥0. For all sufficiently large odd primes p, put n=(p−1)/2. There is a vector-3AP-free A in [0,n)² with density alpha≥exp(−O(sqrt(log p))) such that every real mode (theta₁,theta₂) satisfying, on both axes,

    1≤d_i≤C alpha^(−kappa),   ||d_i theta_i||≤d_i/n

has centered coefficient (averaged over the box) strictly smaller than c alpha². The theorem does not rule out choosing coordinates adaptively or imposing an additional condition on extremizers.

**Proof.** Take an AP-free [0,p/2)-seed of Behrend size (see [Behrend's paper](https://pmc.ncbi.nlm.nih.gov/articles/instance/1078964/pdf/pnas01693-0039.pdf)); it is cyclic-free modulo p by no wrap. Square it in G=(Z/p)², density gamma=p^(−o(1)), and put f=1_seed−gamma. Use normalized Fourier on G. Let epsilon=min(c,1) gamma²/100, tau=epsilon/[18(1+log p)²], R=ceil(16 gamma/epsilon²), and D=max(1,floor(C gamma^(−kappa))). For one coordinate the near-rational grid modes lie in S={k: |dk|_p≤4d for some 1≤d≤D}. Since d is invertible modulo p, |S|≤5D(D+1); its radius-R enlargement has size at most (2R+1)|S|.

Independent random nonzero coordinate dilations send any fixed nonzero mode into the enlarged product with probability at most (2R+1)|S|/(p−1), using at least one nonzero coordinate. Parseval bounds the number of modes of magnitude ≥tau by gamma/tau². Their union bound is p^(−1+o(1)), so a dilation avoids all large modes there.

For any translated n×n half-box Q and off-grid shifts |delta_i|≤1/(2p), multiply f by T_delta=1_Q e(−delta·u), with u the local box coordinates. A one-dimensional Fourier factor of this multiplier at nonzero least absolute residue v has modulus ≤1/|v|, by the geometric sum and the half-grid shift. Thus the product l1 norm is ≤9(1+log p)² and its squared l2 tail outside radius R in the max-coordinate norm is ≤4/R. Split the convolution for (f T_delta)^hat(k), k∈S², into near and far parts. The former is bounded by tau times the l1 norm, the latter by sqrt(gamma) times the l2 tail norm, so the total is <epsilon.

Take a translated Q of density alpha≥gamma by averaging. At zero frequency the same estimate gives beta |alpha−gamma|<epsilon, where beta=n²/p²≥1/9. For a real resonant theta, choose its nearest grid point k/p. Each p||d_i k_i/p||≤(p/n+1/2)d_i≤4d_i, hence k∈S². The centered coefficient on Q is bounded by 2epsilon/beta<c alpha², after correcting its mean. Coordinate dilation and restriction preserve freedom in the cyclic sense, hence also in the integer box. This proves the obstruction. The same union estimate also permits D=floor(p^a) and target c=p^(−e) for 2a+4e<1; the fixed-polynomial-denominator case already refutes the universal shortcut.

## 4. Reproduction and scope

    lean -DwarningAsError=true research/142/LongBlocks.lean
    python3 research/142/verify_long_blocks.py

Five audited Lean declarations check variance, affine phase parity, and relative-versus-ambient algebra, without sorryAx. The Fourier and convexity proofs are mathematical arguments written here, not complete Lean formalizations.

The checker uses NumPy for a finite diagnostic of the Gram inequality and for a grid-mode comparison. A separate rational Taylor bound checks all 25 grid-resonant pairs on a literal 510×510 AP-free example for d_i=1 at threshold alpha²/4. Machin's identity and alternating arctangent sums enclose pi; the degree-40 Taylor remainder and the pi error bound every real and imaginary coefficient error by 2·10^(−15). The check does not claim the all-real-frequency assertion for that literal example; the asymptotic proof above does cover real frequencies.

Related, substantially stronger quantitative Roth methods use regular Bohr sets; see [Bloom–Sisask's exposition of Kelley–Meka](https://msp.org/ent/2023/2-1/ent-v2-n1-p02-p.pdf). The elementary convex-lift step here is a different carrier package, not a replacement for their stopping argument.

Next: either bound the needed span dimension when the carrier is kept convex, or replace fixed-coordinate joint resonance by an adaptive selection with a quantitative relative-mass guarantee. Neither has been derived from AP-freeness alone.
