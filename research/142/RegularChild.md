# Erdős #142: choose a regular translated child instead of a thin phase cell

**Status: partial, U3 in the [proof tree](README.md#dependency-tree).** The [thin-cell example](SpectralTelescope.md) rules out automatic inheritance when one keeps a child of a prescribed phase partition. This note changes the selection operation. Given a regular parent and sufficiently strong centered spectral information, an interior translate of a symmetric regular Bohr window simultaneously gains density, retains a quantitative mass, and stays in the class used for the next geometric and Fourier estimate. The geometric ingredients are classical regular-Bohr smoothing and relative Chang estimates; see [Schoen and Sisask](https://schoen.home.amu.edu.pl/Roth.pdf) and [Bloom–Sisask](https://msp.org/ent/2023/2-1/ent-v2-n1-p02-p.pdf). The purpose here is to attach a precise *multiple-witness entropy transfer* to the project's existing spectral certificate. This is not a stronger extremal bound.

## 1. Set-up and three-output selection lemma

Translate the parent to write K={x: ||η_i x/N||≤r_i for 1≤i≤d}, with 0<r_i≤1/2 and d≥0. Write K_a for the parent with all radii multiplied by a, and K=G when d=0. Set α=|A∩K|/|K|, 0<α<1. Let P,Q be the uniform probabilities on K and A∩K. Suppose P≤exp(κ) P0 with P0 a probability whose Fourier support lies in a symmetric set Σ containing zero, as in [RelativeSpectrum](RelativeSpectrum.md). Let Λ be k≥1 characters dissociated relative to Σ, and assume

    |E_Q χλ − E_P χλ| ≥ δ  for λ∈Λ,
    κ ≤ k δ²/128.

Let L=log(1/α), T=kδ²/64, and choose 0<s<1/4 so that

    (|K_(1+s)|−|K_(1−s)|)/|K| ≤ α T/(2L).             (A)

Alternatively, for the estimates below it suffices to have Q(K \ K_(1−2s))≤T/(2L). A regular parent permits the ambient condition by taking s of order min(1/d, α T/(d L)) with a small absolute prefactor for d>0. For d=0 there is no boundary cost.

There is a symmetric **regular** child window B using the d old radius constraints multiplied by a common factor between s/2 and s and k added phase constraints, and a point z∈K_(1−s), such that
- z+B is entirely in K;
- |A∩(z+B)|/|B| ≥ α exp(T/2);
- |B|/|K| ≥ (s/5)^d · (1/25)^k and the window uses at most d+k generators.

Here “regular” means that changing all radii by factors 1±u changes log volume by O((d+k)|u|) for u in a sufficiently small fixed interval of size c/(d+k), with absolute constants. No assertion about the number of distinct Fourier support frequencies is made merely from this rank bound.

### Construct the candidate window before looking for its center

Start with C={b: ||η_i b/N||≤s r_i and ||λ b/N||≤1/12 for λ∈Λ}. Take a regular dilation B=C_ρ with 1/2≤ρ≤1. For completeness one can obtain such a ρ with the usual one-dimensional maximal-interval argument: log|C_(exp t)| is nondecreasing and changes by at most O(d+k) over t∈[−log 2,0], since partitioning every angular coordinate into at most five bins injects each bin of C into C_(1/2) by subtracting a point of the bin. The variation is a positive finite measure. On a fixed interior subinterval (e.g. [−1/2,−1/4]), the points where some centered interval has variation more than M(d+k) times its length cover a set of length O(1/M), by the standard threefold enlargement of a disjoint interval subcover. Here it is enough to take intervals of radius at most 1/10. Choose M absolute large and a point outside the exceptional set; intervals about this point give the stated log-volume regularity after converting back to radii. Zero variation is harmless.

The inclusion B⊂K_s holds since ρ≤1. For the lower bound subdivide the angular coordinates occupied by K, of lengths 2r_i, into pieces of length at most sr_i/2; this costs at most 5/s bins per old coordinate. Partition each added angular circle into 24 bins of length 1/24, or use at most 25 if counting endpoint conventions. Within any combined nonempty cell, subtract a representative. All differences lie in C_(1/2)⊆B. Thus each cell contains at most |B| points and the stated lower bound follows. This argument needs no independence of the coordinates.

### Prove the density gain by smoothing the full witness

Let μ_B be the uniform probability on B, and P_B=P*μ_B, Q_B=Q*μ_B, R_B=P0*μ_B (convolutions of probabilities). Then P_B≤exp(κ)R_B and the Fourier support of R_B is still contained in Σ. For λ∈Λ, |\hat μ_B(λ)|≥cos(π/6)>1/2, because its phases are in [−1/12,1/12]. Hence their centered coefficients b'_λ after smoothing satisfy b'_λ≥δ/2.

Write D=D(Q_B||P_B). The Riesz-product argument of RelativeSpectrum, now on these smoothed laws, gives

    sum |E_(Q_B) χλ|² ≤ 4(D+κ),
    sum |E_(P_B) χλ|² ≤ 4κ.

Indeed choose separately for each law phases aligning its complex expectations, and factors with amplitude half of the absolute mean. Each product has mean one under R_B by dissociation and therefore mean at most exp(κ) under P_B. The entropy variational inequality proves the first estimate; the second compares P_B directly with R_B. Thus sum (b'_λ)²≤8D+16κ, and D≥kδ²/32−2κ≥T.

Both smoothed laws are supported in K_(1+s); on K_(1−s), P_B(z)=1/|K| since z−B⊂K. Globally Q_B≤P_B/α, so the log likelihood ratio is at most L. Outside K_(1−s) at most T/2 of the KL contribution can be positive: under (A), the probability Q_B there is bounded by the boundary cardinality times 1/(α|K|). Alternatively X∈K_(1−2s), b∈B implies X+b∈K_(1−s), which gives the Q-boundary version directly. The integral of Q_B log(Q_B/P_B) over the inside is therefore at least T/2. Some interior z has log(Q_B(z)/P_B(z))≥T/2. Symmetry of B identifies that ratio as |A∩(z+B)|/(α|B|). This proves all three assertions together.

## 2. One-mode fallback with linear gain

For just one centered witness λ of amplitude δ in the probability normalization, no majorant or dissociation assumption is needed. Use any symmetric regular B⊆K_s with circle distance ||λ b/N|| at most 1/12; one can add it explicitly using the same volume argument. In normalized ambient measure put f=1_(A∩K)−α1_K and F=f*μ_B (convolution here is the expectation over the probability μ_B). Then E F=0; its frequency λ has amplitude ≥|K|αδ/(2N). Since E F_+=E|F|/2, the positive mass is ≥|K|αδ/(4N). Outside K_(1−s) its support lies in the same boundary as before and F≤1. If the boundary ratio is at most αδ/8, some interior z therefore has F(z)≥αδ/8. This yields relative density at least α(1+δ/8). If λ is a bounded integer combination of old generators, it is enough to shrink old widths so that sum_i |c_i| width_i≤1/12; in that case no new generator is needed. This linear-gain fallback is useful when the batch of fresh modes is too weak to pay for itself.

### Return to the midpoint-counting model

For odd N, a symmetric angular window with r_i<1/2 has centered real lifts u_i(x)∈(−1/2,1/2) and integer parts p_i(x) in η_i x/N=p_i(x)+u_i(x). Group its points by p_i(x)+x η_i modulo 2. Given two endpoints in the same group, choose m∈{0,1} with x+z+mN even and let y=(x+z+mN)/2 modulo N. The congruences on p_i ensure that the centered phase vector of y is the arithmetic mean of those of x,z. Thus every within-group ordered pair gives a midpoint in the window; Cauchy–Schwarz over at most 2^d groups gives at least |K|²/2^d ordered progressions including diagonals. The same argument after translating the group gives this bound in a translated window. If a coordinate has radius 1/2, use the corresponding half-open centered interval; in fact for odd N the phase never equals ±1/2. This verifies the connection back to the witness-producing model, rather than assuming all geometric labels transfer.

## 3. Anisotropic repair and a sharp volume warning

Nothing in smoothing requires old coordinates to shrink equally. Replace s by s_i in the window, and use the inner and outer parents defined by widths (1−s_i)r_i and (1+s_i)r_i respectively. Under the same bound (A) for their actual size difference, the conclusion holds with retained mass at least (product_i (s_i/5))·25^(-k). The alternative condition on Q uses widths (1−2s_i)r_i. The proof uses triangle inequalities separately in every coordinate and the same bin count. After selecting all s_i, only one common regularizing dilation is used on the child. This makes the old-width loss a separately testable optimization problem.

The power d in the isotropic cost cannot be removed in general for this operation. Take cyclic groups isomorphic by CRT to products of d large odd prime cyclic groups and impose one separate old constraint in each coordinate, at fixed widths r_i<1/4. With no new tests, shrinking every radius by s retains exactly the product of ratios (2 floor(s r_i p_i)+1)/(2 floor(r_i p_i)+1), which tends to s^d as all p_i tend to infinity. Uniform translations cannot change that fraction. This is a volume obstruction for isotropic shrinking, not for every possible child construction.

## 4. What is still open

A chosen productive branch of Section 1 has sum kδ²≤128 log(1/α_initial), by telescoping its log-density gains. The logarithmic size cost is bounded by the sum of d log(5/s)+k log 25. This fixes the geometric *form* of the child and avoids the thin-cell counterexample: selecting an interior translate does not inherit an arbitrary shifted phase intersection.

What remains unproved is a uniform quantitative gain/cost balance. The small-penalty majorant may have such large old bandwidth that no useful dissociated batch survives outside Σ; some witness amplitudes are still too small; and shrinking every old width at each step incurs rank-dependent loss. Repeatability of the *form* does not give a competitive stopping theorem. The full U3 node stays partial with a conditional geometric certificate, and U4 remains the place to assemble only hypotheses that have actually been forced. No asymptotic improvement is asserted.

### Verification

    lean -DwarningAsError=true research/142/RegularChild.lean
    python3 research/142/verify_regular_child.py

Lean 4.19.0 verifies three elementary bookkeeping lemmas without sorryAx. The general entropy, volume and regularization arguments are written proofs. The script checks 240 finite window configurations, 16 window examples with numerical entropy comparisons, and a thin-cell comparison (100 points vs. 625 for an admissible symmetric window on that input; this is not a universal ratio).
