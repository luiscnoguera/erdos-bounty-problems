# Erdős #142: conserving, charging, and centering spectral witnesses

**Status: Partial, three-term case.** This note starts from [the entropy and cross-level budget](CrossLevel.md). It separates three different claims: conservation of spectral energy across a residue split, a conditional way to charge that energy, and explicit failures of an unconditional multiplicity bound.

## 1. Exact alias energy across dyadic residue levels

On Z/P use normalized Fourier coefficients. If P=q m and f_r(z)=f(r+qz) for 0≤r<q, then Fourier inversion gives

    hat f_r(xi) = sum_{a=0}^{q-1} hat f(xi+a m) exp(2 pi i (xi+a m)r/P).

Orthogonality in r gives

    (1/q) sum_r |hat f_r(xi)|² = sum_{a=0}^{q-1} |hat f(xi+a m)|².

If P and q are powers of two, every alias of a nonzero representative xi mod m has the same 2-adic valuation as xi. Summing over such xi proves exact conservation of the averaged energy in each surviving nonzero band until the band becomes the zero mode. It is an energy ledger, not a claim that seeing the same band again spends a new unit of energy. Lean verifies the residue arithmetic and the finite double-sum charging rule below; the use of complex orthogonality is written.

## 2. What a bounded-multiplicity theorem would buy

Take A⊂[0,N), N=2^n, density alpha, embed it at its original positions in Z/(2N), and inspect J=floor(n/2) rounds of low two-bit splits. This padding makes the Fourier group used for each E_0 witness in the prior note exactly the next child group: a normalized slice with original length L has ambient period 2L, and its grandchild modulus is L/2. At each balanced node choose one of the nonzero coefficients of magnitude at least alpha_r²/16 from the prior note, where alpha_r is the node's density in the original interval. Assign the witness to its root valuation band.

**Conditional theorem.** Suppose each band is used by those chosen witnesses at at most B different rounds (it may be used by many nodes within one round). Then

    alpha³ J (1−32 log(1/alpha)/J)_+^4 ≤ 512 B,

for J>0. Here is the accounting. At round j with q=4^j original classes, the selected child has weight 1/(4q). Thus selected energy is at least alpha/1024 times E_A[alpha_r³ 1_balanced], where E_A chooses a uniform point of A. The alias identity plus bounded multiplicity bounds the sum of these charges by B alpha/2 (the mean square of the indicator in the padded group is alpha/2). Let p_j be the A-weighted probability of balance. Hölder gives E_A[alpha_r³ 1_balanced]≥alpha³ p_j^4: use E_A[1/alpha_r]≤1/alpha. The entropy inequality in the prior note gives sum p_j≥J−32 log(1/alpha). Jensen now gives the displayed bound.

For instance, at density with log(1/alpha)≤J/64, the bound implies alpha³≤8192 B/J. This is a concrete transfer under a new hypothesis, **not a bound on the actual B**. Even B=O(1) would only give a power of log N here; substantially stronger work would be needed to improve the known asymptotic bounds. The elementary finite energy ledger with multiplicities is audited in Lean; the analytic proof is written.

## 3. One raw frequency can dominate for linearly many rounds

There is an exact low-density test with perfectly flat slice densities. Let K=2^t, Q=2^(t+1), P=2^(3t+4), and A={x+Qx²:0≤x<K}. All values lie in [0,P/8). A modular midpoint equation is first an ordinary one by support; reducing modulo Q forces x+z=2y, because the absolute defect is less than Q. Equality of squares then forces x=y=z. Both algebraic steps have Lean kernels.

For every j≤t every class modulo 2^j contains K/2^j members. The normalized slice has the same density alpha and support in the first eighth of its period. Consequently its first harmonic has modulus between cos(pi/8) alpha and alpha: rotate the support arc around its center and take real parts. The same lower bound holds for the global frequency 1. Alias Parseval therefore shows that this one global frequency accounts for at least cos²(pi/8)≈85.4% of the alias energy of the local frequency 1 **at every one of t+1 levels**, with no density imbalance between the slices.

The same obstruction exists at Behrend-scale density for raw spectra. By [Behrend's lower bound](https://pmc.ncbi.nlm.nih.gov/articles/instance/1078964/pdf/pnas01693-0039.pdf), [0,K) can be covered by exp(O(sqrt(t))) AP-free color classes: embed a large free set in Z/(2K) without wrap and repeatedly translate it to cover at least its density fraction of the uncovered points. Assign each point to the first covering translate. Choose distinct AP-free tags h_c in [0,D), with D=exp(O(sqrt(t))), e.g. base-three digits 0 or 1. Take A={x+2K h_colour(x):0≤x<K} and a power of two P in [16KD,32KD). Reduction modulo 2K shows any midpoint first lifts to one among the low x positions; the tags must then form an AP and hence are equal, forcing all x equal by the color construction. There is one point for every low x. The density is exp(−O(sqrt(log P))) or larger, the same atom supplies at least 85.4% as above, and the flat slices last t+1=log₂ P−O(sqrt(log P)) levels. This rules out a blanket bounded-multiplicity rule for reusing that raw witness. It does not rule out choosing different witnesses or exploiting phase cancellation.

## 4. Remove the padding baseline, then localize the remaining signal

A constant-density interval padded by zeros already has nonzero Fourier modes, so a raw signal need not see departures from uniform mass on the underlying interval. Here is a centered version of one mixed interface. On [0,4T), with T even, let B be the normalized residue-0 class in [0,T), C the normalized residue-2 points in [0,T/2), and O the normalized odd points in [T/2,T). Think of the latter two as restrictions to selected high-bit windows. Then w−c belongs to [0,T) for every w∈O and c∈C. Write beta=|B|/T and set h=1_B−beta 1_[0,T) on Z/(2T). The mixed AP-free interface says (B+C)∩O is empty. Consequently the centered triple count involving h,C,O is exactly −beta gamma eta, where gamma and eta are the densities of C and O on Z/(2T). Since h has mean zero, Fourier and Cauchy–Schwarz give

    max_{xi≠0} |hat h(xi)| ≥ beta sqrt(gamma eta).

This lower bound is not manufactured by a uniform interval envelope. For example, if each of the 16 joint low-two-bit/high-two-bit cells contains at least 1/32 of the node's mass, beta≥alpha/2 and gamma,eta≥alpha/8, giving at least alpha²/16. The geometric window calculation is in Lean. This joint high/low partition is not the pure residue filtration of §1, so their ledgers cannot simply be added without an additional argument.

For any h supported on [0,T), its coefficient after zero-padding to Z/(2T) obeys an exact interpolation formula in the native transform on Z/T:

    hat h_(2T)(xi) = (1/2) sum_k hat h_T(k) K_xi(k),
    K_xi(k) = (1/T) sum_{x<T} exp(2 pi i (k−xi/2)x/T).

The kernels have squared norm one by orthogonality. For odd xi, their squared mass outside circular distance R≥1 from xi/2 is at most 2/R, from the geometric-series kernel bound |K_xi(k)|≤1/(2 dist(k,xi/2)). Thus if |hat h_(2T)(xi)|≥s and R≥2||h||²_(L² normalized)/s², the native Fourier energy in the window of radius R is at least s²: bound the tail by Cauchy–Schwarz and use the full kernel norm for the near contribution. Even xi gives just one native frequency with the obvious factor 1/2. This localization is a way to keep genuine native energy instead of treating an odd padded frequency as a native mode.

**Centering does not guarantee freshness.** Take the base-four digit family A_t with digits 0 and 1. It has no three-term AP by digitwise no-carry and its residual copies are A_s at every low-digit level. For M=4^s, s≥2, its convex-hull interval has length L=(M+2)/3≤3M/8. At the primitive frequency 1, the transform divided by density has modulus at most 1/sqrt(2), from the most significant digit. The baseline uniform on the convex-hull interval, with the same mass, has normalized modulus at least 1−pi²(L²−1)/(6M²)≥49/64, by rotating to its center and using cos u≥1−u²/2. Thus the centered witness has modulus at least (3/64) alpha_s, since 1/sqrt(2)≤23/32. The same primitive band can recur across all nontrivial low-digit levels even after hull centering. This last family is sparse and does not prove a comparable centered obstruction at extremal density.

## 5. A separate exact identifiability result for the centered spectrum

For two m-point subsets A and B of an N-point interval, suppose their exact centered Fourier powers agree on a zero-padded cyclic group of length at least 2N−1. If g=gcd(m,N) and N>mg, then B is A or its reflection. To prove this, write c_d for the aperiodic pair count at lag d and s_d for the sum of the counts in the initial and final intervals of length N−d. The centered autocorrelation at lag d is c_d−(m/N)s_d+(N−d)(m/N)². The assumed equality gives N Δc_d=m Δs_d, and so N/g divides Δs_d. The two endpoint intervals are either disjoint or cover the whole interval, which gives |Δs_d|≤m. Thus every Δs_d and Δc_d vanishes. The pair counts give equality of P P* and Q Q*, with P,Q the indicator polynomials and star reversal in the N-point interval; the differences between successive s_d give P+P*=Q+Q*. Hence (P−Q)(P−Q*)=0 over the integers.

If instead identical cardinalities are also supplied on each full contiguous row of length B dividing N, then |Δs_d|≤B by cancelling full rows and using the two partial rows. Consequently N/g>min(m,B) suffices. This is exact finite recovery, not a high-density theorem. For a counterexample outside these conditions, A={0,1,6,7} and B={2,3,4,5} have identical high and low marginals on [0,8), and their centered indicators are negatives. Every centered Fourier magnitude therefore agrees, yet only A is progression-free. The finite data are certified in Lean. Python exhaustively checks small instances without the optional row information; the proof is written. It illustrates why removing the interval baseline changes the information in the spectrum instead of merely relabeling the uncentered homometric example.

## 6. Verification and next target

    lean -DwarningAsError=true research/142/Spectral.lean
    python3 research/142/verify_spectral.py

Ten named Lean kernels audited without sorryAx; the complex Fourier and asymptotic arguments above are written proofs. Python verifies finite progression witnesses by exact arithmetic and checks Fourier identities and numerical inequalities to explicit tolerance. No historical priority is claimed.

The next target is a charge to a genuinely new subspace or a signed, phase-sensitive energy increment, not merely to a dyadic valuation band. The exact alias and centering identities specify what such a claim must improve. No new unconditional asymptotic bound is obtained.
