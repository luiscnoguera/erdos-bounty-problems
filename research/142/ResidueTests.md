# Erdős #142: randomized residue certificates and a fixed-precision obstruction

**Status: partial.** The [moment note](SpectralTelescope.md) recovers exact progression counts from logarithmically many exact moments. Here we separate detection from counting. A single bit, queried on randomly restricted sets, can detect progressions with uniform probability; finite-field weighting gives another certificate that uses only characteristic-two arithmetic. But no fixed modulus on the original *unlabelled* histogram suffices, even with all moment orders. This does not determine the extremal asymptotic.

## 1. One bit after a random restriction

Fix an integer interval and A inside it. For B⊆A let U_k(B) count increasing nontrivial k-term arithmetic progressions. Choose B by keeping each point of A independently with probability 1/2. The parity of U_k(B) is the evaluation of

    P(X)=sum_{increasing k-AP E in A} product_{x∈E} X_x

over F_2. Distinct increasing interval progressions have distinct vertex sets; hence the polynomial is nonzero if A has a progression. A nonzero multilinear polynomial of degree d over F_2 has a uniformly random Boolean evaluation equal to 1 with probability ≥2^(-d). For a short proof, if d>0 pick a variable in a degree-d monomial and write P=X_x Q+R. Then Q has degree d−1 and is nonzero. Whenever Q=1, the two settings of X_x give opposite outputs, so induction proves the bound. The degree-zero base is constant 1. This is the standard minimum-weight argument of binary Reed–Muller codes, applied to interval progressions.

Consequently a single parity query on B gives a one-sided certificate with probability at least 2^(-k) if A has a progression and never gives a false positive. Repeating independently t times gives failure probability ≤(1−2^(-k))^t. For k=3, 35 repetitions already give <1% failure. The 1/8 lower bound is sharp because a set containing exactly one triple attains it. This is stronger than testing one aggregate residue of A, which can vanish at any fixed precision.

For three terms, let c_s=[z^s]F_B(z)^2, where F_B(z)=sum_{x∈B}z^x after translating into nonnegative integers. For y∈B, c_(2y) consists of its one diagonal pair and twice the number of increasing triples with center y. Hence the answer bit is

    U_3(B) mod 2 = sum_{y∈B} ((c_(2y)−1)/2) mod 2.

It suffices to multiply polynomials modulo 4 and read the second binary bit at the marked centers (c_(2y) is odd). Equivalently, the signed factorial identity shows U_3(B) mod 2 = S_3(B) mod 2. For odd lengths the same argument with the centered profile of the moment note gives U_k(B) mod 2 from M_s(y) modulo 4 on B. No full integer moments or full counts are needed. Ordinary exact convolution already computes the entire three-term count from labelled input; this certificate is not asserted to be asymptotically faster than established counting methods.

There is also a deterministic identity using parity on interval restrictions. For i<j, take the difference of counts on [i,j], subtract counts on [i+1,j] and [i,j−1], and add the count on [i+1,j−1], always intersecting with A. Only progressions with both extreme endpoints i,j survive. In three terms this is either zero or one because the center is forced. Reducing modulo 2 preserves this endpoint test, at the cost of using all endpoint pairs if sought blindly.

## 2. Two-field-element test without division by two

For a second route use the bivariate polynomial over F_2

    Q_A(U,V)=sum_{x<z in A, x+z even, (x+z)/2∈A} U^x V^z.

Use A⊂[0,N−1]. The distinct endpoints make every monomial unique. Thus Q_A is identically zero exactly for progression-free A, and its total degree is at most 2N−2. At independent u,v uniform in a finite field of size q=2^b>2N, a nonzero polynomial evaluates to zero with probability ≤(2N−2)/q by the [Schwartz–Zippel bound](https://pages.cs.wisc.edu/~cs787-1/Schwartz1980.pdf). A nonzero answer is a one-sided certificate. Choosing q proportional to N/ε achieves error ≤ε with two field elements of O(log(N/ε)) bits rather than one random bit per element of A.

Compute the value without enumerating endpoint pairs or lifting to characteristic four. Split [0,N−1] into a balanced binary tree of contiguous intervals down to singletons. At each node let L,R be its left and right halves and convolve the polynomials sum_{x∈A∩L}u^x z^x and sum_{z'∈A∩R}v^z' z^z'. Sum the coefficients of their product at even positions 2y for y∈A. A pair of distinct endpoints is counted at exactly its first separating split (its lowest common ancestor), with left endpoint in L and right endpoint in R. This proves equality with Q_A(u,v). In implementation use local exponents relative to the interval's lower endpoint, shifting coefficient queries accordingly. At each depth the spans are disjoint and the sum of convolution sizes is O(N). If M(n) denotes a polynomial multiplication cost over the chosen field with M(n)/n nondecreasing, the bound is O(M(N) log N) field operations. This is an alternative algebraic detector, not a new extremal bound.

## 3. Why fixed precision of all unlabelled moments fails

Here the input really is only the unlabelled midpoint histogram. There is a strong impossibility even if **every** order of raw and factorial moment is supplied modulo a fixed precision 2^r. For r≥1 consider the base-23 digit sets in G=Z/23^(r+1). Use first digit either A_0={0,1,3} or B_0={0,1,2}; use D={0,1,4,10} in each of the r remaining digit positions. Each ordered pair-sum digit is at most 20, below 23, so the entire pair-sum multiplicity function factors coordinatewise. The midpoint map is a permutation of the residue classes since 23 is odd.

All unordered sums in D, including diagonal sums, are distinct. The positive buckets of its ordered-pair multiplicity histogram therefore contain 4 labels of multiplicity 1 and 6 labels of multiplicity 2. Both bucket sizes are even. Multiplying by one digit factor D multiplies the histogram of positive bucket sizes by multiplicative convolution: H_new(j)=sum_(ab=j)H_old(a)H_D(b), j≥1. Its positive bucket sizes thus all become even, and the r spectator digits make them individually divisible by 2^r, for either choice of first digit. The zero bucket has the same residue too, since both groups have exactly 23^(r+1) labels. Hence the two inputs have
- identical size 3·4^r and identical ambient size;
- the same value of **every** histogram bucket modulo 2^r;
- the same value of **every** raw or factorial moment modulo 2^r, by summing against integer functions of the bucket index.

Yet A_0×D^r is cyclically 3-AP-free and B_0×D^r has exactly 2·4^r directed nontrivial progressions. Indeed each congruence x+z−2y=0 separates digitwise because the defect is in [−20,20], strictly inside (−23,23). A_0 and D allow only diagonal progressions, whereas B_0 has one increasing triple and its reverse. The obstruction also works for any fixed integer modulus m by using a Sidon spectator of cardinality 2m (e.g. powers of three with a correspondingly larger odd radix): its two positive histogram bucket sizes, 2m and binom(2m,2), are multiples of m. In both cases, side information identifying positions or allowing new restrictions is what breaks the obstruction.

## 4. A simpler pointwise precision failure

Even when labeled centers are available, at the original A a global test that only asks whether M(y)≡1 mod 2^r on y∈A is not enough. Let A={0}∪{±4^j:1≤j≤2^(r−1)} in an integer interval. The only increasing triples are (−4^j,0,4^j): in x+z−2y=0 a nonzero coefficient of the largest power has magnitude ≥1, and the smaller-power terms have magnitude at most 4 times the next largest power; more directly, successive division by four forces each power coefficient to vanish unless it is ±4. For distinct x,y,z, a coefficient of magnitude 4 cannot occur, since each signed power occurs at most twice at a given magnitude, with distinct signs, and its weighted coefficient has magnitude at most 3. Thus coefficients vanish at each power, forcing the opposite endpoints and zero center. Consequently M(y)=1 on all other centers in A, but M(0)=1+2^r≡1 mod 2^r. The claimed pointwise test would incorrectly accept.

The new distinction is test access: low precision can detect a progression when allowed to restrict or reweight, but even the full list of fixed-precision unlabelled summaries of just the original input cannot do so. Turning such active tests into an asymptotic extremal theorem remains open in this project.

Reproduce with Lean 4.19.0 and Python 3:

    lean -DwarningAsError=true research/142/ResidueTests.lean
    python3 research/142/verify_residue_tests.py

The three Lean kernels verify the second-bit, modular-arithmetic and no-carry steps; no dependency on sorryAx. The randomized bounds and full histogram obstruction are written proofs. The script checks all 19,683 subset-mask cases on a nine-point interval, 32,768 finite-field evaluations, four complete modular histogram collisions, and five pointwise collisions.
