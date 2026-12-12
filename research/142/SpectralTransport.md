# Erdős #142 · U4 · Which frequencies can we afford to discard?

**Partial, k=3.** A signed projection on cross midpoints is sufficient for joint selection. It need not survive a valid selection. Even the earlier reduced test can fail at every frequency of an admissible descendant. This leaves open the existence of a suitably chosen path.

## 1. Fixed interface and candidate definitions

Baseline [EndpointGuard §§2–5](https://github.com/luiscnoguera/erdos-bounty-problems/blob/dff497f29e4a19d95491bcc20e630f905894d46a/research/142/EndpointGuard.md), commit `dff497f29e4a19d95491bcc20e630f905894d46a`, file blob `be212751e4bd027b81f9d493e2d132377ce377c3`.

Use an odd cyclic group of order N, convex carrier K in fixed phase lifts, nonempty 3-AP-free A⊆K, M=|K|, a=|A|, α=a/M, P and Q uniform on K and A. A signature records the parities of the least nonnegative phase residues. Fix an integer H≥2 for the whole path. A class must carry ≥1/H of Q. Stop if a≤H.

The common family is all nonzero r modulo N, each with all prefixes and suffixes in y(x)=(rx mod N)/N. Append r to the old coordinates unless already present. At each r allow all cores C of L prospective labels with 1≤L<H, taking occupied labels if possible. Empty labels cannot improve a minimum since deleting one increases τ=1−L/H. Write R for Q restricted outside C, without rescaling. At threshold t the two sides I are [0,t) and [t,1) pulled back to K. Write p=P(I), q=Q(I), l(I) for the number of prospective labels on A∩I. The precise tests are

    V_r = ∫₀¹ |Q([0,t))−P([0,t))| dt,
    E*_{r,C} = ∫₀¹ Σ_{I:l(I)>H} (R(I)/τ−p)₊ dt,
    θ = α/(3H),     v = θ/(2π),     V_r ≥ v,     E*_{r,C} ≤ V_r/2.

These are frequency and core tests before the side is chosen. They cost no choice of a second child.

| Candidate | Measures | Forgets | Consequence or obstruction |
|---|---|---|---|
| Positive surplus law | Weight sides by (q−p)₊ dt | Which labels survive | Its mass is V. Maximizing the weight fails in EndpointGuard's Z/9 example. |
| Collision fraction | Σ_i Q(i∩I)²/q² on nonempty sides | Largest atom at fixed second moment | ≥1/H suffices by the maximum bound. The vector (1/2,1/4,1/4) passes H=2 but scores only 3/8. |
| Oriented rank transport | How far outside-core mass must move past active thresholds | The sign of the Fourier term | Recovers E* exactly and admits upper bounds by unsorted assignments, §2. |
| Signed discarded projection | The part of the missing midpoint mass explained by expensive frequencies | Distribution within the kept spectrum | Forces enough discrepancy on that very complement, §3. |
| Future size reserve | log(a/H) minus the remaining reciprocal-density allowance times a per-step loss, §4 | Splitting geometry | A stopping certificate if transitions exist. The blocked descendant in §5 shows why a size account alone is insufficient. |

## 2. Exact residual cost from two lists of ranks

Fix r,C. Work in integer sites yN. In the forward order let h be the (H+1)-st smallest first occurrence of a distinct prospective label on A, counting ties. Put h=N if absent. Construct two sorted lists, demand from R/τ and supply from P, by clearing denominators with one common integer W. Thus x outside C in A contributes W/(aτ) units and x in K contributes W/M supply units. Pad the shorter list on the right at dummy site N. If d_i,p_i are matched sites in increasing rank order, put

    T_forward = Σ_i (p_i − max(d_i,h))₊ /(NW).

Repeat the entire construction in the reflected order yN ↦ N−1−yN, keeping the same labels and core but using dummy site N−1 and h=N−1 if absent. Call the result T_reverse. Then

    T_forward + T_reverse = E*_{r,C}.

**Proof.** On the threshold cell corresponding to the prefix of sites <j, 1≤j≤N, the mask is active exactly if j>h. The ranks of demand and supply below j are initial segments. Hence exactly (#demand below j − #supply below j)₊ ranks have d_i<j≤p_i. Dummy units do not enter either prefix. Summing these crossings over j>h gives the forward formula. Reflection accounts for the suffix of sites ≥j via the prefix of length N−j. The reflected lengths are 0 through N−1, which explains the different dummy sites. In particular the forward full prefix at j=N can cost (R(K)/τ−1)₊ when more than H labels occur. This endpoint matters even though the full prefix contributes zero to V.

In either order any other matching pays at least this much, since net excess below a threshold is at most the number of forward crossings. Thus a cheap assignment is sufficient and sorted assignment is exact. The two assignments need not coincide. This converts the residual part into a test on label first occurrences and rank displacements, independent of which cut gains.

## 3. Signed projection theorem

For each r let T_r be the minimum two-order cost over cores. Before choosing a side, discard

    F = {r≠0 : T_r > v/2}.

An enlarged discarded set is allowed if using upper bounds for T_r. Let a>H and split a class of size ≥a/H into nonempty balanced parts B,D with sizes b,d. By [LongBlocks §2](LongBlocks.md), each cross midpoint is in K, since equal parity in each phase makes the averaged residue an integer in the same convex lift. Disjointness and AP avoidance put every such midpoint outside A.

Write χ_r(x)=exp(2πirx/N), h=1_A−α1_K, and h_F for its normalized Fourier projection onto F. Define the signed loss and available amplitude by

    L_F = − Re Σ_{x∈B,z∈D} h_F((x+z)/2) / (a√(bd)),
    s = √(bd)/M.

This statistic permits cancellation on the actual midpoint set. No absolute value is taken before averaging. In particular F need not be small or symmetric.

**Theorem.** For every such state and split, if

    L_F < s − θ,                                                   (S)

then some retained frequency satisfies V_r≥v and some core at it satisfies E*≤V_r/2. More precisely the mass of frequencies satisfying both, in the subprobability below, is at least (s−L_F−θ)/(2−θ). Without (S) the mass satisfying just V_r≥v in the original family is at least (s−θ)/(2−θ)>0.

**Proof.** With hats normalized by 1/N and negative phase, put

    δ_r = |E_Q χ_r − E_P χ_r|,
    μ_r = |Σ_{x∈B} χ_{r/2}(x)| |Σ_{z∈D} χ_{r/2}(z)| / (N√(bd)).

Division by two is modular. Summing over nonzero r gives Σμ≤1 by Parseval and Cauchy–Schwarz. The contribution of frequency r to the signed loss is

    Re [(E_P χ_{−r}−E_Q χ_{−r}) Σ_B χ_{r/2} Σ_D χ_{r/2}] / (N√(bd)),

at most μ_r δ_r. The sum over all nonzero r is s exactly since h vanishes in mean and equals −α at every cross midpoint. Thus the complement of F carries Σ μδ≥s−L_F. On any subfamily of total weight at most one with weighted signal ≥u, the weight w at δ≥θ satisfies u≤θ+(2−θ)w since δ≤2. Apply this first to the whole spectrum with u=s and then to the complement with u=s−L_F. For a balanced split of k≥2 points, √(bd)≥k/√5 (square both sides using bd≥(k²−1)/4 for k≥3 and check k=2), so s>θ.

Integrating the derivative of the exponential against the signed prefix function gives δ_r≤2πV_r. Every retained r with δ_r≥θ therefore satisfies V_r≥v and admits E*=T_r≤v/2≤V_r/2. This is a weighted intersection estimate on one family. It does not infer an intersection from two positive averages. Equivalently, failure of joint selection forces L_F≥s−θ for **every** eligible split.

**Child recovery.** At a threshold the two discrepancies are opposite. Their positive parts integrate to V_r. A positive side with no label reaching q/H has more than H occupied labels and outside-core mass >τq, so its surplus is charged to E*. At most one side per threshold contributes. Some surviving side therefore has

    q−p ≥ V_r/2 ≥ α/(12πH),   q/p ≥ 1+α/(12πH),   p ≥ αq.

The last inequality follows from A⊆K. Use this same side, with a label of relative mass ≥1/H. It is a convex restriction in the old lifts and at most one new phase. Its midpoints satisfy the same parity rule. There is no bound on accumulated rank or majorant complexity here. The transport identity is bidirectional. Condition (S) only implies the residual criterion, as §5 shows.

## 4. Conditional reassembly

Write J=12πH. Suppose at each nonterminal state along the selection one can supply a split satisfying (S). Initially an interval [1,n] with N=2n+1 and coordinate 1 has at most two signatures, so the class condition holds. The larger modulus prevents wrap in x+z−2y. Initial (S) is a separate hypothesis.

Each step gives 1/α−1/α'≥1/(J+α)≥1/(J+1) and q≥α₀/J. With g=log(α'/α), the log-size cost is c=g+log(1/q)≤g+log(J/α₀). In the [RunningBudget §3](RunningBudget.md) notation choose any positive price λ. Then g−λc≥(1−λ)g−λlog(J/α₀), and the gains telescope only once. Equivalently

    log(a/H) − (J+1) log(J/α₀)/α

is nondecreasing, by the bounds on q and the reciprocal drop. There are at most (J+1)/α₀ steps until a≤H. The terminal reserve is nonpositive, hence

    log n ≤ log(H/α₀) + (J+1) log(J/α₀)/α₀.

Uniform fixed H would give only the conditional upper bound α₀=O_H(log log n/log n), by monotonicity and substitution. This is no improvement of the general bound, order of magnitude, or asymptotic equivalent for r₃(n). No transfer to higher k is asserted.

## 5. Examples, obstruction and next dependency

All examples have H=2, initial coordinate 1, N=2n+1, and ordinary AP avoidance by checking distinct pairs. In each table V and the minimum E* are given in units 1/(NaM) of the state before the cut. The supplied [exact verifier](verify_spectral_transport.py) includes all frequencies, all singleton cores, both orders and the full prefix.

**Two consecutive applications.** Start with n=10 and A={1,2,4,8,10}. Use these choices in sequence.

| B and D | L_F enclosure | s−θ | r, side in integer phase sites | V, min E* in units | retained K and A |
|---|---|---|---|---|---|
| {2,4}, {8,10} | (0.0957,0.0959) | 7/60 | 5, ≥6 | 85, 0 | {2,3,4,6,7,8,10}, {2,4,8,10} |
| {2}, {4,10} | (0.1046,0.1048) | √2/7−2/21 | 1, <3 | 22, 0 | {2}, {2} |

The discarded sets have 14 and 12 frequencies respectively out of 20. For instance the first split loses the odd point while the prospective bit separates 8 from the other even points. The next split uses three points of one refined class. These are nonvacuous tests even with many expensive frequencies.

**(S) is not inherited.** For n=8, A={1,5,7,8}, B={1}, D={5,7}, one has 0.0635<L_F<0.0637<√2/8−1/12. At r=1 the pair is (32,0). Keeping sites ≥4 gives K'=[4,8], A'={5,7,8}, with surplus 3/4−5/8=1/8 above V/2. The only eligible class is {5,7}. Its unique balanced split up to exchange has 0.1321<L_F<0.1324 while s−θ=0.1. The old axis still has two labels and therefore E*=0. Its prefix of length 6 contains 5 in the child and has discrepancy 1/3−2/5, and length 5 has discrepancy −1/5. Length 7 contributes another 4/15 in absolute discrepancy. Thus V≥(1/15+1/5+4/15)/17>α'/(12π). Thus the old test can hold when (S) fails.

**Even the reduced test is not hereditary.** Start instead with n=8, A={1,3,6,7}. At r=8 the core (1,1) gives (64,24) in parent units 1/544. The prefix of length 15 keeps K'={1,3,5,6,7,8} and all four points of A. Its surplus 1/4 exceeds V/2 and the class {3,7} carries half. For the child, in units 1/408, the pairs (V,min E*) for r=1 through 8 are

    (18,12), (36,24), (54,192), (24,156), (36,24), (74,192), (44,144), (16,12).

Frequencies 9 through 16 give the reverse list. Each has 2 min E*>V. These finite values also follow directly by summing the two positive parts for each j=1,...,17 with q scaled to M|A∩I|, p to a|I| and R/τ to twice M times the outside-core count on that side whenever more than two labels occur. Thus the universal descendant question in EndpointGuard §5 has a negative answer for H=2. This does not rule out another path from that root.

**Subsequent U4 result.** [BranchReserve](BranchReserve.md) proves a direct terminal escape without (S), verifies that (S) can fail at an interval root in Z/9, and recovers the blocked Z/17 descendant above by a terminal cut or a certified nonterminal child. A hereditary rank-gap and block-heavy certificate closes an old-axis branch. A joint positive-surplus ledger charges loss of heavy labels and loss of continuation separately, and yields one viable child under an explicit charge inequality. Neither universal initialization of the new certificate nor the joint charge bound has been forced; the large gap example in the new note refutes universal initialization. The pending paragraph below is retained as the earlier, sufficient spectral route, not a necessary condition.

**Pending.** Force a viable path. A specific next sufficient lemma is to find a fixed H and a class of interval states containing all nonterminal roots of interest where (S) holds and where the surplus integral on retained frequencies can pay for unsafe children. Precisely, at one retained r with δ_r≥θ, require the integral of positive surplus on label-good, nonterminal sides leaving the class to be ≤V_r/2−E* for a passing core. Then at least V_r/2 remains inside or terminal, so the same proof iterates. Merely keeping a heavy label fails to imply this closure.

## Verification and scope

For the concrete version of the pending lemma take the class defined by existence of a balanced split passing (S), using the minimal F. Its initialization and the unsafe-side bound are both open. One may first test the bound on this class without claiming necessity for any successful path.

Run `python3 research/142/verify_spectral_transport.py`. The rank and threshold evaluations agree in the examples and 1,966 additional cases. The Fourier enclosures use the displayed real-part formula summed over cross midpoints. Angles are reduced to [−π,π], replacing π by 3.1415926 changes the cosine by less than 10⁻⁷. The Taylor polynomial through degree 23 has remainder below 10⁻⁸. Truncation to integer units of 10⁻⁷ therefore costs less than three units total per cosine. Rational comparisons after squaring certify the positive enclosures. The same script checks the selected frequencies against δ² using the squared difference of characteristic functions.

[Lean file](SpectralTransport.lean) passed Lean 4.28.0-pre (WASM 38f3c0c, `-j1 -DwarningAsError=true`). Theorem `crossing` identifies the excess ranks at one threshold. The private `account` and `common_row` prove the integer finite selection step with a strict margin. For its application one can round down μδ and round up μθ in common units on each row. A strictly positive gap on the complement survives for sufficiently fine units since each row loses at most two units. The real rounding argument, transport sum, Fourier identities, signed estimate and iteration are written proofs.

The line comparison is [Vallender (1974)](https://epubs.siam.org/doi/10.1137/1118101) on Wasserstein distance for probability laws. Here two oriented costs have unequal masses and different activation thresholds. [Croot–Sisask §2 and §3](https://arxiv.org/pdf/0801.2577) use normalized Fourier counting and a spectral cutoff. Here the cutoff is determined by prospective-label transport and the discarded projection is evaluated on cross midpoints. No priority claim is made.
