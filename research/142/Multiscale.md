# Erdős #142: multiscale barriers and exact automaton certificates

**Status: partial, k=3.** These results build on [the incidence case study](README.md) and [the thirteen reformulations](Reformulations.md). They diagnose what several finite abstractions can and cannot certify. They do not improve the known general asymptotic bounds.

## 1. Sparse tests cannot certify arbitrarily small densities for free

For a nonempty finite set S of positive steps, let rho(S) be the limiting maximal density when only those steps are forbidden. The same finite-window compression and maximum-cycle proof applies with the largest member of S as memory bound.

**Alteration bound.** If |S|=m, then rho(S)≥2/(3 sqrt(3m)). In an N-point interval keep every point independently with probability p. There are at most mN candidate three-term progressions with steps in S, so the expected number of retained points minus contained progressions is at least N(p−mp³). In each outcome delete one point from each contained progression, which costs at most their number and creates no new progressions. Some outcome has at least the expected lower bound. Take p=1/sqrt(3m) and the limit. In particular, an approach giving an upper bound delta by retaining only m literal steps must have m≥4/(27 delta²). Polylogarithmically many steps alone cannot establish a stretched-exponentially small upper bound in a growing scale. This does not rule out genuinely aggregated constraints enforcing many steps at once. The probabilistic argument is a standard alteration; only an associated integer budget is formalized in Lean.

**Residue obstruction.** If S contains no multiple of q≥2, one residue class modulo q survives, giving rho(S)≥1/q. This immediately defeats any attempt to certify small density with tests that omit an entire modular scale.

**Ternary scales.** If every selected step has the same ternary valuation j, forbid the digit 2 in position j of the retained set. A selected step adds a number congruent to ±1 to that ternary digit, so its three consecutive values exhaust the residues modulo 3. The witness has density 2/3. Conversely, one forbidden step d forces at least one deletion in every successive disjoint block of three along each residue class modulo d, giving at most 2/3 asymptotically. Thus rho(S)=2/3 in the single-valuation case. In particular, testing any nonempty family of powers of two gives exactly 2/3, even if the family spans many scales. For s different ternary valuations the same digit construction gives the simultaneous periodic lower bound (2/3)^s. This last bound need not be sharp. Lean checks the digit and residue arithmetic, including that powers of two never hit valuation ≥1.

## 2. Exact minimization and an optimal-period plateau

**Bounded continuation test.** Two states of the compressed short-step automaton have the same admissible language exactly when they agree through length 2D. After 2D successfully appended bits all original suffix bits have been replaced; in particular the last D occupied and next D forbidden bits depend only on the new suffix. Thus any longer disagreement would already have been detected earlier. Compute equivalence by 2D rounds of signatures consisting of the successor classes for 0 and 1 (or rejection). The quotient preserves all finite accepted words from the initial state and therefore the maximal density. The generic cutoff proof is in Lean, and the numerical minimization is checked in Python.

**Plateau theorem.** If a nonzero optimal periodic witness at step bound D has period q with floor(q/2)≤D<q, it stays optimal through D=q−1. A step d between 1 and q−1 is equivalent modulo q to d or −d with positive absolute representative at most floor(q/2); reversing an occupied progression changes the sign but not its existence. Thus the same word remains admissible, and monotonicity supplies the upper bound. The reversal lemma is in Lean.

At D=13 a period-19 word of weight 6 already attains the maximum. Thus rho_D=6/19 throughout D=13,...,18. Independent compressed-state certificates were also run for D=16, 17, and 18. For those two values the continuation quotient reduces 123,770→114,252 and 237,598→220,832 states. This is an exact reduction but not a proof of polynomial state growth. At D=19 the density drops to 8/27, independently certified using a period-27 word and a potential on 792,484 compressed states. The plateau theorem with q=27 then gives rho_D=8/27 for D=19,...,26, without building the seven larger automata. Conversely, at D=12 the reduced optimal fraction 56/177 forces every optimal period to be a multiple of 177. Searching periods only up to 2D+1 would miss this optimum.

**Critical transitions.** In an integer potential certificate, sigma=h(v)−h(u)−qb+p≥0 for a transition with bit b. If a word of length N has density at least p/q−epsilon, then at most q epsilon N+osc(h) of its transitions have positive slack, by telescoping and integrality. In particular an optimal periodic orbit uses tight edges only, and any closed walk of tight edges is optimal. This can guide which states deserve a scale-aware description. The summed inequality was compiled in Lean.

**Exact test for one more step.** Given an optimal certificate at D, run the synchronized product of the D and D+1 automata (or use raw suffixes with truncation). Mark a transition tight if its D-projection is tight. The D+1 density equals the D density iff this tight subgraph has a reachable directed cycle. One direction repeats the cycle after an admissible prefix. For the converse, if the longest tight path has L edges, every block of L+1 transitions has a non-tight edge. The integer-slack inequality then gives rho_(D+1)≤rho_D−1/[q(L+1)]. One must use the synchronized product or valid raw projection: the compressed forbidden mask alone need not record which step caused a prohibition. This criterion is written, not used to infer new numerical values here.

**Logarithmic transfer.** The gap of at most 3/2 in the earlier transfer becomes an additive error of at most log(3/2) between log(1/rho_D) and log((2D+1)/r3(2D+1)). Hence an asymptotic equivalent on this logarithmic scale would transfer without losing a multiplicative constant in that logarithm. This would still not automatically give an asymptotic equivalent for r3 itself.

## 3. Carry automata: exact rates and a fixed-memory obstruction

In a positional product, keep the set C⊆{−1,+1} of nonzero reachable carries. Each nonzero state already marks a nonconstant triple. Zero unmarked is always possible using equal digits. If a nonconstant triple reaches zero, it is fatal immediately: append equal digits at all later positions. For a nonempty ordinary progression-free alphabet D of radix M let E={x+z−2y : x,y,z in D}. Reject if −c belongs to E for any c in C. Otherwise the new live set is

    {e in {−1,+1} : M e − c belongs to E for some c in C ∪ {0}}.

Reflection of the alphabet changes the sign of every defect. So with all alphabets allowed, one may exactly merge the two singleton carry states for weighted optimization, leaving three states by cardinality. A quotient walk lifts from either sign by reflecting its next alphabet if necessary. In base 6 and base 14 the complete weighted transition matrices (zero means no edge) are

    M=6:  [[2,3,4], [2,2,3], [2,0,2]]
    M=14: [[4,5,8], [3,4,5], [3,3,4]].

With integer potentials h=(8,9,16) and h=(3,4,8), respectively, each edge of weight w satisfies w² h(source)≤L h(target) with L=8 and L=24. The path bound telescopes (formalized in Lean). The two-edge cycle from empty to both signs and back attains that rate, so the optimal growth rates per position are exactly sqrt(8) and sqrt(24) **within these positional product models**. Python exhaustively verifies the matrices and integer certificates. These rates are not record bounds for the full interval problem.

**A finite independent-digit library cannot reach the near-linear scale.** Suppose every radix is at most M and alphabets are chosen independently at each position. Any full alphabet of radix at least 3 already contains a progression. Two adjacent full binary alphabets contain the progression formed by digits encoding 0,1,2 with all other digits fixed. Thus in every pair of consecutive positions at least one alphabet loses a fraction at least 1/M. For t positions the density is at most (1−1/M)^floor(t/2). Since N≤M^t this gives a power saving with an exponent depending only on M. The adjacent-binary obstruction is in Lean.

**Even coupled digits need growing memory to reach Behrend scale.** Fix radix M and a deterministic finite automaton reading low digits first. For each n, assume the integers represented by its accepted length-n words are 3-AP-free. Trim to K states reachable from the start and able to reach acceptance. From every trimmed state some word exits the trim: if not, color all length-n digit blocks by their destination state. Finite van der Waerden supplies three numerical blocks in AP with the same color for sufficiently large n. Prefix the same low digits reaching the chosen state, and append the same high acceptance suffix from that common destination. This preserves the progression and gives a contradiction. A shortest exit word has length at most K (a repeated interior state would give a shorter exit), so every trimmed state admits at most M^K−1 surviving K-letter words. Therefore

    accepted_count(n) ≤ M^n (1−M^(−K))^floor(n/K).

In particular, fixed K forces a power saving rather than density exp(−O(sqrt(n))) at N=M^n. For fixed M, a family of such globally progression-free automata attaining that latter scale at length n needs K≥(1/2)log_M n−O(log log n). This applies even when digits are coupled. Lean proves the iteration of the block count, not the van der Waerden argument.

## 4. Verification and next targets

    lean -DwarningAsError=true research/142/Scales.lean
    python3 research/142/verify_scales.py

Twelve named Lean results were audited under Lean 4.19.0. All used no axioms or only propext and Quot.sound. The probabilistic, limit, cyclic-density and coloring arguments above are written proofs with the indicated formal kernels. No historical priority is claimed. For related restricted-step questions in finite fields see [*A note on arithmetic progressions with restricted differences*](https://www.its.caltech.edu/~dconlon/restrictedaps.pdf); the finite-integer step model here is different.

The next upper-bound target is an all-edge potential that reuses constraints across many scales, instead of selecting a sparse list of steps. The next lower-bound target is a family of coupled digit automata whose memory grows with the word length. The bounds above rule out keeping either abstraction too small, but do not yet show how to attain the general asymptotic formula.
