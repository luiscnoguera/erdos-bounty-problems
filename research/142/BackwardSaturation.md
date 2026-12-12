# Erdős #142 · U4 · Backward saturation with a fault budget

**Partial, k=3.** This adapts the [P56/P57 saturation and obstruction-witness tool](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/README.md#saturation-and-obstruction-witnesses) to the fixed median tree of [ClusteredEntry §3](ClusteredEntry.md#3-fault-tolerant-median-reserve). It removes two requirements on *unchosen* branches. It does not force inexpensive entry from an arbitrary root.

## Exact budgeted certificate

Use the same fixed old lifts, median thresholds, and fault test as ClusteredEntry. A state with at most H points of A is terminal. At a nonterminal state v, allow only median children w with nondecreasing density; discard nonterminal children without a heavy signature. A nonheavy nonterminal state is itself forbidden. Both sides can be allowed in an exact density tie. Write f(v)=1 for a fault and 0 otherwise.

On pairs (v,j), with j a nonnegative integer budget, initialize the saturated set with all terminal pairs. In each step add (v,j) if v is not forbidden, j>=f(v), and at least one allowed child (w,j-f(v)) is already present. Then (v,j) is in the saturation **if and only if** a density-nondecreasing, heavy-throughout median path from v reaches a terminal with at most j faults. Each adding step stores its child, recovering a single actual path. Conversely every path of length t is recovered within t predecessor steps, by induction.

Equivalently, compute d(v)=0 at leaves, infinity at forbidden states, and d(v)=f(v)+min_w d(w) otherwise, with the empty minimum infinity. This is a bottom-up calculation on the complete finite median tree; it does not require a successful path as input. The negative witness for a pair is recursive: a forbidden state, insufficient budget, or a list certifying failure for *every* allowed child with the residual budget. Unlike the topological application, this finite saturation needs no transfinite iteration. Unlike the old maximum fault depth, it ignores losing sides and does not require heavy signatures in unvisited subtrees.

## RunningBudget and the retained-mass refinement

On a recovered path every step retains an A-fraction q>=1/3. Nonfault steps decrease reciprocal density by at least 1/(36H+1), and fault steps never increase it, by the proof in ClusteredEntry. Thus, with starting density alpha and carrier size M,

    log M <= log(H/alpha) + ((36H+1)/alpha + d(root)) log 3.

We can instead weight each fault edge by log(1/q) and each productive edge by zero. Use the same backward recurrence with edge weights inside the minimum, obtaining a real toll W. Taking logarithms of the product of retained A-fractions on a minimizing path gives the sharper bound

    log M <= log(H/alpha) + ((36H+1)/alpha) log 3 + W.

Both bounds allow the heavy signature to change between visited nodes, with the old lifts kept fixed. W<=d(root) log 3 whenever a viable path exists. A sufficient root-scale result would be W=O_H(1/alpha); neither recurrence proves such an estimate.

**Subsequent U4 result.** [BalancedEscape](BalancedEscape.md) supplies a relative small-doubling reduction proving the finite-W bound with the published Bloom–Sisask theorem as input; it is not an independent Roth proof. It also gives a reachable heavy state with W=infinity and an internal balanced-gap extension of the saturation graph that rescues it. The latter preserves R with a density-independent A-retention bound. A new independent quantitative forcing argument remains open.

## Strict test cases

1. In Z/19 let K=[1,9], A={1,3,4,8,9}, H=2, and use old axes (1,5), the latter unrestricted on K. Distinct endpoints have no midpoint in A (the integer model has no wrap). The signatures in order are (1,1),(1,1),(0,1),(0,0),(1,1). The root is heavy. The two prescribed median thresholds coincide after 3. The prefix keeps q=2/5 and p=1/3, so its surplus is 1/15 and the branch terminates immediately without a fault. The other child has three distinct signatures on three points, so the full-tree heavy requirement fails. Backward saturation certifies the root with budget zero nevertheless.
2. With only axis 1 in Z/25 take K=[1,12], A={1,3,6,7,10}, H=2. All nodes are heavy and there is no 3-AP. The winning median prefix is [1,3], with q=2/5>p=1/4, terminal. Its sibling has three A-points, and its only prescribed median threshold gives q=p=1/3 on the prefix. Thus the worst fault depth is 1 but the backward budget is 0.

The transfer uses the exact step-versus-saturation and positive/negative witness pattern, not a topology theorem as a premise. The recursion is elementary dynamic programming. The contribution here is the admissibility and cost bookkeeping in the existing U4 model, and the strict separation from the all-branches certificate. No general upper bound or new Lean formalization is claimed.
