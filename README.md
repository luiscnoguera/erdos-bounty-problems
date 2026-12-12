# Erdős Bounty Problems

A research project on Erdős problems that carry cash prizes. We look for ways to restate a hard problem so that a proof or counterexample becomes easier to find, then check that the new statement still answers the original question.

This project adapts the proof methodology developed in [Topology Open Problems](https://github.com/luiscnoguera/Topology-Open-Problems). It is an independent research repository, not an official register of prizes or solutions.

## Results index

- [Open research and partial results](research/README.md), starting with [the Erdős #142 proof tree and research ledger](research/142/README.md#dependency-tree).
- [Complete solutions from this project](solved/README.md).
- [Resolutions from the literature](literature/README.md).

## Method

**Difficult problem → decompose → reformulate → prove → reassemble.**

1. **Start with the difficult problem.** Pin down the original statement, hypotheses, quantifiers, and what counts as a solution. Check the literature, including preprints. Record the source and, when relevant, the stated prize and the date it was checked.
2. **Decompose it.** Build a dependency tree: the original goal at the root, the lemmas and constructions below it. Give each unresolved node a concrete target and state what other nodes need from it. When a node is still too hard, decompose it again.
3. **Reformulate each piece.** Try several representations of the same obstacle. Record what each preserves, what it forgets, and whether the bridge is an equivalence, a necessary condition, or a sufficient one. Use small examples and counterexamples to test where the bridge fails.
4. **Prove the pieces.** Prove each result under its exact assumptions. Record failed routes as narrowly as possible. Use computation to test examples and Lean to verify identified statements; keep finite evidence and formalized kernels separate from full proofs.
5. **Reassemble the original claim.** Compose the proved pieces in dependency order and check that each output supplies the next piece’s hypotheses, including compatibility when several choices must be made together. Translate the combined proof or counterexample back to the original statement. If the pieces do not yet fit, add the missing bridge to the tree and repeat. A result remains **Partial** until the reassembled argument covers the original claim.

### Reusing a proof from another problem

- **Extract the working mechanism.** Start with the actual proof: which witness, invariant, or accounting identity made it work, and under which hypotheses?
- **Translate and stress-test it.** Specify the objects and maps in the new problem. Look for two inputs the new summary identifies but the desired conclusion distinguishes. If the transfer loses information, add a recovery rule or state the limitation.
- **Reassemble only proved bridges.** Keep proved transfers and exact obstructions in the dependency tree. Keep unsuccessful or conditional exploratory routes in a separate ledger, linked to the first missing step.

The [topology audit and worked transfers for #142](research/142/TopologyTransfers.md) apply this checklist.

## What each problem record should contain

- Original statement, source, literature status, and dated prize information.
- A live dependency tree, the reformulations at each node, and the argument that reassembles them into the original claim.
- Proofs, counterexamples, and failed routes worth recording.
- Current status: **Open**, **Partial**, **Resolved in the literature**, or **Complete project proof**. Independent review and formal verification are tracked separately.

A special case remains **Partial** unless it settles the full original statement. No prize is claimed here merely because a result is complete, formalized, or published in this repository.
