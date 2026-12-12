# Erdős Bounty Problems

A research project on Erdős problems that carry cash prizes. We look for ways to restate a hard problem so that a proof or counterexample becomes easier to find, then check that the new statement still answers the original question.

This project adapts the proof methodology developed in [Topology Open Problems](https://github.com/luiscnoguera/Topology-Open-Problems). It is an independent research repository, not an official register of prizes or solutions.

## Results index

- [Open research and partial results](research/README.md), starting with [the Erdős #142 proof tree and research ledger](research/142/README.md#dependency-tree).
- [Complete solutions from this project](solved/README.md).
- [Resolutions from the literature](literature/README.md).

## Method

1. **Fix the original question.** Record the problem number, exact hypotheses and quantifiers, source, and known results. Check the literature, including preprints, before starting. Record the stated prize and the date it was checked; a listed prize is not a claim of eligibility or payment.
2. **Find the obstruction.** Start with small cases, boundary cases, and failed arguments. Ask which part of the original formulation makes the problem hard.
3. **Reformulate, abstract, or redefine.** A reformulation changes how the same question is expressed. An abstraction keeps only the structure needed by the argument. A redefinition changes a notion or invariant to make its role precise; list any assumptions it adds or removes. For each proposal, write down what it preserves and what it forgets.
4. **Prove the bridge back.** Show how a proof or counterexample in the new formulation yields one in the original problem. Prove both directions before calling a reformulation equivalent. When only one direction holds, label it as a necessary or sufficient condition.
5. **Test what was lost.** Look for two objects that look identical after abstraction but behave differently in the original problem. If such a pair exists, identify the missing information, repair the abstraction, or use the pair as an obstruction. Computation helps find these cases; finite tests do not prove the general statement.
6. **Verify the proof at its actual scope.** Write a self-contained proof or counterexample. Where useful, formalize the key lemmas in Lean and state exactly what was checked. Keep machine-checked statements separate from written arguments and from independent mathematical review.

## What each problem record should contain

- Original statement, source, literature status, and dated prize information.
- Proposed reformulation and the precise argument that connects it to the original.
- Proofs, counterexamples, and failed routes worth recording.
- Current status: **Open**, **Partial**, **Resolved in the literature**, or **Complete project proof**. Independent review and formal verification are tracked separately.

A special case remains **Partial** unless it settles the full original statement. No prize is claimed here merely because a result is complete, formalized, or published in this repository.
