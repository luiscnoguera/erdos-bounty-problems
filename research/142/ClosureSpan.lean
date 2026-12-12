import Lean

namespace Erdos142.ClosureSpan

/-- Equal ordinary midpoints and smaller endpoint distance imply nesting.
This is the arithmetic reason a single nearest representation suffices
in the ordinary integer order; it does not apply across a modular seam. -/
theorem nearest_pair_nested (x z u v : Nat)
    (hx : x < z) (hu : u < v)
    (hm : x + z = u + v) (hd : z-x ≤ v-u) :
    u ≤ x ∧ z ≤ v := by omega

theorem nearest_pair_unique (x z u v : Nat)
    (hx : x < z) (hu : u < v)
    (hm : x + z = u + v) (hd : z-x = v-u) :
    x = u ∧ z = v := by omega

/-- An interval containing any representation contains the nearest one. -/
theorem interval_retains_nearest (x z u v lo hi : Nat)
    (hx : x < z) (hu : u < v)
    (hm : x + z = u + v) (hd : z-x ≤ v-u)
    (hl : lo ≤ u) (hh : v ≤ hi) :
    lo ≤ x ∧ z ≤ hi := by
  obtain ⟨h1,h2⟩ := nearest_pair_nested x z u v hx hu hm hd
  omega

/-- A boundary separates a representing pair only if it separates the
nearest pair in the required direction: every outer pair crosses a
boundary crossed by the inner pair. -/
theorem nearest_crossing_forces_outer (x z u v c : Nat)
    (hx : x < z) (hu : u < v)
    (hm : x + z = u + v) (hd : z-x ≤ v-u)
    (hl : x ≤ c) (hh : c < z) :
    u ≤ c ∧ c < v := by
  obtain ⟨h1,h2⟩ := nearest_pair_nested x z u v hx hu hm hd
  omega

private theorem sum_le_price (xs : List Nat) (P : Nat)
    (h : ∀ x ∈ xs, x ≤ P) :
    xs.sum ≤ xs.length * P := by
  induction xs with
  | nil => simp
  | cons x tail ih =>
    have hx : x ≤ P := h x (by simp)
    have ht : tail.sum ≤ tail.length * P :=
      ih (by intro y hy; exact h y (by simp [hy]))
    simp only [List.sum_cons, List.length_cons, Nat.succ_mul]
    omega

/-- Aggregate multiblock defect cannot pass its linear boundary price if
every single boundary fails. Each cross count is nonnegative, and the
actual defect is bounded by unused sites plus the sum of crossing counts.
All units can be scaled by a common rational denominator. -/
theorem no_multiblock_gain (unused price defect : Nat) (cross : List Nat)
    (hne : cross ≠ [])
    (hbound : defect ≤ unused + cross.sum)
    (hfail : ∀ c ∈ cross, unused + c ≤ price) :
    defect ≤ cross.length * price := by
  cases cross with
  | nil => exact False.elim (hne rfl)
  | cons c cs =>
    have hc := hfail c (by simp)
    have ht : cs.sum ≤ cs.length * price :=
      sum_le_price cs price (by
        intro x hx
        have h := hfail x (by simp [hx])
        omega)
    simp only [List.sum_cons] at hbound
    simp only [List.length_cons, Nat.succ_mul]
    omega

/-- Contrapositive: one actual boundary witnesses a passing two-block
aggregate whenever the multiblock defect exceeds its price. -/
theorem multiblock_forces_boundary (unused price defect : Nat)
    (cross : List Nat) (hne : cross ≠ [])
    (hbound : defect ≤ unused + cross.sum)
    (hgain : cross.length * price < defect) :
    ∃ c ∈ cross, price < unused + c := by
  by_cases h : ∃ c ∈ cross, price < unused + c
  · exact h
  · have hf : ∀ c ∈ cross, unused + c ≤ price := by
      intro c hc
      by_cases hh : unused+c ≤ price
      · exact hh
      · exact False.elim (h ⟨c,hc,by omega⟩)
    have hb := no_multiblock_gain unused price defect cross hne hbound hf
    omega

#print axioms nearest_pair_nested
#print axioms nearest_pair_unique
#print axioms interval_retains_nearest
#print axioms nearest_crossing_forces_outer
#print axioms no_multiblock_gain
#print axioms multiblock_forces_boundary

end Erdos142.ClosureSpan
