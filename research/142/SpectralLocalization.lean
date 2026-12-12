import Lean

namespace Erdos142.SpectralLocalization

/-- The three sites of an internal edge in an injective rank order.
The modular midpoint and partner maps are transported to that order.
The partner identities encode uniqueness of the other endpoint. -/
structure Edge (A : Nat → Prop) (mid partner : Nat → Nat → Nat) where
  x : Nat
  m : Nat
  z : Nat
  ordered : x < z
  x_mem : A x
  z_mem : A z
  m_not : ¬ A m
  midpoint : m = mid x z
  partnerLeft : z = partner m x
  partnerRight : x = partner m z

namespace Edge

def lo {A : Nat → Prop} {mid partner : Nat → Nat → Nat}
    (e : Edge A mid partner) : Nat :=
  if e.m < e.x then e.m else e.x

def hi {A : Nat → Prop} {mid partner : Nat → Nat → Nat}
    (e : Edge A mid partner) : Nat :=
  if e.z < e.m then e.m else e.z

theorem lo_le_hi {A : Nat → Prop} {mid partner : Nat → Nat → Nat}
    (e : Edge A mid partner) : e.lo ≤ e.hi := by
  have h := e.ordered
  unfold lo hi
  split <;> split <;> omega

/-- Two internal edges with the same extreme ranks have the same three sites.
The proof uses the A/non-A distinction even when the midpoint wraps in the
chosen phase order. -/
theorem same_extremes {A : Nat → Prop} {mid partner : Nat → Nat → Nat}
    (e f : Edge A mid partner)
    (hl : e.lo = f.lo) (hh : e.hi = f.hi) :
    e.x = f.x ∧ e.m = f.m ∧ e.z = f.z := by
  have ex := e.ordered
  have fx := f.ordered
  unfold lo at hl
  unfold hi at hh
  by_cases el : e.m < e.x
  · have er : ¬ e.z < e.m := by omega
    simp only [if_pos el, if_neg er] at hl hh
    by_cases fl : f.m < f.x
    · have fr : ¬ f.z < f.m := by omega
      simp only [if_pos fl, if_neg fr] at hl hh
      have hx : e.x = f.x := by
        calc
          e.x = partner e.m e.z := e.partnerRight
          _ = partner f.m f.z := by rw [hl, hh]
          _ = f.x := f.partnerRight.symm
      exact ⟨hx, hl, hh⟩
    · simp only [if_neg fl] at hl
      exact False.elim (e.m_not (by rw [hl]; exact f.x_mem))
  · simp only [if_neg el] at hl
    by_cases fl : f.m < f.x
    · simp only [if_pos fl] at hl
      exact False.elim (f.m_not (by rw [← hl]; exact e.x_mem))
    · simp only [if_neg fl] at hl
      by_cases er : e.z < e.m
      · simp only [if_pos er] at hh
        by_cases fr : f.z < f.m
        · simp only [if_pos fr] at hh
          have hz : e.z = f.z := by
            calc
              e.z = partner e.m e.x := e.partnerLeft
              _ = partner f.m f.x := by rw [hh, hl]
              _ = f.z := f.partnerLeft.symm
          exact ⟨hl, hh, hz⟩
        · simp only [if_neg fr] at hh
          exact False.elim (e.m_not (by rw [hh]; exact f.z_mem))
      · simp only [if_neg er] at hh
        by_cases fr : f.z < f.m
        · simp only [if_pos fr] at hh
          exact False.elim (f.m_not (by rw [← hh]; exact e.z_mem))
        · simp only [if_neg fr] at hh
          have hm : e.m = f.m := by
            calc
              e.m = mid e.x e.z := e.midpoint
              _ = mid f.x f.z := by rw [hl, hh]
              _ = f.m := f.midpoint.symm
          exact ⟨hl, hm, hh⟩

end Edge

/-- A subinterval cannot contain a triple of at least its own span without
sharing both extreme sites. This is independent of modular arithmetic. -/
theorem minimal_span_forces_extremes (lo hi lo' hi' : Nat)
    (hsubL : lo ≤ lo') (hsubR : hi' ≤ hi)
    (horder : lo' ≤ hi')
    (hspan : hi - lo ≤ hi' - lo') :
    lo = lo' ∧ hi = hi' := by omega

/-- The minimum-span interval contains only the minimizing edge (up to its
canonical endpoint order). This is the abstract combinatorial part of
SpectralLocalization section 3; modular realization of the maps is separate. -/
theorem minimum_span_unique {A : Nat → Prop}
    {mid partner : Nat → Nat → Nat}
    (e f : Edge A mid partner)
    (hsubL : e.lo ≤ f.lo) (hsubR : f.hi ≤ e.hi)
    (hmin : e.hi - e.lo ≤ f.hi - f.lo) :
    e.x = f.x ∧ e.m = f.m ∧ e.z = f.z := by
  obtain ⟨hl, hh⟩ :=
    minimal_span_forces_extremes e.lo e.hi f.lo f.hi
      hsubL hsubR (Edge.lo_le_hi f) hmin
  exact Edge.same_extremes e f hl hh

/-- The reciprocal debt of an exact three-site, radius-one terminal macro
is at most one when the parent reciprocal reserve is at least two.
This is the cross-multiplied integer arithmetic case. -/
theorem triple_exit_debt_nat (u : Nat) (hu : 2 ≤ u) :
    3 - u ≤ 1 := by omega

#print axioms Edge.lo_le_hi
#print axioms Edge.same_extremes
#print axioms minimal_span_forces_extremes
#print axioms minimum_span_unique
#print axioms triple_exit_debt_nat

end Erdos142.SpectralLocalization
