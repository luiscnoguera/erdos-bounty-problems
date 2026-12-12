import Lean

namespace Erdos142.RelativeSpectrum

def mass : List Int → Int
  | [] => 0
  | x :: xs => x + mass xs

theorem expansion_vanishes_off_support (xs : List Int)
    (hz : ∀ x, x ∈ xs → x = 0) : mass xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx := hz x (by simp)
    have ht : ∀ y, y ∈ xs → y = 0 := by
      intro y hy
      exact hz y (by simp [hy])
    simp [mass, hx, ih ht]

theorem expansion_keeps_constant (xs : List Int) (c : Int)
    (hz : ∀ x, x ∈ xs → x = 0) :
    c + mass xs = c := by rw [expansion_vanishes_off_support xs hz, Int.add_zero]

theorem extract_signed_relation (f tail sigma : Int)
    (h : f + tail = sigma ∨ -f + tail = sigma) :
    f = sigma - tail ∨ f = -sigma + tail := by omega

theorem cardinality_from_charge (k threshold resource charged : Nat)
    (h : k * threshold ≤ charged) (hb : charged ≤ resource) :
    k * threshold ≤ resource := Nat.le_trans h hb

#print axioms expansion_vanishes_off_support
#print axioms expansion_keeps_constant
#print axioms extract_signed_relation
#print axioms cardinality_from_charge

end Erdos142.RelativeSpectrum
