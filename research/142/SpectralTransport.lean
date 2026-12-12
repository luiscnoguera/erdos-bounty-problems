import Init

namespace Erdos142.SpectralTransport

-- At a threshold, monotonically coupled quantile ranks are initial segments.
theorem crossing (d p i : Nat) :
    (p ≤ i ∧ i < d) ↔ ∃ j < d - p, i = p + j := by
  constructor
  · intro h
    exact ⟨i - p, by omega, by omega⟩
  · rintro ⟨j, hj, he⟩
    omega

-- Each row has integer units of signal and capacity. The forbidden rows
-- are fixed before selection. A strict excess cannot live on them alone.
structure Row where
  signal : Nat
  cap : Nat
  forbidden : Bool

def loss (x : Row) := if x.forbidden then x.signal else 0

def reserve (x : Row) := if x.forbidden then 0 else x.signal - x.cap

private theorem account (xs : List Row) :
    (xs.map Row.signal).sum ≤
      (xs.map loss).sum + (xs.map Row.cap).sum + (xs.map reserve).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have h : x.signal ≤ loss x + x.cap + reserve x := by
      cases h : x.forbidden <;> simp [loss, reserve, h] <;> omega
    simp only [List.map_cons, List.sum_cons]
    omega

theorem common_row (xs : List Row) (margin : Nat)
    (h : (xs.map loss).sum + (xs.map Row.cap).sum + margin <
        (xs.map Row.signal).sum) :
    margin < (xs.map reserve).sum ∧
    ∃ x ∈ xs, x.forbidden = false ∧ x.cap < x.signal := by
  have ha := account xs
  have hr : margin < (xs.map reserve).sum := by omega
  refine ⟨hr, ?_⟩
  have hp : 0 < (xs.map reserve).sum := by omega
  clear h hr ha
  induction xs with
  | nil => simp at hp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons] at hp
    by_cases hx : 0 < reserve x
    · refine ⟨x, by simp, ?_⟩
      cases he : x.forbidden <;> simp [reserve, he] at hx ⊢ <;> omega
    · obtain ⟨y, hy, hz⟩ := ih (by omega)
      exact ⟨y, by simp [hy], hz⟩

end Erdos142.SpectralTransport
