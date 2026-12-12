import Init

namespace Erdos142.EndpointGuard

private theorem capacity (xs : List Nat) (k : Nat)
    (h : ∀ x ∈ xs, x ≤ k) : xs.sum ≤ xs.length * k := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    simp only [List.sum_cons, List.length_cons, Nat.succ_mul]
    omega

-- Counts in the retained, refined classes of a specified core.
theorem split_in_child (xs : List Nat) (k : Nat) (hk : 1 ≤ k)
    (h : xs.length * k < xs.sum) :
    ∃ b ∈ xs, k < b ∧ 1 ≤ b / 2 ∧ b ≤ 3 * (b / 2) ∧ b / 2 ≤ b - b / 2 := by
  apply Classical.byContradiction
  intro hn
  apply Nat.not_le_of_gt h
  apply capacity
  intro x hx
  by_cases he : x ≤ k
  · exact he
  · exact False.elim (hn ⟨x, hx, by omega, by omega, by omega, by omega⟩)

theorem excluded_center {X : Type} (A K : X → Prop) (mid : X → X → X)
    (free : ∀ x z, A x → A z → A (mid x z) → x = z)
    (B C : X → Prop) (left : ∀ x, B x → A x) (right : ∀ z, C z → A z)
    (apart : ∀ x, B x → ¬ C x) (inside : ∀ x z, B x → C z → K (mid x z))
    (x z : X) (hx : B x) (hz : C z) : K (mid x z) ∧ ¬ A (mid x z) := by
  refine ⟨inside x z hx hz, ?_⟩
  intro hm
  have eq := free x z (left x hx) (right z hz) hm
  exact apart z (eq ▸ hx) hz

end Erdos142.EndpointGuard
