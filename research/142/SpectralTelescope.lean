import Lean

namespace Erdos142.SpectralTelescope

theorem remove_observation_error (x D κ err : Nat)
    (h : 2*x ≤ 32*D + 48*κ + err) (he : err ≤ x) :
    x ≤ 32*D + 48*κ := by omega

theorem absorb_majorant_cost (x D twicePenalty : Nat)
    (h : 2*x ≤ 64*D + twicePenalty)
    (hp : twicePenalty ≤ x) : x ≤ 64*D := by omega

def total : List Nat → Nat
  | [] => 0
  | x :: xs => x + total xs

theorem weighted_budget_adds (entries : List (Nat × Nat))
    (h : ∀ p ∈ entries, p.1 ≤ 64*p.2) :
    total (entries.map Prod.fst) ≤ 64 * total (entries.map Prod.snd) := by
  induction entries with
  | nil => simp [total]
  | cons p ps ih =>
    have hp := h p (by simp)
    have ht := ih (fun z hz => h z (by simp [hz]))
    simp only [List.map_cons, total]
    omega

theorem stop_budget (space cost budget : Nat)
    (lower : space ≤ 2*cost) (upper : cost ≤ budget) :
    space ≤ 2*budget := by omega

theorem odd_detects_diagonal (pairs diag m : Nat)
    (hd : diag ≤ 1) (hm : m = 2*pairs + diag) :
    (m % 2 = 1 ↔ diag = 1) := by omega

theorem nontrivial_count_at_odd_center (pairs diag m : Nat)
    (hd : diag ≤ 1) (hm : m = 2*pairs + diag) (ho : m % 2 = 1) :
    m-1 = 2*pairs := by omega

theorem exact_count_from_residue (actual representative modulus : Nat)
    (ha : actual < modulus) (hr : representative < modulus)
    (heq : actual % modulus = representative % modulus) :
    actual = representative := by
  rwa [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hr] at heq

#print axioms exact_count_from_residue
#print axioms remove_observation_error
#print axioms absorb_majorant_cost
#print axioms weighted_budget_adds
#print axioms stop_budget
#print axioms odd_detects_diagonal
#print axioms nontrivial_count_at_odd_center

end Erdos142.SpectralTelescope
