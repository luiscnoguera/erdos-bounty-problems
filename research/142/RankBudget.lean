import Lean

namespace Erdos142RankBudget

/-- Three fixing-position counts pay the full deletion cost. -/
theorem removal_budget (before after slots removed left middle right : Nat)
    (h : before ≤ after+left+middle+right)
    (hl : left≤slots*removed) (hm : middle≤slots*removed)
    (hr : right≤slots*removed) :
    before≤after+3*(slots*removed) := by omega

/-- Exact phase recognition cannot have fewer signatures than occupied points,
    if all surviving progressions are diagonal. -/
theorem exact_rank_threshold (points signatures triples : Nat)
    (hp : 0<points) (low : points*points ≤ signatures*triples)
    (diag : triples≤points) : points≤signatures := by
  have h := Nat.le_trans low (Nat.mul_le_mul_left signatures diag)
  have hs : signatures*points ≥ points*points := h
  by_cases hgood : points≤signatures
  · exact hgood
  · have hlt : signatures<points := by omega
    have hm := Nat.mul_lt_mul_of_pos_right hlt hp
    omega

/-- Cross-multiplied error lower bound, avoiding rational rounding. -/
theorem precision_defect (L R A missing : Nat)
    (h : L*L ≤ R*(A+3*(L*missing))) :
    L*L - R*A ≤ R*(3*(L*missing)) := by
  rw [Nat.mul_add] at h
  omega

/-- Retention factors compound without an untracked integer floor. -/
theorem retain_budget (mass : Nat → Nat) (num den n : Nat)
    (step : ∀ i, num*mass i≤den*mass (i+1)) :
    num^n * mass 0≤den^n * mass n := by
  induction n with
  | zero => simp
  | succ i ih =>
    calc
      num^(i+1)*mass 0 = num*(num^i*mass 0) := by rw [Nat.pow_succ]; ac_rfl
      _ ≤ num*(den^i*mass i) := Nat.mul_le_mul_left _ ih
      _ = den^i*(num*mass i) := by ac_rfl
      _ ≤ den^i*(den*mass (i+1)) := Nat.mul_le_mul_left _ (step i)
      _ = den^(i+1)*mass (i+1) := by rw [Nat.pow_succ, Nat.mul_assoc]

/-- A fixed decrease of an integer-scaled reciprocal gives a finite budget. -/
theorem reciprocal_step_budget (v : Nat → Int) (gain : Int) (n : Nat)
    (step : ∀ i, v (i+1)+gain≤v i) (positive : 0≤v n) :
    (n:Int)*gain≤v 0 := by
  have h : ∀ j : Nat, v j+(j:Int)*gain≤v 0 := by
    intro j
    induction j with
    | zero => simp
    | succ i ih =>
      have hi := step i
      simp only [Int.natCast_succ, Int.add_mul, Int.one_mul]
      omega
  have hn := h n
  omega

#print axioms removal_budget
#print axioms exact_rank_threshold
#print axioms precision_defect
#print axioms retain_budget
#print axioms reciprocal_step_budget
end Erdos142RankBudget
