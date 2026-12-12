import Lean

namespace Erdos142.RunningBudget

theorem no_ap_after_outward_swap_left (u v : Nat) (h : u < v) :
    (u-2)+v ≠ 2*(u-1) := by
  by_cases hu : 2 ≤ u
  · omega
  · omega

theorem no_ap_after_outward_swap_right (u v : Nat) (h : u < v) :
    u+(v+2) ≠ 2*(v+1) := by omega

theorem screen_moderate_contradiction (gain penalty required η : Nat)
    (gainEnough : required + penalty ≤ gain)
    (strict : η < required)
    (stop : gain < η + penalty) : False := by omega

theorem scores_across_phases (old fresh debt final budget : Nat)
    (account : old + fresh ≤ final + debt)
    (cap : final ≤ budget) : old ≤ budget + debt := by omega

#print axioms no_ap_after_outward_swap_left
#print axioms no_ap_after_outward_swap_right
#print axioms screen_moderate_contradiction
#print axioms scores_across_phases

end Erdos142.RunningBudget

theorem swap_breaks_AP (N u v : Nat)
    (hN : 7 ≤ N) (hu : 1 ≤ u) (huv : u < v) (hv : v ≤ N) :
    ∃ a b c x y z : Nat,
      1 ≤ a ∧ a < b ∧ b < c ∧ c ≤ N ∧ a+c = 2*b ∧
      1 ≤ x ∧ x < y ∧ y < z ∧ z ≤ N ∧ x+z ≠ 2*y ∧
      ((a=x ∧ b=y ∧ c=u ∧ z=v) ∨
       (a=v ∧ x=u ∧ b=y ∧ c=z) ∨
       (a=u ∧ x=b ∧ y=c ∧ z=v)) := by
  by_cases h : 3 ≤ u
  · refine ⟨u-2,u-1,u,u-2,u-1,v,?_⟩; omega
  · by_cases k : v+2 ≤ N
    · refine ⟨v,v+1,v+2,u,v+1,v+2,?_⟩; omega
    · refine ⟨u,u+1,u+2,u+1,u+2,v,?_⟩; omega

#print axioms swap_breaks_AP
