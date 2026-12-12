import Lean

namespace Erdos142.DeepReformulations

theorem plateau_bound (a b η : Nat) (h : a ≤ b) (h' : b ≤ a + η) :
    b-a ≤ η := by omega

theorem floor_rejects_intermediate_gain (gain price slack defect : Nat)
    (large : slack + defect < gain) (admissible : gain ≤ slack + price)
    (priced : price ≤ defect) : False := by omega

theorem below_floor_preserves_multiplicative_guard (p a s : Nat)
    (thin : p < s*s) (retained : s ≤ a) : p < a*a := by
  have mult : s*s ≤ a*a := Nat.mul_le_mul retained retained
  exact Nat.lt_of_lt_of_le thin mult

theorem padding_keeps_positive_mass (oldResidual paddedResidual charge cap : Nat)
    (h : oldResidual ≤ paddedResidual + charge)
    (before : 2*cap ≤ oldResidual) (small : charge ≤ cap) :
    cap ≤ paddedResidual := by omega

#print axioms plateau_bound
#print axioms floor_rejects_intermediate_gain
#print axioms below_floor_preserves_multiplicative_guard
#print axioms padding_keeps_positive_mass

end Erdos142.DeepReformulations
