import Lean

namespace Erdos142.RegularChild

theorem entropy_forces_gain (gain divergence penalty : Nat)
    (bound : 2*gain ≤ divergence + penalty)
    (small : penalty ≤ gain) : gain ≤ divergence := by omega

theorem discard_boundary_budget (inside total outside threshold : Nat)
    (decompose : total ≤ inside + outside)
    (lower : 2*threshold ≤ total) (budget : outside ≤ threshold) :
    threshold ≤ inside := by omega

theorem simultaneous_width_budget (p q r b : Nat)
    (move : b ≤ r) (center : p + r ≤ q) :
    p + b ≤ q := by omega

#print axioms entropy_forces_gain
#print axioms discard_boundary_budget
#print axioms simultaneous_width_budget

end Erdos142.RegularChild
