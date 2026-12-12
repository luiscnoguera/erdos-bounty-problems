import Lean

namespace Erdos142.FaceCompression

theorem occupied_band_mass (q p eps bad good : Nat)
    (sum : q = bad + good) (large : p+eps ≤ q) (small : bad ≤ p) :
    eps ≤ good := by omega

theorem some_band_carries_half (a b floorMass : Nat)
    (h : 2*floorMass ≤ a+b) :
    floorMass ≤ a ∨ floorMass ≤ b := by omega

theorem telescoping_cost_reserve (start last gains losses : Nat)
    (budget : last+gains = start+losses) : gains ≤ start+losses := by omega

#print axioms occupied_band_mass
#print axioms some_band_carries_half
#print axioms telescoping_cost_reserve

end Erdos142.FaceCompression
