import Lean

namespace Erdos142.BoundarySwitch

theorem positive_mass_retained (total inside outside αδ budget : Nat)
    (hsum : total ≤ inside + outside) (ht : 2*αδ ≤ total)
    (he : outside ≤ budget) (hb : budget ≤ αδ) : αδ ≤ inside := by omega

theorem face_excess_certified (mass ambient tail excess δ : Nat)
    (h : ambient + tail + excess = mass)
    (hm : 4*δ < mass) (ha : ambient ≤ δ) (ht : tail ≤ δ) :
    2*δ < excess := by omega

theorem rank_free_or_single_new (d k : Nat) (h : k = d ∨ k = d+1) :
    d ≤ k ∧ k ≤ d+1 := by omega

#print axioms positive_mass_retained
#print axioms face_excess_certified
#print axioms rank_free_or_single_new

end Erdos142.BoundarySwitch
