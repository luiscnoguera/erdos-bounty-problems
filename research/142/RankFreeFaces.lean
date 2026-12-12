import Lean

namespace Erdos142.RankFreeFaces

theorem good_cells_capture (total good bad δ : Nat)
    (h : total ≤ good + bad) (ht : 2*δ ≤ total) (hb : bad ≤ δ) :
    δ ≤ good := by omega

theorem density_cost_chain (initial middle final gain₁ gain₂ : Nat)
    (h₁ : middle + gain₁ = initial)
    (h₂ : final + gain₂ = middle) :
    gain₁ + gain₂ ≤ initial := by omega

theorem face_gap_forces_old_harmonic (boundary ambient tail b gap : Nat)
    (bound : boundary ≤ ambient + tail + 6*b)
    (excess : ambient + tail + gap ≤ boundary) : gap ≤ 6*b := by omega

#print axioms good_cells_capture
#print axioms density_cost_chain
#print axioms face_gap_forces_old_harmonic

end Erdos142.RankFreeFaces
