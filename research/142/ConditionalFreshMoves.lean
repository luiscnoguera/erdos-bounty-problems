import Lean

namespace Erdos142.ConditionalFreshMoves

theorem run_padding_cost (L runs cap : Nat)
    (h : 4*L*runs ≤ cap) (actual upper : Nat)
    (ha : actual ≤ upper) (hu : upper ≤ 4*L*runs) : actual ≤ cap := by omega

theorem post_padding_residual (old padding new margin : Nat)
    (hb : 2*margin ≤ old) (hc : padding ≤ margin)
    (h : old ≤ new + padding) : margin ≤ new := by omega

theorem reciprocal_stage_count (steps stepCredit initial remaining : Nat)
    (h : steps*stepCredit + remaining ≤ initial) :
    steps*stepCredit ≤ initial := by omega

#print axioms run_padding_cost
#print axioms post_padding_residual
#print axioms reciprocal_stage_count

end Erdos142.ConditionalFreshMoves
