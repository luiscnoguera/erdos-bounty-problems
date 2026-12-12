import Lean

namespace Erdos142.MacroCompression

theorem selected_cost_budget (cost densityDebt angle S cap : Nat)
    (hs : cost + densityDebt ≤ angle + S) (hc : angle ≤ cap) :
    cost ≤ S + cap := by omega

theorem angular_price_can_pay_debt (initial final angle : Nat)
    (h : initial ≤ final + angle) : initial - final ≤ angle := by omega

theorem width_floor_branch (numer denominator width f : Nat)
    (h : numer * (width + f) ≤ denominator * f) :
    numer * width ≤ denominator * f - numer * f := by
  rw [Nat.mul_add] at h
  omega

#print axioms selected_cost_budget
#print axioms angular_price_can_pay_debt
#print axioms width_floor_branch

end Erdos142.MacroCompression
