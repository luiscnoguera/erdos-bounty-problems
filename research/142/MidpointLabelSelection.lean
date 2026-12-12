import Lean

namespace Erdos142.MidpointLabelSelection

def contribution (x : Int) (keep : Bool) : Int :=
  if keep then x else 0

def keepPositive (x : Int) : Bool := decide (0 < x)

/-- For a fixed endpoint vector, each midpoint-label price is independent
of the other midpoint-label choices. -/
theorem positive_choice_optimal (x : Int) (keep : Bool) :
    contribution x keep ≤ contribution x (keepPositive x) := by
  cases keep <;> by_cases h : 0 < x <;>
    simp [contribution, keepPositive, h] <;> omega

/-- The exact maximum of the separable label score is attained by taking
all positive-credit labels. Integer units are obtained by clearing
denominators of a fixed rational price and endpoint vector. -/
theorem label_score_optimal (xs : List (Int × Bool)) :
    (xs.map fun x => contribution x.1 x.2).sum ≤
    (xs.map fun x => contribution x.1 (keepPositive x.1)).sum := by
  induction xs with
  | nil => simp
  | cons x tail ih =>
    have h := positive_choice_optimal x.1 x.2
    simp only [List.map_cons, List.sum_cons]
    omega

/-- The two binomial exponential-moment bases used in the ternary example
are strictly smaller than one, after raising to the twelfth power and
clearing denominators. -/
theorem carrier_moment_strict : 7^12 * 2^5 < 6^12 * 3^5 := by decide

theorem edge_moment_strict : 5^12 * 3^5 < 6^12 * 2^5 := by decide

#print axioms positive_choice_optimal
#print axioms label_score_optimal
#print axioms carrier_moment_strict
#print axioms edge_moment_strict

end Erdos142.MidpointLabelSelection
