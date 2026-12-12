import Lean

namespace Erdos142.ResidueTests

theorem paired_coeff_bit (pairs coefficient : Nat)
    (h : coefficient = 1 + 2*pairs) :
    coefficient % 4 = 1 + 2*(pairs % 2) := by omega

theorem residue_ignores_multiple (p a b : Nat) :
    (a + p*b) % p = a % p := by
  simp [Nat.add_mod, Nat.mul_mod]

theorem carry_forces_zero (radix : Nat) (defect quotient : Int)
    (lo : -(Int.ofNat radix) < defect) (hi : defect < Int.ofNat radix)
    (h : defect = Int.ofNat radix * quotient) :
    defect = 0 := by
  have rp : 0 < Int.ofNat radix := by omega
  by_cases hq : quotient = 0
  · simp [hq] at h
    exact h
  · by_cases hqpos : 0 < quotient
    · have h1 : 1 ≤ quotient := by omega
      have hh := Int.mul_le_mul_of_nonneg_left h1 (Int.le_of_lt rp)
      simp only [Int.mul_one] at hh
      omega
    · have h1 : quotient ≤ -1 := by omega
      have hh := Int.mul_le_mul_of_nonneg_left h1 (Int.le_of_lt rp)
      simp only [Int.mul_neg, Int.mul_one] at hh
      omega

#print axioms paired_coeff_bit
#print axioms residue_ignores_multiple
#print axioms carry_forces_zero

end Erdos142.ResidueTests
