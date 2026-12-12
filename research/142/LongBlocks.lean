import Lean

namespace Erdos142LongBlocks

def sumi (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumi f n + f n

theorem sumi_mono (f g : Nat → Int) (n : Nat)
    (h : ∀ i, i<n → f i≤g i) : sumi f n ≤ sumi g n := by
  induction n with
  | zero => simp [sumi]
  | succ i ih =>
    have a := ih (fun j hj => h j (by omega))
    have b := h i (by omega)
    simp only [sumi]
    omega

/-- A bounded nonnegative local model has its second moment bounded by
    its maximum times its first moment. -/
theorem square_from_cap (a : Nat → Int) (n : Nat) (cap : Int)
    (h : ∀ i, i<n → 0≤a i ∧ a i≤cap) :
    sumi (fun i => a i*a i) n ≤ sumi (fun i => cap*a i) n := by
  apply sumi_mono
  intro i hi
  exact Int.mul_le_mul_of_nonneg_right (h i hi).2 (h i hi).1

/-- Integer-scaled form of the relative density increment with discarded mass. -/
theorem retained_energy_budget (alpha mu tail delta V : Int)
    (ha : 0≤alpha) (hd : 0≤delta)
    (lo : alpha-tail≤mu) (hi : mu≤alpha+tail)
    (raw : V≤delta*mu+alpha*(alpha-mu)) :
    V≤delta*(alpha+tail)+alpha*tail := by
  have h1 := Int.mul_le_mul_of_nonneg_left hi hd
  have h2 := Int.mul_le_mul_of_nonneg_left
    (show alpha-mu≤tail by omega) ha
  omega

/-- Matching floor parities remove the carry when taking a midpoint in lifted
    coordinates. Writing a+b=2*c expresses that compatibility. -/
theorem lifted_midpoint (N X Y Z a b c r s : Int)
    (hx : X=N*a+r) (hz : Z=N*b+s) (hm : X+Z=2*Y)
    (parity : a+b=2*c) :
    2*(Y-N*c)=r+s := by
  have hp := congrArg (fun t : Int => N*t) parity
  change N*(a+b)=N*(2*c) at hp
  rw [← Int.mul_assoc N 2 c, Int.mul_comm N 2, Int.mul_assoc] at hp
  simp only [Int.mul_add] at hp
  rw [Int.mul_sub]
  omega

/-- A translation of density coordinates must transport expected mass too:
    an uncovered fraction beta scales a relative expectation before comparing
    it to an ambient one. This is its nonnegative order consequence. -/
theorem ambient_gain_budget (relative baseline beta : Int)
    (h : relative≤baseline) (hb : 0≤beta) :
    beta*relative≤beta*baseline := Int.mul_le_mul_of_nonneg_left h hb


/-- The possible modular midpoint adds a period; parity selects the same
    lifted convex cell. -/
theorem modular_phase_midpoint (N X Y Z a b c r s e : Int)
    (hx : X=N*a+r) (hz : Z=N*b+s) (hm : X+Z+N*e=2*Y)
    (parity : a+b+e=2*c) :
    2*(Y-N*c)=r+s := by
  have hp := congrArg (fun t : Int => N*t) parity
  change N*(a+b+e)=N*(2*c) at hp
  rw [← Int.mul_assoc N 2 c, Int.mul_comm N 2, Int.mul_assoc] at hp
  simp only [Int.mul_add] at hp
  rw [Int.mul_sub]
  omega

#print axioms modular_phase_midpoint
#print axioms square_from_cap
#print axioms retained_energy_budget
#print axioms lifted_midpoint
#print axioms ambient_gain_budget
end Erdos142LongBlocks
