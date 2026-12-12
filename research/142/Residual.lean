import Lean

namespace Erdos142Residual

def sumi (a : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumi a n + a n

theorem energy_expansion (g h : Nat → Int) (n : Nat) :
    sumi (fun i => (g i+h i)*(g i+h i)) n =
      sumi (fun i => g i*g i) n + sumi (fun i=>h i*h i) n +
        2*sumi (fun i => g i*h i) n := by
  induction n with
  | zero => simp [sumi]
  | succ i ih =>
    have hc : h i*g i = g i*h i := Int.mul_comm _ _
    have e : (g i+h i)*(g i+h i) = g i*g i+h i*h i+2*(g i*h i) := by
      simp only [Int.add_mul, Int.mul_add, hc]
      omega
    simp only [sumi]
    rw [ih, e]
    omega

theorem orthogonal_energy (g h : Nat → Int) (n : Nat)
    (orth : sumi (fun i => g i*h i) n=0) :
    sumi (fun i => (g i+h i)*(g i+h i)) n =
      sumi (fun i => g i*g i) n+sumi (fun i => h i*h i) n := by
  rw [energy_expansion, orth]
  simp

/-- Abstract numerical form of a finite energy-increment budget. -/
theorem fresh_energy_steps (E : Nat → Int) (gain cap : Int) (n : Nat)
    (step : ∀ i, E i+gain ≤ E (i+1))
    (hc : E n≤cap) : (n : Int)*gain≤cap-E 0 := by
  have h : ∀ j : Nat, E 0+(j : Int)*gain≤E j := by
    intro j
    induction j with
    | zero => simp
    | succ i ih =>
      have hi := step i
      simp only [Int.natCast_succ, Int.add_mul, Int.one_mul]
      omega
  have hn := h n
  omega

/-- Doubling leaves the complement of a dyadic Fourier subgroup only from
    the single adjacent band: a multiple of q, but not of 2q. -/
theorem doubling_divisibility (q d : Nat) : 2*q ∣ 2*d ↔ q ∣ d := by
  constructor
  · intro h
    rcases h with ⟨j,hj⟩
    rw [Nat.mul_assoc] at hj
    exact ⟨j,Nat.eq_of_mul_eq_mul_left (by decide : 0<2) hj⟩
  · intro h
    rcases h with ⟨j,rfl⟩
    exact ⟨j,(Nat.mul_assoc _ _ _).symm⟩

theorem dyadic_boundary_only (q d : Nat) :
    (¬ (2*q ∣ d) ∧ 2*q ∣ 2*d) ↔ (q ∣ d ∧ ¬ (2*q ∣ d)) := by
  rw [doubling_divisibility, and_comm]

/-- For bounded low-axis defects, the equality of a scalar midpoint encoded
    in two axes splits into independent equalities. -/
theorem two_axis_no_carry (W u v : Int) (hW : 0<W)
    (lo : -W<u) (hi : u<W) (e : u+W*v=0) : u=0 ∧ v=0 := by
  have ev : v=0 := by
    by_cases hp : 0<v
    · have hm := Int.mul_le_mul_of_nonneg_left (show 1≤v by omega) (show 0≤W by omega)
      simp only [Int.mul_one] at hm
      omega
    · by_cases hn : v<0
      · have hm := Int.mul_le_mul_of_nonneg_left (show v≤ -1 by omega) (show 0≤W by omega)
        rw [show W*(-1) = -W by omega] at hm
        omega
      · omega
  rw [ev, Int.mul_zero, Int.add_zero] at e
  exact ⟨e,ev⟩

#print axioms energy_expansion
#print axioms orthogonal_energy
#print axioms fresh_energy_steps
#print axioms doubling_divisibility
#print axioms dyadic_boundary_only
#print axioms two_axis_no_carry

end Erdos142Residual
