import Lean

namespace Erdos142CrossLevel

def isum (a : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => isum a n + a n

/-- A forbidden set on which the representation count vanishes consumes
    a square-deviation budget. Distances are scaled to integer units. -/
theorem forbidden_energy {m : Nat} (c : Nat → Int) (target : Int)
    (hit : Nat → Bool) (zero : ∀ i, i<m → hit i=true → c i=0) :
    isum (fun i => if hit i=true then target*target else 0) m ≤
      isum (fun i => (c i-target)*(c i-target)) m := by
  induction m with
  | zero => simp [isum]
  | succ n ih =>
    have hp := ih (fun i hi hx => zero i (by omega) hx)
    by_cases ht : hit n=true
    · have hz := zero n (by omega) ht
      simp only [isum, if_pos ht, hz, Int.zero_sub, Int.neg_mul_neg]
      omega
    · simp only [isum, if_neg ht]
      have hsq : 0≤(c n-target)*(c n-target) :=
        by
          by_cases hpos : 0 ≤ c n-target
          · exact Int.mul_nonneg hpos hpos
          · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
      omega

theorem block_affine_preserves_midpoint (base offset x y z : Int)
    (e : x+z=2*y) :
    (offset+base*x)+(offset+base*z)=2*(offset+base*y) := by
  have he := congrArg (fun v => base*v) e
  change base*(x+z)=base*(2*y) at he
  rw [← Int.mul_assoc, Int.mul_comm base 2, Int.mul_assoc, Int.mul_add] at he
  simp only [Int.mul_add]
  omega

/-- The scaled width bound after q complete blocks is a repeated counting rule,
    independent of how the viable endpoint classes are obtained. -/
theorem block_width_budget (count : Nat → Nat) (K cap : Nat)
    (h0 : count 0≤1) (h : ∀ j, count (j+1)≤(K*cap)*count j) (q : Nat) :
    count q≤(K*cap)^q := by
  induction q with
  | zero => simpa using h0
  | succ n ih =>
    calc
      count (n+1) ≤ (K*cap)*count n := h n
      _ ≤ (K*cap)*(K*cap)^n := Nat.mul_le_mul_left _ ih
      _ = (K*cap)^(n+1) := by rw [Nat.pow_succ, Nat.mul_comm]

theorem telescope_information (h : Nat → Int) (n : Nat) :
    isum (fun i => h i - h (i+1)) n = h 0 - h n := by
  induction n with
  | zero => simp [isum]
  | succ i ih =>
    change isum (fun i => h i - h (i+1)) i + (h i-h (i+1)) = h 0-h (i+1)
    omega

/-- In the parity factor, the midpoint coordinate vanishes on doubling. -/
theorem midpoint_parity (x y z : Nat) :
    (x+z)%2=(2*y)%2 ↔ x%2=z%2 := by
  rw [Nat.add_mod x z 2, Nat.mul_mod 2 y 2]
  omega

def OddMid (q x y z : Nat) : Prop := x≠z ∧ (x+z)%q=(2*y)%q

/-- In product coordinates, a valid marked lift is precisely a two-coloring
    of the graph of pairs with a midpoint in the projected set. The number-
    theoretic Chinese remainder is written in the accompanying note. -/
theorem midpoint_graph_coloring (q : Nat) (S : Nat → Prop) (color : Nat → Nat) :
    (∀ x y z, S x → S y → S z → OddMid q x y z →
      ¬ ((color x+color z)%2 = (2*color y)%2)) ↔
      (∀ x z, S x → S z → (∃ y, S y ∧ OddMid q x y z) →
        color x % 2 ≠ color z % 2) := by
  constructor
  · intro h x z hx hz ⟨y,hy,hm⟩ eq
    exact h x y z hx hy hz hm ((midpoint_parity _ _ _).mpr eq)
  · intro h x y z hx hy hz hm eq
    exact h x z hx hz ⟨y,hy,hm⟩ ((midpoint_parity _ _ _).mp eq)


/-- Restricting the local singleton distribution sends deleted unit masses to empty. -/
theorem singleton_marginal_consistent (m larger smaller : Nat)
    (h1 : smaller≤larger) (h2 : larger≤m) :
    m-larger+(larger-smaller)=m-smaller := by omega

#print axioms singleton_marginal_consistent
#print axioms forbidden_energy
#print axioms block_affine_preserves_midpoint
#print axioms block_width_budget
#print axioms telescope_information
#print axioms midpoint_parity
#print axioms midpoint_graph_coloring

end Erdos142CrossLevel
