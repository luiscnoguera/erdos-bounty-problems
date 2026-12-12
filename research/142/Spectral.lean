import Lean

namespace Erdos142Spectral

/-- Every alias in a refining dyadic slice has the same residues up to its
    slice modulus; this is the arithmetic part of conservation of bands. -/
theorem mod_band_stable (x j a b : Nat) (h : a≤b) :
    (x+j*2^b)%(2^a)=x%(2^a) := by
  have e : a+(b-a)=b := by omega
  have hp : 2^b=2^a*2^(b-a) := by
    calc
      2^b = 2^(a+(b-a)) := congrArg (fun n : Nat => 2^n) e.symm
      _ = 2^a*2^(b-a) := Nat.pow_add _ _ _
  rw [hp, ← Nat.mul_assoc, Nat.mul_comm j (2^a), Nat.mul_assoc]
  simp [Nat.add_mod, Nat.mul_mod]

/-- A product at least one full base in magnitude cannot cancel a
    signed digit defect lying strictly inside the base. -/
theorem no_small_multiple (q u v : Int) (hq : 0<q)
    (hl : -q<u) (hh : u<q) (he : u=q*v) : u=0 := by
  by_cases hv : v=0
  · simp [hv] at he
    exact he
  · by_cases hpos : 0<v
    · have h1 : 1≤v := by omega
      have hp := Int.mul_le_mul_of_nonneg_left h1 (by omega : 0≤q)
      simp only [Int.mul_one] at hp
      omega
    · have h1 : v≤ -1 := by omega
      have hp := Int.mul_le_mul_of_nonneg_left h1 (by omega : 0≤q)
      rw [show q*(-1) = -q by omega] at hp
      omega

/-- Affine and square midpoint identities have only the diagonal solution. -/
theorem parabola_midpoint (x y z : Int) (h1 : x+z=2*y)
    (h2 : x*x+z*z=2*(y*y)) : x=y ∧ y=z := by
  let a := x-y
  have e1 : x = y+a := by dsimp [a]; omega
  have e2 : z = y-a := by dsimp [a]; omega
  rw [e1,e2] at h2
  simp only [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_comm a y] at h2
  have ha : a*a=0 := by omega
  have ez : a=0 := by
    rcases Int.mul_eq_zero.mp ha with hp | hp <;> exact hp
  omega

/-- The chosen central midpoint window sees every point of the low side. -/
theorem centered_window (w c T : Nat) (hw0 : T/2≤w) (hw1 : w<T)
    (hc : c<T/2) : c≤w ∧ w-c<T := by omega


def sumi (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumi f n + f n

theorem sumi_add (f g : Nat → Int) (n : Nat) :
    sumi (fun i => f i+g i) n = sumi f n+sumi g n := by
  induction n with
  | zero => simp [sumi]
  | succ k ih => simp only [sumi, ih]; omega

theorem sumi_factor (c : Int) (f : Nat → Int) (n : Nat) :
    sumi (fun i => f i*c) n = sumi f n*c := by
  induction n with
  | zero => simp [sumi]
  | succ k ih => simp only [sumi, ih, Int.add_mul]

theorem sumi_mono (f g : Nat → Int) (n : Nat)
    (h : ∀ i, i<n → f i≤g i) :
    sumi f n≤sumi g n := by
  induction n with
  | zero => simp [sumi]
  | succ k ih =>
    have hi := ih (fun j hj => h j (by omega))
    have hk := h k (by omega)
    simp only [sumi]
    omega

theorem sumi_exchange (f : Nat → Nat → Int) (n m : Nat) :
    sumi (fun i => sumi (f i) m) n = sumi (fun j => sumi (fun i => f i j) n) m := by
  induction n with
  | zero =>
    induction m with
    | zero => rfl
    | succ k ih => simp only [sumi, Int.add_zero] at *; exact ih
  | succ k ih =>
    simp only [sumi]
    rw [sumi_add, ih]

/-- An energy account may be charged at most its multiplicity, even when
    different levels use completely different subsets of the bands. -/
theorem band_multiplicity_budget (weight energy : Nat → Int) (use : Nat → Nat → Int)
    (levels bands : Nat) (B : Int)
    (pos : ∀ j, j<bands → 0≤energy j)
    (loc : ∀ i, i<levels → weight i≤sumi (fun j => use i j*energy j) bands)
    (mult : ∀ j, j<bands → sumi (fun i => use i j) levels≤B) :
    sumi weight levels≤sumi (fun j => B*energy j) bands := by
  have H := sumi_mono weight (fun i => sumi (fun j => use i j*energy j) bands) levels loc
  rw [sumi_exchange (fun i j => use i j*energy j) levels bands] at H
  apply Int.le_trans H
  apply sumi_mono
  intro j hj
  rw [sumi_factor]
  exact Int.mul_le_mul_of_nonneg_right (mult j hj) (pos j hj)

#print axioms band_multiplicity_budget
#print axioms mod_band_stable
#print axioms no_small_multiple
#print axioms parabola_midpoint
#print axioms centered_window


def leftWitness : List Nat := [0,1,6,7]
def rightWitness : List Nat := [2,3,4,5]
theorem half_complement : ∀ x : Fin 8, x.val ∈ leftWitness ↔ x.val ∉ rightWitness := by decide
theorem low_marginals : ∀ r : Fin 4,
    (leftWitness.filter (fun x => x%4 = r.val)).length =
    (rightWitness.filter (fun x => x%4 = r.val)).length := by decide
theorem high_marginals : ∀ r : Fin 2,
    (leftWitness.filter (fun x => x/4 = r.val)).length =
    (rightWitness.filter (fun x => x/4 = r.val)).length := by decide
theorem left_free : ∀ x d : Nat, 0<d → x∈leftWitness →
    x+d∈leftWitness → x+2*d∈leftWitness → False := by
  intro x d hd hx hy hz
  simp [leftWitness] at hx hy hz
  omega
theorem right_bad : 2∈rightWitness ∧ 3∈rightWitness ∧ 4∈rightWitness := by decide

#print axioms half_complement
#print axioms low_marginals
#print axioms high_marginals
#print axioms left_free
#print axioms right_bad
end Erdos142Spectral
