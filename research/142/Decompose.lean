import Lean

namespace Erdos142Decomposition

abbrev SetN := Nat → Prop

def Occurs (A : SetN) (k x d : Nat) : Prop :=
  ∀ i, i<k → A (x+i*d)

def FreeK (A : SetN) (k : Nat) : Prop :=
  ∀ x d, 0<d → Occurs A k x d → False

def Slice (A : SetN) (q r : Nat) : SetN := fun a => A (r+q*a)

/-- Reconstruct a point exactly from its residue and quotient. -/
theorem interface_at_index (A : SetN) (q X T a b i : Nat) :
    A ((a+q*X)+i*(b+q*T)) ↔
      Slice A q ((a+i*b)%q) (X+i*T+(a+i*b)/q) := by
  unfold Slice
  have hd := Nat.mod_add_div (a+i*b) q
  have hleft : (a+q*X)+i*(b+q*T) = a+i*b+q*X+q*(i*T) := by
    rw [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm i q, Nat.mul_assoc]
    omega
  have hright : (a+i*b)%q+q*(X+i*T+(a+i*b)/q) =
      a+i*b+q*X+q*(i*T) := by
    simp only [Nat.mul_add]
    omega
  rw [hleft, hright]

theorem crossing_interface_iff (A : SetN) (k q X T a b : Nat) :
    Occurs A k (a+q*X) (b+q*T) ↔
      ∀ i, i<k → Slice A q ((a+i*b)%q) (X+i*T+(a+i*b)/q) := by
  constructor
  · intro h i hi
    exact (interface_at_index A q X T a b i).mp (h i hi)
  · intro h i hi
    exact (interface_at_index A q X T a b i).mpr (h i hi)

theorem divisible_step_iff (A : SetN) (k q r a d : Nat) :
    Occurs A k (r+q*a) (q*d) ↔ Occurs (Slice A q r) k a d := by
  have e (i : Nat) : r+q*(a+i*d) = r+q*a+i*(q*d) := by
    rw [Nat.mul_add, ← Nat.mul_assoc i q d, Nat.mul_comm i q, Nat.mul_assoc]
    omega
  constructor
  · intro h i hi
    change A (r+q*(a+i*d))
    rw [e i]
    exact h i hi
  · intro h i hi
    rw [← e i]
    exact h i hi

def UnitFree (A : SetN) (k q : Nat) : Prop :=
  ∀ x d, 0<d → d%q ≠ 0 → Occurs A k x d → False

/-- A full residue-stack theorem, abstracting only the elementary factorization. -/
theorem free_iff_residue_stack (A : SetN) (k q : Nat) (hq : 1<q)
    (factor : ∀ d, 0<d → ∃ j u, 0<u ∧ u%q ≠ 0 ∧ d=q^j*u) :
    FreeK A k ↔ ∀ j r, r<q^j → UnitFree (Slice A (q^j) r) k q := by
  constructor
  · intro h j r _ x d hd _ hslice
    have hm : 0<q^j := Nat.pow_pos (by omega)
    exact h (r+q^j*x) (q^j*d) (Nat.mul_pos hm hd)
      ((divisible_step_iff A k (q^j) r x d).mpr hslice)
  · intro h x d hd hit
    rcases factor d hd with ⟨j,u,hu,hmod,e⟩
    have hm : 0<q^j := Nat.pow_pos (by omega)
    have hx := Nat.mod_add_div x (q^j)
    have hit' : Occurs A k (x%(q^j)+q^j*(x/(q^j))) ((q^j)*u) := by
      rw [hx, ← e]
      exact hit
    exact h j (x%(q^j)) (Nat.mod_lt _ hm) (x/(q^j)) u hu hmod
      ((divisible_step_iff A k (q^j) (x%(q^j)) (x/(q^j)) u).mp hit')

/-- Elementary factorization by repeated exact division, valid even for composite bases. -/
theorem factor_into_level (q d : Nat) (hq : 1<q) (hd : 0<d) :
    ∃ j u, 0<u ∧ u%q ≠ 0 ∧ d=q^j*u := by
  by_cases he : d%q=0
  · have hdiv := Nat.mod_add_div d q
    rw [he, Nat.zero_add] at hdiv
    have ht : 0<d/q := by
      by_cases hz : 0 < d/q
      · exact hz
      have hzero : d/q=0 := Nat.le_antisymm (Nat.le_of_not_gt hz) (Nat.zero_le _)
      simp [hzero] at hdiv
      omega
    have hlt : d/q<d := Nat.div_lt_self hd hq
    rcases factor_into_level q (d/q) hq ht with ⟨j,u,hu,hn,eq⟩
    refine ⟨j+1,u,hu,hn,?_⟩
    calc
      d = q*(d/q) := hdiv.symm
      _ = q*(q^j*u) := by rw [eq]
      _ = q^(j+1)*u := by rw [Nat.pow_succ]; ac_rfl
  · exact ⟨0,d,hd,he,by simp⟩
termination_by d

theorem free_exact_residue_stack (A : SetN) (k q : Nat) (hq : 1<q) :
    FreeK A k ↔ ∀ j r, r<q^j → UnitFree (Slice A (q^j) r) k q :=
  free_iff_residue_stack A k q hq (fun d hd => factor_into_level q d hq hd)

/-- A future obligation is a completed prefix missing only its last vertex.
    The full progression has l+2 terms, its present prefix has l+1 terms. -/
def Pending (A : SetN) (l D n w : Nat) : Prop :=
  ∃ x d, 0<d ∧ d≤D ∧ x+l*d<n ∧ x+(l+1)*d=w ∧ Occurs A (l+1) x d

theorem general_future_mask_update (A : SetN) (l D n j : Nat) :
    Pending A l D (n+1) (n+1+j) ↔
      Pending A l D n (n+1+j) ∨
      (j+1≤D ∧ ∃ x, x+l*(j+1)=n ∧ Occurs A (l+1) x (j+1)) := by
  constructor
  · intro ⟨x,d,hd,hD,ht,he,ho⟩
    by_cases old : x+l*d<n
    · exact Or.inl ⟨x,d,hd,hD,old,he,ho⟩
    · have hmid : x+l*d=n := by omega
      rw [Nat.add_mul, Nat.one_mul] at he
      have e : d=j+1 := by omega
      subst d
      exact Or.inr ⟨hD,x,hmid,ho⟩
  · intro h
    rcases h with ⟨x,d,hd,hD,ht,he,ho⟩ | ⟨hD,x,hx,ho⟩
    · exact ⟨x,d,hd,hD,by omega,he,ho⟩
    · refine ⟨x,j+1,by omega,hD,by omega,?_,ho⟩
      rw [Nat.add_mul, Nat.one_mul]
      omega

theorem general_future_bounded (A : SetN) (l D n w : Nat) (h : n+D≤w) :
    ¬ Pending A l D n w := by
  intro ⟨x,d,hd,hD,ht,he,_⟩
  rw [Nat.add_mul, Nat.one_mul] at he
  omega


/-- Subtracting floors from an arithmetic sequence turns its second difference
    into the difference of two consecutive carries. -/
theorem residue_carry_identity (P x y z j k l : Int) (h : x+z=2*y) :
    (x-P*j)+(z-P*l)-2*(y-P*k) = P*((k-j)-(l-k)) := by
  simp only [Int.mul_sub]
  omega

theorem carry_cannot_repeat_over_flat_run (a b c d : Int)
    (ha : 0≤a) (hd : d≤1) (h1 : b-a=1) (flat : c=b) :
    d-c ≠ 1 := by omega


def EvenMixedSafe (A : SetN) : Prop :=
  ∀ u v o : Nat, u<v → u+v=2*o+1 → A (2*u) → A (2*v) → A (2*o+1) → False

def OddMixedSafe (A : SetN) : Prop :=
  ∀ u v e : Nat, u<v → u+v+1=2*e → A (2*u+1) → A (2*v+1) → A (2*e) → False

theorem three_iff_two_interfaces (A : SetN) :
    FreeK A 3 ↔
      FreeK (Slice A 2 0) 3 ∧ FreeK (Slice A 2 1) 3 ∧
      EvenMixedSafe A ∧ OddMixedSafe A := by
  constructor
  · intro h
    have fibers (r : Nat) : FreeK (Slice A 2 r) 3 := by
      intro x d hd hh
      exact h (r+2*x) (2*d) (by omega) ((divisible_step_iff A 3 2 r x d).mpr hh)
    refine ⟨fibers 0,fibers 1,?_,?_⟩
    · intro u v o huv eq hu hv ho
      apply h (2*u) (v-u) (by omega)
      intro i hi
      have options : i=0 ∨ i=1 ∨ i=2 := by omega
      rcases options with h0 | h1 | h2
      · rw [h0]; simpa using hu
      · rw [h1, show 2*u+1*(v-u)=2*o+1 by omega]; exact ho
      · rw [h2, show 2*u+2*(v-u)=2*v by omega]; exact hv
    · intro u v e huv eq hu hv he
      apply h (2*u+1) (v-u) (by omega)
      intro i hi
      have options : i=0 ∨ i=1 ∨ i=2 := by omega
      rcases options with h0 | h1 | h2
      · rw [h0]; simpa using hu
      · rw [h1, show 2*u+1+1*(v-u)=2*e by omega]; exact he
      · rw [h2, show 2*u+1+2*(v-u)=2*v+1 by omega]; exact hv
  · intro ⟨he,ho,hem,hom⟩ x d hd hit
    by_cases hd0 : d%2=0
    · have ed : 2*(d/2)=d := by omega
      by_cases hx0 : x%2=0
      · have ex : 0+2*(x/2)=x := by omega
        have hh : Occurs A 3 (0+2*(x/2)) (2*(d/2)) := by rw [ex,ed]; exact hit
        exact he (x/2) (d/2) (by omega) ((divisible_step_iff A 3 2 0 (x/2) (d/2)).mp hh)
      · have ex : 1+2*(x/2)=x := by omega
        have hh : Occurs A 3 (1+2*(x/2)) (2*(d/2)) := by rw [ex,ed]; exact hit
        exact ho (x/2) (d/2) (by omega) ((divisible_step_iff A 3 2 1 (x/2) (d/2)).mp hh)
    · have h0 := hit 0 (by decide)
      have h1 := hit 1 (by decide)
      have h2 := hit 2 (by decide)
      by_cases hx0 : x%2=0
      · apply hem (x/2) (x/2+d) (x/2+d/2) (by omega) (by omega)
        · rwa [show 2*(x/2)=x+0*d by omega]
        · rwa [show 2*(x/2+d)=x+2*d by omega]
        · rwa [show 2*(x/2+d/2)+1=x+1*d by omega]
      · apply hom (x/2) (x/2+d) (x/2+d/2+1) (by omega) (by omega)
        · rwa [show 2*(x/2)+1=x+0*d by omega]
        · rwa [show 2*(x/2+d)+1=x+2*d by omega]
        · rwa [show 2*(x/2+d/2+1)=x+1*d by omega]



def PrefixSafeK (A : SetN) (l D n : Nat) : Prop :=
  ∀ x d, 0<d → d≤D → x+(l+1)*d<n → Occurs A (l+2) x d → False

theorem general_accept_iff (A : SetN) (l D n : Nat) (safe : PrefixSafeK A l D n) :
    PrefixSafeK A l D (n+1) ↔ ¬ (A n ∧ Pending A l D n n) := by
  constructor
  · intro h ⟨hx,x,d,hd,hD,ht,he,ho⟩
    apply h x d hd hD (by omega)
    intro i hi
    by_cases old : i<l+1
    · exact ho i old
    · have hl : i=l+1 := by omega
      rwa [hl,he]
  · intro h x d hd hD hs hit
    by_cases old : x+(l+1)*d<n
    · exact safe x d hd hD old hit
    · have e : x+(l+1)*d=n := by omega
      have hx := hit (l+1) (by omega)
      rw [e] at hx
      have dh : x+l*d<n := by
        rw [Nat.add_mul, Nat.one_mul] at e
        omega
      exact h ⟨hx,x,d,hd,hD,dh,e,fun i hi => hit i (by omega)⟩

#print axioms general_accept_iff
def fourDigits : List Nat := [0,1,2,4,5,12,13,14,16,17]

set_option maxRecDepth 5000 in
set_option maxHeartbeats 3000000 in
theorem cyclic_four_digits : ∀ x d : Fin 36, 0<d.val →
    ¬ ((x.val)%36 ∈ fourDigits ∧ (x.val+d.val)%36 ∈ fourDigits ∧
       (x.val+2*d.val)%36 ∈ fourDigits ∧ (x.val+3*d.val)%36 ∈ fourDigits) := by decide

#print axioms cyclic_four_digits
#print axioms three_iff_two_interfaces
#print axioms residue_carry_identity
#print axioms carry_cannot_repeat_over_flat_run
#print axioms interface_at_index
#print axioms crossing_interface_iff
#print axioms divisible_step_iff
#print axioms factor_into_level
#print axioms free_exact_residue_stack
#print axioms general_future_mask_update
#print axioms general_future_bounded
end Erdos142Decomposition
