import Lean

namespace Erdos142Routes

abbrev SetN := Nat → Prop

def Free (A : SetN) : Prop :=
  ∀ x d : Nat, 0 < d → A x → A (x+d) → A (x+2*d) → False

def IsCenter (A : SetN) (y : Nat) : Prop :=
  ∃ x d : Nat, 0 < d ∧ x+d=y ∧ A x ∧ A y ∧ A (y+d)

def CenterPruned (A : SetN) : SetN := fun y => A y ∧ ¬ IsCenter A y

theorem center_pruning_free (A : SetN) : Free (CenterPruned A) := by
  intro x d hd hx hy hz
  exact hy.2 ⟨x,d,hd,rfl,hx.1,hy.1,by
    have eq : x+d+d=x+2*d := by omega
    simpa only [eq] using hz.1⟩

theorem free_has_no_centers {A : SetN} (h : Free A) (y : Nat) :
    ¬ IsCenter A y := by
  rintro ⟨x,d,hd,hy,hx,hmid,hz⟩
  subst y
  exact h x d hd hx hmid (by
    have hsum : x+d+d=x+2*d := by omega
    simpa only [hsum] using hz)

def Short (A : SetN) (D : Nat) : Prop :=
  ∀ x d : Nat, 0 < d → d ≤ D → A x → A (x+d) → A (x+2*d) → False

def CyclicFree (A : SetN) (m : Nat) : Prop :=
  ∀ x y z : Nat, A x → A y → A z → (x+z)%m = (2*y)%m → x=y ∧ y=z

theorem safe_cyclic_embedding {A : SetN} {N m : Nat}
    (hw : ∀ x, A x → x ≤ N) (hm : 2*N < m) :
    Free A ↔ CyclicFree A m := by
  constructor
  · intro h x y z hx hy hz he
    have hh : x+z = 2*y := by
      have hl : x+z < m := by have := hw x hx; have := hw z hz; omega
      have hr : 2*y < m := by have := hw y hy; omega
      simpa only [Nat.mod_eq_of_lt hl, Nat.mod_eq_of_lt hr] using he
    by_cases hxy : x = y
    · exact ⟨hxy, by omega⟩
    · exfalso
      by_cases hlt : x < y
      · exact h x (y-x) (by omega) hx
          (by rwa [show x+(y-x)=y by omega]) (by rwa [show x+2*(y-x)=z by omega])
      · exact h z (y-z) (by omega) hz
          (by rwa [show z+(y-z)=y by omega]) (by rwa [show z+2*(y-z)=x by omega])
  · intro h x d hd hx hy hz
    have he : (x+(x+2*d))%m = (2*(x+d))%m := by
      rw [show x+(x+2*d)=2*(x+d) by omega]
    have hh := h x (x+d) (x+2*d) hx hy hz he
    omega

/-- The consecutive subblocks cut out by three ordered indices have equal mass
    exactly when the corresponding cumulative coordinates form a 3-AP. -/
theorem gap_blocks_iff (p i j k : Nat) (hij : i ≤ j) (hjk : j ≤ k) :
    (p+j)-(p+i) = (p+k)-(p+j) ↔ (p+i)+(p+k)=2*(p+j) := by omega

def GapSafe (cumulative : Nat → Nat) : Prop :=
  ∀ i j k, i < j → j < k →
    cumulative j - cumulative i ≠ cumulative k - cumulative j

theorem increasing_gap_blocks_iff (c : Nat → Nat)
    (hi : ∀ i j, i < j → c i < c j) :
    GapSafe c ↔ Free (fun x => ∃ i, c i = x) := by
  constructor
  · intro h x d hd ⟨i, ei⟩ ⟨j, ej⟩ ⟨k, ek⟩
    have ordered : ∀ a b, c a < c b → a < b := by
      intro a b hab
      by_cases hlt : a < b
      · exact hlt
      · by_cases heq : a = b
        · subst b; omega
        · have hba : b < a := by omega
          have := hi b a hba
          omega
    exact h i j k (ordered i j (by omega)) (ordered j k (by omega)) (by omega)
  · intro h i j k hij hjk he
    have h₁ := hi i j hij
    have h₂ := hi j k hjk
    let d := c j-c i
    have e₁ : c i+d = c j := by dsimp [d]; omega
    have e₂ : c i+2*d = c k := by dsimp [d]; omega
    exact h (c i) d (by dsimp [d]; omega) ⟨i,rfl⟩ ⟨j,e₁.symm⟩ ⟨k,e₂.symm⟩

def MidFree (A : SetN) : Prop :=
  ∀ x y z, A x → A y → A z → x+z=y+y → x=y ∧ y=z

theorem midpoint_iff (A : SetN) : Free A ↔ MidFree A := by
  constructor
  · intro h x y z hx hy hz hh
    by_cases hxy : x < y
    · have e1 : x+(y-x)=y := by omega
      have e2 : x+2*(y-x)=z := by omega
      exact False.elim (h x (y-x) (by omega) hx (by simpa only [e1] using hy)
        (by simpa only [e2] using hz))
    · by_cases hzy : z < y
      · have e1 : z+(y-z)=y := by omega
        have e2 : z+2*(y-z)=x := by omega
        exact False.elim (h z (y-z) (by omega) hz (by simpa only [e1] using hy)
          (by simpa only [e2] using hx))
      · exact ⟨by omega,by omega⟩
  · intro h x d hd hx hy hz
    have e := (h x (x+d) (x+2*d) hx hy hz (by omega)).1
    omega

def NoSteps (A S : SetN) : Prop :=
  ∀ x d, 0 < d → S d → A x → A (x+d) → A (x+2*d) → False
def pullShift (A : SetN) (d : Nat) : SetN := fun x => A (x+d)

theorem triple_intersections_iff (A S : SetN) :
    NoSteps A S ↔ ∀ d, 0 < d → S d →
      ∀ x, ¬ (A x ∧ pullShift A d x ∧ pullShift A (2*d) x) := by
  constructor
  · intro h d hd hs x ⟨hx,hy,hz⟩
    exact h x d hd hs hx hy hz
  · intro h x d hd hs hx hy hz
    exact h d hd hs x ⟨hx,hy,hz⟩

def tally (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => tally f n + f n
def bit (A : Nat → Bool) (x : Nat) : Nat := if A x = true then 1 else 0

private theorem pair_tally (u v : Nat → Nat) (R : Nat)
    (h : ∀ i, i < R → u i + v i ≤ 1) :
    tally u R + tally v R ≤ R := by
  induction R with
  | zero => simp [tally]
  | succ n ih =>
    have hb := ih (fun i hi => h i (by omega))
    have hn := h n (by omega)
    simp only [tally]
    omega

theorem reflected_window_capacity (A : Nat → Bool) {c R : Nat} (hR : R ≤ c)
    (h : Free (fun x => A x = true)) (hc : A c = true) :
    tally (fun i => bit A (c-(i+1))) R
      + tally (fun i => bit A (c+(i+1))) R ≤ R := by
  apply pair_tally
  intro i hi
  have hmid : c-(i+1)+(i+1) = c := by omega
  have hend : c-(i+1)+2*(i+1) = c+(i+1) := by omega
  by_cases hL : A (c-(i+1)) = true
  · have hRight : ¬ A (c+(i+1)) = true := by
      intro hRight
      exact h (c-(i+1)) (i+1) (by omega) hL
        (by simpa only [hmid] using hc) (by simpa only [hend] using hRight)
    simp [bit, hL, hRight]
  · by_cases hRight : A (c+(i+1)) = true <;> simp [bit, hL, hRight]

def affineSlice (A : SetN) (b m : Nat) : SetN := fun x => A (b+m*x)

theorem affine_slice_free {A : SetN} (h : Free A) (b m : Nat) (hm : 0<m) :
    Free (affineSlice A b m) := by
  intro x d hd hx hy hz
  change A (b+m*x) at hx
  change A (b+m*(x+d)) at hy
  change A (b+m*(x+2*d)) at hz
  have h2 : m*(2*d) = 2*(m*d) := by rw [← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
  rw [Nat.mul_add] at hy
  rw [Nat.mul_add, h2] at hz
  exact h (b+m*x) (m*d) (Nat.mul_pos hm hd) hx
    (by simpa only [Nat.add_assoc] using hy) (by simpa only [Nat.add_assoc] using hz)

def OddSafe (A : SetN) : Prop :=
  ∀ x d, d%2=1 → A x → A (x+d) → A (x+2*d) → False

theorem parity_split_iff (A : SetN) :
    Free A ↔ Free (affineSlice A 0 2) ∧ Free (affineSlice A 1 2) ∧ OddSafe A := by
  constructor
  · intro h
    exact ⟨affine_slice_free h 0 2 (by decide), affine_slice_free h 1 2 (by decide),
      fun x d hd hx hy hz => h x d (by omega) hx hy hz⟩
  · intro ⟨he,ho,hs⟩ x d hd hx hy hz
    by_cases hh : d%2 = 1
    · exact hs x d hh hx hy hz
    · have expand (b : Nat) (xb : x%2=b) (hb : Free (affineSlice A b 2)) : False := by
        have h0 : b+2*(x/2) = x := by omega
        have h1 : b+2*(x/2+d/2) = x+d := by omega
        have h2 : b+2*(x/2+2*(d/2)) = x+2*d := by omega
        apply hb (x/2) (d/2) (by omega)
        · change A (b+2*(x/2)); rwa [h0]
        · change A (b+2*(x/2+d/2)); rwa [h1]
        · change A (b+2*(x/2+2*(d/2))); rwa [h2]
      by_cases hx0 : x%2=0
      · exact expand 0 hx0 he
      · exact expand 1 (by omega) ho

def radixProduct (M : Nat) (A B : SetN) : SetN :=
  fun x => ∃ a b, A a ∧ B b ∧ x = M*a+b

private theorem digit_mod {M a b : Nat} (hb : b<M) : (M*a+b)%M=b := by
  calc
    (M*a+b)%M = ((M*a)%M+b%M)%M := Nat.add_mod _ _ _
    _ = b := by rw [Nat.mul_mod M a M]; simp [Nat.mod_eq_of_lt hb]

theorem split_digit_ap {M R x y z u v w : Nat}
    (hx : x≤R) (hy : y≤R) (hz : z≤R) (hM : 2*R<M)
    (hm : M*(u+v)+(x+z) = M*(2*w)+2*y) :
    x+z=2*y ∧ u+v=2*w := by
  have hlow := congrArg (fun a => a%M) hm
  have hb1 : x+z<M := by omega
  have hb2 : 2*y<M := by omega
  change (M*(u+v)+(x+z))%M = (M*(2*w)+2*y)%M at hlow
  rw [digit_mod hb1, digit_mod hb2] at hlow
  have hMpos : 0 < M := by omega
  have hprod : M*(u+v) = M*(2*w) := by omega
  exact ⟨hlow, Nat.eq_of_mul_eq_mul_left hMpos hprod⟩

theorem radix_product_free {M R : Nat} {A B : SetN} (hM : 2*R<M)
    (hA : Free A) (hB : Free B) (bound : ∀ b, B b → b≤R) :
    Free (radixProduct M A B) := by
  intro x d hd hx hy hz
  rcases hx with ⟨u,a,hu,ha,e0⟩
  rcases hy with ⟨w,b,hw,hb,e1⟩
  rcases hz with ⟨v,c,hv,hc,e2⟩
  have hblock : M*(u+v)+(a+c)=M*(2*w)+2*b := by
    simp only [Nat.mul_add, Nat.mul_comm 2 w, Nat.mul_succ, Nat.mul_one, Nat.mul_zero, Nat.zero_add]
    omega
  rcases split_digit_ap (bound a ha) (bound b hb) (bound c hc) hM hblock with ⟨ed,eq⟩
  have euw := ((midpoint_iff A).mp hA u w v hu hw hv (by omega)).1
  have eab := ((midpoint_iff B).mp hB a b c ha hb hc (by omega)).1
  rw [euw,eab] at e0
  omega

def lpPrefix (w : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => lpPrefix w n + w n

theorem fractional_triple_block_bound (w : Nat → Int)
    (h : ∀ i, w i+w (i+1)+w (i+2) ≤ 6) (m : Nat) :
    lpPrefix w (3*m) ≤ 6*(m : Int) := by
  induction m with
  | zero => simp [lpPrefix]
  | succ m ih =>
    rw [show 3*(m+1)=3*m+1+1+1 by omega]
    simp only [lpPrefix]
    have hblock := h (3*m)
    omega

theorem fractional_uniform_feasible :
    ∃ w : Nat → Int, (∀ i, w i=2) ∧
      (∀ i d : Nat, 0<d → w i+w (i+d)+w (i+2*d) ≤ 6) := by
  refine ⟨fun _ => 2, ?_, ?_⟩
  · intro i; rfl
  · intro i d hd; change (2 : Int)+2+2 ≤ 6; decide


/-- Free digit alphabets may or may not pack at full radix; reflection matters. -/
theorem reflected_carry_test :
    Free (fun x => x ∈ ([0,3,4,15,18,19,25,28,29] : List Nat)) ∧
    ¬ Free (fun x => x ∈ ([0,1,4,15,16,19,25,26,29] : List Nat)) := by
  constructor
  · intro x d hd hx hy hz
    simp at hx hy hz
    omega
  · intro h
    exact h 1 14 (by decide) (by decide) (by decide) (by decide)

/-- A certificate for fewer steps is also an upper-bound certificate for all of them. -/
theorem restrict_steps {A S T : SetN} (h : NoSteps A T)
    (hsub : ∀ d, S d → T d) : NoSteps A S :=
  fun x d hd hs hx hy hz => h x d hd (hsub d hs) hx hy hz


/-- Digits are in low-to-high order. Each pair is (radix, endpoint-midpoint defect). -/
def evalDefects : List (Int × Int) → Int
  | [] => 0
  | (m,v)::rest => v + m * evalDefects rest

def Carries : List (Int × Int) → Int → Prop
  | [], c => c = 0
  | (m,v)::rest, c =>
    ∃ next : Int, -1 ≤ next ∧ next ≤ 1 ∧ v+c=m*next ∧ Carries rest next

def ValidRadices : List (Int × Int) → Prop
  | [] => True
  | (m,v)::rest => 2 ≤ m ∧ -2*(m-1) ≤ v ∧ v ≤ 2*(m-1) ∧ ValidRadices rest

theorem bounded_carries_iff (xs : List (Int × Int)) (c : Int)
    (hc0 : -1 ≤ c) (hc1 : c ≤ 1) (hv : ValidRadices xs) :
    Carries xs c ↔ evalDefects xs+c = 0 := by
  induction xs generalizing c with
  | nil => simp [Carries, evalDefects]
  | cons a xs ih =>
    rcases a with ⟨m,v⟩
    rcases hv with ⟨hm,hv0,hv1,hr⟩
    constructor
    · intro hh
      rcases hh with ⟨next,hn0,hn1,e,ht⟩
      have htail := (ih next hn0 hn1 hr).mp ht
      have hneg : next = -evalDefects xs := by omega
      rw [hneg, Int.mul_neg] at e
      change v + m * evalDefects xs + c = 0
      omega
    · intro hh
      change v + m * evalDefects xs + c = 0 at hh
      let next := -evalDefects xs
      have e : v+c=m*next := by dsimp [next]; rw [Int.mul_neg]; omega
      have hn0 : -1 ≤ next := by
        by_cases ok : -1 ≤ next
        · exact ok
        have h2 : next ≤ -2 := by omega
        have hprod := Int.mul_le_mul_of_nonneg_left h2 (by omega : 0 ≤ m)
        rw [show m*(-2)=-2*m by omega] at hprod
        omega
      have hn1 : next ≤ 1 := by
        by_cases ok : next ≤ 1
        · exact ok
        have h2 : 2 ≤ next := by omega
        have hprod := Int.mul_le_mul_of_nonneg_left h2 (by omega : 0 ≤ m)
        rw [show m*2=2*m by omega] at hprod
        omega
      exact ⟨next,hn0,hn1,e,(ih next hn0 hn1 hr).mpr (by dsimp [next]; omega)⟩


def Blocked (A : SetN) (D n k : Nat) : Prop :=
  ∃ x d, 0 < d ∧ d ≤ D ∧ x+d < n ∧ x+2*d=k ∧ A x ∧ A (x+d)

/-- The new future-mask bit comes from an old completion or a pair
    whose midpoint is exactly the bit just appended. -/
theorem future_mask_update (A : SetN) (D n j : Nat) :
    Blocked A D (n+1) (n+1+j) ↔
      Blocked A D n (n+1+j) ∨
        (j+1 ≤ D ∧ j+1 ≤ n ∧ A n ∧ A (n-(j+1))) := by
  constructor
  · intro ⟨x,d,hd,hD,hm,he,hx,hy⟩
    by_cases old : x+d<n
    · exact Or.inl ⟨x,d,hd,hD,old,he,hx,hy⟩
    · have ed : d = j+1 := by omega
      have em : x+d=n := by omega
      have ex : x=n-(j+1) := by omega
      exact Or.inr ⟨by omega,by omega,by simpa only [em] using hy,
        by simpa only [ex] using hx⟩
  · intro h
    rcases h with ⟨x,d,hd,hD,hm,he,hx,hy⟩ | ⟨hj,hn,hmid,hfirst⟩
    · exact ⟨x,d,hd,hD,by omega,he,hx,hy⟩
    · have em : n-(j+1)+(j+1)=n := by omega
      exact ⟨n-(j+1),j+1,by omega,hj,by omega,by omega,hfirst,
        by simpa only [em] using hmid⟩

theorem future_mask_zero_beyond (A : SetN) (D n k : Nat) (h : n+D ≤ k) :
    ¬ Blocked A D n k := by
  intro ⟨x,d,hd,hD,hm,he,_,_⟩
  omega

def PrefixSafe (A : SetN) (D n : Nat) : Prop :=
  ∀ x d, 0<d → d≤D → x+2*d<n → A x → A (x+d) → A (x+2*d) → False

theorem accept_bit_iff (A : SetN) (D n : Nat) (safe : PrefixSafe A D n) :
    PrefixSafe A D (n+1) ↔ ¬ (A n ∧ Blocked A D n n) := by
  constructor
  · intro h ⟨hbit,x,d,hd,hD,hm,he,hx,hy⟩
    exact h x d hd hD (by omega) hx hy (by simpa only [he] using hbit)
  · intro hb x d hd hD ht hx hy hz
    by_cases old : x+2*d<n
    · exact safe x d hd hD old hx hy hz
    · have he : x+2*d=n := by omega
      exact hb ⟨by simpa only [he] using hz, x,d,hd,hD,by omega,he,hx,hy⟩

#print axioms future_mask_update
#print axioms future_mask_zero_beyond
#print axioms accept_bit_iff
#print axioms bounded_carries_iff
#print axioms midpoint_iff
#print axioms triple_intersections_iff
#print axioms reflected_window_capacity
#print axioms affine_slice_free
#print axioms parity_split_iff
#print axioms safe_cyclic_embedding
#print axioms radix_product_free
#print axioms increasing_gap_blocks_iff
#print axioms center_pruning_free
#print axioms fractional_triple_block_bound
#print axioms fractional_uniform_feasible
#print axioms reflected_carry_test
#print axioms restrict_steps
end Erdos142Routes
