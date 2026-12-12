import Lean

namespace Erdos142

abbrev Pred := Nat → Prop

def Free (A : Pred) : Prop :=
  ∀ x d : Nat, 0 < d → A x → A (x + d) → A (x + 2*d) → False

def Edge (A : Pred) (d x y : Nat) : Prop :=
  A x ∧ A y ∧ (x + d = y ∨ y + d = x)

def Matching (A : Pred) (d : Nat) : Prop :=
  ∀ x y z, Edge A d x y → Edge A d x z → y = z

theorem free_iff_step_matching (A : Pred) :
    Free A ↔ ∀ d, 0 < d → Matching A d := by
  constructor
  · intro h d hd x y z ⟨hx, hy, hxy⟩ ⟨_, hz, hxz⟩
    rcases hxy with hxy | hyx <;> rcases hxz with hxz | hzx
    · omega
    · have h₁ : A (z+d) := by simpa only [hzx] using hx
      have h₂ : A (z+2*d) := by
        have e : z+2*d = y := by omega
        simpa only [e] using hy
      exact False.elim (h z d hd hz h₁ h₂)
    · have h₁ : A (y+d) := by simpa only [hyx] using hx
      have h₂ : A (y+2*d) := by
        have e : y+2*d = z := by omega
        simpa only [e] using hz
      exact False.elim (h y d hd hy h₁ h₂)
    · omega
  · intro h x d hd hx hy hz
    have h₁ : Edge A d (x+d) x := ⟨hy, hx, Or.inr rfl⟩
    have h₂ : Edge A d (x+d) (x+2*d) := ⟨hy, hz, Or.inl (by omega)⟩
    have e := h d hd _ _ _ h₁ h₂
    omega

def ShortFree (A : Pred) (D : Nat) : Prop :=
  ∀ x d : Nat, 0 < d → d ≤ D → A x → A (x+d) → A (x+2*d) → False

theorem window_free {A : Pred} {D t : Nat} (h : ShortFree A D) :
    Free (fun x => A x ∧ t ≤ x ∧ x ≤ t+2*D) := by
  intro x d hd hx hy hz
  have hlo := hx.2.1
  have hhi := hz.2.2
  exact h x d hd (by omega) hx.1 hy.1 hz.1

theorem periodic_padding {A : Pred} {D : Nat} (h : Free A)
    (hw : ∀ x, A x → x ≤ 2*D) :
    ShortFree (fun x => A (x % (3*D+1))) D := by
  intro x d hd hdD hx hy hz
  have step (u : Nat) (hu : A (u % (3*D+1))) :
      (u+d) % (3*D+1) = u % (3*D+1) + d := by
    have hb := hw (u % (3*D+1)) hu
    have hdP : d < 3*D+1 := by omega
    have hsum : u % (3*D+1) + d < 3*D+1 := by omega
    calc
      (u+d) % (3*D+1) = (u % (3*D+1) + d % (3*D+1)) % (3*D+1) :=
        Nat.add_mod u d (3*D+1)
      _ = (u % (3*D+1) + d) % (3*D+1) :=
        congrArg (fun z => (u % (3*D+1) + z) % (3*D+1)) (Nat.mod_eq_of_lt hdP)
      _ = u % (3*D+1) + d := Nat.mod_eq_of_lt hsum
  have hy' : A (x % (3*D+1) + d) := by simpa only [step x hx] using hy
  have he : (x+2*d) % (3*D+1) = x % (3*D+1) + 2*d := by
    rw [show x+2*d = x+d+d by omega, step (x+d) hy, step x hx]
    omega
  have hz' : A (x % (3*D+1) + 2*d) := by simpa only [he] using hz
  exact h (x % (3*D+1)) d hd hx hy' hz'

def prefixSum (a : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => prefixSum a n + a n

/-- A local step certificate telescopes for every finite walk. -/
theorem telescope (a h : Nat → Int)
    (step : ∀ n, a n ≤ h (n+1) - h n) (N : Nat) :
    prefixSum a N ≤ h N - h 0 := by
  induction N with
  | zero => simp [prefixSum]
  | succ n ih =>
    have hn := step n
    change prefixSum a n + a n ≤ h (n+1) - h 0
    omega

/-- Padding a locally admissible block of arbitrary length preserves admissibility. -/
theorem periodic_padding_short {A : Pred} {D L : Nat} (h : ShortFree A D)
    (hw : ∀ x, A x → x < L) :
    ShortFree (fun x => A (x % (L+D))) D := by
  intro x d hd hdD hx hy hz
  have step (u : Nat) (hu : A (u % (L+D))) :
      (u+d) % (L+D) = u % (L+D) + d := by
    have hb := hw (u % (L+D)) hu
    have hdP : d < L+D := by omega
    have hsum : u % (L+D) + d < L+D := by omega
    calc
      (u+d) % (L+D) = (u % (L+D) + d % (L+D)) % (L+D) := Nat.add_mod u d (L+D)
      _ = (u % (L+D) + d) % (L+D) :=
        congrArg (fun z => (u % (L+D) + z) % (L+D)) (Nat.mod_eq_of_lt hdP)
      _ = u % (L+D) + d := Nat.mod_eq_of_lt hsum
  have hy' : A (x % (L+D) + d) := by simpa only [step x hx] using hy
  have he : (x+2*d) % (L+D) = x % (L+D) + 2*d := by
    rw [show x+2*d = x+d+d by omega, step (x+d) hy, step x hx]
    omega
  have hz' : A (x % (L+D) + 2*d) := by simpa only [he] using hz
  exact h (x % (L+D)) d hd hdD hx hy' hz'

def leftPoints : List Nat := [0,1,4,5,11,13]
def rightPoints : List Nat := [0,1,2,6,10,13]

theorem left_points_free : Free (fun x => x ∈ leftPoints) := by
  intro x d hd hx hy hz
  simp [leftPoints] at hx hy hz
  omega

theorem right_points_not_free : ¬ Free (fun x => x ∈ rightPoints) := by
  intro h
  exact h 0 1 (by decide) (by decide) (by decide) (by decide)

def positiveDifferences (points : List Nat) : List Nat :=
  points.flatMap (fun x => (points.filter (fun y => x < y)).map (fun y => y-x))

theorem equal_difference_counts : ∀ d : Fin 14,
    (positiveDifferences leftPoints).count d.val =
      (positiveDifferences rightPoints).count d.val := by decide

#print axioms periodic_padding_short
#print axioms left_points_free
#print axioms right_points_not_free
#print axioms equal_difference_counts
#print axioms free_iff_step_matching
#print axioms window_free
#print axioms periodic_padding
#print axioms telescope
end Erdos142
