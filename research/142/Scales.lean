import Lean

namespace Erdos142Scales

def DigitOk (x b : Nat) : Prop := (x/b)%3 ≠ 2

/-- Three distinct residues appear whenever the normalized step is nonzero. -/
theorem ternary_step_obstruction (x d : Nat) (hd : d%3 ≠ 0)
    (hx : x%3 ≠ 2) (hy : (x+d)%3 ≠ 2) : (x+2*d)%3=2 := by
  have bx : x%3=0 ∨ x%3=1 := by omega
  have bd : d%3=1 ∨ d%3=2 := by omega
  rw [Nat.add_mod x d 3] at hy
  rw [Nat.add_mod x (2*d) 3, Nat.mul_mod 2 d 3]
  change (x%3 + (2 * (d%3))%3)%3=2
  rcases bx with ex | ex <;> rcases bd with ed | ed <;> simp [ex,ed] at hy ⊢

/-- A residue class gives a witness whenever the test misses multiples of its modulus. -/
theorem missing_modulus_certificate (x d q : Nat)
    (hd : d%q ≠ 0) (hx : x%q=0) : (x+d)%q ≠ 0 := by
  rw [Nat.add_mod x d q, hx, Nat.zero_add, Nat.mod_mod]
  exact hd

theorem dyadic_steps_miss_ternary (n : Nat) : (2^n)%3 ≠ 0 := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [Nat.pow_succ, Nat.mul_mod (2^n) 2 3]
    change ((2^n)%3 * 2)%3 ≠ 0
    omega

/-- A step b*d changes the digit determined by quotienting by b. -/
theorem selected_digit_certificate {b x d : Nat} (hb : 0<b) (hd : d%3 ≠ 0)
    (hx : DigitOk x b) (hy : DigitOk (x+b*d) b) :
    ¬ DigitOk (x+2*(b*d)) b := by
  have h1 : (x+b*d)/b = x/b+d := by
    exact Nat.add_mul_div_left x d hb
  have h2 : (x+2*(b*d))/b = x/b+2*d := by
    have he : 2*(b*d)=b*(2*d) := by
      calc
        2*(b*d) = (2*b)*d := (Nat.mul_assoc 2 b d).symm
        _ = (b*2)*d := by rw [Nat.mul_comm 2 b]
        _ = b*(2*d) := Nat.mul_assoc b 2 d
    rw [he]
    exact Nat.add_mul_div_left x (2*d) hb
  show ¬ ((x+2*(b*d))/b%3 ≠ 2)
  rw [h2]
  exact fun h => h (ternary_step_obstruction (x/b) d hd hx (by simpa [DigitOk,h1] using hy))

/-- Integer numerator of p-m*p^3 when p=1/(2*k); sampling itself is written. -/
theorem sparse_budget_numerator (k m : Nat) (h : m≤k*k) :
    3*(k*k) ≤ 4*(k*k)-m := by omega

def run {S : Type} (step : S → Bool → Option S) : S → List Bool → Option S
  | s, [] => some s
  | s, b::ws => (step s b).bind (fun t => run step t ws)

theorem run_append {S : Type} (step : S → Bool → Option S)
    (xs ys : List Bool) (s : S) :
    run step s (xs++ys) = (run step s xs).bind (fun t => run step t ys) := by
  induction xs generalizing s with
  | nil => rfl
  | cons b bs ih =>
    simp only [List.cons_append, run]
    cases step s b with
    | none => rfl
    | some t => exact ih t

/-- Once a prefix of length H resets the surviving state, language equality is
    completely determined by words of length at most H. -/
theorem finite_lookahead {S : Type} (step : S → Bool → Option S) (H : Nat)
    (s t : S)
    (reset : ∀ w a b, w.length=H →
       run step s w=some a → run step t w=some b → a=b)
    (agree : ∀ w : List Bool, w.length≤H →
       (run step s w).isSome=(run step t w).isSome) :
    ∀ w : List Bool, (run step s w).isSome=(run step t w).isSome := by
  intro w
  by_cases h : w.length≤H
  · exact agree w h
  · have hp : (w.take H).length=H := by simp [List.length_take, Nat.min_eq_left (by omega : H≤w.length)]
    rw [← List.take_append_drop H w, run_append, run_append]
    have ha := agree (w.take H) (by omega)
    cases es : run step s (w.take H) with
    | none =>
      cases et : run step t (w.take H) with
      | none => rfl
      | some a => simp [es,et] at ha
    | some a =>
      cases et : run step t (w.take H) with
      | none => simp [es,et] at ha
      | some b =>
        have eq := reset (w.take H) a b hp es et
        subst b
        rfl


/-- Positive integer slack pays for any non-tight edge. -/
theorem non_tight_edge_budget (w stepCount p q hStart hEnd nonTight : Int)
    (h : nonTight ≤ hEnd-hStart-q*w+p*stepCount) :
    nonTight + q*w ≤ p*stepCount + hEnd-hStart := by omega

def weightProduct (w : Nat → Nat) : Nat → Nat
  | 0 => 1
  | n+1 => weightProduct w n * w n

theorem square_potential (w h : Nat → Nat) (L n : Nat)
    (step : ∀ i, w i * w i * h i ≤ L * h (i+1)) :
    weightProduct w n * weightProduct w n * h 0 ≤ L^n * h n := by
  induction n with
  | zero => simp [weightProduct]
  | succ n ih =>
    change (weightProduct w n * w n)*(weightProduct w n*w n)*h 0 ≤ L^(n+1)*h (n+1)
    calc
      (weightProduct w n * w n)*(weightProduct w n*w n)*h 0 =
        (weightProduct w n * weightProduct w n * h 0)*(w n*w n) := by ac_rfl
      _ ≤ (L^n * h n)*(w n*w n) := Nat.mul_le_mul_right _ ih
      _ = L^n * (w n*w n * h n) := by ac_rfl
      _ ≤ L^n * (L * h (n+1)) := Nat.mul_le_mul_left _ (step n)
      _ = L^(n+1)*h (n+1) := by rw [Nat.pow_succ, Nat.mul_assoc]


/-- If two consecutive radix-two alphabets are full, fixing other digits
    exposes a forbidden progression at their common position weight. -/
theorem adjacent_full_binary_progression (A : Nat → Prop) (b P : Nat)
    (hp : 0<P)
    (full : ∀ u v : Nat, u≤1 → v≤1 → A (b+P*(u+2*v))) :
    ∃ x d, 0<d ∧ A x ∧ A (x+d) ∧ A (x+2*d) := by
  refine ⟨b,P,hp,?_,?_,?_⟩
  · simpa using full 0 0 (by decide) (by decide)
  · simpa using full 1 0 (by decide) (by decide)
  · simpa [Nat.mul_comm] using full 0 1 (by decide) (by decide)


def isum (a : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => isum a n + a n

theorem nontight_count (cost h : Nat → Int)
    (H : ∀ i, cost i ≤ h (i+1) - h i) (n : Nat) :
    isum (fun i => if cost i < h (i+1) - h i then 1 else 0) n +
      isum cost n ≤ h n - h 0 := by
  induction n with
  | zero => simp [isum]
  | succ k ih =>
    have hk := H k
    by_cases hn : cost k < h (k+1) - h k
    · simp only [isum, if_pos hn]
      omega
    · simp only [isum, if_neg hn]
      omega

theorem block_count (count : Nat → Nat) (C : Nat)
    (base : count 0≤1) (step : ∀ j, count (j+1)≤C*count j) (j : Nat) :
    count j≤C^j := by
  induction j with
  | zero => simpa using base
  | succ k ih =>
    calc
      count (k+1) ≤ C*count k := step k
      _ ≤ C*(C^k) := Nat.mul_le_mul_left _ ih
      _ = C^(k+1) := by rw [Nat.pow_succ, Nat.mul_comm]


/-- Reversal reduces nonzero steps in a periodic word to its half-period. -/
theorem half_period_suffices (A : Nat → Prop) (q : Nat)
    (period : ∀ x, A (x+q) ↔ A x)
    (short : ∀ x d, 0<d → d≤q/2 → A x → A (x+d) → A (x+2*d) → False) :
    ∀ x d, 0<d → d<q → A x → A (x+d) → A (x+2*d) → False := by
  intro x d hd hq hx hy hz
  by_cases near : d ≤ q/2
  · exact short x d hd near hx hy hz
  · have e1 : x+2*d+(q-d)=x+d+q := by omega
    have e2 : x+2*d+2*(q-d)=(x+q)+q := by omega
    exact short (x+2*d) (q-d) (by omega) (by omega) hz
      (by rw [e1]; exact (period (x+d)).mpr hy)
      (by rw [e2]; exact (period (x+q)).mpr ((period x).mpr hx))

#print axioms half_period_suffices
#print axioms nontight_count
#print axioms block_count
#print axioms adjacent_full_binary_progression
#print axioms square_potential
#print axioms non_tight_edge_budget
#print axioms ternary_step_obstruction
#print axioms missing_modulus_certificate
#print axioms dyadic_steps_miss_ternary
#print axioms selected_digit_certificate
#print axioms sparse_budget_numerator
#print axioms finite_lookahead

end Erdos142Scales
