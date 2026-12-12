import Lean

namespace Erdos142.MidpointSampling

def phase (N r x : Nat) : Nat := (r*x)%N

-- Adding N² to the signed exposing functional gives this natural score
-- on least nonnegative residues. The threshold is unaffected.
def exposureScore (N r n x : Nat) : Nat :=
  phase N r x + N * (N - phase N n x)

theorem scaled_phase (g n r j : Nat) :
    phase (g*n) r (g*j) = g * phase n r j := by
  unfold phase
  rw [show r*(g*j) = g*(r*j) by ac_rfl]
  exact Nat.mul_mod_mul_left g (r*j) n

theorem kernel_phase (g n x : Nat) :
    phase (g*n) n x = n * (x%g) := by
  unfold phase
  rw [Nat.mul_comm g n]
  exact Nat.mul_mod_mul_left n x g

theorem inverse_cancel (n r s j : Nat)
    (hi : (s*r)%n = 1) (hj : j < n) :
    (s*((r*j)%n))%n = j := by
  calc
    (s*((r*j)%n))%n = ((s%n)*((r*j)%n))%n := by
      rw [Nat.mul_mod s ((r*j)%n) n, Nat.mod_mod]
    _ = (s*(r*j))%n := (Nat.mul_mod s (r*j) n).symm
    _ = ((s*r)*j)%n := by rw [Nat.mul_assoc]
    _ = j := by rw [Nat.mul_mod (s*r) j n, hi, Nat.one_mul,
                      Nat.mod_mod, Nat.mod_eq_of_lt hj]

/-- A two-phase functional has a unique maximum at g*k. The modular
inverse and negative-inverse identities are the explicit arithmetic
certificates for the chosen frequency; their existence is a separate
elementary coprimality argument in the manuscript. -/
theorem expose_nonzero (g n r s k x : Nat)
    (hg : 0 < g) (hn : 1 < n) (hk : k < n)
    (hi : (s*r)%n = 1)
    (htarget : (r*k)%n = n-1)
    (hx : x < g*n) (hne : x ≠ g*k) :
    exposureScore (g*n) r n x <
      exposureScore (g*n) r n (g*k) := by
  have hN : 0 < g*n := Nat.mul_pos hg (by omega)
  have hp : phase (g*n) n (g*k) = 0 := by
    rw [kernel_phase, Nat.mul_mod_right, Nat.mul_zero]
  have htarget' : phase (g*n) r (g*k) = g*(n-1) := by
    rw [scaled_phase]
    exact congrArg (fun t => g*t) htarget
  unfold exposureScore
  rw [hp, Nat.sub_zero, htarget']
  by_cases hz : x%g = 0
  · let j := x/g
    have heq : x = g*j := by
      have h := Nat.mod_add_div x g
      rw [hz, Nat.zero_add] at h
      exact h.symm
    have hj : j < n := by
      by_cases h : j < n
      · exact h
      · have hle : n ≤ j := by omega
        have hm := Nat.mul_le_mul_left g hle
        rw [← heq] at hm
        omega
    have hne' : j ≠ k := by
      intro h
      exact hne (heq.trans (congrArg (fun t => g*t) h))
    have hrne : (r*j)%n ≠ n-1 := by
      intro h
      have he : (r*j)%n = (r*k)%n := h.trans htarget.symm
      have he' : (s*((r*j)%n))%n = (s*((r*k)%n))%n :=
        congrArg (fun t => (s*t)%n) he
      rw [inverse_cancel n r s j hi hj, inverse_cancel n r s k hi hk] at he'
      exact hne' he'
    have hlt : (r*j)%n < n-1 := by
      have hmod := Nat.mod_lt (r*j) (show 0 < n by omega)
      omega
    have hmul := Nat.mul_lt_mul_of_pos_left hlt hg
    rw [heq, scaled_phase, kernel_phase, Nat.mul_mod_right,
        Nat.mul_zero, Nat.sub_zero]
    unfold phase
    omega
  · have hphase : 0 < phase (g*n) n x := by
      rw [kernel_phase]
      exact Nat.mul_pos (by omega) (by omega)
    have hmod : phase (g*n) r x < g*n := Nat.mod_lt _ hN
    have hle : g*n - phase (g*n) n x ≤ g*n-1 := by omega
    have hm := Nat.mul_le_mul_left (g*n) hle
    have hs : (g*n)*(g*n-1) + g*n = (g*n)*(g*n) := by
      rw [← Nat.mul_succ]
      have h : g*n-1+1 = g*n := by omega
      exact congrArg (fun v => (g*n)*v) h
    omega

-- A common finite row must carry strict excess if the total credit
-- exceeds the total charge. Probabilities and rational scores may be
-- cleared to common integer denominators before applying this lemma.
structure SampleRow where
  credit : Nat
  charge : Nat

theorem positive_sample (xs : List SampleRow)
    (h : (xs.map SampleRow.charge).sum < (xs.map SampleRow.credit).sum) :
    ∃ row ∈ xs, row.charge < row.credit := by
  induction xs with
  | nil => simp at h
  | cons row tail ih =>
    simp only [List.map_cons, List.sum_cons] at h
    by_cases hp : row.charge < row.credit
    · exact ⟨row, by simp, hp⟩
    · obtain ⟨other, hm, hc⟩ := ih (by omega)
      exact ⟨other, by simp [hm], hc⟩

#print axioms scaled_phase
#print axioms kernel_phase
#print axioms inverse_cancel
#print axioms expose_nonzero
#print axioms positive_sample

end Erdos142.MidpointSampling
