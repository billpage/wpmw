import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# How many worlds it takes (docs/supplement/worlds_benchmarks.md, label WB2)

  * `weights_cauchy`: worlds are distributed over places `i` with density `n i < 1`, and add their packets with any
    weights `w i`. A world's packet has the part `w √n` along the exact state and `w √(1 - n)` across it. The square
    of the mean of the first is at most the mean square of the second times `∑ n² / (1 - n)` (Cauchy and Schwarz,
    for finitely many places).
-/

namespace Wpmw.WorldsBenchmarks

theorem weights_cauchy {ι : Type*} (s : Finset ι) (n w : ι → ℝ) (h0 : ∀ i ∈ s, 0 ≤ n i)
    (h1 : ∀ i ∈ s, n i < 1) :
    (∑ i ∈ s, n i * (w i * √(n i))) ^ 2
      ≤ (∑ i ∈ s, n i * (w i ^ 2 * (1 - n i))) * ∑ i ∈ s, n i ^ 2 / (1 - n i) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => √(n i) * w i * √(1 - n i))
    (fun i => n i / √(1 - n i))
  have e1 : ∑ i ∈ s, (√(n i) * w i * √(1 - n i)) * (n i / √(1 - n i))
      = ∑ i ∈ s, n i * (w i * √(n i)) :=
    Finset.sum_congr rfl fun i hi => by
      have : √(1 - n i) ≠ 0 := (Real.sqrt_pos.mpr (sub_pos.mpr (h1 i hi))).ne'
      field_simp
  have e2 : ∑ i ∈ s, (√(n i) * w i * √(1 - n i)) ^ 2 = ∑ i ∈ s, n i * (w i ^ 2 * (1 - n i)) :=
    Finset.sum_congr rfl fun i hi => by
      rw [mul_pow, mul_pow, Real.sq_sqrt (h0 i hi), Real.sq_sqrt (sub_pos.mpr (h1 i hi)).le]; ring
  have e3 : ∑ i ∈ s, (n i / √(1 - n i)) ^ 2 = ∑ i ∈ s, n i ^ 2 / (1 - n i) :=
    Finset.sum_congr rfl fun i hi => by
      rw [div_pow, Real.sq_sqrt (sub_pos.mpr (h1 i hi)).le]
  rw [← e1, ← e2, ← e3]; exact h

end Wpmw.WorldsBenchmarks
