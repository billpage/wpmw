import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# How many worlds it takes (docs/supplement/worlds_benchmarks.md, label WB2)

  * `weights_cauchy`: for worlds distributed over places `i` with chances `n i`, and any weights `w i`,
    `(E[w √n])² ≤ E[w²] · ∑ n²` (Cauchy and Schwarz, for finitely many places).
  * `overlap_bound`: the algebra that turns this into a bound on the overlap. `c` is the mean of `w √n`, `m` the
    squared length of the mean contribution of a world, `e` the mean of `w²`, `σ` the mean of `n`, `N` the number
    of worlds. The right-hand side is the mean squared length of the company, divided by `N²`.
-/

namespace Wpmw.WorldsBenchmarks

theorem weights_cauchy {ι : Type*} (s : Finset ι) (n w : ι → ℝ) (hn : ∀ i ∈ s, 0 ≤ n i) :
    (∑ i ∈ s, n i * (w i * √(n i))) ^ 2 ≤ (∑ i ∈ s, n i * w i ^ 2) * ∑ i ∈ s, n i ^ 2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => √(n i) * w i) n
  have h1 : ∑ i ∈ s, (√(n i) * w i) * n i = ∑ i ∈ s, n i * (w i * √(n i)) :=
    Finset.sum_congr rfl fun i _ => by ring
  have h2 : ∑ i ∈ s, (√(n i) * w i) ^ 2 = ∑ i ∈ s, n i * w i ^ 2 :=
    Finset.sum_congr rfl fun i hi => by rw [mul_pow, Real.sq_sqrt (hn i hi)]
  rw [← h1, ← h2]; exact h

theorem overlap_bound (c m e σ N : ℝ) (hm : c ^ 2 ≤ m) (hσ : 0 < σ)
    (he : c ^ 2 ≤ e * σ) (hN : 1 ≤ N) :
    c ^ 2 * (1 + (1 / σ - 1) / N) ≤ (1 - 1 / N) * m + e / N := by
  have hN0 : 0 < N := by linarith
  have h1 : 0 ≤ 1 - 1 / N := by
    rw [sub_nonneg, div_le_one hN0]; exact hN
  have h2 : c ^ 2 / σ ≤ e := by rwa [div_le_iff₀ hσ]
  have h3 : c ^ 2 / σ / N ≤ e / N := by gcongr
  have h4 := mul_le_mul_of_nonneg_left hm h1
  have h5 : c ^ 2 * (1 + (1 / σ - 1) / N) = (1 - 1 / N) * c ^ 2 + c ^ 2 / σ / N := by
    field_simp; ring
  linarith

end Wpmw.WorldsBenchmarks
