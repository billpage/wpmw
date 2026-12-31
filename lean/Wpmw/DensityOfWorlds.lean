import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# The density of worlds and Husimi's function (docs/analysis/opposite_worlds.md §17, labels OW15 to OW17)

  * `current_real_packet` (OW15(c)): a real packet drops out of the current, before the sum over the distance `s`.
  * `parity_ge` (OW16): with chances `c k ≥ 0` of finitely many levels, the sum with alternating signs is at least
    twice the chance of the lowest level less the sum of all. With sum 1 this is `(h/2) W ≥ 2 n - 1`.
  * `window_q`, `window_p`, `window_analytic` (OW17): the window of a world at `(q, p)`, a Gaussian times a wave,
    obeys one linear equation of first order in `q` and `p`. The amplitude is an integral of windows, weighted by the
    wave function, and inherits it (that step is in the note).
  * `clock_from_number` (OW17): the real and imaginary part of that equation, for the logarithm of the amplitude.
-/

namespace Wpmw.DensityOfWorlds

open Complex

/-- `g` is the packet and `g'` its slope, both real; `ψ`, `ψ'` the wave function and its slope. -/
theorem current_real_packet (g g' : ℝ) (ψ ψ' : ℂ) :
    ((starRingEnd ℂ) (g * ψ) * (g' * ψ + g * ψ')).im = g ^ 2 * ((starRingEnd ℂ) ψ * ψ').im := by
  simp only [map_mul, conj_ofReal, mul_im, mul_re, add_re, add_im, conj_re, conj_im, ofReal_re, ofReal_im]
  ring

theorem parity_ge (N : ℕ) (c : ℕ → ℝ) (hc : ∀ k, 0 ≤ c k) :
    2 * c 0 - ∑ k ∈ Finset.range (N + 1), c k ≤ ∑ k ∈ Finset.range (N + 1), (-1) ^ k * c k := by
  induction N with
  | zero => simp; linarith
  | succ N ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ (fun k => (-1) ^ k * c k)]
    have h := hc (N + 1)
    rcases neg_one_pow_eq_or ℝ (N + 1) with e | e <;> rw [e] <;> linarith

/-- What a world at `(q, p)` sees of the place `x`: `v` is the variance of `|g|²`. -/
noncomputable def window (ħ v x q p : ℂ) : ℂ := exp (-(x - q) ^ 2 / (4 * v) - I * p * (x - q) / ħ)

theorem window_q (ħ v x q p : ℂ) :
    HasDerivAt (fun q => window ħ v x q p) (window ħ v x q p * ((x - q) / (2 * v) + I * p / ħ)) q := by
  have h1 : HasDerivAt (fun q : ℂ => x - q) (-1) q := by simpa using (hasDerivAt_id q).const_sub x
  have h2 : HasDerivAt (fun q : ℂ => (x - q) ^ 2) (-2 * (x - q)) q :=
    ((hasDerivAt_pow 2 (x - q)).comp q h1).congr_deriv (by push_cast; ring)
  have h3 : HasDerivAt (fun q : ℂ => -(x - q) ^ 2 / (4 * v) - I * p * (x - q) / ħ)
      (-(-2 * (x - q)) / (4 * v) - I * p * (-1) / ħ) q :=
    (h2.neg.div_const (4 * v)).sub ((h1.const_mul (I * p)).div_const ħ)
  refine h3.cexp.congr_deriv ?_
  simp only [window]
  ring

theorem window_p (ħ v x q p : ℂ) :
    HasDerivAt (fun p => window ħ v x q p) (window ħ v x q p * (-I * (x - q) / ħ)) p := by
  have h1 : HasDerivAt (fun p : ℂ => I * p * (x - q) / ħ) (I * (x - q) / ħ) p := by
    simpa using (((hasDerivAt_id p).const_mul I).mul_const (x - q)).div_const ħ
  refine (h1.const_sub (-(x - q) ^ 2 / (4 * v))).cexp.congr_deriv ?_
  simp only [window]
  ring

theorem window_analytic (ħ v x q p : ℂ) (hħ : ħ ≠ 0) (hv : v ≠ 0) :
    window ħ v x q p * ((x - q) / (2 * v) + I * p / ħ) - I * p / ħ * window ħ v x q p
      - I * ħ / (2 * v) * (window ħ v x q p * (-I * (x - q) / ħ)) = 0 := by
  field_simp
  ring_nf
  simp only [I_sq]
  ring

/-- `a`, `b` are half the slopes of `ln n` in `q` and `p`; `α`, `β` are the slopes of the clock. -/
theorem clock_from_number (ħ v p a b α β : ℝ) (hħ : ħ ≠ 0) (hv : v ≠ 0)
    (h : ((a : ℂ) + I * α) - I * p / ħ - I * ħ / (2 * v) * ((b : ℂ) + I * β) = 0) :
    β = -(v / ħ) * (2 * a) ∧ α = p / ħ + ħ / (4 * v) * (2 * b) := by
  have e : ((a : ℂ) + I * α) - I * p / ħ - I * ħ / (2 * v) * ((b : ℂ) + I * β)
      = ((a + ħ / (2 * v) * β : ℝ) : ℂ) + ((α - p / ħ - ħ / (2 * v) * b : ℝ) : ℂ) * I := by
    push_cast
    linear_combination (-(ħ : ℂ) / (2 * v) * β) * I_sq
  rw [e] at h
  have hr := congrArg re h
  have hi := congrArg im h
  simp only [add_re, add_im, mul_re, mul_im, ofReal_re, ofReal_im, I_re, I_im, zero_re, zero_im] at hr hi
  have hr' : a = -(ħ / (2 * v) * β) := by linear_combination hr
  have hi' : α = p / ħ + ħ / (2 * v) * b := by linear_combination hi
  constructor
  · rw [hr']; field_simp
  · rw [hi']; ring

end Wpmw.DensityOfWorlds
