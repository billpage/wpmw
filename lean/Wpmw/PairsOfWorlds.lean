import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# Pairs of worlds (docs/supplement/pairs_of_worlds.md, labels PW)

  * `packet_halfTurn` (PW1): half a turn about `(X, P)` takes the partner packet at `(q, p)` to the packet at
    the opposite place, times a phase.
  * `pair_phase` (PW1): the phase of a pair at `Z` is its angle `phi` plus the chord times the distance of `Z`
    from the middle.
  * `pair_turning` (PW2): two worlds that move by Newton with clocks at the rate `L / hbar` change `phi` only
    by the error of the trapezoid rule for the potential between them.
  * `trapezoid_quadratic` (PW2): that error is zero for a quadratic potential.
-/

namespace Wpmw.PairsOfWorlds

open Complex

/-- The packet that a world at `(q, p)` adds to its company (`g` real in the note; any function here). -/
noncomputable def packet (ħ : ℝ) (g : ℝ → ℂ) (q p x : ℝ) : ℂ :=
  g (x - q) * exp (I * p * (x - q) / ħ)

theorem packet_halfTurn (ħ : ℝ) (g : ℝ → ℂ) (hg : ∀ y, g (-y) = g y) (X P q p x : ℝ) :
    exp (2 * I * P * (x - X) / ħ) * packet ħ g q p (2 * X - x)
      = exp (2 * I * P * (X - q) / ħ) * packet ħ g (2 * X - q) (2 * P - p) x := by
  unfold packet
  have h : g (2 * X - x - q) = g (x - (2 * X - q)) := by
    rw [← hg]; congr 1; ring
  rw [h, mul_left_comm, ← exp_add, mul_left_comm, ← exp_add]
  congr 2
  push_cast
  ring

/-- Left: `2P(X - q_k)` from the half turn, and the phase of the overlap of the packets at `z_j` and at the
place opposite to `z_k`. Right: the angle of the pair, and chord times distance from the middle. -/
theorem pair_phase (qj pj qk pk X P : ℝ) :
    2 * P * (X - qk) + (pj + (2 * P - pk)) / 2 * (qj - (2 * X - qk))
      = -((pj + pk) / 2 * (qk - qj))
        + ((X - (qj + qk) / 2) * (pk - pj) - (P - (pj + pk) / 2) * (qk - qj)) := by
  ring

/-- `phi = theta_k - theta_j - (p_j + p_k)(q_k - q_j)/(2 hbar)` along two Newton paths. -/
theorem pair_turning (ħ m : ℝ) (V V' : ℝ → ℝ) (qj pj tj qk pk tk : ℝ → ℝ) (t : ℝ) (hh : ħ ≠ 0) (hm : m ≠ 0)
    (h1 : HasDerivAt qj (pj t / m) t) (h2 : HasDerivAt pj (-V' (qj t)) t)
    (h3 : HasDerivAt tj ((pj t ^ 2 / (2 * m) - V (qj t)) / ħ) t)
    (h4 : HasDerivAt qk (pk t / m) t) (h5 : HasDerivAt pk (-V' (qk t)) t)
    (h6 : HasDerivAt tk ((pk t ^ 2 / (2 * m) - V (qk t)) / ħ) t) :
    HasDerivAt (fun t => tk t - tj t - (pj t + pk t) * (qk t - qj t) / (2 * ħ))
      (-(V (qk t) - V (qj t) - (qk t - qj t) * (V' (qj t) + V' (qk t)) / 2) / ħ) t := by
  have h := (h6.sub h3).sub (((h2.add h5).mul (h4.sub h1)).div_const (2 * ħ))
  refine h.congr_deriv ?_
  simp only [Pi.add_apply, Pi.sub_apply]
  field_simp
  ring

theorem trapezoid_quadratic (a b c x y : ℝ) :
    (a + b * y + c * y ^ 2) - (a + b * x + c * x ^ 2) - (y - x) * ((b + 2 * c * x) + (b + 2 * c * y)) / 2 = 0 := by
  ring

end Wpmw.PairsOfWorlds
