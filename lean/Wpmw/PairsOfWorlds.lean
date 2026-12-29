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
  * `packet_kick`, `pair_kick`, `kick_sum` (PW3): a wave `exp (i k x)` in the potential takes the packet of a
    world at `(q, p)` to `(q, p + hbar k)`; a pair of which one world is kicked by `hbar k` counts as the old
    pair, moved by `hbar k / 2`; the four kicks of a cosine add up to the term of the Wigner equation.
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

theorem packet_kick (ħ : ℝ) (hh : ħ ≠ 0) (g : ℝ → ℂ) (k q p x : ℝ) :
    exp (I * k * x) * packet ħ g q p x = exp (I * k * q) * packet ħ g q (p + ħ * k) x := by
  have hc : (ħ : ℂ) ≠ 0 := by exact_mod_cast hh
  unfold packet
  rw [mul_left_comm, ← exp_add, mul_left_comm, ← exp_add]
  congr 2
  push_cast
  field_simp
  ring

/-- `hbar` times the phase of the pair at `(X, P)`, clocks left out (the right side of `pair_phase`). -/
noncomputable def reading (qj pj qk pk X P : ℝ) : ℝ :=
  -((pj + pk) / 2 * (qk - qj)) + ((X - (qj + qk) / 2) * (pk - pj) - (P - (pj + pk) / 2) * (qk - qj))

/-- World `k` kicked by `hbar K` and its clock turned by `K q_k`: the pair reads at `P` what it read at
`P - hbar K / 2`, turned by `K X`. Likewise for world `j`, whose clock counts with the other sign. -/
theorem pair_kick (ħ K qj pj qk pk X P : ℝ) :
    ħ * K * qk + reading qj pj qk (pk + ħ * K) X P = ħ * K * X + reading qj pj qk pk X (P - ħ * K / 2)
      ∧ -(ħ * K * qj) + reading qj (pj + ħ * K) qk pk X P
        = -(ħ * K * X) + reading qj pj qk pk X (P - ħ * K / 2) := by
  unfold reading
  constructor <;> ring

/-- `e = exp (i K X)`, `f = exp (-i K X)`; `dn`, `up` are the entry of the pair at `P - hbar K/2` and
`P + hbar K/2`. World `k` contributes with `-i/2`, world `j` with `+i/2`; `(e - f)/(2i)` is `sin (K X)`. -/
theorem kick_sum (e f dn up : ℂ) :
    -I / 2 * (e * dn + f * up) + I / 2 * (f * dn + e * up) = (e - f) / (2 * I) * (dn - up) := by
  have h : (e - f) / (2 * I) = -I / 2 * (e - f) := by
    rw [div_eq_iff (by simp : (2 : ℂ) * I ≠ 0)]
    linear_combination (e - f) * I_sq
  rw [h]; ring

end Wpmw.PairsOfWorlds
