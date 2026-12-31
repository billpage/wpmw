import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# The quadratic part of the exchange, and Husimi's flow (docs/supplement/husimi_literature.md, labels HL1 to HL3)

At one position, as functions of the momentum `p`, the amplitude of the worlds is `u + i v`. `c` is `V'' - κ` there.

  * `push_from_curvature` (HL1): the rate at which the quadratic part of the exchange, `-(i/ħ)(c/2) s²` with
    `s = iħ ∂_p`, changes the number of worlds `u² + v²` is minus the slope in `p` of `ħ c (u v' - v u')`.
  * `slope_of_clock` (HL1): with `u = r cos θ`, `v = r sin θ` that flow is `ħ c r² θ'`: number times `ħ c` times the
    slope of the clock.
  * `push_is_diffusion` (HL2): with the clock from the numbers (`clock_from_number`, OW17) it is `-c σ² ∂_q n`.
  * `flow_unique` (HL3): two flows in momentum with the same slope in `p` that agree at one momentum are the same.
-/

namespace Wpmw.HusimiFlow

open Complex

theorem push_from_curvature (ħ c p : ℝ) (u v u' v' : ℝ → ℝ) (u'' v'' : ℝ)
    (hu : HasDerivAt u (u' p) p) (hv : HasDerivAt v (v' p) p)
    (hu' : HasDerivAt u' u'' p) (hv' : HasDerivAt v' v'' p) :
    HasDerivAt (fun p => ħ * c * (u p * v' p - v p * u' p))
      (-(2 * ((starRingEnd ℂ) (u p + v p * I) * (I * (ħ * c / 2 : ℝ) * (u'' + v'' * I))).re)) p := by
  have h := ((hu.mul hv').sub (hv.mul hu')).const_mul (ħ * c)
  refine h.congr_deriv ?_
  simp only [map_add, map_mul, conj_ofReal, conj_I, mul_re, mul_im, add_re, add_im, neg_re, neg_im, ofReal_re,
    ofReal_im, I_re, I_im]
  ring

theorem slope_of_clock (r θ r' θ' : ℝ) :
    (r * Real.cos θ) * (r' * Real.sin θ + r * (θ' * Real.cos θ))
      - (r * Real.sin θ) * (r' * Real.cos θ - r * (θ' * Real.sin θ)) = r ^ 2 * θ' := by
  linear_combination r ^ 2 * θ' * Real.sin_sq_add_cos_sq θ

theorem push_is_diffusion (ħ c v n nq θp : ℝ) (hħ : ħ ≠ 0) (hn : n ≠ 0) (clock : θp = -(v / ħ) * (nq / n)) :
    ħ * c * (n * θp) = -(c * v * nq) := by
  rw [clock]; field_simp

theorem flow_unique (J K : ℝ → ℝ) (hJ : Differentiable ℝ J) (hK : Differentiable ℝ K)
    (h : ∀ p, deriv J p = deriv K p) (p₀ : ℝ) (h0 : J p₀ = K p₀) : J = K := by
  funext p
  have hd : ∀ x, deriv (J - K) x = 0 := fun x => by
    rw [deriv_sub (hJ x) (hK x), h x, sub_self]
  have e := is_const_of_deriv_eq_zero (hJ.sub hK) hd p p₀
  simp only [Pi.sub_apply] at e
  linarith

end Wpmw.HusimiFlow
