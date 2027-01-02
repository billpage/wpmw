import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Basic.Complex.Basic
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
# The quantum residual in a Husimi ensemble (docs/analysis/quantum_residual.md, labels QR2 to QR5)

In the coordinates `(q, s)` the amplitude of a Husimi ensemble is `ψ(q + s) g(s)`, and `c` stands for `ħ²/2m`.

  * `kinetic_cancels` (QR2): the free part of the rule, `-2c ∂q∂s + c ∂s²`, turns `ψ(q + s) g(s)` into
    `c (-ψ'' g + ψ g'')`. The mixed terms `ψ' g'` cancel.
  * `exchange_forced` (QR2): if for one `ψ` without zeros the rule with the potential part `F(q, s)` gives again a
    product `χ(q + s) g(s)`, then `F(q, s) = U(q + s) - c g''(s)/g(s)`, and `χ = -c ψ'' + U ψ`: Schrödinger's equation.
  * `exchange_is_remainder` (QR2): with a Gaussian packet and the clock's potential `F(q, 0) = V(q)`, the slope of `F` in
    `s` is `V'(q)`, Newton's force, and the rest is the exchange `R_κ`.
  * `no_exchange_quadratic` (QR3): Newton and the clock alone are enough only for a quadratic potential of curvature `κ`.
  * `no_odd_quadratic` (QR3): the odd part can be left out only for a quadratic potential. No smoothness is assumed.
  * `pair_split` (QR4): the residual of a pair at the half chord `Y + s` is the sum of four contributions: clocks, Newton's
    forces, even part, odd part. `κ` drops out.
  * `odd_average_zero` (QR5): the mean of an odd function over an even packet is zero.
-/

namespace Wpmw.QuantumResidual

theorem kinetic_cancels (ψ ψ1 ψ2 g g1 g2 : ℝ → ℂ) (c : ℂ) (hψ : ∀ x, HasDerivAt ψ (ψ1 x) x)
    (hψ1 : ∀ x, HasDerivAt ψ1 (ψ2 x) x) (hg : ∀ x, HasDerivAt g (g1 x) x) (hg1 : ∀ x, HasDerivAt g1 (g2 x) x)
    (q s : ℝ) :
    ∃ fqs fss : ℂ,
      (∀ q s, HasDerivAt (fun s => ψ (q + s) * g s) (ψ1 (q + s) * g s + ψ (q + s) * g1 s) s) ∧
      HasDerivAt (fun q => ψ1 (q + s) * g s + ψ (q + s) * g1 s) fqs q ∧
      HasDerivAt (fun s => ψ1 (q + s) * g s + ψ (q + s) * g1 s) fss s ∧
      -(2 * c) * fqs + c * fss = c * (-(ψ2 (q + s)) * g s + ψ (q + s) * g2 s) := by
  refine ⟨ψ2 (q + s) * g s + ψ1 (q + s) * g1 s,
    (ψ2 (q + s) * g s + ψ1 (q + s) * g1 s) + (ψ1 (q + s) * g1 s + ψ (q + s) * g2 s), ?_, ?_, ?_, by ring⟩
  · intro q s
    exact ((hψ (q + s)).comp_const_add q s).mul (hg s)
  · exact (((hψ1 (q + s)).comp_add_const q s).mul_const (g s)).add
      (((hψ (q + s)).comp_add_const q s).mul_const (g1 s))
  · exact (((hψ1 (q + s)).comp_const_add q s).mul (hg s)).add (((hψ (q + s)).comp_const_add q s).mul (hg1 s))

theorem exchange_forced (F : ℝ → ℝ → ℂ) (ψ ψ2 g g2 χ : ℝ → ℂ) (c : ℂ) (h0 : ∀ x, ψ x ≠ 0) (hg : ∀ s, g s ≠ 0)
    (h : ∀ q s, c * (-(ψ2 (q + s)) * g s + ψ (q + s) * g2 s) + F q s * (ψ (q + s) * g s) = χ (q + s) * g s) :
    ∃ U : ℝ → ℂ, (∀ q s, F q s = U (q + s) - c * (g2 s / g s)) ∧ ∀ x, χ x = -c * ψ2 x + U x * ψ x := by
  refine ⟨fun x => (χ x + c * ψ2 x) / ψ x, fun q s => ?_, fun x => ?_⟩
  · have h1 := h q s
    have a := h0 (q + s)
    have b := hg s
    field_simp
    linear_combination h1
  · have a := h0 x
    field_simp
    ring

theorem exchange_is_remainder (F : ℝ → ℝ → ℝ) (U V V1 : ℝ → ℝ) (κ c : ℝ)
    (hF : ∀ q s, F q s = U (q + s) - κ * s ^ 2 / 2 + c) (h0 : ∀ q, F q 0 = V q)
    (hV : ∀ x, HasDerivAt V (V1 x) x) :
    (∀ q s, F q s = V q + V1 q * s + (V (q + s) - V q - V1 q * s - κ * s ^ 2 / 2)) ∧
      ∀ q, HasDerivAt (F q) (V1 q) 0 := by
  have hU : ∀ x, U x = V x - c := fun x => by
    have a := hF x 0
    rw [h0] at a
    simp at a
    linarith
  refine ⟨fun q s => by rw [hF, hU]; ring, fun q => ?_⟩
  have e : F q = fun s => V (q + s) - κ * s ^ 2 / 2 := by
    funext s
    rw [hF, hU]
    ring
  rw [e]
  have a : HasDerivAt (fun s => V (q + s)) (V1 q) 0 := by
    have := hV (q + 0)
    simpa using this.comp_const_add q 0
  have b : HasDerivAt (fun s : ℝ => κ * s ^ 2 / 2) 0 0 := by
    have := (((hasDerivAt_id (0 : ℝ)).pow 2).const_mul κ).div_const 2
    simpa using this
  exact (a.sub b).congr_deriv (sub_zero _)

theorem no_exchange_quadratic (V V1 U : ℝ → ℝ) (κ c : ℝ)
    (h : ∀ q s, V q + V1 q * s = U (q + s) - κ * s ^ 2 / 2 + c) (x : ℝ) :
    V x = V 0 + V1 0 * x + κ * x ^ 2 / 2 := by
  have a := h 0 x
  have b := h x 0
  simp at a b
  linarith

theorem no_odd_quadratic (V V1 : ℝ → ℝ) (h : ∀ q s, V (q + s) - V (q - s) = 2 * V1 q * s) (x : ℝ) :
    V x = V 0 + V1 0 * x + (V1 1 - V1 0) * x ^ 2 / 2 := by
  have lin : ∀ q, V1 q = V1 0 + (V1 1 - V1 0) * q := fun q => by
    have a := h q 1
    have b := h 1 q
    have d := h 0 (1 - q)
    have e1 : (1 : ℝ) + q = q + 1 := by ring
    have e2 : (0 : ℝ) + (1 - q) = 1 - q := by ring
    have e3 : (0 : ℝ) - (1 - q) = q - 1 := by ring
    rw [e1] at b
    rw [e2, e3] at d
    linarith
  have a := h (x / 2) (x / 2)
  have e1 : x / 2 + x / 2 = x := by ring
  have e2 : x / 2 - x / 2 = 0 := by ring
  rw [e1, e2, lin (x / 2)] at a
  linarith

theorem pair_split (V : ℝ → ℝ) (V1 : ℝ → ℝ) (κ X Y s : ℝ) :
    let R := fun q s : ℝ => V (q + s) - V q - V1 q * s - κ * s ^ 2 / 2
    let E := fun q s : ℝ => (R q s + R q (-s)) / 2
    let O := fun q s : ℝ => (R q s - R q (-s)) / 2
    V (X + (Y + s)) - V (X - (Y + s)) - 2 * V1 X * (Y + s)
      = (V (X + Y) - V (X - Y) - 2 * V1 X * Y) + (V1 (X + Y) + V1 (X - Y) - 2 * V1 X) * s
        + (E (X + Y) s - E (X - Y) s) + (O (X + Y) s + O (X - Y) s) := by
  intro R E O
  simp only [E, O, R]
  have e1 : X + (Y + s) = X + Y + s := by ring
  have e2 : X - (Y + s) = X - Y + -s := by ring
  rw [e1, e2]
  ring

theorem odd_average_zero (f w : ℝ → ℝ) (hf : ∀ s, f (-s) = -f s) (hw : ∀ s, w (-s) = w s) :
    ∫ s, f s * w s = 0 := by
  have a := MeasureTheory.integral_neg_eq_self (fun s => f s * w s) MeasureTheory.volume
  simp only [hf, hw, neg_mul] at a
  rw [MeasureTheory.integral_neg] at a
  linarith

end Wpmw.QuantumResidual
