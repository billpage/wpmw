import Mathlib.Algebra.Algebra.Basic
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Basic.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring

/-!
# Husimi worlds: free motion and oscillators (docs/analysis/husimi_worlds.md, labels HW2 to HW7)

  * `partner_lowering` (HW2): with `[s, π] = iħ` the operator `D = iπ + mΩ s` of the partner obeys
    `H D - D H = -ħΩ D` for the partner's energy `H = π²/2m + mΩ² s²/2`.
  * `packet_kept` (HW2): if the energies of system and partner commute, the generator commutes with the partner's energy.
    So `Φ` stays an eigenfunction of it, whatever the packet.
  * `husimi_kept` (HW2): if the system's energy commutes with `D`, the generator `-(i/ħ)(H_S - H_P)` changes `D` only by
    the factor `-iΩ`. So `D Φ = 0` stays true.
  * `clock_along_path` (HW3): the clock's rate from the exchange plus inter-world force times slope is `(ħc/2)(θ'² + r''/r)`.
  * `pressure_free` (HW4): `-κσ² = -ħΩ/2` for `κ = mΩ²`, `σ² = ħ/(2mΩ)`.
  * `ground_state_turns` (HW5): in the ground state of an oscillator `ω` the worlds turn at the frequency `√(ωΩ)`.
  * `far_field_place`, `far_field_velocity` (HW7): with `y = m q/t`, `u = p - y`, `q' = p/m` and the inter-world force `(u + f)/t`:
    `y' = u/t` and `u' = f/t`, which is Newton's motion in the logarithm of the time.
-/

namespace Wpmw.HusimiWorlds

open Complex

theorem partner_lowering {A : Type*} [Ring A] [Algebra ℂ A] (s π : A) (ħ m Ω : ℂ) (hm : m ≠ 0)
    (h : s * π = π * s + (I * ħ) • (1 : A)) :
    ((1 / (2 * m)) • (π * π) + (m * Ω ^ 2 / 2) • (s * s)) * (I • π + (m * Ω) • s)
      - (I • π + (m * Ω) • s) * ((1 / (2 * m)) • (π * π) + (m * Ω ^ 2 / 2) • (s * s))
      = (-(ħ * Ω)) • (I • π + (m * Ω) • s) := by
  have h1 : s * s * π = π * (s * s) + (2 * I * ħ) • s := by
    rw [mul_assoc, h, mul_add, ← mul_assoc, h, add_mul, mul_assoc]
    simp only [mul_smul_comm, smul_mul_assoc, mul_one, one_mul]
    module
  have h2 : s * (π * π) = π * π * s + (2 * I * ħ) • π := by
    rw [← mul_assoc, h, add_mul, mul_assoc, h, mul_add, ← mul_assoc]
    simp only [mul_smul_comm, smul_mul_assoc, mul_one, one_mul]
    module
  simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_add, smul_smul, h1, h2, mul_assoc]
  match_scalars <;> field_simp <;> ring_nf <;> simp only [I_sq] <;> ring

theorem packet_kept {A : Type*} [Ring A] [Algebra ℂ A] (HS HP : A) (ħ E : ℂ) (h : HS * HP = HP * HS) :
    ((-(I / ħ)) • (HS - HP)) * (HP - E • (1 : A)) = (HP - E • (1 : A)) * ((-(I / ħ)) • (HS - HP)) := by
  simp only [smul_mul_assoc, mul_smul_comm, sub_mul, mul_sub, mul_one, one_mul, h]
  module

theorem husimi_kept {A : Type*} [Ring A] [Algebra ℂ A] (HS HP D : A) (ħ Ω : ℂ) (hħ : ħ ≠ 0)
    (hS : HS * D = D * HS) (hP : HP * D - D * HP = (-(ħ * Ω)) • D) :
    ((-(I / ħ)) • (HS - HP)) * D - D * ((-(I / ħ)) • (HS - HP)) = (-(I * Ω)) • D := by
  have e : ((-(I / ħ)) • (HS - HP)) * D - D * ((-(I / ħ)) • (HS - HP))
      = (I / ħ) • (HP * D - D * HP) := by
    simp only [smul_mul_assoc, mul_smul_comm, sub_mul, mul_sub, hS]
    module
  rw [e, hP, smul_smul]
  congr 1
  field_simp

theorem clock_along_path (ħ c slope curv : ℝ) :
    ħ * c / 2 * (curv - slope ^ 2) + ħ * c * slope * slope = ħ * c / 2 * (slope ^ 2 + curv) := by ring

theorem pressure_free (ħ m Ω : ℝ) (hm : m ≠ 0) (hΩ : Ω ≠ 0) :
    -(m * Ω ^ 2) * (ħ / (2 * m * Ω)) = -(ħ * Ω / 2) := by field_simp

theorem ground_state_turns (ħ m ω Ω : ℝ) (hħ : 0 < ħ) (hm : 0 < m) (hω : 0 < ω) (hΩ : 0 < Ω) :
    ω ^ 2 - (m * ω ^ 2 - m * Ω ^ 2) / m * (ħ / (2 * m * Ω)) / (ħ / (2 * m * ω) + ħ / (2 * m * Ω)) = ω * Ω := by
  have : ω + Ω ≠ 0 := by positivity
  field_simp
  ring

theorem far_field_place (m t : ℝ) (q p : ℝ → ℝ) (hm : m ≠ 0) (ht : t ≠ 0) (hq : HasDerivAt q (p t / m) t) :
    HasDerivAt (fun t => m * q t / t) ((p t - m * q t / t) / t) t := by
  have h := (hq.const_mul m).div (hasDerivAt_id t) ht
  refine h.congr_deriv ?_
  simp only [id]
  field_simp

theorem far_field_velocity (m t f : ℝ) (q p : ℝ → ℝ) (hm : m ≠ 0) (ht : t ≠ 0) (hq : HasDerivAt q (p t / m) t)
    (hp : HasDerivAt p (((p t - m * q t / t) + f) / t) t) :
    HasDerivAt (fun t => p t - m * q t / t) (f / t) t := by
  have h := hp.sub (far_field_place m t q p hm ht hq)
  refine h.congr_deriv ?_
  ring

end Wpmw.HusimiWorlds
