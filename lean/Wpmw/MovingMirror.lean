/-
  A turn as a moving mirror: the addendum of step 28,
  docs/analysis/lines_that_turn_in_time.md §13 (Propositions LT5 to LT7).

  Momenta live in a real inner product space `E` (any dimension). A turn at a parent of
  momentum `P'` sends the incoming momentum `P` to `reflect P' P = 2 P' - P` (LT3(b)).

  Results:
  * `mirror_elastic` (LT5(b)): `‖reflect P' P - P'‖ = ‖P - P'‖`, so in the parent's frame
    the turn is elastic.
  * `mirror_energy`, `mirror_energy_mass` (LT5(c)): the kinetic energy changes by
    `⟪P'/m, ΔP⟫`, the parent's velocity dotted into the momentum transfer.
  * `mean_energy` (LT6): for channels `q` with weights `θ q` and transfers `Q q`, a parent
    at `P'` that puts `+θ q` at `P' + Q q` and `-θ q` at `P' - Q q` moves the kinetic energy at
    `⟪P'/m, Σ θ q • 2 Q q⟫`: the parent's velocity dotted into the mean momentum transfer.
  * `pair_force_cancel` (LT7(a)): for a pair potential `V (x₁ - x₂)` the two partial
    derivatives cancel at every point, so the chord-mean forces of FL5 cancel pointwise.
  * `two_body_energy`, `rel_velocity_boost` (LT7(b)): when one turn moves the two momenta
    by opposite amounts, the kinetic energy changes by the relative velocity dotted into
    `ΔP₁`, and the relative velocity is unchanged by a Galilean boost.

  What is not formalised: the Fourier dictionary that makes the full kernel's first
  moment `-∇V` (CA3) and puts a pair potential's kernel on `Q₁ + Q₂ = 0`; both are checked
  in SymPy in `src/demo_moving_mirror.py` (Part A).
-/
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace Wpmw.MovingMirror

open RealInnerProductSpace Finset

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The turn's momentum law of LT3(b): reflection about the parent's momentum. -/
def reflect (P' P : E) : E := (2 : ℝ) • P' - P

/-- **LT5(b).** In the parent's frame the turn is elastic. -/
theorem mirror_elastic (P' P : E) : ‖reflect P' P - P'‖ = ‖P - P'‖ := by
  have : reflect P' P - P' = P' - P := by
    simp only [reflect, two_smul]; abel
  rw [this, norm_sub_rev]

/-- **LT5(c).** `‖P_out‖² - ‖P_in‖² = 2 ⟪P', ΔP⟫`. -/
theorem mirror_energy (P' P : E) :
    ‖reflect P' P‖ ^ 2 - ‖P‖ ^ 2 = 2 * ⟪P', reflect P' P - P⟫ := by
  simp only [reflect, ← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right,
    inner_smul_left, inner_smul_right, real_inner_comm P P']
  simp
  ring

/-- **LT5(c)** with the mass: `ΔT = ⟪P'/m, ΔP⟫`. -/
theorem mirror_energy_mass (P' P : E) {m : ℝ} (hm : m ≠ 0) :
    (‖reflect P' P‖ ^ 2 - ‖P‖ ^ 2) / (2 * m) = ⟪(1 / m) • P', reflect P' P - P⟫ := by
  rw [mirror_energy, real_inner_smul_left]
  field_simp

/-- **LT6.** The mean kinetic power of a parent's events is its velocity dotted into their
mean momentum transfer. -/
theorem mean_energy {ι : Type*} (s : Finset ι) (θ : ι → ℝ) (Q : ι → E) (P' : E)
    {m : ℝ} (hm : m ≠ 0) :
    ∑ q ∈ s, θ q * ((‖P' + Q q‖ ^ 2 - ‖P' - Q q‖ ^ 2) / (2 * m))
      = ⟪(1 / m) • P', ∑ q ∈ s, θ q • ((2 : ℝ) • Q q)⟫ := by
  rw [inner_sum]
  refine sum_congr rfl (fun q _ => ?_)
  rw [inner_smul_right, inner_smul_right, real_inner_smul_left,
    ← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq]
  simp only [inner_add_left, inner_add_right, inner_sub_left, inner_sub_right,
    real_inner_comm (Q q) P']
  field_simp
  ring

/-- **LT7(a).** For a pair potential the forces on the two particles cancel at every point. -/
theorem pair_force_cancel (V : ℝ → ℝ) (a b : ℝ) :
    deriv (fun x => V (x - b)) a + deriv (fun y => V (a - y)) b = 0 := by
  rw [deriv_comp_sub_const, deriv_comp_const_sub]
  ring

/-- **LT7(b).** The relative velocity is unchanged by a Galilean boost `P_i ↦ P_i + m_i u`. -/
theorem rel_velocity_boost (P₁ P₂ u : E) {m₁ m₂ : ℝ} (h₁ : m₁ ≠ 0) (h₂ : m₂ ≠ 0) :
    (1 / m₁) • (P₁ + m₁ • u) - (1 / m₂) • (P₂ + m₂ • u) = (1 / m₁) • P₁ - (1 / m₂) • P₂ := by
  simp only [smul_add, smul_smul, one_div, inv_mul_cancel₀ h₁, inv_mul_cancel₀ h₂, one_smul]
  abel

/-- **LT7(b).** A turn that moves the two momenta by opposite amounts changes the kinetic
energy by the parents' relative velocity dotted into `ΔP₁`. -/
theorem two_body_energy (P₁' P₂' P₁ P₂ : E) {m₁ m₂ : ℝ} (h₁ : m₁ ≠ 0) (h₂ : m₂ ≠ 0)
    (hP : reflect P₂' P₂ - P₂ = -(reflect P₁' P₁ - P₁)) :
    (‖reflect P₁' P₁‖ ^ 2 - ‖P₁‖ ^ 2) / (2 * m₁) + (‖reflect P₂' P₂‖ ^ 2 - ‖P₂‖ ^ 2) / (2 * m₂)
      = ⟪(1 / m₁) • P₁' - (1 / m₂) • P₂', reflect P₁' P₁ - P₁⟫ := by
  rw [mirror_energy_mass P₁' P₁ h₁, mirror_energy_mass P₂' P₂ h₂, hP, inner_neg_right,
    inner_sub_left]
  ring

end Wpmw.MovingMirror
