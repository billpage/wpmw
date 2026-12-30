import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Royer's half turn for several particles (docs/supplement/signs_as_parities.md §9, labels RP17 to RP19;
docs/analysis/opposite_worlds.md §10, label OW14)

`ι` is the set of all coordinates, `A` the coordinates of the particles that are asked.

  * `halfTurnOn_involutive`, `halfTurnOn_union`, `halfTurnOn_comm` (RP17): the half turn of some of the particles,
    done twice, does nothing; half turns of different particles commute, and one after the other they are the half
    turn of all of them together.
  * `joint_answers`, `joint_bounds` (RP18): the chances of the four joint answers of two particles from the three
    parities, and what this forbids.
  * `swap_eq_relative_halfTurn` (RP19): the exchange of two particles is the half turn of their relative motion about
    rest at distance zero.
  * `packet_halfTurnOn` (OW14): the half turn for the coordinates in `A` takes the packet of a world to the packet
    whose coordinates in `A` are opposite and whose other coordinates are the same, times a phase.
-/

namespace Wpmw.SeveralParticles

open Complex

variable {ι : Type*} [DecidableEq ι]

/-- Turn the coordinates in `A` to the opposite side of `X`; leave the others. -/
def flip (A : Finset ι) (X x : ι → ℝ) : ι → ℝ := fun i => if i ∈ A then 2 * X i - x i else x i

/-- The half turn about `(X, P)` for the coordinates in `A`. -/
noncomputable def halfTurnOn (ħ : ℝ) (A : Finset ι) (X P : ι → ℝ) (ψ : (ι → ℝ) → ℂ) : (ι → ℝ) → ℂ :=
  fun x => exp (2 * I * (∑ i ∈ A, P i * (x i - X i) : ℝ) / ħ) * ψ (flip A X x)

theorem flip_flip (A : Finset ι) (X x : ι → ℝ) : flip A X (flip A X x) = x := by
  funext i; by_cases h : i ∈ A <;> simp [flip, h]

theorem flip_union (A B : Finset ι) (hAB : Disjoint A B) (X x : ι → ℝ) :
    flip B X (flip A X x) = flip (A ∪ B) X x := by
  funext i
  by_cases ha : i ∈ A
  · have hb : i ∉ B := Finset.disjoint_left.mp hAB ha
    simp [flip, ha, hb]
  · by_cases hb : i ∈ B <;> simp [flip, ha, hb]

theorem halfTurnOn_involutive (ħ : ℝ) (A : Finset ι) (X P : ι → ℝ) (ψ : (ι → ℝ) → ℂ) :
    halfTurnOn ħ A X P (halfTurnOn ħ A X P ψ) = ψ := by
  funext x
  have h : (∑ i ∈ A, P i * (flip A X x i - X i)) = -∑ i ∈ A, P i * (x i - X i) := by
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i hi => by simp only [flip, hi, ite_true]; ring
  simp only [halfTurnOn]
  rw [h, flip_flip, ← mul_assoc, ← exp_add]
  have : 2 * I * ((∑ i ∈ A, P i * (x i - X i) : ℝ) : ℂ) / ħ
      + 2 * I * ((-∑ i ∈ A, P i * (x i - X i) : ℝ) : ℂ) / ħ = 0 := by push_cast; ring
  rw [this, exp_zero, one_mul]

theorem halfTurnOn_union (ħ : ℝ) (A B : Finset ι) (hAB : Disjoint A B) (X P : ι → ℝ)
    (ψ : (ι → ℝ) → ℂ) :
    halfTurnOn ħ A X P (halfTurnOn ħ B X P ψ) = halfTurnOn ħ (A ∪ B) X P ψ := by
  funext x
  have h : (∑ i ∈ B, P i * (flip A X x i - X i)) = ∑ i ∈ B, P i * (x i - X i) :=
    Finset.sum_congr rfl fun i hi => by
      have : i ∉ A := Finset.disjoint_right.mp hAB hi
      simp [flip, this]
  simp only [halfTurnOn]
  rw [h, flip_union A B hAB, ← mul_assoc, ← exp_add, Finset.sum_union hAB]
  congr 2; push_cast; ring

theorem halfTurnOn_comm (ħ : ℝ) (A B : Finset ι) (hAB : Disjoint A B) (X P : ι → ℝ)
    (ψ : (ι → ℝ) → ℂ) :
    halfTurnOn ħ A X P (halfTurnOn ħ B X P ψ) = halfTurnOn ħ B X P (halfTurnOn ħ A X P ψ) := by
  rw [halfTurnOn_union ħ A B hAB, halfTurnOn_union ħ B A hAB.symm, Finset.union_comm]

/-- The packet that a world at `(q, p)` adds to its company. -/
noncomputable def packet [Fintype ι] (ħ : ℝ) (g : (ι → ℝ) → ℂ) (q p x : ι → ℝ) : ℂ :=
  g (fun i => x i - q i) * exp (I * (∑ i, p i * (x i - q i) : ℝ) / ħ)

theorem packet_halfTurnOn [Fintype ι] (ħ : ℝ) (g : (ι → ℝ) → ℂ) (A : Finset ι)
    (hg : ∀ y, g (fun i => if i ∈ A then -y i else y i) = g y) (X P q p : ι → ℝ) :
    halfTurnOn ħ A X P (packet ħ g q p)
      = fun x => exp (2 * I * (∑ i ∈ A, P i * (X i - q i) : ℝ) / ħ)
          * packet ħ g (flip A X q) (flip A P p) x := by
  funext x
  have h1 : g (fun i => flip A X x i - q i) = g (fun i => x i - flip A X q i) := by
    rw [← hg (fun i => x i - flip A X q i)]
    congr 1; funext i; by_cases h : i ∈ A <;> simp [flip, h]; ring
  have h2 : 2 * (∑ i ∈ A, P i * (x i - X i)) + ∑ i, p i * (flip A X x i - q i)
      = 2 * (∑ i ∈ A, P i * (X i - q i)) + ∑ i, flip A P p i * (x i - flip A X q i) := by
    have e : ∀ f : ι → ℝ, ∑ i ∈ A, f i = ∑ i, if i ∈ A then f i else 0 := fun f => by
      simp [Finset.sum_ite_mem]
    rw [e, e, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases h : i ∈ A <;> simp [flip, h]; ring
  simp only [halfTurnOn, packet]
  rw [h1, mul_left_comm, ← exp_add, mul_left_comm, ← exp_add]
  congr 2
  have h3 := congrArg (fun r : ℝ => I * (r : ℂ) / ħ) h2
  simp only [ofReal_add, ofReal_mul, ofReal_ofNat] at h3
  linear_combination h3

/-- `χ` is the wave function written in the centre `(x₁ + x₂)/2` and the distance `x₁ - x₂`. -/
theorem swap_eq_relative_halfTurn (ħ : ℝ) (χ : ℝ → ℝ → ℂ) (x₁ x₂ : ℝ) :
    χ ((x₂ + x₁) / 2) (x₂ - x₁)
      = exp (2 * I * (0 : ℝ) * ((x₁ - x₂ : ℝ) - (0 : ℝ)) / ħ) * χ ((x₁ + x₂) / 2) (2 * 0 - (x₁ - x₂)) := by
  simp; congr 1; ring

theorem joint_answers (a b c d E₁ E₂ E₁₂ : ℝ) (h : a + b + c + d = 1) (h1 : E₁ = a + b - c - d)
    (h2 : E₂ = a - b + c - d) (h12 : E₁₂ = a - b - c + d) :
    a = (1 + E₁ + E₂ + E₁₂) / 4 ∧ b = (1 + E₁ - E₂ - E₁₂) / 4 ∧ c = (1 - E₁ + E₂ - E₁₂) / 4
      ∧ d = (1 - E₁ - E₂ + E₁₂) / 4 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem joint_bounds (a b c d E₁ E₂ E₁₂ : ℝ) (h : a + b + c + d = 1) (h1 : E₁ = a + b - c - d)
    (h2 : E₂ = a - b + c - d) (h12 : E₁₂ = a - b - c + d) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hd : 0 ≤ d) : |E₁ + E₂| ≤ 1 + E₁₂ ∧ |E₁ - E₂| ≤ 1 - E₁₂ := by
  constructor <;> rw [abs_le] <;> constructor <;> linarith

end Wpmw.SeveralParticles
