/-
  A rate law in τ: step 29, docs/analysis/rate_law_in_tau.md (prefix RL).

  The finite part of Theorem RL3: no rule with one rate per world reproduces the
  single-mode term of the quantum Liouville equation on a momentum lattice.

  Setting. Densities of worlds on `M` momentum sites are vectors `Fin M → ℝ`. A
  one-body jump rule (each world jumps on its own, at rates that depend only on where
  it is) moves a density `n` by `dn/dt = G *ᵥ n` with `G` a *generator*: off-diagonal
  entries (the rate from `j` to `i`) nonnegative and every column summing to zero.
  Forward pieces (density `u`) and backward pieces (density `v`) may follow different
  generators, `Gp` and `Gm`; the signed density is `W = u - v`.

  Results:
  * `generator_zero_diag`: a generator with zero diagonal is zero.
  * `chord`, `chord_diag`, `chord_antisymm`, `chord_ne_zero`: the lattice term
    `γ (W_{j+1} - W_{j-1})` as a matrix: zero diagonal, antisymmetric (odd), nonzero.
  * `chord_not_generator`: neither the chord matrix nor its negative is a generator
    ("an odd kernel with zero diagonal is not a rate matrix").
  * `closure`: if `Gp u + Gm v = A (u - v)` for all nonnegative `u, v` (the change of
    `W` depends on `W` alone, whatever W-null population is added), then `Gp = A` and
    `Gm = -A`.
  * `no_one_body_rule` (RL3): no pair of generators reproduces the chord term.
  * `one_body_flux` (RL3, in words "a rule with one rate per world gives a flux
    proportional to the density at the departure point"): a flux `n * q` with a fixed
    rate `q` cannot equal `γ w` for every density `n ≥ 0` and midpoint value `w`.
-/
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring

open Matrix Finset

namespace Wpmw.RateLaw

variable {M : ℕ}

/-- A generator of a one-body jump process on `M` sites, acting on density vectors. -/
def IsGenerator (G : Matrix (Fin M) (Fin M) ℝ) : Prop :=
  (∀ i j, i ≠ j → 0 ≤ G i j) ∧ ∀ j, ∑ i, G i j = 0

/-- A generator with zero diagonal is zero: its columns are nonnegative and sum to zero. -/
theorem generator_zero_diag (G : Matrix (Fin M) (Fin M) ℝ) (hG : IsGenerator G)
    (hd : ∀ i, G i i = 0) : G = 0 := by
  ext i j
  have hnn : ∀ k ∈ (univ : Finset (Fin M)), 0 ≤ G k j := by
    intro k _
    by_cases hk : k = j
    · subst hk; simp [hd]
    · exact hG.1 k j hk
  have := (Finset.sum_eq_zero_iff_of_nonneg hnn).mp (hG.2 j) i (mem_univ i)
  simpa using this

/-- The single-mode term on the lattice: `(chord γ *ᵥ W) j = γ (W (j+1) - W (j-1))`
(open ends). -/
noncomputable def chord (γ : ℝ) : Matrix (Fin M) (Fin M) ℝ :=
  fun i j => if j.val = i.val + 1 then γ else if j.val + 1 = i.val then -γ else 0

theorem chord_diag (γ : ℝ) (i : Fin M) : chord γ i i = 0 := by
  simp [chord]

theorem chord_antisymm (γ : ℝ) (i j : Fin M) : chord γ j i = - chord γ i j := by
  unfold chord
  split_ifs <;> first | (exfalso; omega) | ring

theorem chord_ne_zero (γ : ℝ) (hγ : γ ≠ 0) (hM : 2 ≤ M) :
    (chord γ : Matrix (Fin M) (Fin M) ℝ) ≠ 0 := by
  intro h
  have := congrFun (congrFun h ⟨0, by omega⟩) ⟨1, by omega⟩
  simp [chord] at this
  exact hγ this

/-- An odd kernel with zero diagonal is not a rate matrix, with either sign. -/
theorem chord_not_generator (γ : ℝ) (hγ : γ ≠ 0) (hM : 2 ≤ M) :
    ¬ IsGenerator (chord γ : Matrix (Fin M) (Fin M) ℝ) ∧
    ¬ IsGenerator (-(chord γ) : Matrix (Fin M) (Fin M) ℝ) := by
  constructor
  · intro hG
    exact chord_ne_zero γ hγ hM (generator_zero_diag _ hG (chord_diag γ))
  · intro hG
    have h0 := generator_zero_diag _ hG (fun i => by simp [chord_diag])
    exact chord_ne_zero γ hγ hM (neg_eq_zero.mp h0)

/-- If the change of `W = u - v` depends on `W` alone, the two generators are `A` and
`-A`. -/
theorem closure (Gp Gm A : Matrix (Fin M) (Fin M) ℝ)
    (h : ∀ u v : Fin M → ℝ, 0 ≤ u → 0 ≤ v → Gp *ᵥ u + Gm *ᵥ v = A *ᵥ (u - v)) :
    Gp = A ∧ Gm = -A := by
  have hs : ∀ j : Fin M, (0 : Fin M → ℝ) ≤ Pi.single j 1 := by
    intro j k; by_cases hk : k = j <;> simp [hk]
  constructor
  · ext i j
    have := congrFun (h (Pi.single j 1) 0 (hs j) le_rfl) i
    simpa [Matrix.mulVec_single_one] using this
  · ext i j
    have := congrFun (h 0 (Pi.single j 1) le_rfl (hs j)) i
    simp [Matrix.mulVec_neg] at this
    simpa using this

/-- **RL3.** No one-body rule, with any generators for the forward and the backward
pieces, reproduces the single-mode term. -/
theorem no_one_body_rule (γ : ℝ) (hγ : γ ≠ 0) (hM : 2 ≤ M) :
    ¬ ∃ Gp Gm : Matrix (Fin M) (Fin M) ℝ, IsGenerator Gp ∧ IsGenerator Gm ∧
      ∀ u v : Fin M → ℝ, 0 ≤ u → 0 ≤ v → Gp *ᵥ u + Gm *ᵥ v = chord γ *ᵥ (u - v) := by
  rintro ⟨Gp, Gm, hp, hm, h⟩
  obtain ⟨rfl, rfl⟩ := closure Gp Gm (chord γ) h
  exact (chord_not_generator γ hγ hM).1 hp

/-- **RL3, the flux form.** A fixed rate per world gives the flux `n * q`, which vanishes
where there are no worlds; the chord term needs `γ w`, set by the midpoint. -/
theorem one_body_flux (q γ : ℝ) (hγ : γ ≠ 0) :
    ¬ ∀ n w : ℝ, 0 ≤ n → n * q = γ * w := by
  intro h
  have := h 0 1 le_rfl
  simp at this
  exact hγ this.symm

end Wpmw.RateLaw
