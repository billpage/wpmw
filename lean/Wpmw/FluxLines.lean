/-
  Step 27, open item FL-SP1: what fixes the momentum current of the Wigner flux form.
  docs/analysis/flux_lines_and_identity.md (prefix FL), Proposition FL5 and §11.

  Chord variables. At a midpoint `X` a momentum current that commutes with translations in
  momentum is a multiplier `m Y` acting on `ρ̃(X, Y)`; here `m Y` is a covector (an element
  of `E →L[ℝ] ℝ`) at each half-chord `Y`, and `E` is the configuration space (`ℝ^n`, or any
  real normed space where no compactness is needed). The continuity equation fixes only the
  radial component, `m Y Y = -1/2 (V(X + Y) - V(X - Y))`.

  Results:
  * `current_unique_1d` (FL5(c)): in one dimension, two differentiable currents with the
    same derivative that both vanish at `+∞` are equal.
  * `chord_continuity` (FL5(a)): for `V` of class C¹ on any real normed space,
    `∫_{-1}^{1} V'(X + sY) Y ds = V(X + Y) - V(X - Y)`; `chordMean_radial` restates it
    for the chord-mean multiplier.
  * `hasFDerivAt_residual`, `segment_eq_chordMean` (FL5(d), chord-variable form): the
    derivative of the compensated residual in `Y` is
    `V'(X + Y) + V'(X - Y) - 2 V'(X)`, and the multiplier of the straight-segment current,
    `-1/4 ∫ ∂_Y R(X, sY) ds`, equals the quantum part of the chord-mean multiplier,
    `-1/2 ∫ (V'(X + sY) - V'(X)) ds`, for any C¹ potential in any dimension.
  * `eq_zero_of_symm_of_radial`, `multiplier_unique`: a differentiable multiplier with a
    symmetric derivative is determined by its radial component.
  * `hasFDerivAt_chordMean`, `chordMean_symm` (finite dimension, `V` of class C²): the
    chord-mean multiplier is differentiable and its derivative is symmetric.
  * `chordMean_unique` (FL12): the chord-mean multiplier is the only differentiable
    multiplier with a symmetric derivative that satisfies the continuity equation.

  Not formalised: the Fourier dictionary between multipliers in `Y` and currents in `P`
  (multiplication by `Y` is `(iħ/2) ∂_P`), and the transform of the event kernel `Θ`
  (CA3); these are the standard steps stated in the note.
-/
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.Analysis.Calculus.ContDiff.FiniteDimension
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Module

set_option maxSynthPendingDepth 3

namespace Wpmw.FluxLines

open Filter Topology MeasureTheory intervalIntegral

/-! ### One dimension: the current is fixed by its divergence and its decay -/

theorem const_zero_of_deriv_zero {g : ℝ → ℝ} (hd : Differentiable ℝ g)
    (h0 : ∀ p, deriv g p = 0) (hlim : Tendsto g atTop (𝓝 0)) (p : ℝ) : g p = 0 := by
  have hc : ∀ q, g q = g 0 := fun q => is_const_of_deriv_eq_zero hd h0 q 0
  have hconst : g = fun _ => g 0 := funext hc
  have h1 : Tendsto g atTop (𝓝 (g 0)) := by rw [hconst]; exact tendsto_const_nhds
  rw [hc p, tendsto_nhds_unique h1 hlim]

/-- FL5(c): two momentum currents with the same divergence that vanish at large momentum
are equal. -/
theorem current_unique_1d {J₁ J₂ : ℝ → ℝ} (h₁ : Differentiable ℝ J₁) (h₂ : Differentiable ℝ J₂)
    (hdiv : ∀ p, deriv J₁ p = deriv J₂ p)
    (hl₁ : Tendsto J₁ atTop (𝓝 0)) (hl₂ : Tendsto J₂ atTop (𝓝 0)) : J₁ = J₂ := by
  funext p
  have hd : Differentiable ℝ (J₁ - J₂) := h₁.sub h₂
  have h0 : ∀ q, deriv (J₁ - J₂) q = 0 := by
    intro q
    rw [deriv_sub (h₁ q) (h₂ q), hdiv q, sub_self]
  have hl : Tendsto (J₁ - J₂) atTop (𝓝 0) := by
    have := hl₁.sub hl₂
    rw [sub_zero] at this
    exact this
  have := const_zero_of_deriv_zero hd h0 hl p
  simp only [Pi.sub_apply] at this
  linarith

/-! ### Any dimension: continuity along the chord -/

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- FL5(a): the force integrated along the chord gives the potential difference. -/
theorem chord_continuity {V : E → ℝ} (hV : ContDiff ℝ 1 V) (X Y : E) :
    ∫ s in (-1 : ℝ)..1, fderiv ℝ V (X + s • Y) Y = V (X + Y) - V (X - Y) := by
  have hdiff : Differentiable ℝ V := hV.differentiable one_ne_zero
  have hderiv : ∀ s ∈ Set.uIcc (-1 : ℝ) 1,
      HasDerivAt (fun s : ℝ => V (X + s • Y)) (fderiv ℝ V (X + s • Y) Y) s := by
    intro s _
    have hline : HasDerivAt (fun s : ℝ => X + s • Y) Y s := by
      simpa using ((hasDerivAt_id s).smul_const Y).const_add X
    exact (hdiff (X + s • Y)).hasFDerivAt.comp_hasDerivAt s hline
  have hcont : Continuous (fun s : ℝ => fderiv ℝ V (X + s • Y) Y) := by
    have := hV.continuous_fderiv one_ne_zero
    exact (this.comp (continuous_const.add (continuous_id.smul continuous_const))).clm_apply
      continuous_const
  rw [integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable _ _)]
  simp [sub_eq_add_neg]

/-! ### Any dimension: straight momentum segments carry the chord mean -/

section Segment

variable {G : Type*} [NormedAddCommGroup G] [NormedSpace ℝ G] [CompleteSpace G]

theorem segment_symmetrize {F : ℝ → G} (hF : Continuous F) :
    ∫ s in (-1 : ℝ)..1, (F s + F (-s) - (2 : ℝ) • F 0)
      = (2 : ℝ) • ∫ s in (-1 : ℝ)..1, (F s - F 0) := by
  have hi : ∀ f : ℝ → G, Continuous f → IntervalIntegrable f volume (-1) 1 :=
    fun f hf => hf.intervalIntegrable _ _
  have hneg : ∫ s in (-1 : ℝ)..1, F (-s) = ∫ s in (-1 : ℝ)..1, F s := by
    rw [intervalIntegral.integral_comp_neg]; norm_num
  have e1 : ∫ s in (-1 : ℝ)..1, (F s + F (-s) - (2 : ℝ) • F 0)
      = (∫ s in (-1 : ℝ)..1, (F s + F (-s))) - ∫ _ in (-1 : ℝ)..1, (2 : ℝ) • F 0 :=
    integral_sub (hi (fun s => F s + F (-s)) (hF.add (hF.comp continuous_neg)))
      (hi (fun _ => (2 : ℝ) • F 0) continuous_const)
  have e2 : ∫ s in (-1 : ℝ)..1, (F s + F (-s))
      = (∫ s in (-1 : ℝ)..1, F s) + ∫ s in (-1 : ℝ)..1, F (-s) :=
    integral_add (hi F hF) (hi (fun s => F (-s)) (hF.comp continuous_neg))
  have e3 : ∫ s in (-1 : ℝ)..1, (F s - F 0)
      = (∫ s in (-1 : ℝ)..1, F s) - ∫ _ in (-1 : ℝ)..1, F 0 :=
    integral_sub (hi F hF) (hi (fun _ => F 0) continuous_const)
  rw [e1, e2, hneg, e3]
  simp only [intervalIntegral.integral_const]
  module

end Segment

/-- The derivative in the half-chord of the compensated residual
`R(X, Y) = V(X + Y) - V(X - Y) - 2 V'(X) Y`. -/
theorem hasFDerivAt_residual {V : E → ℝ} (hV : Differentiable ℝ V) (X Y : E) :
    HasFDerivAt (fun Y => V (X + Y) - V (X - Y) - 2 * fderiv ℝ V X Y)
      (fderiv ℝ V (X + Y) + fderiv ℝ V (X - Y) - (2 : ℝ) • fderiv ℝ V X) Y := by
  have h1 : HasFDerivAt (fun Y => V (X + Y)) (fderiv ℝ V (X + Y)) Y := by
    have := (hV (X + Y)).hasFDerivAt.comp Y ((hasFDerivAt_id Y).const_add X)
    simpa [Function.comp_def] using this
  have h2 : HasFDerivAt (fun Y => V (X - Y)) (-fderiv ℝ V (X - Y)) Y := by
    have := (hV (X - Y)).hasFDerivAt.comp Y ((hasFDerivAt_id Y).const_sub X)
    simpa [Function.comp_def] using this
  have h3 : HasFDerivAt (fun Y => 2 * fderiv ℝ V X Y) ((2 : ℝ) • fderiv ℝ V X) Y :=
    ((fderiv ℝ V X).hasFDerivAt (x := Y)).const_mul (2 : ℝ)
  refine ((h1.sub h2).sub h3).congr_fderiv ?_
  abel

/-- FL5(d) in chord variables, any dimension: the multiplier of the straight-segment
current, `-1/4 ∫ ∂_Y R(X, sY) ds` (the integrand written out by `hasFDerivAt_residual`),
is the quantum part of the chord-mean multiplier. -/
theorem segment_eq_chordMean {V : E → ℝ} (hV : ContDiff ℝ 1 V) (X Y : E) :
    -(1 / 4 : ℝ) • ∫ s in (-1 : ℝ)..1,
        (fderiv ℝ V (X + s • Y) + fderiv ℝ V (X - s • Y) - (2 : ℝ) • fderiv ℝ V X)
      = -(1 / 2 : ℝ) • ∫ s in (-1 : ℝ)..1, (fderiv ℝ V (X + s • Y) - fderiv ℝ V X) := by
  set F : ℝ → (E →L[ℝ] ℝ) := fun s => fderiv ℝ V (X + s • Y)
  have hF : Continuous F :=
    (hV.continuous_fderiv one_ne_zero).comp
      (continuous_const.add (continuous_id.smul continuous_const))
  have hm : ∀ s : ℝ, fderiv ℝ V (X - s • Y) = F (-s) := by
    intro s; simp [F, sub_eq_add_neg, neg_smul]
  have h0 : fderiv ℝ V X = F 0 := by simp [F]
  simp_rw [hm, h0]
  rw [segment_symmetrize hF, smul_smul]
  norm_num
  rfl

/-! ### Any dimension: a symmetric multiplier is fixed by its radial component -/

/-- A differentiable multiplier with a symmetric derivative whose radial component vanishes
is zero. Proof: differentiating `n Y Y = 0` and using the symmetry gives
`n Y = -n'(Y) Y`, so `t ↦ t • n (t • Y)` has derivative zero. -/
theorem eq_zero_of_symm_of_radial {n : E → (E →L[ℝ] ℝ)} (hd : Differentiable ℝ n)
    (hY : ∀ Y, n Y Y = 0) (hs : ∀ Y Z W, fderiv ℝ n Y Z W = fderiv ℝ n Y W Z) (Y : E) :
    n Y = 0 := by
  have hD : ∀ P Z, fderiv ℝ n P Z P + n P Z = 0 := by
    intro P Z
    have h1 : HasFDerivAt (fun y => n y y) ((n P).comp (ContinuousLinearMap.id ℝ E)
        + (fderiv ℝ n P).flip P) P :=
      (hd P).hasFDerivAt.clm_apply (hasFDerivAt_id P)
    have h0 : (fun y => n y y) = fun _ => (0 : ℝ) := funext hY
    rw [h0] at h1
    have := h1.unique (hasFDerivAt_const (0 : ℝ) P)
    have := congrArg (fun L => L Z) this
    simpa [add_comm] using this
  have hline : ∀ t : ℝ, HasDerivAt (fun t : ℝ => t • Y) Y t := fun t => by
    simpa using (hasDerivAt_id t).smul_const Y
  have hg : ∀ t, HasDerivAt (fun t : ℝ => t • n (t • Y))
      (t • fderiv ℝ n (t • Y) Y + n (t • Y)) t := by
    intro t
    have hc : HasDerivAt (fun t : ℝ => n (t • Y)) (fderiv ℝ n (t • Y) Y) t :=
      (hd (t • Y)).hasFDerivAt.comp_hasDerivAt t (hline t)
    have := (hasDerivAt_id' t).smul hc
    rw [one_smul] at this
    exact this
  have hg0 : ∀ t, deriv (fun t : ℝ => t • n (t • Y)) t = 0 := by
    intro t
    rw [(hg t).deriv]
    ext W
    have h1 := hD (t • Y) W
    rw [(fderiv ℝ n (t • Y) W).map_smul, hs (t • Y) W Y] at h1
    simpa [smul_eq_mul] using h1
  have hgd : Differentiable ℝ (fun t : ℝ => t • n (t • Y)) := fun t => (hg t).differentiableAt
  have := is_const_of_deriv_eq_zero hgd hg0 1 0
  simpa using this

/-- Two differentiable multipliers with symmetric derivatives and the same radial component
(the same continuity data) are equal. -/
theorem multiplier_unique {m₁ m₂ : E → (E →L[ℝ] ℝ)} (h₁ : Differentiable ℝ m₁)
    (h₂ : Differentiable ℝ m₂)
    (hs₁ : ∀ Y Z W, fderiv ℝ m₁ Y Z W = fderiv ℝ m₁ Y W Z)
    (hs₂ : ∀ Y Z W, fderiv ℝ m₂ Y Z W = fderiv ℝ m₂ Y W Z)
    (hc : ∀ Y, m₁ Y Y = m₂ Y Y) : m₁ = m₂ := by
  funext Y
  have hd : Differentiable ℝ (m₁ - m₂) := h₁.sub h₂
  have hY : ∀ Y, (m₁ - m₂) Y Y = 0 := by intro Y; simp [hc Y]
  have hs : ∀ Y Z W, fderiv ℝ (m₁ - m₂) Y Z W = fderiv ℝ (m₁ - m₂) Y W Z := by
    intro Y Z W
    rw [fderiv_sub (h₁ Y) (h₂ Y)]
    simp [hs₁ Y Z W, hs₂ Y Z W]
  have := eq_zero_of_symm_of_radial hd hY hs Y
  simpa [sub_eq_zero] using this

/-! ### The chord-mean multiplier -/

/-- The chord-mean multiplier: minus one half of the gradient of `V` integrated along the
chord, `-1/2 ∫_{-1}^{1} V'(X + sY) ds`. -/
noncomputable def chordMean (V : E → ℝ) (X Y : E) : E →L[ℝ] ℝ :=
  (-(1 / 2 : ℝ)) • ∫ s in (-1 : ℝ)..1, fderiv ℝ V (X + s • Y)

/-- Its radial component is the continuity equation's. -/
theorem chordMean_radial {V : E → ℝ} (hV : ContDiff ℝ 1 V) (X Y : E) :
    chordMean V X Y Y = -(1 / 2 : ℝ) * (V (X + Y) - V (X - Y)) := by
  have hF : Continuous (fun s : ℝ => fderiv ℝ V (X + s • Y)) :=
    (hV.continuous_fderiv one_ne_zero).comp
      (continuous_const.add (continuous_id.smul continuous_const))
  rw [chordMean, ContinuousLinearMap.smul_apply,
    ContinuousLinearMap.intervalIntegral_apply (hF.intervalIntegrable _ _),
    chord_continuity hV X Y, smul_eq_mul]

theorem hasFDerivAt_chordMean [FiniteDimensional ℝ E] {V : E → ℝ} (hV : ContDiff ℝ 2 V)
    (X Y : E) :
    HasFDerivAt (chordMean V X)
      ((-(1 / 2 : ℝ)) • ∫ s in (-1 : ℝ)..1, s • fderiv ℝ (fderiv ℝ V) (X + s • Y)) Y := by
  have hV1 : ContDiff ℝ 1 (fderiv ℝ V) := hV.fderiv_right (by norm_num)
  have hV1d : Differentiable ℝ (fderiv ℝ V) := hV1.differentiable one_ne_zero
  have hV2c : Continuous (fderiv ℝ (fderiv ℝ V)) := hV1.continuous_fderiv one_ne_zero
  have hV1c : Continuous (fderiv ℝ V) := hV1.continuous
  have hn : Continuous (fun x => ‖fderiv ℝ (fderiv ℝ V) x‖) := hV2c.norm
  -- the compact set swept by the chords from a neighbourhood of `Y`
  set K : Set E :=
    (fun p : ℝ × E => X + p.1 • p.2) '' (Set.Icc (-1 : ℝ) 1 ×ˢ Metric.closedBall Y 1)
  have hK : IsCompact K :=
    (isCompact_Icc.prod (isCompact_closedBall Y 1)).image
      (continuous_const.add (continuous_fst.smul continuous_snd))
  obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn hn.continuousOn
  have hsmooth : ∀ x : E, ∀ t : ℝ,
      HasFDerivAt (fun x => fderiv ℝ V (X + t • x))
        (t • fderiv ℝ (fderiv ℝ V) (X + t • x)) x := by
    intro x t
    have hl : HasFDerivAt (fun x : E => X + t • x) (t • ContinuousLinearMap.id ℝ E) x :=
      ((hasFDerivAt_id x).const_smul t).const_add X
    have := (hV1d (X + t • x)).hasFDerivAt.comp x hl
    simpa [Function.comp_def, ContinuousLinearMap.comp_smul] using this
  have key := intervalIntegral.hasFDerivAt_integral_of_dominated_of_fderiv_le
    (μ := volume) (a := -1) (b := 1) (bound := fun _ => C)
    (F := fun x t => fderiv ℝ V (X + t • x))
    (F' := fun x t => t • fderiv ℝ (fderiv ℝ V) (X + t • x))
    (s := Metric.ball Y 1) (x₀ := Y)
    (Metric.ball_mem_nhds Y one_pos)
    (Filter.Eventually.of_forall fun x =>
      ((hV1c.comp (continuous_const.add
        (continuous_id.smul continuous_const))).aestronglyMeasurable))
    ((hV1c.comp (continuous_const.add
      (continuous_id.smul continuous_const))).intervalIntegrable _ _)
    ((continuous_id.smul (hV2c.comp (continuous_const.add
      (continuous_id.smul continuous_const)))).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun t ht x hx => by
      have htI : t ∈ Set.Icc (-1 : ℝ) 1 := by
        rw [Set.uIoc_of_le (by norm_num)] at ht
        exact ⟨le_of_lt ht.1, ht.2⟩
      have hmem : X + t • x ∈ K :=
        ⟨(t, x), ⟨htI, Metric.ball_subset_closedBall hx⟩, rfl⟩
      have h1 : |t| ≤ 1 := abs_le.mpr ⟨htI.1, htI.2⟩
      have hb : ‖fderiv ℝ (fderiv ℝ V) (X + t • x)‖ ≤ C := by
        have := hC _ hmem
        rwa [norm_norm] at this
      calc ‖t • fderiv ℝ (fderiv ℝ V) (X + t • x)‖
          = |t| * ‖fderiv ℝ (fderiv ℝ V) (X + t • x)‖ := by rw [norm_smul, Real.norm_eq_abs]
        _ ≤ 1 * C := mul_le_mul h1 hb (norm_nonneg _) zero_le_one
        _ = C := one_mul C)
    intervalIntegrable_const
    (Filter.Eventually.of_forall fun t _ x _ => hsmooth x t)
  exact key.const_smul (-(1 / 2 : ℝ))

/-- The derivative of the chord-mean multiplier is symmetric (the multiplier is a gradient
in the half-chord): it is an average of second derivatives of `V`. -/
theorem chordMean_symm [FiniteDimensional ℝ E] {V : E → ℝ} (hV : ContDiff ℝ 2 V) (X Y Z W : E) :
    fderiv ℝ (chordMean V X) Y Z W = fderiv ℝ (chordMean V X) Y W Z := by
  have hV1 : ContDiff ℝ 1 (fderiv ℝ V) := hV.fderiv_right (by norm_num)
  have hV1d : Differentiable ℝ (fderiv ℝ V) := hV1.differentiable one_ne_zero
  have hVd : Differentiable ℝ V := hV.differentiable (by norm_num)
  have hV2c : Continuous (fderiv ℝ (fderiv ℝ V)) := hV1.continuous_fderiv one_ne_zero
  have hc : Continuous (fun s : ℝ => s • fderiv ℝ (fderiv ℝ V) (X + s • Y)) :=
    continuous_id.smul (hV2c.comp (continuous_const.add (continuous_id.smul continuous_const)))
  have hcZ : Continuous (fun s : ℝ => (s • fderiv ℝ (fderiv ℝ V) (X + s • Y)) Z) :=
    hc.clm_apply continuous_const
  have hcW : Continuous (fun s : ℝ => (s • fderiv ℝ (fderiv ℝ V) (X + s • Y)) W) :=
    hc.clm_apply continuous_const
  rw [(hasFDerivAt_chordMean hV X Y).fderiv]
  simp only [ContinuousLinearMap.smul_apply]
  rw [ContinuousLinearMap.intervalIntegral_apply (hc.intervalIntegrable _ _),
    ContinuousLinearMap.intervalIntegral_apply (hc.intervalIntegrable _ _),
    ContinuousLinearMap.intervalIntegral_apply (hcZ.intervalIntegrable _ _),
    ContinuousLinearMap.intervalIntegral_apply (hcW.intervalIntegrable _ _)]
  congr 1
  apply intervalIntegral.integral_congr
  intro s _
  simp only [ContinuousLinearMap.smul_apply]
  rw [second_derivative_symmetric (f := V) (f' := fderiv ℝ V)
    (fun y => (hVd y).hasFDerivAt) (hV1d (X + s • Y)).hasFDerivAt Z W]

/-- FL12: the chord-mean multiplier is the only differentiable multiplier with a symmetric
derivative that satisfies the continuity equation. -/
theorem chordMean_unique [FiniteDimensional ℝ E] {V : E → ℝ} (hV : ContDiff ℝ 2 V) (X : E)
    {m : E → (E →L[ℝ] ℝ)} (hm : Differentiable ℝ m)
    (hs : ∀ Y Z W, fderiv ℝ m Y Z W = fderiv ℝ m Y W Z)
    (hc : ∀ Y, m Y Y = -(1 / 2 : ℝ) * (V (X + Y) - V (X - Y))) :
    m = chordMean V X := by
  refine multiplier_unique hm (fun Y => (hasFDerivAt_chordMean hV X Y).differentiableAt)
    hs (chordMean_symm hV X) ?_
  intro Y
  rw [hc Y, chordMean_radial (hV.of_le (by norm_num)) X Y]

end Wpmw.FluxLines
