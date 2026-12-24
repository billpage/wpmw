/-
  Interacting lines: step 30, docs/analysis/interacting_lines.md (prefix IL).

  Setting. At one position the worlds sit on momentum cells indexed by `ℤ`; `n j` is the
  net count of cell `j` (positons minus negatons). Face `f` lies between cells `f - 1`
  and `f`. The *straddle count* of face `f` at half-width `r` is the net number of worlds
  within `r` cells of it, `n (f - r) + ... + n (f + r - 1)`.

  Results:
  * `straddle_step`: moving one face up changes the straddle count by
    `n (f + r) - n (f - r)`.
  * `flux_divergence` (IL1 and the mean of IL4): with the flux
    `J f = ∑ θ q * straddle n (r q) f`, the net count lost through the two faces of a
    cell is the event rule's change, `∑ θ q * (n (f - r q) - n (f + r q))`, for any finite
    set of channels, any strengths and any ring of counts.
  * `straddle_deriv` (IL1 in the continuum): `d/dP ∫_{P-ξ}^{P+ξ} W = W (P+ξ) - W (P-ξ)`
    for continuous `W`.
  * `cross` and `cross_net`, `cross_single`, `cross_minimal`, `cross_birth` (IL4): the
    rule by which one unit crosses from a donor cell to a receiver cell. Whatever the
    occupancies, the net counts change by `-1` and `+1`; cells that hold one sign keep
    holding one sign; the unsigned population afterwards is the least one compatible with
    the net counts; and a pair is born only if the donor has no positon and the receiver
    no negaton.
  * `four_actions_flux`: the net flux of the four-action rates across a face is the
    one-step flux `-κ (W k + W (k + 1))`.
-/
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

open Finset

namespace Wpmw.InteractingLines

section Straddle

variable {R : Type*} [CommRing R]

/-- Net number of worlds within `r` cells of face `f` (cells `f - r, ..., f + r - 1`). -/
def straddle (n : ℤ → R) (r : ℕ) (f : ℤ) : R :=
  ∑ i ∈ range (2 * r), n (f - r + i)

theorem straddle_step (n : ℤ → R) (r : ℕ) (f : ℤ) :
    straddle n r (f + 1) - straddle n r f = n (f + r) - n (f - r) := by
  unfold straddle
  have h := Finset.sum_range_succ' (fun i : ℕ => n (f - r + (i : ℤ))) (2 * r)
  have h2 := Finset.sum_range_succ (fun i : ℕ => n (f - r + (i : ℤ))) (2 * r)
  have e : ∑ i ∈ range (2 * r), n (f + 1 - r + (i : ℤ))
      = ∑ i ∈ range (2 * r), n (f - r + ((i + 1 : ℕ) : ℤ)) := by
    refine Finset.sum_congr rfl fun i _ => ?_
    congr 1; push_cast; ring
  have e2 : f - (r : ℤ) + ((2 * r : ℕ) : ℤ) = f + r := by push_cast; ring
  rw [e2] at h2
  simp only [Nat.cast_zero, add_zero] at h
  rw [e]
  linear_combination h2 - h

/-- The flux through face `f`: strength times straddle count, summed over channels. -/
def flux {Q : Type*} (s : Finset Q) (θ : Q → R) (r : Q → ℕ) (n : ℤ → R) (f : ℤ) : R :=
  ∑ q ∈ s, θ q * straddle n (r q) f

/-- **IL1 on the lattice.** Cell `f` lies between faces `f` and `f + 1`; what it gains is
the event rule, one unit of `θ` in from below and one out from above, per channel. -/
theorem flux_divergence {Q : Type*} (s : Finset Q) (θ : Q → R) (r : Q → ℕ)
    (n : ℤ → R) (f : ℤ) :
    flux s θ r n f - flux s θ r n (f + 1)
      = ∑ q ∈ s, θ q * (n (f - r q) - n (f + r q)) := by
  unfold flux
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun q _ => ?_
  linear_combination (-(θ q)) * straddle_step n (r q) f

end Straddle

/-- **IL1 in the continuum.** -/
theorem straddle_deriv (W : ℝ → ℝ) (hW : Continuous W) (ξ P : ℝ) :
    HasDerivAt (fun P => ∫ u in (P - ξ)..(P + ξ), W u) (W (P + ξ) - W (P - ξ)) P := by
  have h1 : ∀ x, HasDerivAt (fun x => ∫ u in (0 : ℝ)..x, W u) (W x) x := fun x =>
    intervalIntegral.integral_hasDerivAt_right (hW.intervalIntegrable _ _)
      (hW.stronglyMeasurableAtFilter _ _) hW.continuousAt
  have ha : HasDerivAt (fun P => ∫ u in (0 : ℝ)..(P + ξ), W u) (W (P + ξ)) P :=
    HasDerivAt.comp_add_const P ξ (h1 (P + ξ))
  have hb : HasDerivAt (fun P => ∫ u in (0 : ℝ)..(P - ξ), W u) (W (P - ξ)) P :=
    HasDerivAt.comp_sub_const P ξ (h1 (P - ξ))
  have e : (fun P => ∫ u in (P - ξ)..(P + ξ), W u)
      = fun P => (∫ u in (0 : ℝ)..(P + ξ), W u) - ∫ u in (0 : ℝ)..(P - ξ), W u := by
    funext x
    exact (intervalIntegral.integral_interval_sub_left (hW.intervalIntegrable _ _)
      (hW.intervalIntegrable _ _)).symm
  rw [e]
  exact ha.sub hb

/-- Two neighbouring cells: positons and negatons of the donor and of the receiver. -/
structure Pair where
  pd : ℕ
  nd : ℕ
  pr : ℕ
  nr : ℕ

namespace Pair

/-- Net count of the donor cell. -/
def netD (c : Pair) : ℤ := (c.pd : ℤ) - c.nd
/-- Net count of the receiver cell. -/
def netR (c : Pair) : ℤ := (c.pr : ℤ) - c.nr
/-- All worlds in the two cells, whatever their sign. -/
def unsigned (c : Pair) : ℤ := (c.pd : ℤ) + c.nd + c.pr + c.nr
/-- Each cell holds worlds of one sign only. -/
def Single (c : Pair) : Prop := (c.pd = 0 ∨ c.nd = 0) ∧ (c.pr = 0 ∨ c.nr = 0)

end Pair

/-- One unit crosses from the donor to the receiver (Definition IL4). In order: both
vanish; a positon steps; a negaton steps back; a pair is born. -/
def cross (c : Pair) : Pair :=
  if 0 < c.pd ∧ 0 < c.nr then { c with pd := c.pd - 1, nr := c.nr - 1 }
  else if 0 < c.pd then { c with pd := c.pd - 1, pr := c.pr + 1 }
  else if 0 < c.nr then { c with nd := c.nd + 1, nr := c.nr - 1 }
  else { c with nd := c.nd + 1, pr := c.pr + 1 }

/-- All four realisations change the net counts alike. -/
theorem cross_net (c : Pair) :
    (cross c).netD = c.netD - 1 ∧ (cross c).netR = c.netR + 1 := by
  unfold cross Pair.netD Pair.netR
  split_ifs <;> constructor <;> simp only [] <;> omega

/-- Cells that hold one sign keep holding one sign. -/
theorem cross_single (c : Pair) (h : c.Single) : (cross c).Single := by
  unfold cross
  unfold Pair.Single at *
  split_ifs <;> simp only [] <;> omega

/-- The population afterwards is the least one its net counts allow. -/
theorem cross_minimal (c : Pair) (h : c.Single) :
    (cross c).unsigned = |c.netD - 1| + |c.netR + 1| := by
  have hs := cross_single c h
  obtain ⟨h1, h2⟩ := cross_net c
  rw [← h1, ← h2]
  unfold Pair.Single at hs
  unfold Pair.unsigned Pair.netD Pair.netR
  rcases hs with ⟨a | a, b | b⟩ <;> rw [a, b] <;> simp

/-- A pair is born (the population grows) exactly when there is no world to move: no
positon in the donor and no negaton in the receiver. -/
theorem cross_birth (c : Pair) :
    c.unsigned < (cross c).unsigned ↔ c.pd = 0 ∧ c.nr = 0 := by
  unfold cross Pair.unsigned
  split_ifs <;> simp only [] <;> omega

/-- The net flux of the four actions across the face between `k` and `k + 1`: the hops
`(k-1 → k+1)` and `(k → k+2)` at rates `-(κ/2)(W (k-1) + W (k+1))` and
`-(κ/2)(W k + W (k+2))`, Focus onto `k` (one unit down across the face) and onto `k + 1`
(one unit up). It is the one-step flux. -/
theorem four_actions_flux {F : Type*} [Field F] [CharZero F] (κ : F) (W : ℤ → F) (k : ℤ) :
    -(κ / 2) * (W (k - 1) + W (k + 1)) + -(κ / 2) * (W k + W (k + 2))
      - (κ / 2) * (W (k + 1) - W (k - 1)) + (κ / 2) * (W (k + 2) - W k)
      = -κ * (W k + W (k + 1)) := by
  ring

end Wpmw.InteractingLines
