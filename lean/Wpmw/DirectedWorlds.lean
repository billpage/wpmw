/-
  Directed worlds: step 28, the tutorial step on the folds of step 27,
  docs/analysis/lines_that_turn_in_time.md §8 (prefix LT).

  A directed world is a chain of pieces of world line run in the order of a parameter
  `τ`, each with a direction in time `σ = dt/dτ = ±1`. Its turns are the joins.

  Results:
  * `net_crossing` (LT4): a chain whose pieces run between the times `t 0, …, t N`
    crosses the slice `t = s` with a net signed count `Σ crossing (t k) (t (k+1)) s`
    equal to `crossing (t 0) (t N) s`: it depends on the two ends only, however often
    the world turns. `net_crossing_carrier`: a world from before the slice to after it
    carries `+1`; `net_crossing_loop`: a world with both ends on one side carries `0`.
  * `four_readings` (LT3(b)): a turn with incoming direction `σin` and outgoing
    direction `σout` changes `W`, just after the event time against just before it, by
    `-1` at the incoming momentum and `+1` at the outgoing one, for all four choices:
    a kink `(1, 1)`, a birth `(-1, 1)`, an annihilation `(1, -1)` and a backward kink
    `(-1, -1)`.
  * `reflect_involutive`, `reflect_boost` (LT3(c)): the turn's momentum law
    `P ↦ 2P' - P` (reflection about the parent's momentum `P'`) is an involution and
    commutes with Galilean boosts.
  * `fold_smooth_in_parent_frame` (LT3(c)): a fold that reverses both `σ` and the
    momentum relative to the parent keeps `σ (P - P')`, so the position moves on in `τ`
    without a kink in the parent's frame.

  Conventions. `crossing a b s = before a s - before b s` with `before a s = 1` if
  `a < s` and `0` otherwise; a piece that ends exactly on the slice counts as after it.
  Directions are integers with `σ = 1 ∨ σ = -1`.
-/
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Wpmw.DirectedWorlds

open Finset

/-- `1` if the time `a` is before the slice `t = s`, else `0`. -/
noncomputable def before (a s : ℝ) : ℤ := if a < s then 1 else 0

/-- Signed crossing of the slice `t = s` by a piece of world line run from time `a` to
time `b`: `+1` forward through the slice, `-1` backward, `0` if it misses it. -/
noncomputable def crossing (a b s : ℝ) : ℤ := before a s - before b s

theorem crossing_forward {a b s : ℝ} (ha : a < s) (hb : s ≤ b) : crossing a b s = 1 := by
  have : ¬ b < s := not_lt.mpr hb
  simp [crossing, before, ha, this]

theorem crossing_backward {a b s : ℝ} (ha : s ≤ a) (hb : b < s) : crossing a b s = -1 := by
  have : ¬ a < s := not_lt.mpr ha
  simp [crossing, before, hb, this]

theorem crossing_same_side {a b s : ℝ} (h : (a < s ↔ b < s)) : crossing a b s = 0 := by
  by_cases ha : a < s
  · simp [crossing, before, ha, h.mp ha]
  · have : ¬ b < s := fun hb => ha (h.mpr hb)
    simp [crossing, before, ha, this]

/-- **LT4.** The net crossing of a directed world depends on its two ends only. -/
theorem net_crossing (t : ℕ → ℝ) (s : ℝ) (N : ℕ) :
    ∑ k ∈ range N, crossing (t k) (t (k + 1)) s = crossing (t 0) (t N) s := by
  unfold crossing
  exact sum_range_sub' (fun k => before (t k) s) N

/-- A world from before the slice to after it carries one unit through it, however often
it turns. -/
theorem net_crossing_carrier (t : ℕ → ℝ) (s : ℝ) (N : ℕ) (h0 : t 0 < s) (hN : s ≤ t N) :
    ∑ k ∈ range N, crossing (t k) (t (k + 1)) s = 1 := by
  rw [net_crossing]; exact crossing_forward h0 hN

/-- A world with both ends on one side of the slice (a loop from the future, or a closed
loop) contributes nothing to it. -/
theorem net_crossing_loop (t : ℕ → ℝ) (s : ℝ) (N : ℕ) (h : (t 0 < s ↔ t N < s)) :
    ∑ k ∈ range N, crossing (t k) (t (k + 1)) s = 0 := by
  rw [net_crossing]; exact crossing_same_side h

/-- A direction in time. -/
def IsSign (σ : ℤ) : Prop := σ = 1 ∨ σ = -1

/-- What a world turning at an event contributes to `W` just before the event time, at
its incoming and outgoing momenta. The piece before the turn (in `τ`) lies before the
event time if `σin = 1` and after it if `σin = -1`; the piece after the turn lies after
the event time if `σout = 1` and before it if `σout = -1`. A piece contributes its
direction where it lies. -/
def justBefore (σin σout : ℤ) : ℤ × ℤ :=
  (if σin = 1 then σin else 0, if σout = -1 then σout else 0)

/-- The same just after the event time. -/
def justAfter (σin σout : ℤ) : ℤ × ℤ :=
  (if σin = -1 then σin else 0, if σout = 1 then σout else 0)

/-- **LT3(b).** The four readings of a turn change `W` in the same way. -/
theorem four_readings (σin σout : ℤ) (hin : IsSign σin) (hout : IsSign σout) :
    justAfter σin σout - justBefore σin σout = (-1, 1) := by
  rcases hin with rfl | rfl <;> rcases hout with rfl | rfl <;> decide

/-- The turn's momentum law: reflection about the parent's momentum `P'`. -/
def reflect (P' P : ℝ) : ℝ := 2 * P' - P

theorem reflect_involutive (P' P : ℝ) : reflect P' (reflect P' P) = P := by
  unfold reflect; ring

/-- **LT3(c).** The reflection commutes with Galilean boosts. -/
theorem reflect_boost (P' P u : ℝ) : reflect (P' + u) (P + u) = reflect P' P + u := by
  unfold reflect; ring

/-- **LT3(c).** In the parent's frame a fold reverses the direction in time and the
momentum relative to the parent together, so `σ (P - P')` (`m` times the rate of change
of position along `τ`, relative to the parent) is the same on both sides. -/
theorem fold_smooth_in_parent_frame (σ P' P : ℝ) :
    (-σ) * (reflect P' P - P') = σ * (P - P') := by
  unfold reflect; ring

end Wpmw.DirectedWorlds
