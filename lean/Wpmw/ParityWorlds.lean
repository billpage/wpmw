/-
  Signs as parities: supplement docs/supplement/signs_as_parities.md (labels RP), and step 31,
  docs/analysis/leaning_worlds.md (labels LW).

  * `royer_difference`, `royer_sum`, `royer_bound`, `royer_upper_iff`, `royer_lower_iff`
    (RP1): equations (22) to (24) of A. Royer, Phys. Rev. A 15, 449 (1977), for any
    linear map `S` on a complex inner-product space. The real part of `⟨ψ, S ψ⟩` is the
    squared norm of the even part `(ψ + S ψ)/2` minus that of the odd part. If `S`
    preserves norms, the two add to `‖ψ‖²`, the mean lies between `-‖ψ‖²` and `‖ψ‖²`,
    and it reaches the upper (lower) end exactly when `S ψ = ψ` (`S ψ = -ψ`).
  * `map_even`, `map_odd`: if `S` applied twice does nothing, the two parts are
    eigenvectors of `S` with eigenvalues `+1` and `-1` (Royer's (13) to (16)).
  * `halfTurn` and `halfTurn_involutive`, `halfTurn_wigner`, `halfTurn_planeWave` (RP1,
    RP2): the half turn about `(X, P)` on wave functions; done twice it is the identity;
    at `x = X - Y` the integrand of its mean is the integrand of Wigner's formula; and it
    exchanges the plane waves of momentum `P + K` and `P - K`.
  * `dens_sum`, `dens_diff`, `dens_pos`, `cur_sum`, `cur_diff`, `force` (LW8, LW9): the two
    populations `(B ± W)/2`; their currents add to one that does not depend on `P`, and
    differ by the current of the quantum Liouville equation; the force on a world of
    sign `s` is the classical one plus `s Jq/(B + s W)`; both populations are positive
    where `|W| < B`.
  * `exchange_net`, `exchange_number` (step 31 §6.2): one exchange of signs changes the net counts
    of donor and receiver by `-2` and `+2` and leaves the number of worlds alone.
  * `royer_levels` (§2.5): if the orthonormal states `e n` are even for even `n` and odd
    for odd `n`, the mean of `S` is the sum of the level probabilities with alternating
    signs (Royer 1985; 1989, (64)), here for a state with finitely many levels.
  * `half_period` (§2.5): half a period of a harmonic well multiplies level `n` by
    `-i (-1)^n`, so it is the half turn, times `-i`.
  * `two_slits_sum`, `two_slits_diff` (RP8): two amplitudes added and subtracted.
  * `uneven_net`, `uneven_sum` (LW11): if the filling is `B + σ` in place of `B` while the forces
    are those for an even filling, the net current is `J (1 + B σ/(B² - W²))` and the total
    current is `-J W σ/(B² - W²)`.
  * `push_conserves`, `flips_track`, `remainder_le_half` (LW4): the push on words of bits
    conserves votes plus twice the remainders; the flips made follow the gains up to the change
    of the remainder; and a remainder after rounding is at most one half.
  * `flips_invisible` (LW5): if votes plus twice the remainders make the flow, these totals do not
    depend on which flips are made.
  * `rung_stepUp`, `answer_changes` (LW7): on the ladder of four values a step up adds one to the value of
    a world, and changes its answer exactly when it leans the new way.
  * `mirror_pairs` (RP9): for the rank-one matrix `ρ = u vᵀ`, `tr(ρ S ρ S) = (vᵀ S u)²`.
    With `u = ψ`, `v = ψ*` and `S` the half turn, the left side is the overlap of the
    state with its turned image and the right side the square of the mean parity.
-/
import Mathlib.Algebra.Order.Round
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.InnerProductSpace.Orthonormal
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Module
import Mathlib.Tactic.Ring

open Complex

namespace Wpmw.ParityWorlds

section Royer

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The even part of `ψ` under `S`. -/
noncomputable def even (S : E →ₗ[ℂ] E) (ψ : E) : E := (1 / 2 : ℂ) • (ψ + S ψ)

/-- The odd part of `ψ` under `S`. -/
noncomputable def odd (S : E →ₗ[ℂ] E) (ψ : E) : E := (1 / 2 : ℂ) • (ψ - S ψ)

theorem even_add_odd (S : E →ₗ[ℂ] E) (ψ : E) : even S ψ + odd S ψ = ψ := by
  unfold even odd
  module

theorem map_even (S : E →ₗ[ℂ] E) (hS : ∀ φ, S (S φ) = φ) (ψ : E) :
    S (even S ψ) = even S ψ := by
  simp only [even, map_smul, map_add, hS]
  rw [add_comm]

theorem map_odd (S : E →ₗ[ℂ] E) (hS : ∀ φ, S (S φ) = φ) (ψ : E) :
    S (odd S ψ) = -odd S ψ := by
  simp only [odd, map_smul, map_sub, hS]
  module

theorem norm_half_sq (v : E) : ‖(1 / 2 : ℂ) • v‖ ^ 2 = ‖v‖ ^ 2 / 4 := by
  rw [norm_smul, mul_pow]
  norm_num
  ring

/-- Royer (22): the mean of `S` is the even weight minus the odd weight. -/
theorem royer_difference (S : E →ₗ[ℂ] E) (ψ : E) :
    ‖even S ψ‖ ^ 2 - ‖odd S ψ‖ ^ 2 = (inner ℂ ψ (S ψ)).re := by
  have h1 := @norm_add_sq ℂ E _ _ _ ψ (S ψ)
  have h2 := @norm_sub_sq ℂ E _ _ _ ψ (S ψ)
  simp only [RCLike.re_to_complex] at h1 h2
  rw [even, odd, norm_half_sq, norm_half_sq, h1, h2]
  ring

/-- Royer (23): the two weights add to the norm squared. -/
theorem royer_sum (S : E →ₗ[ℂ] E) (hn : ∀ φ, ‖S φ‖ = ‖φ‖) (ψ : E) :
    ‖even S ψ‖ ^ 2 + ‖odd S ψ‖ ^ 2 = ‖ψ‖ ^ 2 := by
  have h1 := @norm_add_sq ℂ E _ _ _ ψ (S ψ)
  have h2 := @norm_sub_sq ℂ E _ _ _ ψ (S ψ)
  rw [even, odd, norm_half_sq, norm_half_sq, h1, h2, hn]
  ring

/-- Royer (24): the bound. -/
theorem royer_bound (S : E →ₗ[ℂ] E) (hn : ∀ φ, ‖S φ‖ = ‖φ‖) (ψ : E) :
    |(inner ℂ ψ (S ψ)).re| ≤ ‖ψ‖ ^ 2 := by
  have h1 := royer_difference S ψ
  have h2 := royer_sum S hn ψ
  rw [abs_le]
  constructor <;> linarith [sq_nonneg ‖even S ψ‖, sq_nonneg ‖odd S ψ‖]

/-- The upper bound is reached exactly by the even states. -/
theorem royer_upper_iff (S : E →ₗ[ℂ] E) (hn : ∀ φ, ‖S φ‖ = ‖φ‖) (ψ : E) :
    (inner ℂ ψ (S ψ)).re = ‖ψ‖ ^ 2 ↔ S ψ = ψ := by
  have h1 := royer_difference S ψ
  have h2 := royer_sum S hn ψ
  constructor
  · intro h
    have h0 : ‖odd S ψ‖ ^ 2 = 0 := by linarith
    have h3 : odd S ψ = 0 := by simpa using h0
    have h4 : ψ - S ψ = 0 := (smul_eq_zero.mp h3).resolve_left (by norm_num)
    exact (sub_eq_zero.mp h4).symm
  · intro h
    have h3 : odd S ψ = 0 := by simp [odd, h]
    rw [h3, norm_zero] at h1 h2
    linarith

/-- The lower bound is reached exactly by the odd states. -/
theorem royer_lower_iff (S : E →ₗ[ℂ] E) (hn : ∀ φ, ‖S φ‖ = ‖φ‖) (ψ : E) :
    (inner ℂ ψ (S ψ)).re = -‖ψ‖ ^ 2 ↔ S ψ = -ψ := by
  have h1 := royer_difference S ψ
  have h2 := royer_sum S hn ψ
  constructor
  · intro h
    have h0 : ‖even S ψ‖ ^ 2 = 0 := by linarith
    have h3 : even S ψ = 0 := by simpa using h0
    have h4 : ψ + S ψ = 0 := (smul_eq_zero.mp h3).resolve_left (by norm_num)
    exact (neg_eq_of_add_eq_zero_right h4).symm
  · intro h
    have h3 : even S ψ = 0 := by simp [even, h]
    rw [h3, norm_zero] at h1 h2
    linarith

end Royer

section HalfTurn

/-- Half a turn of phase space about `(X, P)`, acting on wave functions. -/
noncomputable def halfTurn (ħ X P : ℝ) (ψ : ℝ → ℂ) : ℝ → ℂ :=
  fun x => Complex.exp (2 * I * P * (x - X) / ħ) * ψ (2 * X - x)

theorem halfTurn_involutive (ħ X P : ℝ) (ψ : ℝ → ℂ) :
    halfTurn ħ X P (halfTurn ħ X P ψ) = ψ := by
  funext x
  simp only [halfTurn]
  rw [← mul_assoc, ← Complex.exp_add]
  have h : (2 * I * P * (x - X) / ħ + 2 * I * P * (((2 * X - x : ℝ) : ℂ) - X) / ħ : ℂ) = 0 := by
    push_cast
    ring
  rw [h, Complex.exp_zero, one_mul]
  congr 1
  ring

/-- The integrand of `⟨ψ, Π ψ⟩` at `x = X - Y` is the integrand of Wigner's formula. -/
theorem halfTurn_wigner (ħ X P Y : ℝ) (ψ : ℝ → ℂ) :
    (starRingEnd ℂ) (ψ (X - Y)) * halfTurn ħ X P ψ (X - Y)
      = Complex.exp (-(2 * I * P * Y / ħ)) * ((starRingEnd ℂ) (ψ (X - Y)) * ψ (X + Y)) := by
  simp only [halfTurn]
  have h1 : 2 * X - (X - Y) = X + Y := by ring
  have h2 : (2 * I * P * (((X - Y : ℝ) : ℂ) - X) / ħ : ℂ) = -(2 * I * P * Y / ħ) := by
    push_cast
    ring
  rw [h1, h2]
  ring

/-- A half turn about `(X, P)` exchanges the plane waves of momentum `P + K` and `P - K`,
up to a phase that depends on `X`. -/
theorem halfTurn_planeWave (ħ X P K : ℝ) :
    halfTurn ħ X P (fun x : ℝ => Complex.exp (I * (P + K) * x / ħ))
      = fun x : ℝ =>
        Complex.exp (2 * I * K * X / ħ) * Complex.exp (I * (P - K) * x / ħ) := by
  funext x
  simp only [halfTurn]
  rw [← Complex.exp_add, ← Complex.exp_add]
  congr 1
  push_cast
  ring

end HalfTurn

section Fluids

variable {F : Type*} [Field F]

/-- Density of the worlds of sign `s = ±1`: `B` is the fixed total, `W` the excess. -/
def dens (B W s : F) : F := (B + s * W) / 2

theorem dens_sum (B W : F) (h2 : (2 : F) ≠ 0) : dens B W 1 + dens B W (-1) = B := by
  unfold dens
  field_simp
  ring

theorem dens_diff (B W : F) (h2 : (2 : F) ≠ 0) : dens B W 1 - dens B W (-1) = W := by
  unfold dens
  field_simp
  ring

/-- Momentum current of the worlds of sign `s`: the classical force `f` on all of them,
and half of the quantum current with the sign `s`. -/
def cur (f B W Jq s : F) : F := f * dens B W s + s * Jq / 2

theorem cur_diff (f B W Jq : F) (h2 : (2 : F) ≠ 0) :
    cur f B W Jq 1 - cur f B W Jq (-1) = f * W + Jq := by
  unfold cur dens
  field_simp
  ring

theorem cur_sum (f B W Jq : F) (h2 : (2 : F) ≠ 0) :
    cur f B W Jq 1 + cur f B W Jq (-1) = f * B := by
  unfold cur dens
  field_simp
  ring

theorem force (f B W Jq s : F) (h2 : (2 : F) ≠ 0) (h : B + s * W ≠ 0) :
    cur f B W Jq s / dens B W s = f + s * Jq / (B + s * W) := by
  unfold cur dens
  field_simp

theorem dens_pos (B W : ℝ) (h : |W| < B) : 0 < dens B W 1 ∧ 0 < dens B W (-1) := by
  have h' := abs_lt.mp h
  unfold dens
  constructor <;> linarith [h'.1, h'.2]

end Fluids

section Exchange

/-- Numbers of yes and no worlds in a donor cell and a receiver cell. -/
structure Cells where
  dYes : ℤ
  dNo : ℤ
  rYes : ℤ
  rNo : ℤ

/-- A yes world of the donor and a no world of the receiver exchange signs. -/
def Cells.exchange (c : Cells) : Cells := ⟨c.dYes - 1, c.dNo + 1, c.rYes + 1, c.rNo - 1⟩

theorem exchange_net (c : Cells) :
    (c.exchange.dYes - c.exchange.dNo = c.dYes - c.dNo - 2)
    ∧ (c.exchange.rYes - c.exchange.rNo = c.rYes - c.rNo + 2) := by
  unfold Cells.exchange
  constructor <;> ring

theorem exchange_number (c : Cells) :
    (c.exchange.dYes + c.exchange.dNo = c.dYes + c.dNo)
    ∧ (c.exchange.rYes + c.exchange.rNo = c.rYes + c.rNo) := by
  unfold Cells.exchange
  constructor <;> ring

end Exchange

section Uneven

/-- Net current when the filling is uneven by `σ` and the forces assume that it is even. -/
theorem uneven_net (B W σ J : ℝ) (h1 : B + W ≠ 0) (h2 : B - W ≠ 0) :
    (B + σ + W) / 2 * (J / (B + W)) - (B + σ - W) / 2 * (-(J / (B - W)))
      = J * (1 + B * σ / (B ^ 2 - W ^ 2)) := by
  have h3 : B ^ 2 - W ^ 2 = (B + W) * (B - W) := by ring
  rw [h3]
  field_simp
  ring

/-- Total current in the same case: it vanishes only for an even filling (or `J W = 0`). -/
theorem uneven_sum (B W σ J : ℝ) (h1 : B + W ≠ 0) (h2 : B - W ≠ 0) :
    (B + σ + W) / 2 * (J / (B + W)) + (B + σ - W) / 2 * (-(J / (B - W)))
      = -(J * W * σ / (B ^ 2 - W ^ 2)) := by
  have h3 : B ^ 2 - W ^ 2 = (B + W) * (B - W) := by ring
  rw [h3]
  field_simp
  ring

end Uneven

section Levels

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- Royer 1985: the mean parity from the probabilities of the levels of a symmetric well. -/
theorem royer_levels (S : E →ₗ[ℂ] E) (e : ℕ → E) (he : Orthonormal ℂ e)
    (hS : ∀ n, S (e n) = ((-1 : ℂ) ^ n) • e n) (s : Finset ℕ) (c : ℕ → ℂ) :
    (inner ℂ (∑ n ∈ s, c n • e n) (S (∑ n ∈ s, c n • e n))).re
      = ∑ n ∈ s, (-1 : ℝ) ^ n * ‖c n‖ ^ 2 := by
  have h1 : S (∑ n ∈ s, c n • e n) = ∑ n ∈ s, (c n * (-1 : ℂ) ^ n) • e n := by
    rw [map_sum]
    refine Finset.sum_congr rfl fun n _ => ?_
    rw [map_smul, hS, smul_smul]
  rw [h1, he.inner_sum, Complex.re_sum]
  refine Finset.sum_congr rfl fun n _ => ?_
  have h2 : (starRingEnd ℂ) (c n) * (c n * (-1 : ℂ) ^ n)
      = (((-1 : ℝ) ^ n * ‖c n‖ ^ 2 : ℝ) : ℂ) := by
    rw [← mul_assoc, Complex.conj_mul']
    push_cast
    ring
  rw [h2, Complex.ofReal_re]

/-- Half a period of a harmonic well multiplies level `n` by `-i (-1)^n`. -/
theorem half_period (n : ℕ) :
    Complex.exp (-(I * Real.pi * (n + 1 / 2))) = -I * (-1 : ℂ) ^ n := by
  have h : (-(I * Real.pi * (n + 1 / 2)) : ℂ) = -(Real.pi / 2 * I) + n * (-(Real.pi * I)) := by
    ring
  rw [h, Complex.exp_add, Complex.exp_nat_mul, Complex.exp_neg, Complex.exp_neg,
    Complex.exp_pi_mul_I, Complex.exp_pi_div_two_mul_I, Complex.inv_I]
  norm_num

end Levels

section Pairs

theorem two_slits_sum (a b : ℂ) :
    ‖a + b‖ ^ 2 / 2 + ‖a - b‖ ^ 2 / 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
  simp only [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, Complex.add_re, Complex.add_im,
    Complex.sub_re, Complex.sub_im]
  ring

theorem two_slits_diff (a b : ℂ) :
    ‖a + b‖ ^ 2 / 2 - ‖a - b‖ ^ 2 / 2 = 2 * ((starRingEnd ℂ) a * b).re := by
  simp only [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, Complex.add_re, Complex.add_im,
    Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

open Matrix in
/-- For a pure state the overlap with the turned image is the square of the mean parity. -/
theorem mirror_pairs {ι R : Type*} [Fintype ι] [CommRing R] (u v : ι → R) (S : Matrix ι ι R) :
    (vecMulVec u v * S * vecMulVec u v * S).trace = (v ⬝ᵥ S *ᵥ u) ^ 2 := by
  have h1 : vecMulVec u v * S * vecMulVec u v = (v ⬝ᵥ S *ᵥ u) • vecMulVec u v := by
    rw [Matrix.vecMulVec_mul, Matrix.vecMulVec_mul_vecMulVec, Matrix.dotProduct_mulVec]
    ext i j
    simp only [vecMulVec_apply, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  have h2 : (vecMulVec u v * S).trace = v ⬝ᵥ S *ᵥ u := by
    rw [Matrix.vecMulVec_mul, Matrix.trace_vecMulVec, Matrix.dotProduct_mulVec, dotProduct_comm]
  rw [h1, Matrix.smul_mul, Matrix.trace_smul, h2, smul_eq_mul, sq]

end Pairs

section Bits

/-- A column of words on a ring of `n` rows, with votes `N` and remainders `r`. Whatever the flow `z`
through the faces and whatever numbers of flips `e` are made, `Σ (N + 2 r)` does not change. -/
theorem push_conserves {n : ℕ} [NeZero n] (N r z e : ZMod n → ℝ) :
    ∑ j, ((N j + 2 * e j) + 2 * (r j + (z j - z (j + 1)) - e j)) = ∑ j, (N j + 2 * r j) := by
  have h : ∑ j, z (j + 1) = ∑ j, z j := Equiv.sum_comp (Equiv.addRight (1 : ZMod n)) z
  have h2 : ∀ j, (N j + 2 * e j) + 2 * (r j + (z j - z (j + 1)) - e j)
      = (N j + 2 * r j) + 2 * (z j - z (j + 1)) := fun j => by ring
  simp only [h2, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, h, sub_self,
    mul_zero, add_zero]

/-- If the flow is made by the totals `N + 2 r`, through any function `z` of them, then the totals after a
push do not depend on the numbers of flips `e`. -/
theorem flips_invisible {n : ℕ} (z : (ZMod n → ℝ) → ZMod n → ℝ) (N r e : ZMod n → ℝ) (j : ZMod n) :
    let a := fun i => N i + 2 * r i
    (N j + 2 * e j) + 2 * (r j + (z a j - z a (j + 1)) - e j) = a j + 2 * (z a j - z a (j + 1)) := by
  intro a; simp only [a]; ring

/-- The value of a world with a large answer `s` and a small answer `c` worth one half (`true` is yes). -/
def rung (s c : Bool) : ℚ := (if s then 1 else -1) + (if c then 1 else -1) / 2

/-- One step up: the small answer changes, and the large one changes with it if the world already leans to
yes. This is adding one in binary. -/
def stepUp (s c : Bool) : Bool × Bool := (s || c, !c)

/-- A step up adds exactly one to the value of a world, unless it is on the last rung. -/
theorem rung_stepUp (s c : Bool) (h : (s && c) = false) :
    rung (stepUp s c).1 (stepUp s c).2 = rung s c + 1 := by
  cases s <;> cases c <;> simp_all [rung, stepUp] <;> norm_num

/-- The large answer changes exactly when a world that says no and leans to yes steps up. -/
theorem answer_changes (s c : Bool) (h : (s && c) = false) :
    (stepUp s c).1 ≠ s ↔ (s = false ∧ c = true) := by
  cases s <;> cases c <;> simp_all [stepUp]

/-- The flips made in a word follow the gains received, up to the change of the remainder. -/
theorem flips_track (a e r : ℕ → ℝ) (h : ∀ t, r (t + 1) = r t + a t - e t) (T : ℕ) :
    ∑ t ∈ Finset.range T, e t = ∑ t ∈ Finset.range T, a t + r 0 - r T := by
  induction T with
  | zero => simp
  | succ T ih => rw [Finset.sum_range_succ, Finset.sum_range_succ, ih, h T]; ring

/-- After rounding to the nearest number of flips the remainder is at most one half. -/
theorem remainder_le_half (q : ℝ) : |q - round q| ≤ 1 / 2 := abs_sub_round q

end Bits

end Wpmw.ParityWorlds
