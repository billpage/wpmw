/-
  Worlds with clocks: step 32, docs/analysis/opposite_worlds.md (labels OW).

  * `odd_rate` (OW1): if `S S = 1` is a half turn, `E` commutes with it and `O` changes sign, then the
    commutator of `E + O` with `S` is `2 O S`: only the part of the energy that is odd about the point
    changes the parity there.
  * `flow_kills_cube`, `third_derivative_cube` (OW2): a first-order operator (any derivation) gives 0
    on `u ^ 3` where `u = 0`; three derivatives give 6. So the third derivative in the quantum
    Liouville equation is not the action of any flow.
  * `functions_commutators` (OW3): on functions of `q` and `p`, in any commutative algebra with
    two commuting derivations, `s = h d/dp` and `P = -h d/dq` have the commutators used next
    (`h` stands for `i ħ`).
  * `system_partner_commute` (OW3): in any ring, `q + s` and `P` are a canonical pair, `s` and `p - P`
    are another, and each of the first two commutes with each of the last two.
  * `kinetic_split` (OW4): `P² - (p - P)² = 2 p P - p²`, so the kinetic energy of the system less that
    of the partner is Newton's drift and a clock, with nothing left.
  * `remainder_quadratic` (OW5): the exchange `V(q + s) - V(q) - V'(q) s - κ s²/2` is zero when `V` is a
    quadratic of curvature `κ`. `odd_part`: its odd part in `s` is the residual of step 14.
  * `amplitude_halfTurn` (OW6): if the partner packet is even, turning the state half a turn about
    `(X, P)` takes the amplitude at `(q, p)` to a phase times the amplitude at the opposite point
    `(2X - q, 2P - p)`. The half turn is that of `ParityWorlds`.
  * `flow_antisymm`, `weight_rate`, `total_weight`, `flow_sine`, `clock_cosine` (OW7): for a Hermitian
    exchange `r`, the weight of a group changes by flows from the other groups; what one gains the
    other loses; the total is constant; a flow is a sine of the angle between two clocks, and
    the exchange turns a clock at a rate that is a cosine of it.
  * `rios_ozorio_21` (OW8): equation (21) of Rios and Ozorio de Almeida (2002) is the difference of two
    clocks plus the change of the area of a triangle.
  * `jumps_both_ways` (OW9): jumps at the rates `max(J, 0)` and `max(-J, 0)` give the net flow `J`.
  * `own_clock_error`, `error_times_root` (OW13): if every world keeps a clock of its own and the exchange
    turns it by the cosine law, a small error `d` of one clock changes at `-1/2` times the relative gain
    of its group, so `sqrt n * d` is constant.
-/
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Wpmw.ParityWorlds

open Complex MeasureTheory

namespace Wpmw.OppositeWorlds

section Operators
variable {A : Type*} [Ring A]

theorem odd_rate (S E O : A) (hE : S * E = E * S) (hO : S * O = -(O * S)) :
    (E + O) * S - S * (E + O) = 2 * (O * S) := by
  rw [mul_add, hE, hO, add_mul, two_mul]; abel

theorem system_partner_commute (q p s P c : A)
    (hqp : Commute q p) (hqs : Commute q s) (hsP : Commute s P) (hpP : Commute p P)
    (hsp : s * p - p * s = c) (hqP : q * P - P * q = c) :
    (q + s) * P - P * (q + s) = c ∧ s * (p - P) - (p - P) * s = c ∧
    Commute (q + s) s ∧ Commute (q + s) (p - P) ∧ Commute P s ∧ Commute P (p - P) := by
  have h1 := hqp.eq
  have h2 := hqs.eq
  have h3 := hsP.eq
  have h4 := hpP.eq
  refine ⟨?_, ?_, ?_, ?_, hsP.symm, ?_⟩
  · linear_combination (norm := noncomm_ring) hqP + h3
  · linear_combination (norm := noncomm_ring) hsp - h3
  · show (q + s) * s = s * (q + s)
    linear_combination (norm := noncomm_ring) h2
  · show (q + s) * (p - P) = (p - P) * (q + s)
    linear_combination (norm := noncomm_ring) h1 - h3 + hsp - hqP
  · show P * (p - P) = (p - P) * P
    linear_combination (norm := noncomm_ring) -h4

theorem kinetic_split (p P : A) (h : Commute p P) :
    P * P - (p - P) * (p - P) = 2 * (p * P) - p * p := by
  have := h.eq
  linear_combination (norm := noncomm_ring) (-1 : ℤ) • this

end Operators

section Derivations
variable {F : Type*} [CommRing F]

theorem functions_commutators [Algebra ℂ F] (Dq Dp : Derivation ℂ F F) (q p : F) (h : ℂ)
    (hqq : Dq q = 1) (hpp : Dp p = 1) (hqp : Dq p = 0) (hpq : Dp q = 0) (f : F) :
    (h • Dp (p * f) - p * (h • Dp f) = h • f) ∧
    (q * (-(h • Dq f)) - (-(h • Dq (q * f))) = h • f) ∧
    (h • Dp (q * f) = q * (h • Dp f)) ∧ (h • Dq (p * f) = p * (h • Dq f)) := by
  simp only [Derivation.leibniz, hqq, hpp, hqp, hpq, smul_eq_mul, mul_one, mul_zero, add_zero,
    smul_add, mul_smul_comm, mul_neg]
  refine ⟨by abel, by abel, trivial, trivial⟩

theorem flow_kills_cube [Algebra ℝ F] (D : Derivation ℝ F F) (e : F →+* ℝ) (u : F) (hu : e u = 0) :
    e (D (u ^ 3)) = 0 := by
  rw [Derivation.leibniz_pow]; simp [hu]

theorem third_derivative_cube [Algebra ℝ F] (D : Derivation ℝ F F) (u : F) (hu : D u = 1) :
    D (D (D (u ^ 3))) = 6 := by
  have h2 : D (u ^ 3) = 3 * u ^ 2 := by rw [Derivation.leibniz_pow]; simp [hu]
  have h3 : D (3 * u ^ 2) = 6 * u := by
    have : (3 : F) * u ^ 2 = (3 : ℕ) • u ^ 2 := by simp
    rw [this, map_nsmul, Derivation.leibniz_pow]; simp [hu]; ring
  have h4 : D (6 * u) = 6 := by
    have : (6 : F) * u = (6 : ℕ) • u := by simp
    rw [this, map_nsmul, hu]; simp
  rw [h2, h3, h4]

end Derivations

section Remainder
variable {K : Type*} [Field K]

/-- The one-sided remainder of a potential: `V1` is its slope at `q`, `k` the partner's stiffness. -/
def remainder (V : K → K) (V1 k : K) (q s : K) : K := V (q + s) - V q - V1 * s - k * s ^ 2 / 2

theorem remainder_quadratic [CharZero K] (a b k q s : K) :
    remainder (fun x => a + b * x + k * x ^ 2 / 2) (b + k * q) k q s = 0 := by
  unfold remainder; ring

theorem odd_part (V : K → K) (V1 k X Y : K) :
    remainder V V1 k X Y - remainder V V1 k X (-Y) = V (X + Y) - V (X - Y) - 2 * Y * V1 := by
  unfold remainder
  rw [← sub_eq_add_neg]; ring

end Remainder

section Turn

/-- The amplitude of the worlds at `(q, p)`, for the wave function `ψ` and the partner packet `g`. -/
noncomputable def amplitude (ħ : ℝ) (g ψ : ℝ → ℂ) (q p : ℝ) : ℂ :=
  ∫ s : ℝ, g s * ψ (q + s) * exp (-(I * p * s / ħ))

theorem amplitude_halfTurn (ħ X P : ℝ) (g ψ : ℝ → ℂ) (hg : ∀ s, g (-s) = g s) (q p : ℝ) :
    amplitude ħ g (ParityWorlds.halfTurn ħ X P ψ) q p =
      exp (2 * I * P * (q - X) / ħ) * amplitude ħ g ψ (2 * X - q) (2 * P - p) := by
  unfold amplitude ParityWorlds.halfTurn
  rw [← integral_neg_eq_self, ← integral_const_mul]
  refine integral_congr_ae (Filter.Eventually.of_forall fun s => ?_)
  simp only [hg]
  have h1 : 2 * X - (q + -s) = 2 * X - q + s := by ring
  rw [h1]
  have : exp (2 * I * P * (((q + -s : ℝ) : ℂ) - X) / ħ) * exp (-(I * p * ((-s : ℝ) : ℂ) / ħ))
      = exp (2 * I * P * (q - X) / ħ) * exp (-(I * ((2 * P - p : ℝ) : ℂ) * s / ħ)) := by
    rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
  linear_combination (g s * ψ (2 * X - q + s)) * this

end Turn

section Exchange
variable {ι : Type*}

/-- What group `i` gains from group `j` per unit time. -/
noncomputable def flow (ħ : ℝ) (r : ι → ι → ℂ) (Φ : ι → ℂ) (i j : ι) : ℝ :=
  2 / ħ * (starRingEnd ℂ (Φ i) * (r i j * Φ j)).im

theorem flow_antisymm (ħ : ℝ) (r : ι → ι → ℂ) (hr : ∀ i j, r j i = starRingEnd ℂ (r i j))
    (Φ : ι → ℂ) (i j : ι) : flow ħ r Φ j i = -flow ħ r Φ i j := by
  unfold flow
  rw [hr i j]
  simp only [mul_im, mul_re, conj_re, conj_im]; ring

theorem weight_rate [Fintype ι] (ħ : ℝ) (r : ι → ι → ℂ) (Φ : ι → ℝ → ℂ) (t : ℝ) (i : ι)
    (h : HasDerivAt (Φ i) (-(I / ħ) * ∑ j, r i j * Φ j t) t) :
    HasDerivAt (fun t => normSq (Φ i t)) (∑ j, flow ħ r (fun j => Φ j t) i j) t := by
  have hre : HasDerivAt (fun t => (Φ i t).re) (-(I / ħ) * ∑ j, r i j * Φ j t).re t :=
    (Complex.reCLM.hasFDerivAt.comp_hasDerivAt t h)
  have him : HasDerivAt (fun t => (Φ i t).im) (-(I / ħ) * ∑ j, r i j * Φ j t).im t :=
    (Complex.imCLM.hasFDerivAt.comp_hasDerivAt t h)
  have := (hre.mul hre).add (him.mul him)
  have e : ∑ j, flow ħ r (fun j => Φ j t) i j
      = 2 / ħ * (starRingEnd ℂ (Φ i t) * ∑ j, r i j * Φ j t).im := by
    unfold flow; rw [Finset.mul_sum, Complex.im_sum, Finset.mul_sum]
  rw [e]
  refine this.congr_deriv ?_
  have hI : (-(I / ħ) : ℂ) = ((-(1 / ħ) : ℝ) : ℂ) * I := by push_cast; ring
  rw [hI]
  simp only [mul_im, mul_re, conj_re, conj_im, ofReal_re, ofReal_im, I_re, I_im]; ring

theorem total_weight [Fintype ι] (ħ : ℝ) (r : ι → ι → ℂ)
    (hr : ∀ i j, r j i = starRingEnd ℂ (r i j)) (Φ : ι → ℂ) :
    ∑ i, ∑ j, flow ħ r Φ i j = 0 := by
  have h : ∑ i, ∑ j, flow ħ r Φ i j = -∑ i, ∑ j, flow ħ r Φ i j := by
    conv_lhs => rw [Finset.sum_comm]
    simp_rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => flow_antisymm ħ r hr Φ i j
  linarith

/-- Groups of weight `a²`, `b²` and clocks `θ`, `φ`; exchange `c e^{iα}`. -/
theorem flow_sine (ħ a b c θ φ α : ℝ) :
    2 / ħ * (starRingEnd ℂ (a * exp (θ * I)) * ((c * exp (α * I)) * (b * exp (φ * I)))).im
      = 2 / ħ * c * (a * b) * Real.sin (φ - θ + α) := by
  have : starRingEnd ℂ (a * exp (θ * I)) * ((c * exp (α * I)) * (b * exp (φ * I)))
      = ((a * b * c : ℝ) : ℂ) * exp (((φ - θ + α : ℝ) : ℂ) * I) := by
    rw [map_mul, ← Complex.exp_conj]
    simp only [map_mul, conj_ofReal, conj_I]
    have : exp (((φ - θ + α : ℝ) : ℂ) * I) = exp (θ * -I) * (exp (α * I) * exp (φ * I)) := by
      rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
    rw [this]; push_cast; ring
  rw [this, Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im]; ring

/-- The rate at which the exchange with one other group turns the clock: `Im (Φ'/Φ)`. -/
theorem clock_cosine (ħ a b c θ φ α : ℝ) (ha : a ≠ 0) :
    ((-(I / ħ) * ((c * exp (α * I)) * (b * exp (φ * I)))) / (a * exp (θ * I))).im
      = -(1 / ħ) * c * (b / a) * Real.cos (φ - θ + α) := by
  have ha' : (a : ℂ) ≠ 0 := by exact_mod_cast ha
  have : (-(I / ħ) * ((c * exp (α * I)) * (b * exp (φ * I)))) / (a * exp (θ * I))
      = ((-(1 / ħ) * c * (b / a) : ℝ) : ℂ) * (I * exp (((φ - θ + α : ℝ) : ℂ) * I)) := by
    have e : exp (((φ - θ + α : ℝ) : ℂ) * I) = exp (α * I) * exp (φ * I) / exp (θ * I) := by
      rw [← Complex.exp_add, ← Complex.exp_sub]; congr 1; push_cast; ring
    rw [e]; push_cast; field_simp
  rw [this, Complex.im_ofReal_mul, Complex.I_mul_im, Complex.exp_ofReal_mul_I_re]

end Exchange

theorem jumps_both_ways (J : ℝ) : max J 0 - max (-J) 0 = J := by
  rcases le_total 0 J with h | h
  · rw [max_eq_left h, max_eq_right (by linarith)]; ring
  · rw [max_eq_right h, max_eq_left (by linarith)]; ring

/-- `a`, `b` are the distances of the two tips from the centre, `g` the angle `α + β` of the paper. -/
theorem rios_ozorio_21 (a b g T : ℝ) :
    (T * (a ^ 2 * a ^ 2 / 2 - a ^ 4 / 4) - T * (b ^ 2 * b ^ 2 / 2 - b ^ 4 / 4))
      + a * b * (Real.sin ((a ^ 2 - b ^ 2) * T - g) - Real.sin (-g)) / 2
    = T * (a ^ 4 - b ^ 4) / 4
      + a * b * (Real.sin (T * (a ^ 2 - b ^ 2) / 2) * Real.cos (T * (a ^ 2 - b ^ 2) / 2 - g)) := by
  have h := Real.sin_sub_sin ((a ^ 2 - b ^ 2) * T - g) (-g)
  have h1 : ((a ^ 2 - b ^ 2) * T - g - -g) / 2 = T * (a ^ 2 - b ^ 2) / 2 := by ring
  have h2 : ((a ^ 2 - b ^ 2) * T - g + -g) / 2 = T * (a ^ 2 - b ^ 2) / 2 - g := by ring
  rw [h1, h2] at h
  rw [h]; ring

section OwnClock

/-- The rate at which another group (weight `m`, clock and exchange phase together `a`) turns a clock that reads
`x` in a group of weight `n`; its derivative in `x` is minus half of what the group gains, per world. -/
theorem own_clock_error (ħ c n m a x : ℝ) (hn : 0 < n) (hm : 0 < m) :
    HasDerivAt (fun x => -(1 / ħ) * c * Real.sqrt (m / n) * Real.cos (a - x))
      (-(1 / 2) * ((2 / ħ * c * Real.sqrt (n * m) * Real.sin (a - x)) / n)) x := by
  have h1 : HasDerivAt (fun x => a - x) (-1) x := by simpa using (hasDerivAt_id x).const_sub a
  have h := (h1.cos).const_mul (-(1 / ħ) * c * Real.sqrt (m / n))
  refine h.congr_deriv ?_
  have e : Real.sqrt (n * m) / n = Real.sqrt (m / n) := by
    rw [Real.sqrt_mul hn.le, Real.sqrt_div hm.le,
      div_eq_div_iff hn.ne' (Real.sqrt_pos.mpr hn).ne',
      show Real.sqrt n * Real.sqrt m * Real.sqrt n = Real.sqrt m * (Real.sqrt n * Real.sqrt n) by ring,
      Real.mul_self_sqrt hn.le]
  rw [← e]; ring

/-- A small error `d` of a clock, while its group gains at the rate `n'`: `sqrt n * d` does not change. -/
theorem error_times_root (n d : ℝ → ℝ) (n' t : ℝ) (hn : 0 < n t) (h1 : HasDerivAt n n' t)
    (h2 : HasDerivAt d (-(1 / 2) * (n' / n t) * d t) t) :
    HasDerivAt (fun t => Real.sqrt (n t) * d t) 0 t := by
  have h := (h1.sqrt hn.ne').mul h2
  refine h.congr_deriv ?_
  have hp : 0 < Real.sqrt (n t) := Real.sqrt_pos.mpr hn
  have hs : Real.sqrt (n t) ^ 2 = n t := Real.sq_sqrt hn.le
  field_simp
  rw [hs]; ring

end OwnClock

end Wpmw.OppositeWorlds
