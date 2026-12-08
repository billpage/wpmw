/-
  The compensated residual (step 14, Theorems C1-C2; supplement chord_action.md, CA2).

  For a potential `V` and the value `d` of its derivative at the midpoint `x`, the
  compensated residual across a half-chord `y` is

    R(x, y) = V(x + y) - V(x - y) - 2 y d .

  The statements hold in any commutative ring, so they say nothing about analysis:
  `V` is an arbitrary function where that is enough, and a polynomial given by its
  coefficients where the degree matters.

  Results:
  * `residual_odd`: R(x, -y) = -R(x, y), for any function `V` and any `d`.
  * `residual_quadratic`: for `V(t) = c0 + c1 t + c2 t^2` and `d = V'(x) = c1 + 2 c2 x`,
    R(x, y) = 0 identically. This is the algebraic core of CA2(b) and of the statement
    behind Theorem G2 (step 17) that the residual channel of a quadratic potential is
    empty; G2 itself is a numerical measurement of that emptiness.
  * `residual_cubic`: for `V(t) = c0 + c1 t + c2 t^2 + c3 t^3`, R(x, y) = 2 c3 y^3: the odd
    part of the cubic Taylor remainder (Theorem C2), which for a cubic is exact.
-/
import Mathlib.Tactic.Ring

namespace Wpmw

variable {R : Type*} [CommRing R]

/-- The compensated residual of `V` at midpoint `x`, half-chord `y`, with `d` standing for
`V'(x)`. -/
def residual (V : R → R) (d x y : R) : R := V (x + y) - V (x - y) - 2 * y * d

theorem residual_odd (V : R → R) (d x y : R) :
    residual V d x (-y) = -residual V d x y := by
  unfold residual
  rw [sub_neg_eq_add, ← sub_eq_add_neg]
  ring

theorem residual_quadratic (c0 c1 c2 x y : R) :
    residual (fun t => c0 + c1 * t + c2 * t ^ 2) (c1 + 2 * c2 * x) x y = 0 := by
  unfold residual
  ring

theorem residual_cubic (c0 c1 c2 c3 x y : R) :
    residual (fun t => c0 + c1 * t + c2 * t ^ 2 + c3 * t ^ 3)
      (c1 + 2 * c2 * x + 3 * c3 * x ^ 2) x y = 2 * c3 * y ^ 3 := by
  unfold residual
  ring

end Wpmw
