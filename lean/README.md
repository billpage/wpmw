# Lean proofs

Lean 4.36.0 with Mathlib v4.36.0, pinned in `lean-toolchain`, `lakefile.toml` and
`lake-manifest.json` (the same pins as `billpage/oziewicz` and
`billpage/fricas-symbolic`; never run `lake update`). The rules for what counts as a
recorded result are in [`../AGENTS.md`](../AGENTS.md): a clean `lean_build` of the
cited commit, and `Axioms.lean` showing at most `propext`, `Classical.choice` and
`Quot.sound` for each cited theorem.

| Module | Contents |
|---|---|
| `Wpmw/Residual.lean` | the compensated residual `R(x, y) = V(x + y) - V(x - y) - 2 y V'(x)` of step 14 and CA2, in any commutative ring: odd in `y` for any `V`; identically zero for a quadratic (the algebraic core of CA2(b) and G2); `2 c3 y^3` for a cubic (Theorem C2, exact at degree three) |
| `Wpmw/FluxLines.lean` | step 27's FL-SP1 (note §11): uniqueness of the one-dimensional current (FL5(c)); continuity along the chord and straight segments giving the chord mean, for C¹ potentials in any dimension (FL5(a), (d)); a differentiable multiplier with a symmetric derivative is fixed by its radial component; the chord mean is that multiplier for C² potentials in finite dimension (Theorem FL12, `chordMean_unique`) |
| `Axioms.lean` | `#print axioms` of the cited theorems (not part of the library) |

**Build.** On the owner's server: `lean_build("wpmw", ref)` on a pushed branch (skill
`research:lean`). Elsewhere: `lake exe cache get && lake build` in this folder. No CI job
builds Lean.

**Licence.** AGPL-3.0-or-later, as for `src/`.
