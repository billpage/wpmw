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
| `Wpmw/DirectedWorlds.lean` | directed worlds of step 28, `docs/analysis/lines_that_turn_in_time.md` §8: the net crossing of a chain of pieces depends only on its ends (LT4, `net_crossing`); the four readings of a turn change `W` alike (LT3(b), `four_readings`); the reflection about the parent's momentum is an involution that commutes with Galilean boosts, and a fold is smooth in the parent's frame (LT3(c)) |
| `Wpmw/RateLaw.lean` | rate laws of step 29, `docs/analysis/rate_law_in_tau.md` §3: a generator (nonnegative rates off the diagonal, columns summing to zero) with zero diagonal is zero (`generator_zero_diag`); the single-mode chord matrix is antisymmetric with zero diagonal and is not a generator with either sign (`chord_antisymm`, `chord_not_generator`); one-body generators for forward and backward pieces whose effect depends on `W` alone must equal `±A` (`closure`), so none exist (Theorem RL3, `no_one_body_rule`); a flux `n q` cannot equal `γ w` for all densities (`one_body_flux`) |
| `Wpmw/MovingMirror.lean` | the addendum of step 28, `docs/analysis/lines_that_turn_in_time.md` §13, in a real inner product space: the reflection about the parent's momentum is elastic in the parent's frame (LT5(b), `mirror_elastic`) and changes the kinetic energy by the parent's velocity dotted into the transfer (LT5(c), `mirror_energy_mass`); the mean kinetic power of a parent's events is its velocity dotted into their mean transfer (LT6, `mean_energy`); a pair potential's forces cancel (LT7(a), `pair_force_cancel`), and a turn with opposite transfers changes the kinetic energy by the relative velocity dotted into the transfer, which a boost leaves unchanged (LT7(b), `two_body_energy`, `rel_velocity_boost`) |
| `Wpmw/InteractingLines.lean` | interacting lines of step 30, `docs/analysis/interacting_lines.md` §§4 to 6: the flux "strength times straddle count" has the event rule as its divergence, on the lattice for any finite set of channels (IL1, IL5(a), `straddle_step`, `flux_divergence`) and in the continuum (`straddle_deriv`); the rule by which one unit crosses between two cells changes the net counts by −1 and +1 (`cross_net`), keeps one sign per cell (`cross_single`), leaves the least population those counts allow (`cross_minimal`) and bears a pair exactly when there is no world to move (IL5, `cross_birth`); the net flux of the four actions is the one-step flux (IL6(b), `four_actions_flux`) |
| `Wpmw/ParityWorlds.lean` | the supplement `docs/supplement/signs_as_parities.md`: Royer's (22) to (24) for a norm-preserving linear map on a complex inner-product space, with both cases of equality (RP1, `royer_difference`, `royer_sum`, `royer_bound`, `royer_upper_iff`, `royer_lower_iff`), and the even and odd parts as eigenvectors of an involution (`map_even`, `map_odd`); the half turn of phase space on wave functions is an involution (`halfTurn_involutive`), its mean has Wigner's integrand (`halfTurn_wigner`), and it exchanges the momenta `P + K` and `P - K` (RP2, `halfTurn_planeWave`); the split of the quantum Liouville current between two populations (RP5, `dens_sum`, `dens_diff`, `cur_sum`, `cur_diff`), the force on each (RP6, `force`) and their positivity (`dens_pos`); one exchange of signs (`exchange_net`, `exchange_number`) |
| `Axioms.lean` | `#print axioms` of the cited theorems (not part of the library) |

**Build.** On the owner's server: `lean_build("wpmw", ref)` on a pushed branch (skill
`research:lean`). Elsewhere: `lake exe cache get && lake build` in this folder. No CI job
builds Lean.

**Licence.** AGPL-3.0-or-later, as for `src/`.
