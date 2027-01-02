# Notation

> The symbols used in `docs/`: what each means here, where it is defined, and how it is spelled in the Python of `src/` and the Lean of `lean/`. §1 states the conventions every note shares (units, the Wigner transform, the chord, the momentum lattice, the sign of the symplectic form). §2 lists the symbols by topic. §3 lists the symbols that carry more than one meaning, with the rule for telling them apart.

This page is a companion to the [glossary](GLOSSARY.md), which defines
**words**. This page defines **symbols**. The same rule holds: an entry is a
pointer, and where an entry and a note disagree, the note is right and the entry
needs fixing. A symbol is listed if it appears in three or more files of
`docs/`, if it is defined in a numbered definition or postulate of the ladder,
or if it has more than one meaning (§3).

How to read the tables:

- **Defined** is the place to read for the full statement. A file is linked;
  the section or label follows it.
- **Python** is the name the code uses. A name that is not yet used in `src/`
  but is the recommended spelling is marked †.
- **Lean** is the form in `lean/` (Lean 4.36.0, Mathlib v4.36.0). A form marked
  † is a recommended spelling that `lean/` does not use yet. A dash means that
  no Lean form is in use or planned.

To find every use of a symbol, search for its LaTeX (for example `\xi_q`) in
`docs/`; for a word, `PYTHONPATH=src python3 -m wpmwlib.where_used <word>`.

---

## 1. Conventions

### 1.1 Units

The demos set $`\hbar = m = 1`$ (or $`\hbar = \mu = 1`$ for a relative
coordinate with reduced mass $`\mu`$), and say so. Notes keep $`\hbar`$ and
$`m`$ in formulas, so that $`\hbar`$-orders stay visible. $`h = 2\pi\hbar`$.

### 1.2 The Wigner function

For one degree of freedom,

```math
W(x, p) \;=\; \frac{1}{\pi\hbar}\int \rho(x + y,\; x - y)\;e^{-2ipy/\hbar}\;dy ,
```

with the ket at $`x + y`$ and the bra at $`x - y`$
([`supplement/what_the_reach_is.md`](supplement/what_the_reach_is.md),
[`supplement/chord_reading.md`](supplement/chord_reading.md)). Then
$`\int W\thinspace dx\thinspace dp = \mathrm{tr}\thinspace\rho = 1`$, the marginals
are the position and momentum densities, and for a pure state
$`\lvert W\rvert \le 1/(\pi\hbar) = 2/h`$. The bound $`2/h`$ is the **crystal
shift** of the lattice spec and the **sea background** $`B`$ of the population
notes. In $`n`$ degrees of freedom the prefactor is $`(\pi\hbar)^{-n}`$ and the
bound is $`(2/h)^n`$
([`supplement/chord_action.md`](supplement/chord_action.md) §3,
[`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1).

### 1.3 The chord: half, not full

**Convention for new notes:** the midpoint is $`X`$ and the **half-chord** is
$`Y`$, so the two ends are at $`X \pm Y`$, and $`P`$ is conjugate to $`Y`$ through
$`e^{-2iP\cdot Y/\hbar}`$ as in §1.2. The lower-case $`(x, y)`$ of the algorithm
specs is the same pair of variables.

Some earlier notes use the **full** separation instead, with ends at
$`X \pm Y/2`$. A factor of 2 moves between the two:

| ends at | $`Y`$ is | notes |
|---|---|---|
| $`x \pm y`$ or $`X \pm Y`$ | half the separation | all specs in [`algorithm/`](algorithm); [`supplement/chord_action.md`](supplement/chord_action.md); [`analysis/reach_energy_coupling.md`](analysis/reach_energy_coupling.md); [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md) |
| $`X \pm Y/2`$ or $`X \pm y/2`$ | the full separation | [`analysis/interworld_coupling.md`](analysis/interworld_coupling.md); [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md); [`analysis/open_position_space.md`](analysis/open_position_space.md) §6 |

The coherence horizon $`L_c`$ bounds the full separation, and the reach
$`y_{\max} = L_c/2`$ bounds the half-chord (Definitions (H) and (R),
[`analysis/open_position_space.md`](analysis/open_position_space.md)).

### 1.4 The variable conjugate to momentum

$`s`$ is conjugate to $`p`$: $`\hat W(x, s) = \int W(x, p)\thinspace e^{-ips}\thinspace dp`$,
and $`y = \hbar s/2`$. In $`(x, s)`$ the whole potential term of the quantum
Liouville equation is multiplication by the **symbol**

```math
M(x, s) \;=\; \frac{i}{\hbar}\bigl[V(x + y) - V(x - y)\bigr]
\;=\; \underbrace{i\thinspace V'(x)\thinspace s}_{M_{\mathrm{cl}}}
\;+\; \underbrace{\frac{i}{\hbar}\bigl[V(x + y) - V(x - y) - 2y\thinspace V'(x)\bigr]}_{M_{\mathrm{res}}}
```

([`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §1.1).
The bracket in $`M_{\mathrm{res}}`$ is the **residual** $`R`$ of the chord
action ([`supplement/chord_action.md`](supplement/chord_action.md), CA2) and is
`residual V (deriv V x) x y` in Lean (`lean/Wpmw/Residual.lean`). The same
equation in chord variables, for any number of degrees of freedom, is
Proposition CA3 of the same supplement:

```math
\partial_t W = -\sum_i \frac{P_i}{m_i}\cdot\nabla_{X_i}W + \nabla V(X)\cdot\nabla_P W
+ \int dQ\thinspace\Theta(X, Q)\thinspace W(X, P - Q) .
```

### 1.5 The momentum lattice

A potential of period $`L`$ is written

```math
V(x) = V_0 + \sum_{q \ge 1} V_q\cos\Bigl(\frac{2\pi q x}{L} + \phi_q\Bigr),
\qquad k_q = \frac{2\pi q}{L},
```

and its mode $`q`$ moves momentum by $`\hbar k_q/2 = q\thinspace\Delta p`$ with
$`\Delta p = \pi\hbar/L`$
([`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §3b,
[`analysis/compensated_liouville_splitting.md`](analysis/compensated_liouville_splitting.md)).
The general rule is Theorem E1 of
[`analysis/reach_energy_coupling.md`](analysis/reach_energy_coupling.md):
$`\Delta p = \pi\hbar/(\text{period of } D_x \text{ in } y)`$. With a reach
$`y_{\max}`$ the rung grid in $`y`$ is a period, so
$`\Delta p = \pi\hbar/(2y_{\max}) = \pi\hbar/L_c`$, $`P_{\max} = N_p\Delta p/2`$,
and the transfers are $`\xi_q = q\thinspace\Delta p`$
([`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §2.1).
Rows are indexed by $`n`$ ($`p_n = n\thinspace\Delta p`$ up to an offset), and a
mode-$`q`$ event connects rows $`n`$ and $`n \pm q`$.

### 1.6 The symplectic form and its sign

On $`T^*Q`$ with canonical coordinates $`(q^i, p_i)`$ the notes write

```math
\omega = \sum_i dq^i\wedge dp_i ,\qquad \mu = \frac{\omega^n}{n!} ,\qquad
\theta = p\cdot dq - H\thinspace dt ,\qquad \mathrm{vol}_E = dt\wedge\mu ,
```

([`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md),
Definition FL0 and "Reading ω"). Arnold writes $`\omega = \sum dp_i\wedge dq^i`$,
the opposite sign; with the convention here
$`d(p\cdot dq) = -\omega`$, which is why the Liouville volume appears as
$`(-d\theta)^n/n!`$ restricted to a time slice (FL1). Here $`q^i`$ is a
position coordinate; the mode number $`q`$ of §1.5 is a different symbol (§3).

### 1.7 Signs, species and counts

A **world** carries a sign $`\varepsilon = \pm 1`$: a positon has
$`\varepsilon = +1`$, a negaton $`\varepsilon = -1`$ (Postulate P0,
[`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md)).
Upper-case letters count worlds in a cell ($`U^\pm`$, $`S`$, $`N_+`$);
lower-case letters are densities in Wigner units ($`u^\pm`$, $`s_n`$). The
observable is the signed density, $`E = u^+ - u^- \equiv W`$
([`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) §1).

### 1.8 Labels are not symbols

Postulates are letters in parentheses — (E), (A), (S), (D), (H), (R), (F),
(C), (S′) — and theorem labels carry each note's prefix (FL3, CA2, D16; see
[`analysis/INDEX.md`](analysis/INDEX.md) for the prefixes and the few that are
reused). Channel names K1–K4 and their *b* variants
([`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md))
are labels. None of these is a symbol, and they are not listed in §2.

### 1.9 Spelling the symbols in code

**Python** (`src/`): ASCII names with Greek letters spelled out (`hbar`, `xi`,
`phi_q`, `gamma`), subscripts after an underscore (`V_q`, `y_max`), and
superscript signs as `_plus` and `_minus` (`U_plus`). Constants fixed for a
whole demo are upper case (`HBAR`, `MU`). Grids are NumPy arrays named after
the coordinate (`x`, `p`) and meshes after its capital (`X`, `P`); cell sizes
are `dx`, `dp`. SymPy symbols take the name of the LaTeX they stand for
(`sp.symbols("q1:4")` for $`q^1, \dots, q^3`$).

**Lean** (`lean/`): Lean 4 identifiers may use Greek letters except `λ`, `Π`
and `Σ`, which are reserved, and letter-like symbols such as `ℝ` and `ℏ`
(the Unicode letter-like block). The project's Lean has so far used plain
`V`, `X`, `Y`, `x`, `y`, `d`, `s` and Mathlib's `fderiv ℝ V x` (the derivative
as a continuous linear map), `deriv V x` (one variable), `c • v` (scalar
action) and `∫ s in (-1)..1, f s` (interval integral). Where a note's symbol has
a Lean counterpart, the docstring of the Lean declaration should name the note
and the symbol. Mathlib's convention that `μ` names a measure fits the
Liouville volume $`\mu`$ of §1.6, and conflicts with the other three
$`\mu`$ of §3.

---

## 2. Symbols

### 2.1 Constants

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`\hbar`$ | reduced Planck constant; 1 in demos | §1.1 | `hbar`, `HBAR` | `ℏ` † |
| $`h`$ | $`2\pi\hbar`$ | §1.1 | `h` | — |
| $`2/h`$ | bound on $`\lvert W\rvert`$ for pure states; crystal shift; sea background | §1.2 | `W_bg` | — |
| $`m`$ | particle mass | §1.1 | `mass`, `MU` (flux-lines demo) | `m` † |
| $`m_i`$ | mass of particle $`i`$ | [`supplement/chord_action.md`](supplement/chord_action.md) CA3 | `m[i]` † | — |
| $`\mu`$ | reduced mass, e.g. $`\mu = 1/2`$ for two unit masses | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md); [`analysis/world_clocks.md`](analysis/world_clocks.md) | `MU` (step 16 demo), `mu` | — |
| $`M`$ | total mass of a two-body system | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | `M_tot` † | — |

### 2.2 Coordinates and phase space

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`x`$, $`p`$ | position and momentum of one degree of freedom | — | `x`, `p` (grids); `X`, `P` (meshes) | `x` |
| $`t`$ | time | — | `t` | — |
| $`X`$ | midpoint of a chord; also the centre-of-mass position | §1.3; [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | `X` | `X` |
| $`P`$ | momentum conjugate to the half-chord; also the total momentum | §1.3; [`analysis/world_clocks.md`](analysis/world_clocks.md) | `P` | — |
| $`y`$ | half ket–bra separation; ket at $`x + y`$, bra at $`x - y`$ | §1.2; [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §1.1 | `y` | `y` |
| $`Y`$ | the chord coordinate: half-chord in new notes, full separation in some older ones | §1.3 | `Y` | `Y` |
| $`s`$ | variable conjugate to momentum; $`y = \hbar s/2`$ | §1.4 | `s` | — |
| $`\xi`$ | momentum transfer, conjugate to $`y`$ | §1.5 | `xi` | — |
| $`Q`$ | momentum transfer in the chord form of the QLE | [`supplement/chord_action.md`](supplement/chord_action.md) CA3 | `Q` † | — |
| $`r`$, $`p_r`$ | relative coordinate and its momentum | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | `r`, `p_r` | — |
| $`\eta`$ | relative half-chord, $`\eta = y_1 - y_2`$ | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | `eta` † | — |
| $`\vec x_i`$, $`\vec p_i`$ | position and momentum of particle $`i`$ in $`d`$ dimensions | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | `x[i]`, `p[i]` | — |
| $`\mathbf x`$, $`\mathbf x'`$ | configuration points of $`\mathbb{R}^{dN}`$ (ket and bra) | [`supplement/chord_action.md`](supplement/chord_action.md) | — | — |
| $`d`$ | spatial dimension | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | `d` | — |
| $`N`$ | number of particles (in multi-body notes) | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | `n_particles` † | — |
| $`n`$ | number of degrees of freedom, $`\dim Q`$ (in forms) | [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md) FL0 | `n` | — |

### 2.3 States

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`W(x, p)`$ | Wigner function | §1.2 | `W`, `self.W` | — |
| $`\hat W(x, s)`$ | partial Fourier transform of $`W`$ in $`p`$ | §1.4 | `W_hat` † | — |
| $`W_0`$ | the initial $`W`$; in the lattice spec, the background $`2/h`$ | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §2 | `W0`, `W_bg` | — |
| $`W'`$ | shifted Wigner function $`W + 2/h \ge 0`$ | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §2 | — | — |
| $`\rho`$, $`\hat\rho`$ | density matrix and operator; $`\rho(x, x')`$ in position | §1.2 | `rho` | — |
| $`C(X, Y)`$ | density matrix in chord coordinates; $`C(X, 0) = \rho(X, X)`$ | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) D8 | — | — |
| $`\psi`$ | wavefunction; $`\psi_p`$ a plane wave | — | `psi`, `psi0` | — |
| $`\Psi`$ | amplitude of a pair, $`\Psi = \psi_a + \psi_b`$ | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) (pair states) | — | — |
| $`\chi`$ | relative wavefunction | [`analysis/world_clocks.md`](analysis/world_clocks.md) | — | — |
| $`g(P)`$ | centre-of-mass factor of a product state | [`analysis/world_clocks.md`](analysis/world_clocks.md) | — | — |
| $`\sigma_r`$, $`\sigma_p`$ | position and momentum widths of a Gaussian packet; $`\sigma_p = \hbar/(2\sigma_r)`$ | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `sigma_r` | — |
| $`p_c`$, $`r_c`$ | centre of a packet | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `p_c`, `r_c` | — |
| $`M_k`$ | momentum moment of order $`k`$ of a kernel or cell: $`M_0`$ count, $`M_1`$ momentum | [`analysis/reach_energy_coupling.md`](analysis/reach_energy_coupling.md); [`analysis/population_control.md`](analysis/population_control.md) | — | — |

### 2.4 The potential

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`V(x)`$ | potential | — | `V(x)` (a function) | `V : ℝ → ℝ`, `V : E → ℝ` |
| $`V'`$, $`V'''`$ | derivatives; $`V''' \equiv 0`$ on the reach means no events | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) C2, C7 | `dV` | `deriv V x`, `fderiv ℝ V x` |
| $`\nabla V`$ | gradient; the force is $`-\nabla V`$ | — | `dV` | `fderiv ℝ V x` |
| $`V_0`$ | constant term of a periodic $`V`$; height or depth of a barrier or well | §1.5; §2.10 | `V0`, `v0` | — |
| $`q`$ | mode number of a periodic potential, $`q \ge 1`$ | §1.5 | `q` (`FourierMode.q`) | — |
| $`V_q`$, $`\phi_q`$ | amplitude and phase of mode $`q`$ | §1.5 | `V_q`, `phi_q` (`FourierMode`) | — |
| $`L`$ | period of $`V`$, and length of the periodic domain | §1.5 | `L` | — |
| $`k_q`$ | wavevector of mode $`q`$, $`2\pi q/L`$ | §1.5 | `k` | — |
| $`\lambda_q`$ | wavelength of mode $`q`$, $`2\pi/k_q`$ | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) | — | — |
| $`D_x(y)`$ | difference field $`V(x + y) - V(x - y)`$ | [`analysis/reach_energy_coupling.md`](analysis/reach_energy_coupling.md) E1 | — | — |
| $`R(X, Y)`$ | chord-action residual $`V(X + Y) - V(X - Y) - 2Y\cdot\nabla V(X)`$ | [`supplement/chord_action.md`](supplement/chord_action.md) CA2 | — | `residual V d X Y` (with `d = deriv V X`) |
| $`U(X, Y)`$ | leg coupling $`V(X + Y/2) - V(X - Y/2)`$ (full $`Y`$) | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) | — | — |
| $`U(r)`$, $`v(r)`$ | two-body interaction as a function of the relative coordinate | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md); [`analysis/world_clocks.md`](analysis/world_clocks.md) | — | — |
| $`H`$ | Hamiltonian | [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md) FL0 | `H` † | — |
| $`T`$, $`T_i`$ | kinetic energy, of the system or of particle $`i`$ | [`analysis/world_clocks.md`](analysis/world_clocks.md) | — | — |
| $`\mathcal L`$ | Lagrangian | [`analysis/world_clocks.md`](analysis/world_clocks.md); [`supplement/chord_action.md`](supplement/chord_action.md) | — | — |

### 2.5 Generator, kernels and rates

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`M(x, s)`$ | symbol of the potential term in $`(x, s)`$ | §1.4 | `m_full` | — |
| $`M_{\mathrm{cl}}`$, $`M_{\mathrm{res}}`$ | classical and residual parts of the symbol | §1.4 | `cls`, `m_res` | `residual` (times $`i/\hbar`$) |
| $`K(x, \xi)`$ | kernel of $`M`$ in $`\xi`$; with $`M_{\mathrm{res}}`$, the residual kernel | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §3 | `k` | — |
| $`K_q`$ | $`K(x, \xi_q)`$; odd, $`K_{-q} = -K_q`$ | [`analysis/reach_energy_coupling.md`](analysis/reach_energy_coupling.md) | `k[:, q]` | — |
| $`K_{\mathrm{res}}`$ | residual kernel, as named in the postulates | [`analysis/compensated_ontology.md`](analysis/compensated_ontology.md) (D) | `k` | — |
| $`B(\xi)`$ | kernel of the reference symbol $`is`$ | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §3 | — | — |
| $`V'_{\mathrm{eff}}`$ | effective force from the first moment of $`K`$ | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §3 | `dv_eff` | — |
| $`\Theta(X, Q)`$ | quantum kernel of the chord form of the QLE, odd in $`Q`$ | §1.4; [`supplement/chord_action.md`](supplement/chord_action.md) CA3 | — | — |
| $`\Gamma_q(x)`$ | signed rate of mode $`q`$, $`-(V_q/\hbar)\sin(k_q x + \phi_q)`$ | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §3b | `_gamma_x(mode)` | — |
| $`\gamma`$, $`\sigma`$ | $`\lvert\Gamma_q(x)\rvert`$ and $`\mathrm{sign}\thinspace\Gamma_q(x)`$ | [`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md) | `gamma`, `sigma` | — |
| $`\gamma_{\max}`$ | largest rate of a mode, $`2V_q/\hbar`$ | [`supplement/representation_cost_and_annihilation.md`](supplement/representation_cost_and_annihilation.md) §7.2 | — | — |
| $`\Gamma`$, $`\Gamma_{\mathrm{tot}}`$ | ionisation rate of a parent, $`\sum_q\lvert K_q\rvert`$ | [`analysis/compensated_ontology.md`](analysis/compensated_ontology.md) (D); [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) | `gamma_tot` | — |
| $`R(x)`$ | the same total rate, as named in the algorithm spec | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) | `gamma_tot` | — |
| $`R_{\mathrm{sink}}`$ | total rate of the non-absorptive unpaired-world sinks | [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) | — | — |
| $`r_q`$ | rate law of a pair collision | [`analysis/sea_depletion.md`](analysis/sea_depletion.md) (C) | — | — |
| $`J`$ (collisions) | net pair-collision flux, $`r_q(s_n^2 - s_{n-q}s_{n+q})`$ | [`analysis/sea_depletion.md`](analysis/sea_depletion.md) (C) | — | — |
| $`\kappa`$ | recombination rate constant; $`\kappa \to \infty`$ is the pinned sea | [`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md) | — | — |
| $`f`$ | absorptive fraction of events; $`f = 1/2`$ in (D) | [`analysis/compensated_ontology.md`](analysis/compensated_ontology.md) (D); [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `late_f` | — |
| $`n_{\mathrm{ev}}`$ | number of events | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `n_events` | — |
| $`A`$, $`A^{-1}`$ | momentum shift operators of the four-rule family; symbol $`e^{iq\theta}`$ | [`analysis/four_rule_microdynamics_equivalence.md`](analysis/four_rule_microdynamics_equivalence.md) | — | — |
| $`F`$, $`G`$, $`H_0`$ | the four-rule family: rate function, free function, null bias | [`analysis/four_rule_microdynamics_equivalence.md`](analysis/four_rule_microdynamics_equivalence.md) | — | — |
| $`\chi_Q`$ | quantum fraction $`\lVert Q_\hbar W\rVert_2/(\lVert L_{\mathrm{cl}}W\rVert_2 + \lVert Q_\hbar W\rVert_2)`$ | [`analysis/compensated_ontology.md`](analysis/compensated_ontology.md) | — | — |
| $`L_{\mathrm{cl}}`$, $`Q_\hbar`$ | Liouville and quantum parts of the generator | [`analysis/compensated_ontology.md`](analysis/compensated_ontology.md) | — | — |

### 2.6 Grids

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`M_x`$, $`M_p`$ | position and momentum cells per axis | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | `M`, `N` | — |
| $`\Delta x`$, $`\Delta p`$ | cell sizes; $`\Delta p = \pi\hbar/L`$ or $`\pi\hbar/L_c`$ | §1.5 | `dx`, `dp` | — |
| $`x_m`$, $`p_n`$ | cell centres; $`m`$ position index, $`n`$ momentum row | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) | `x[m]`, `p[n]` | — |
| $`N_p`$ | number of rungs in $`y`$ (a DFT length) | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §2.1 | `n_p` | — |
| $`y_k`$, $`s_k`$ | rungs, $`y_k = \hbar s_k/2`$ | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) | `y`, `s` | — |
| $`y_{\max}`$ | the reach, $`L_c/2`$ | §1.3; [`analysis/open_position_space.md`](analysis/open_position_space.md) (R) | `y_max` | — |
| $`L_c`$ | coherence horizon: the largest ket–bra separation | [`analysis/open_position_space.md`](analysis/open_position_space.md) (H) | `2 * y_max` | — |
| $`a`$ | rung spacing, $`2L_c/N_p`$ | [`algorithm/compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md) §2.1 | — | — |
| $`P_{\max}`$ | momentum cutoff, $`N_p\Delta p/2`$ | §1.5 | — | — |
| $`\xi_q`$ | transfer of rung index $`q`$, $`q\thinspace\Delta p`$ | §1.5 | `xi` | — |
| $`\vec q`$, $`\vec k_{\vec q}`$ | Fourier index and wavevector in $`d`$ dimensions | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | — | — |
| $`\Delta\Omega`$ | phase-space cell volume | [`algorithm/multi_body_extension.md`](algorithm/multi_body_extension.md) §1 | — | — |
| $`\Delta t`$, $`dt`$ | time step | — | `dt` | — |
| $`\tau`$ | a substep or elapsed time in a factorisation check | [`analysis/compensated_liouville_splitting.md`](analysis/compensated_liouville_splitting.md) | `tau` | — |
| $`k_x`$, $`k_p`$ | FFT wavenumbers in $`x`$ and $`p`$ | [`src/wpmwlib/wigner_split_fourier.py`](../src/wpmwlib/wigner_split_fourier.py) | `kx`, `kp` | — |
| $`A`$ | area of a matching cell in $`(X, P)`$; $`A = \infty`$ is the 1-D ledger | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) M0 | — | — |

### 2.7 Worlds and the ledger

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`\varepsilon`$ | sign of a world: $`+1`$ positon, $`-1`$ negaton | §1.7; P0 | `sg` | — |
| $`u^\pm`$ | densities of unpaired positons and negatons | [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) §1 | `up`, `um` | — |
| $`E`$ | signed density $`u^+ - u^-`$; the observable, $`E \equiv W`$ | [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) §1 | `E`, `e0` | — |
| $`N`$ | unpaired-world density $`u^+ + u^-`$ | [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) §1 | — | — |
| $`U^\pm`$, $`n_\pm`$ | unpaired worlds of each sign in a cell (integers) | [`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md); [glossary: ledger](GLOSSARY.md#ledger) | `U_plus`, `U_minus` | — |
| $`S`$ | sea pairs in a cell | [`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md) | `S` | — |
| $`s_n`$ | sea-pair density on row $`n`$ | [`analysis/sea_depletion.md`](analysis/sea_depletion.md) | — | — |
| $`B`$ | sea background: $`2/h`$ in Wigner units, or the pairs per cell it stands for | [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) §1 | `B` | — |
| $`B_W`$ | Wigner capacity of a cell, $`\mathcal N(2/h)\Delta x\Delta p`$ | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) D16 | — | — |
| $`\beta`$ | sea size in units of $`B_W`$ | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) D16 | — | — |
| $`\mathcal N`$ | micro-mode multiplicity of a cell | [`analysis/sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md) | — | — |
| $`\nu`$ | worlds per unit of $`W`$ and of phase-space area | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §2 | `nu` | — |
| $`N_+(m, n)`$ | positons in cell $`(m, n)`$ of the shifted lattice | [`algorithm/phase_space_crystal_lattice_algorithm.md`](algorithm/phase_space_crystal_lattice_algorithm.md) §2 | `N_plus` | — |
| $`N_0`$ | pairs added to pad an ensemble | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | — | — |
| $`\rho`$ (padding) | padding ratio $`N_0/\lvert E\rvert`$ | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `rho` | — |
| $`\eta`$ (allocation) | safety factor of the adaptive sea allocation | [`analysis/species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md) | — | — |
| $`\mathcal W`$ | number of excess worlds | [`analysis/fourd_microdynamics.md`](analysis/fourd_microdynamics.md) B2 | — | — |
| $`\Delta N`$, $`\Delta S`$ | changes of the ledger over a run | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | — | — |
| $`m`$, $`k`$ (PC3) | net count of a cell; number of $`\pm`$ pairs added | [`analysis/population_control.md`](analysis/population_control.md) PC3 | — | — |
| $`\mathbf R`$ | first moment removed by resampling | [`analysis/population_control.md`](analysis/population_control.md) PC3, PC4 | — | — |
| $`M(t)`$ | negative mass $`\int\max(-W, 0)\thinspace\mu`$ in a slice | [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md) §5 | — | — |
| $`B`$, $`A`$ (folds) | birth and annihilation rates of negative mass, $`dM/dt = B - A`$ | [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md) §5 | — | — |

### 2.8 Phases and clocks

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`\theta`$ | a world's clock: $`\dot\theta = (p^2/2m - V)/\hbar`$ | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) P0, P1 | `theta` | — |
| $`\theta_i`$, $`\alpha_i`$ | world-particle clock and its share of $`v`$ | [`analysis/world_clocks.md`](analysis/world_clocks.md) | — | — |
| $`\Phi(q, p)`$ | amplitude of the worlds at a place, $`\sqrt{n}\,e^{i\theta}`$ (step 32); $`\int\lvert\Phi\rvert^2\,dq\,dp = h`$ | [`analysis/opposite_worlds.md`](analysis/opposite_worlds.md) OW3 | `F`, `Clocks.to_p(f)` | `amplitude` |
| $`\hat\psi`$, $`\hat\Phi`$ | company of worlds that own their clocks: the wave function they make together, and its amplitude (step 32) | [`analysis/opposite_worlds.md`](analysis/opposite_worlds.md) OW11 | `psi`, `F` in `study_own_clocks.py` | — |
| $`R_\kappa(q, s)`$ | exchange: $`V(q + s) - V(q) - V'(q)s - \tfrac12\kappa s^2`$; its odd part in $`s`$ is half of $`R(X, Y)`$ | [`analysis/opposite_worlds.md`](analysis/opposite_worlds.md) OW4 | `Clocks.R` | `remainder` |
| $`\Omega`$ (partner), $`\varsigma`$ | $`\sqrt{\kappa/m}`$, frequency of the partner, with $`\sigma^2 = \hbar/2m\Omega`$; $`\varsigma = \hbar/2\sigma`$, the standard deviation of its momentum (step 33; not the $`\varsigma`$ of OW18) | [`analysis/husimi_worlds.md`](analysis/husimi_worlds.md) §0 | `w` | `Ω` |
| $`\bar s`$ | local displacement of the partner, $`-\hbar\,\partial_p\theta`$; for a pure state and a Gaussian packet $`\sigma^2\,\partial_q\ln n`$ (step 34) | [`analysis/quantum_residual.md`](analysis/quantum_residual.md) QR6 | `sb` | — |
| $`\Delta V(y)`$ | residual of a pair at the half chord $`y = Y + s`$: $`V(X + y) - V(X - y) - 2V'(X)\,y = 2R(X, y)`$ of OW1 (step 34) | [`analysis/quantum_residual.md`](analysis/quantum_residual.md) QR4 | `DV` | `pair_split` |
| $`F(q, s)`$ | potential part of the law for the amplitude of worlds, before any assumption; $`V + V's + R_\kappa`$ by QR2 (step 34) | [`analysis/quantum_residual.md`](analysis/quantum_residual.md) §2 | `F` | `F` |
| $`M_2[n]`$ | $`n^2[1 + \sigma^2\partial_q^2\ln n + \varsigma^2\partial_p^2\ln n]`$, zero where a clock can exist (step 34; after Van Herstraeten and Chabaud; not the $`M`$ of step 21) | [`analysis/quantum_residual.md`](analysis/quantum_residual.md) QR8 | `second_minor` | — |
| $`D`$ (analyticity) | $`\partial_q - ip/\hbar - (i\hbar/2\sigma^2)\,\partial_p`$; $`D\Phi = 0`$ for a Husimi ensemble with a Gaussian packet | [`analysis/husimi_worlds.md`](analysis/husimi_worlds.md) HW2 | — | `D` |
| $`\Phi_j`$ | transported phase $`\theta_j + (p_j(x - x_j) - E_j t)/\hbar`$ | [`analysis/phase_alignment_microdynamics.md`](analysis/phase_alignment_microdynamics.md) | — | — |
| $`\mu`$ (pair) | misalignment $`\Phi_a - \Phi_b`$ of a pair's two members | [`analysis/phase_alignment_microdynamics.md`](analysis/phase_alignment_microdynamics.md); [glossary](GLOSSARY.md#mu-the-two) | — | — |
| $`\mu`$ (ladder) | $`\arg\rho(X, X')`$ between two legs | [`analysis/position_pair_ladder.md`](analysis/position_pair_ladder.md); [glossary](GLOSSARY.md#mu-the-two) | — | — |
| $`\mu_{ij}`$, $`\mu^{(P)}_{ij}`$ | phase difference of worlds $`i`$, $`j`$ (with momentum $`P`$) | [`analysis/world_clocks.md`](analysis/world_clocks.md); [`analysis/sea_phase_reference.md`](analysis/sea_phase_reference.md) | — | — |
| $`\delta`$ | pattern phase of a beat at a vertex | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) P5 | — | — |
| $`C`$ | contrast of a beat; vertex weight $`w(\delta) = \tfrac12(1 + C\cos\delta)`$ | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) P5 | — | — |
| $`\Lambda_j^s`$ | pattern-phase field of a beat | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) | — | — |
| $`(\Delta p, \bar n, \chi)`$ | the class that is a beat | [`analysis/phase_resonance_microdynamics.md`](analysis/phase_resonance_microdynamics.md) (beat) | — | — |
| $`Z`$, $`Z_n`$, $`Z_r`$ | order parameter of a sea's phases (per row) | [`analysis/relational_pairing_and_carrier_lock.md`](analysis/relational_pairing_and_carrier_lock.md) | — | — |
| $`C`$ (integrator) | phases of the fire clocks | [`src/wpmwlib/event_branching.py`](../src/wpmwlib/event_branching.py) | `C` | — |

### 2.9 Extended phase space and forms (step 27)

All from [`analysis/flux_lines_and_identity.md`](analysis/flux_lines_and_identity.md).

| symbol | meaning | defined | Python (SymPy) | Lean |
|---|---|---|---|---|
| $`Q`$, $`T^*Q`$ | configuration space ($`\dim Q = n`$) and its cotangent bundle | FL0 | — | `E` (a normed space) |
| $`E`$ | extended phase space $`\mathbb{R}_t\times T^*Q`$, coordinates $`(t, q, p)`$ | FL0 | — | — |
| $`q^i`$, $`p_i`$ | canonical coordinates | FL0 | `qs`, `ps` | — |
| $`d`$, $`\wedge`$, $`i_X`$ | exterior derivative, wedge product, interior product | FL0 | — | — |
| $`\theta`$ | Poincaré–Cartan form $`p\cdot dq - H\thinspace dt`$ | FL0 | — | — |
| $`\omega`$ | symplectic form $`\sum dq^i\wedge dp_i`$ | FL0, §1.6 | — | — |
| $`\mu`$ | Liouville volume $`\omega^n/n!`$ | FL0 | — | `μ` † |
| $`\mathrm{vol}_E`$ | volume form $`dt\wedge\mu`$ | FL0 | — | — |
| $`J`$ | phase-space current of $`W`$ | FL3 | `J`, `Jres` | — |
| $`X_W`$ | vector field $`W\partial_t + J`$ | FL3 | — | — |
| $`\Omega_W`$ | flux form $`i_{X_W}\mathrm{vol}_E`$; closed iff the Wigner equation holds | FL3 | — | — |
| $`\alpha_W`$ | for $`n = 1`$, the primitive $`G\thinspace dt - F\thinspace dx`$ of $`\Omega_W`$, with $`F`$, $`G`$ the cumulative momentum integrals of $`W`$ and $`(p/m)W`$ (local to step 27 §12; not the four-rule $`F`$, $`G`$) | FL13 | `F`, `G` | — |
| $`J_P`$ | momentum current; the chord-mean current is the Wigner transform of $`-\tfrac12\int_{-1}^{1}\nabla V(X + sY)\thinspace ds`$ | FL12 | — | `chordMean V X Y` |
| $`s`$ (chord) | position along a chord, $`s\in[-1, 1]`$ | FL12 | — | `s` |
| (L), (T), (P) | identity rules: line, time-monotone segment, persistent | FL9 | — | — |

### 2.9a Lines, their parameters and the push (steps 28 to 30)

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`s`$ (line) | flux parameter of a world's line, $`dt/ds = W`$; not a time, unit time × position × momentum | [`analysis/interacting_lines.md`](analysis/interacting_lines.md) §2; FL4 | — | — |
| $`\tau`$ (path time) | laboratory time spent along a line, every piece counted positive, $`dt/d\tau = \sigma`$, $`d\tau = \lvert W\rvert\thinspace ds`$ | LT2; [`analysis/interacting_lines.md`](analysis/interacting_lines.md) §2 | `tau` | — |
| $`\sigma`$ (direction) | direction in time of a piece or crossing, $`+1`$ a positon, $`-1`$ a negaton | LT2 | `sg` | `σ` |
| $`\xi`$ (half-width) | half-width in momentum of a world's push; half the momentum moved by a parent event | [`analysis/interacting_lines.md`](analysis/interacting_lines.md) §1 | `r * hp` | `r` (in cells) |
| $`\Theta_V(X, \xi)`$ | strength of the push, from the whole potential; $`\Theta(X, Q)`$ is what is left when the classical force is taken out | [`analysis/interacting_lines.md`](analysis/interacting_lines.md) §1 | `strength` | `θ` |
| $`N_\xi(X, P)`$ | straddle count, $`\int_{P-\xi}^{P+\xi}W\thinspace dP'`$ | [`analysis/interacting_lines.md`](analysis/interacting_lines.md) §1 | — | `straddle` |
| $`\Omega_C`$ | flux form built from the density of the worlds themselves | IL2 | — | — |
| $`h_x`$, $`h_p`$ | cells of the rule IL4 | IL4 | `hx`, `hp` | — |

### 2.10 Test potentials and their parameters

| symbol | meaning | defined | Python | Lean |
|---|---|---|---|---|
| $`V_0\thinspace\mathrm{sech}^2(x/a)`$ | Eckart barrier: height $`V_0`$, width $`a`$ | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | `eckart(v0, a)` | — |
| $`-V_0\thinspace\mathrm{sech}^2(r/a)`$ | Pöschl–Teller well, $`\lambda(\lambda+1) = 2\mu V_0a^2/\hbar^2`$ | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | `well(v0, a)` | — |
| $`-Z/\sqrt{r^2 + \varepsilon^2}`$ | soft-core Coulomb: charge $`Z`$, softening $`\varepsilon`$ | [`analysis/soft_core_coulomb.md`](analysis/soft_core_coulomb.md) | — | — |
| $`\tfrac12 m\omega^2x^2`$ | harmonic oscillator, frequency $`\omega`$ | [`src/wpmwlib/wigner_split_fourier.py`](../src/wpmwlib/wigner_split_fourier.py) | `omega`, `om` | — |
| $`\Omega`$ | centre-of-mass oscillator frequency | [`analysis/fourd_compensated_ledger.md`](analysis/fourd_compensated_ledger.md) | — | — |
| $`p_b`$ | momentum whose energy is the barrier height | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | — | — |
| $`T(E)`$ | transmission probability at energy $`E`$ | [`analysis/eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md) | — | — |
| $`\kappa`$ (test) | wavenumber of a test potential | [`analysis/open_position_space.md`](analysis/open_position_space.md) Part F | — | — |

### 2.11 General notation

| symbol | meaning | Python | Lean |
|---|---|---|---|
| $`\mathrm{sgn}`$ | sign function | `np.sign` | `Real.sign`, `SignType.sign` |
| $`\mathrm{sech}^2`$ | $`1/\cosh^2`$ | `1/np.cosh(x)**2` | — |
| $`\Theta(\cdot)`$ | Heaviside step (in a proof) | `np.heaviside` | — |
| $`\delta(\cdot)`$, $`\delta t`$ | Dirac delta; a small time | — | — |
| $`L^1`$, $`\lVert\cdot\rVert_2`$ | norms; $`\lVert W\rVert_{L^1}`$ is the total of $`\lvert W\rvert`$ | `np.abs(W).sum()*dx*dp` | — |
| $`\equiv`$ | identically equal, or equal by definition | — | `:=` |
| $`\square`$ | end of proof | — | — |
| **[choice]**, **[normative]** | tags in specs: a design decision, and a requirement on any implementation | — | — |

---

## 3. Symbols with more than one meaning

A symbol below means different things in different notes. Read it in the
sense of the note it appears in, and when a new note uses one of them, say
which sense in its notation paragraph. New notes should avoid adding senses.

| symbol | senses | tell them apart by |
|---|---|---|
| $`\mu`$ | (1) pair misalignment, step 5; (2) ladder phase $`\arg\rho(X, X')`$, step 9; (3) reduced mass; (4) Liouville volume $`\omega^n/n!`$, step 27; (5) a per-world death rate in a proof of [`analysis/sea_population_equilibrium.md`](analysis/sea_population_equilibrium.md) S1 | (1) and (2) are the [glossary's two](GLOSSARY.md#mu-the-two); (3) appears beside $`r`$, $`p_r`$; (4) beside $`\omega`$, $`dt`$ |
| $`\theta`$ | (1) a world's clock; (2) the Poincaré–Cartan form; (3) the Fourier variable of the four-rule symbol, $`A \mapsto e^{iq\theta}`$ | (2) is a 1-form and appears with $`d`$; (3) appears with $`A`$ |
| $`\omega`$ | (1) oscillator frequency; (2) symplectic form | (2) appears with $`\wedge`$ |
| $`E`$ | (1) signed density $`u^+ - u^-`$; (2) energy; (3) extended phase space | (3) is step 27 only |
| $`Y`$, $`y`$ | half-chord or full separation | §1.3 |
| $`q`$ | (1) mode or rung index; (2) position coordinate $`q^i`$ | (2) has a superscript and appears with $`p_i`$ |
| $`Q`$ | (1) momentum transfer in CA3; (2) configuration space; (3) the truncation of a convergence sum in [`analysis/compensated_liouville_splitting.md`](analysis/compensated_liouville_splitting.md) | (2) appears as $`T^*Q`$ |
| $`A`$ | (1) shift operator; (2) area of a matching cell; (3) annihilation rate in $`dM/dt = B - A`$; (4) an amplitude | context |
| $`B`$ | (1) sea background $`2/h`$; (2) reference kernel $`B(\xi)`$; (3) birth rate in $`dM/dt`$ | (2) has an argument |
| $`M`$ | (1) symbol $`M(x, s)`$; (2) cell counts $`M_x`$, $`M_p`$ (the code's `M` is $`M_x`$); (3) moments $`M_k`$; (4) total mass; (5) negative mass $`M(t)`$ | subscript and argument |
| $`N`$ | (1) unpaired-world density; (2) number of particles; (3) the code's momentum cell count `N`, which is $`M_p`$, not the rung count $`N_p`$ | (3) is a code name only |
| $`S`$ | (1) sea pairs; (2) an action (four-action notes); (3) Hamilton's principal function ([glossary](GLOSSARY.md#hamiltons-functions)) | — |
| $`a`$ | (1) rung spacing; (2) width of a $`\mathrm{sech}^2`$ potential; (3) period of a periodic potential in the (H)/(P) table; (4) $`\hbar k/2`$ in the event-branching code | the note's parameter list |
| $`L`$ | (1) domain length and period; (2) $`L_c`$, the horizon; (3) a Lagrangian $`\mathcal L`$ | (3) is calligraphic |
| $`J`$ | (1) phase-space current; (2) pair-collision flux; (3) a coupling in [`supplement/what_the_reach_is.md`](supplement/what_the_reach_is.md) | — |
| $`R`$ | (1) chord-action residual $`R(X, Y)`$; (2) total rate $`R(x)`$; (3) removed moment $`\mathbf R`$; (4) $`R_{\mathrm{sink}}`$ | argument and typeface |
| $`\Gamma`$ | (1) mode rate $`\Gamma_q`$; (2) total rate (D); (3) a plane wave $`e^{i\kappa x}`$ in [`analysis/open_position_space.md`](analysis/open_position_space.md) §6 | subscript |
| $`\Theta`$ | (1) quantum kernel $`\Theta(X, Q)`$, without the classical force; (2) Heaviside step; (3) $`\Theta_V(X, \xi)`$, with it | arguments; subscript $`V`$ |
| $`C`$ | (1) beat contrast; (2) $`C(X, Y)`$; (3) integrator phases in code | argument |
| $`Z`$ | (1) order parameter; (2) Coulomb charge | — |
| $`\varepsilon`$ | (1) species sign; (2) Coulomb softening | (2) is a length |
| $`\lambda`$ | (1) wavelength; (2) Pöschl–Teller index | — |
| $`\kappa`$ | (1) recombination constant; (2) wavenumber of a test potential; (3) stiffness of the partner, step 32 | (3) appears with $`R_\kappa`$ or $`s^2`$ |
| $`\eta`$ | (1) relative half-chord; (2) allocation safety factor | — |
| $`\chi`$ | (1) relative wavefunction; (2) third member of a beat's class; (3) $`\chi_Q`$ | subscript |
| $`\rho`$ | (1) density matrix; (2) padding ratio $`N_0/\lvert E\rvert`$ | — |
| $`\beta`$ | (1) sea size in units of $`B_W`$; (2) an Eckart parameter | — |
| $`s`$ | (1) conjugate variable; (2) position along a chord; (3) row density $`s_n`$; (4) flux parameter of a line; (5) depth of the sea of hairpins (step 29) | (3) has a row index; (4) appears as $`d/ds`$ on the branch of step 27 |
| $`d`$ | (1) spatial dimension; (2) exterior derivative; (3) a separation in [`analysis/sea_phase_reference.md`](analysis/sea_phase_reference.md) | — |
| $`n`$ | (1) momentum row; (2) $`\dim Q`$ | — |
| $`m`$ | (1) mass; (2) position index; (3) net count in PC3 | — |
| (S) | streaming, and the withdrawn sea carrier lock | [`analysis/dark_sea_and_worldline_identity.md`](analysis/dark_sea_and_worldline_identity.md) §9 |

---

## 4. Keeping this page

- A note that introduces a symbol used outside itself adds a row here, in the
  same commit, and says in its own notation paragraph what it means.
- A note that gives an existing symbol a new sense adds the sense to §3, and
  says so in its §0.
- A Python name or Lean declaration that stands for a symbol of a note goes in
  that row's Python or Lean column, and the † comes off when the name is used.
- The survey this page was built from counted 188 distinct symbol bases in the
  math of 60 files, 121 of them in three or more files. The tables list the
  ones a reader needs to carry between notes; one-off symbols defined in a
  single proof are left to their notes.
