# The flux form of the Wigner equation, its field lines, and identity

> First note of a branch that goes back to David Cyganski's slides on the
> readings of a Wigner particle interaction and follows the time-reversed
> one, keeping its relation to the other readings (§4.1). The Wigner equation
> written without coordinates, and what that says about the identity of
> worlds. On extended phase space `E = R x T*Q`, with the
> Poincaré–Cartan form `theta = p dq - H dt`, **Proposition FL1**: Liouville's
> equation is the closure of `W (-d theta)^n / n!`, Cartan's vortex lines
> weighted by the density, and P1's clock is `theta` integrated along a world
> (**Corollary FL2**), so the chord action of CA1 is a difference of two
> Poincaré–Cartan integrals. **Definition FL3** and **Proposition FL4**: the
> Wigner equation is the closure of the flux form `Omega_W = i_X vol_E`, with
> `X = W d_t + J` and `J` the Wigner current; its kernel is the line field of
> `X`, exact, linear in `W` and regular where `W = 0`. **Proposition FL5**: the
> momentum current is the Wigner transform of the *chord-mean force*, the force
> averaged along the chord; it equals the Moyal series term by term, it is the
> only current in one dimension whose position part is classical (postulate
> (S)) and which vanishes at large momentum, and in any dimension it is the
> mean current of WPMW's events drawn as straight momentum segments through
> the parent. **Proposition FL6**: on that current `theta(X) = W L`, so the
> phase clock winds at `L/hbar` per unit time along every line. **Proposition
> FL7**: a line reverses its direction in time exactly where it crosses the
> nodal set `W = 0`, moving there purely in momentum; a birth (a minimum of `t`
> along the line) is where the quantum current points from `W < 0` to `W > 0`,
> and the two halves separate as the square root of the time since the birth.
> With `deg V <= 2` there are no folds at all (G2, V1). **Proposition FL8**: the
> negative mass `M` of `W` changes at the birth flux minus the annihilation
> flux across the nodal set, and the lines are always minimal, so the line
> picture is the equality case of V2 at every instant. **Definition FL9** calls
> an identity rule a decomposition of a signed current into oriented curves
> with a `W`-null completion, and sets three side by side: line identity (one
> world per line, sign the direction of time along it), time-monotone segments,
> and persistent identity (WC6). **Proposition FL10**: persistent identity is
> the statement that every fold of the signed current is the visible half of an
> aligned pair; WPMW's current has the folds at its parents, opened by
> `+-xi_q`, and they cancel in the mean everywhere except on the nodes. Schrödinger
> runs: in the Pöschl–Teller well of step 24 the line rule makes births of
> 2.49 and annihilations of 1.89 by `t = 12`, against a growth of `M` of
> 0.57, and WPMW's gross event count is 5.5, 24 and 69 times the births at
> reach `pi`, `2pi`, `4pi` by `t = 24`; on the Eckart summit of step 16 the
> births are 0.40 against a growth of 0.23, and the event count 7, 22 and 51
> times as large. All 30 turns of the lines traced fall on the nodal set with
> the sign FL7 predicts. Addendum (§11, open item FL-SP1): in more than one
> dimension the continuity equation fixes only the radial part of the
> current's multiplier in chord variables. **Proposition FL11**: rotation
> covariance and smoothness do not single out the chord mean, and the
> smallest current, the one with no curl in momentum, is not smooth at zero
> chord, so it would move even the classical flow. **Theorem FL12**, proved
> in Lean for a twice differentiable potential in any finite dimension: the
> chord mean is the only differentiable multiplier with a symmetric
> derivative (a gradient in the chord) that satisfies continuity; with it,
> FL5(a), (c) and the chord-variable form of (d) are proved in Lean for any
> dimension. Rule (L) is therefore canonical for any number of particles once
> the current is asked to be a gradient in the chord. Checked independently
> in Sage (58 checks in two and three dimensions).
> Second addendum (§12, FL-SP3 for one degree of freedom): **Proposition
> FL13**: `Omega_W = d alpha_W` with `alpha_W = G dt - F dx`, `F` and `G` the
> cumulative integrals of `W` and `(p/m) W` in momentum; **Proposition FL14**:
> the lines are the vortex lines of `alpha_W`, as classical motions are those
> of `theta`, and the extremals of `int alpha_W`, an action with no clock, so
> its extremals fold; it is built from the state, so it is not an action for
> `W`, and CA-SP2 stays open.

*Ladder abstract — see the [full list](README.md#the-ladder).*

1. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
2. [Extended phase space and its forms](#1-extended-phase-space-and-its-forms)
3. [The Wigner flux form](#2-the-wigner-flux-form)
4. [Folds: where lines turn in time](#3-folds-where-lines-turn-in-time)
5. [Identity rules](#4-identity-rules), with the other readings in §4.1
6. [Results](#5-results)
7. [Relation to the literature](#6-relation-to-the-literature)
8. [Figures](#7-figures)
9. [Numerical verification](#8-numerical-verification)
10. [Open items](#9-open-items)
11. [Sources](#10-sources)
12. [Addendum: what fixes the current in more than one dimension](#11-addendum-what-fixes-the-current-in-more-than-one-dimension-fl-sp1)
13. [Second addendum: the lines as vortex lines of a 1-form](#12-second-addendum-the-lines-as-vortex-lines-of-a-1-form-fl-sp3-one-degree-of-freedom)

## 0. What this note asks, settles and leaves open

**A branch.** This note starts a branch of the analysis. David Cyganski's
slides *Wigner Particle Interactions* (the Sozi presentation in the project
files) read one event of the signed-particle picture in five ways: (1) a
particle spawns a positon–negaton pair; (2) a reversed-time particle meets a
forward-time particle and is flipped into a forward-time particle with its
momentum reflected about the other's; (3) a positon–negaton pair interacts
with a forward-time particle and one of the pair is diverted (the extended
Fokker–Planck reading); (4) a reversed-time particle edits the time line, so
that a forward observer sees only a momentum jump; and (5) the phase-space
crystal, in which only positons jump over a background of bound negatons.
Steps 2 to 26 followed (1), (3) and (5). This branch follows (2) and (4), the
reading of Stueckelberg and Feynman, and keeps a table relating its objects to
those of the other readings for as long as it can (§4.1). Starting it does not
retract anything on the ladder.

**Asks.** A review of a synthesis on Cartan's mechanics (December 2026)
found two things worth taking into the ladder: the Poincaré–Cartan form
gives the basic equations without coordinates, and the continuity equation
of $`W`$ can be written as a closed form on extended phase space whose field
lines turn back in time exactly where $`W`$ changes sign, so that the birth of
a positon and a negaton is one line making a U-turn. Bill Page asked for a
step on both, with the second used to say what persistent identity adds.
The Oziewicz project's tutorial on Cartan's mechanics
([`cartan_mechanics.md`](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_mechanics.md),
prefix CM) supplies the conventions: a 1-form $`\theta`$ whose exterior
derivative says *where* a motion goes, and a clock $`\alpha`$ with
$`\alpha(X) = 1`$ that says *when*.
Step 28, [`lines_that_turn_in_time.md`](lines_that_turn_in_time.md), is a
tutorial on the folds of §3, read against Stueckelberg, Feynman and the slides,
and gives the ladder's events equations of motion with a direction in time.

**Inherits.** P1 and Lemma 0 of step 4
([`phase_resonance_microdynamics.md`](phase_resonance_microdynamics.md#2-postulates));
postulate (S) as amended to (S′) (steps 17, 23, 24); Theorem G2 of step 17;
Propositions V1 and V2 of step 24 ([`sea_depletion.md`](sea_depletion.md));
Proposition WC6 of step 25 ([`world_clocks.md`](world_clocks.md#11-proposition-wc6-a-worlds-history));
Definition CA1 and Propositions CA2, CA3 of the supplement
[`chord_action.md`](../supplement/chord_action.md); the test cases of steps 16
and 24 (the Eckart summit packet and the Pöschl–Teller well packet).

**Settles.** FL1 to FL10 below, FL11 and FL12 in the addendum (§11), and FL13
and FL14 in the second addendum (§12). **Corrects nothing.** It sharpens one remark
of the review: the current $`J`$ is not free up to a divergence-free part once
postulate (S) is imposed, at least in one dimension (FL5(c)).

**Leaves open.** FL-SP2, FL-SP4, and FL-SP3 for $`n \ge 2`$ (§9). FL-SP1 is answered in the addendum
(§11, Theorem FL12), and FL-SP3 for one degree of freedom in the second
addendum (§12, Propositions FL13 and FL14).

**Notation.** $`n`$ degrees of freedom; $`Q = \mathbb R^n`$ with points
$`q`$; $`T^*Q = \mathbb R^{2n}`$ with points $`(q, p)`$; mass $`m`$ (one mass
for brevity; the multi-particle case puts $`m_i`$ in each block);
$`H = \lvert p\rvert^2/2m + V(q)`$ and $`L = \lvert p\rvert^2/2m - V(q)`$, the
Lagrangian written on phase space; $`W(t, q, p)`$ the Wigner function of a
density matrix $`\rho`$; $`X = \tfrac12(x + x')`$ and $`Y = \tfrac12(x - x')`$
the midpoint and half-chord of CA1, with $`\tilde\rho(X, Y) = \rho(X + Y, X - Y)`$
and $`W(X, P) = (\pi\hbar)^{-n}\int dY\,\tilde\rho\,e^{-2iP\cdot Y/\hbar}`$;
$`i_X`$ the interior product with a vector field; $`\mathcal L_X`$ the Lie
derivative.

---

## 1. Extended phase space and its forms

**Definition FL0.** *Extended phase space is $`E = \mathbb R_t \times T^*Q`$,
of dimension $`2n + 1`$. On it:*

```math
\theta = \sum_i p_i\,dq^i - H\,dt,\qquad
\omega = \sum_i dq^i\wedge dp_i,\qquad
\mu = \frac{\omega^n}{n!},\qquad
\mathrm{vol}_E = dt\wedge\mu .
```

*$`\theta`$ is the Poincaré–Cartan form, $`\mu`$ the Liouville volume and
$`dt`$ the clock.* $`d\theta = -\omega - dH\wedge dt`$ has rank $`2n`$, so its
kernel is a line at every point, spanned by Cartan's vortex field
$`X_H = \partial_t + \partial_p H\cdot\partial_q - \partial_q H\cdot\partial_p`$,
normalised by the clock, $`dt(X_H) = 1`$ (CM §3).

**Reading $`\omega`$.** For readers new to forms, $`\omega`$ is the canonical
symplectic form of phase space. On two displacements $`u`$ and $`v`$ it gives

```math
\omega(u, v) = \sum_i\bigl(u^{q_i}v^{p_i} - u^{p_i}v^{q_i}\bigr) ,
```

the oriented area of the parallelogram they span, projected onto each
$`(q^i, p_i)`$ plane and summed over the planes. Three uses in this note:

- *Volume.* $`\mu = \omega^n/n!`$ is the Liouville volume element: $`dq\wedge dp`$
  for one degree of freedom, $`dq^1\wedge dp_1\wedge dq^2\wedge dp_2`$ for two,
  where $`\omega^2 = 2\,dq^1\wedge dp_1\wedge dq^2\wedge dp_2`$ and the $`n!`$
  removes the repeats. So $`W\mu`$ is the probability in a slice of fixed
  $`t`$, and $`\int W\mu`$ is the ordinary $`\int W\,dq\,dp`$.
- *Hamilton's equations.* The field $`v = (\partial_p H, -\partial_q H)`$
  satisfies $`i_v\omega = dH`$ in each slice; $`X_H = \partial_t + v`$.
- *Its relation to $`\theta`$.* On $`E`$, $`\omega`$ has no $`dt`$ part, so it
  does not see the time direction, $`i_{\partial_t}\omega = 0`$; the
  Poincaré–Cartan 2-form adds the Hamiltonian,
  $`d\theta = dp\wedge dq - dH\wedge dt = -\omega - dH\wedge dt`$.

*The sign convention.* Arnold (1989) and most texts on mechanics define
$`\omega = \sum_i dp_i\wedge dq^i`$, so that $`\omega = d(p\,dq)`$ with no
sign. This note takes the opposite order, $`dq\wedge dp`$, to keep $`\mu`$ in the
usual $`(q, p)`$ orientation. The cost is the minus sign above, which is why
FL1 is written with $`(-d\theta)^n/n!`$. Only signs move; the checks in Part A
and the Lean module use the same convention.

**Proposition FL1 (Liouville as a closed form).** *(a)*
$`i_{X_H}\mathrm{vol}_E = (-d\theta)^n/n!`$. *(b) For a density $`W`$ on
$`E`$,*

```math
d\Big(W\,\frac{(-d\theta)^n}{n!}\Big) = X_H(W)\,\mathrm{vol}_E ,
```

*so Liouville's equation $`X_H(W) = 0`$ says that the $`2n`$-form
$`W(-d\theta)^n/n!`$ is closed.*

*Proof.* (a) $`i_{X_H}(dt\wedge\mu) = \mu - dt\wedge i_v\mu`$ with $`v`$ the
spatial part of $`X_H`$; $`i_v\omega = dH`$ restricted to the slice, so
$`i_v\mu = dH\wedge\omega^{n-1}/(n-1)!`$, and $`(\omega + dH\wedge dt)^n/n!`$
expands to the same two terms. (b) $`d(W\,i_{X_H}\mathrm{vol}_E) = dW\wedge i_{X_H}\mathrm{vol}_E + W\,\mathcal L_{X_H}\mathrm{vol}_E`$;
the first term is $`X_H(W)\mathrm{vol}_E`$ and the second vanishes because
$`X_H`$ has zero divergence on $`E`$. Part A checks both for $`n = 1, 2`$ with a
general $`H`$. $`\square`$

So a classical density is Cartan's integral invariant of order $`2n`$ with a
weight: the vortex lines of $`\theta`$, each carrying the density it was
given. Where $`W = 0`$ the form vanishes and no line is defined; a node is
carried along by the flow and nothing crosses it.

**Corollary FL2 (P1 and the chord action in Cartan form).** *Along any
history $`\gamma_w`$ that satisfies $`\dot q = p/m`$, $`\theta = L\,dt`$, so P1
reads*

```math
\hbar\,\theta^w(t) = \int_{\gamma_w}\theta ,
```

*and CA1's chord action of two worlds is
$`\Delta S_{ww'} = \int_{\gamma_w}\theta - \int_{\gamma_{w'}}\theta`$. A
transformation that changes $`\theta`$ by an exact form $`dF`$ shifts each
clock by $`F`$ at its endpoints, and the misalignment across a chord by
$`F(x) - F(x')`$.* For a Galilean boost by $`u`$,
$`F = m u\cdot q - \tfrac12 m\lvert u\rvert^2 t`$ up to a constant, and the
misalignment shifts by $`m u\cdot(x - x')`$: the lever of Theorem L8 of step 22
([`sea_phase_reference.md`](sea_phase_reference.md)). Lemma 0's plane wave
$`e^{i(p\cdot x - Et)/\hbar}`$ is the integral of $`\theta`$ with constant
$`p`$ and $`E`$. These are restatements; their value is a definition of the
clock that does not mention coordinates.

---

## 2. The Wigner flux form

**Definition FL3 (the flux form).** *For a density $`W`$ and a current
$`J = J_q\cdot\partial_q + J_p\cdot\partial_p`$ on $`E`$, put*

```math
X_W = W\,\partial_t + J ,\qquad \Omega_W = i_{X_W}\mathrm{vol}_E .
```

*For $`n = 1`$, $`\Omega_W = W\,dq\wedge dp + (J_q\,dp - J_p\,dq)\wedge dt`$.*

**Proposition FL4.** *(a) $`d\Omega_W = (\partial_t W + \nabla\cdot J)\,\mathrm{vol}_E`$,
so the continuity equation is the closure of $`\Omega_W`$. (b) $`i_{X_W}\Omega_W = 0`$:
where $`X_W \ne 0`$ the kernel of $`\Omega_W`$ is the line spanned by $`X_W`$.
(c) $`dt(X_W) = W`$: the clock's reading on the line direction is the
density, so the line runs forward in time where $`W > 0`$ and backward where
$`W < 0`$.*

*Proof.* (a) $`d\,i_X\mathrm{vol}_E = \mathcal L_X\mathrm{vol}_E = (\mathrm{div}_E X)\,\mathrm{vol}_E`$
by Cartan's formula. (b) $`i_X i_X = 0`$, and a $`2n`$-form of the form
$`i_X\mathrm{vol}_E`$ with $`X \ne 0`$ has a kernel of dimension one. (c) is
the definition. Part A checks (a) and (b) for $`n = 1, 2`$ with general
functions. $`\square`$

In the CM tutorial's words, $`\Omega_W`$ says where and $`dt`$ says when; here
$`dt(X) = W`$ is not normalised to one, and its sign is the sign of the
density. The classical case is $`J = W(\partial_p H, -\partial_q H)`$, for which
$`X_W = W X_H`$ and $`\Omega_W = W(-d\theta)^n/n!`$ (FL1).

**The quantum current.** The Wigner equation is a continuity equation
(Wigner 1932), but $`J`$ is not fixed by it. Write the potential part of the
von Neumann equation in midpoint and chord, as CA3 does:
$`\partial_t\tilde\rho = -(i/\hbar)[V(X + Y) - V(X - Y)]\tilde\rho`$.

**Proposition FL5 (the chord-mean current).** *Let*

```math
\bar F(X, Y) = -\frac12\int_{-1}^{1}\nabla V(X + sY)\,ds ,
\qquad
J_P(X, P) = (\pi\hbar)^{-n}\int dY\,\bar F(X, Y)\,\tilde\rho(X, Y)\,e^{-2iP\cdot Y/\hbar},
```

*and $`J_X = (P/m)\,W`$.*

*(a) $`J = (J_X, J_P)`$ satisfies $`\partial_t W + \nabla\cdot J = 0`$ exactly,
for any $`V`$ and any $`n`$.*

*(b) $`J_P = -\nabla V(X)\,W + J^Q_P`$, where $`J^Q_P`$ is the transform of
$`\bar F - \bar F|_{Y = 0}`$, which is even in $`Y`$ and $`O(\lvert Y\rvert^2)`$.
For $`n = 1`$ its expansion is the Moyal series current
$`J_P = -\sum_{l \ge 0}\frac{(i\hbar/2)^{2l}}{(2l+1)!}\,V^{(2l+1)}\,\partial_P^{2l}W`$
(Steuernagel et al. 2013, Eq. 2), term by term.*

*(c) For $`n = 1`$, it is the only current with $`J_X = PW/m`$ whose momentum
part vanishes as $`\lvert P\rvert \to \infty`$.*

*(d) In any $`n`$, it is the mean current of events drawn as straight
momentum segments: if a world at $`P'`$ parents the dipole $`+\Theta(X, Q)`$ at
$`P' + Q`$ and $`-\Theta(X, Q)`$ at $`P' - Q`$ (CA3), and the dipole is drawn
as the segment from $`P' - Q`$ to $`P' + Q`$ through $`P'`$, the resulting
current is $`J^Q_P`$.*

*Proof.* (a) $`\partial_P`$ acts on the transform as multiplication of
$`\tilde\rho`$ by $`-2iY/\hbar`$, and
$`-2iY\cdot\bar F/\hbar = (i/\hbar)[V(X + Y) - V(X - Y)]`$, so
$`-\nabla_P\cdot J_P`$ is the potential part of $`\partial_t W`$; the
kinetic part is $`-\nabla_X\cdot J_X`$ as usual. (b) $`\bar F`$ is the Taylor
series $`-\sum_l V^{(2l+1)}(X)Y^{2l}/(2l+1)!`$, and $`Y^{2l}\tilde\rho`$
transforms to $`(-\hbar^2/4)^l\partial_P^{2l}W`$. (c) Two such currents differ
by $`(0, g)`$ with $`\partial_P g = 0`$, so $`g = g(t, X)`$, and vanishing at
large $`\lvert P\rvert`$ forces $`g = 0`$. (d) A segment from $`P' - Q`$ to
$`P' + Q`$ carrying flux $`\Theta(X, Q)W(X, P')`$ has current density
$`\Theta W\int_{-1}^{1}\delta(P - P' - sQ)\,Q\,ds`$. Summing over $`P'`$ and
over $`Q`$ (half of $`\mathbb R^n`$, by the oddness of $`\Theta`$), the
transform multiplies $`\tilde\rho`$ by
$`\tfrac12\int dQ\,\Theta(X, Q)\,Q\int_{-1}^{1}e^{2isQ\cdot Y/\hbar}ds`$.
From CA3, $`\int dQ\,\Theta\,e^{-2iQ\cdot Z/\hbar} = (i/\hbar)R(X, Z)`$, so
$`\int dQ\,\Theta\,Q\,e^{-2iQ\cdot Z/\hbar} = -\tfrac12\nabla_Z R(X, Z)`$, and
since $`\nabla R`$ is even the multiplier is
$`-\tfrac14\int_{-1}^{1}\nabla_Y R(X, sY)\,ds`$. With
$`\nabla_Y R(X, Y) = \nabla V(X + Y) + \nabla V(X - Y) - 2\nabla V(X)`$ this is
$`-\tfrac12\int_{-1}^{1}[\nabla V(X + sY) - \nabla V(X)]\,ds`$, the multiplier
of $`J^Q_P`$. Part A checks (a), (b) for a polynomial of degree 11 and (d) for
a general quartic in two dimensions. $`\square`$

The chord mean is the exact average of the force along the chord. Its
classical part is the force at the midpoint, the midpoint rule; the
anticommutator $`\tfrac12\{\hat F, \hat\rho\}`$ would transform the endpoint
average $`-\tfrac12[\nabla V(X + Y) + \nabla V(X - Y)]`$, the trapezoid rule,
which does not satisfy (a): it differs at $`O(Y^2)`$, with $`V'''Y^2/2`$ in
place of $`V'''Y^2/6`$. Theorem L7 of step 22 met the same pair of rules: the
partners' own forces subtract the trapezoid residual, the compensated kernel
the midpoint residual. In more than one dimension (c) fails, since any
current $`(0, g)`$ with $`\nabla_P\cdot g = 0`$ and decay can be added; (d) is
one thing that singles out the chord mean there, and §11 gives another that
does not refer to events: its multiplier is a gradient in the chord
(Theorem FL12).

From here on $`J`$ means the chord-mean current, and
$`X_W = W\,\partial_t + (P/m)W\cdot\partial_X + J_P\cdot\partial_P`$. Then
$`X_W = W X_H + J^Q_P\cdot\partial_P`$ and

```math
\Omega_W = W\,\frac{(-d\theta)^n}{n!} + i_{J^Q_P\cdot\partial_P}\,\mathrm{vol}_E ,
```

the classical density form plus a flux along momentum only. Positions stream
classically and everything quantum is a current in momentum: postulate (S),
read as a property of $`\Omega_W`$.

**Proposition FL6 (the clock along a line).** *If a vector field $`X`$ on
$`E`$ satisfies the second-order condition $`dq(X) = (p/m)\,dt(X)`$, then
$`\theta(X) = L\,dt(X)`$. In particular $`\theta(X_W) = W L`$, so along a line
of $`\Omega_W`$ parametrised by $`s`$, $`dt/ds = W`$ and P1's clock satisfies*

```math
\hbar\,\frac{d\theta^{\rm clock}}{ds} = \theta(X_W) = W L ,
\qquad
\hbar\,\frac{d\theta^{\rm clock}}{dt} = L
```

*on both sides of a node.*

*Proof.* $`\theta(X) = p\cdot dq(X) - H\,dt(X) = (\lvert p\rvert^2/m - H)\,dt(X)`$,
and $`\lvert p\rvert^2/m - H = L`$. Part A checks it for $`n = 1, 2`$. $`\square`$

The clock is continuous along a line, so the two halves that leave a fold
(§3) carry the same phase at the moment they separate: they are born
aligned, as the two members of a dark pair are (Lemma 1 of step 4).

---

## 3. Folds: where lines turn in time

Let $`N = \{W = 0\} \subset E`$ be the nodal set, generically a hypersurface.

**Proposition FL7 (folds).** *(a) A line of $`\Omega_W`$ that crosses $`N`$
transversally reverses its direction in time there: $`t`$ has a local
extremum along the line.*

*(b) On $`N`$, $`X_W = J^Q_P\cdot\partial_P`$: the line moves purely in
momentum, at fixed time and position.*

*(c) Along the line, $`d^2t/ds^2 = X_W(W) = J^Q_P\cdot\nabla_P W`$ on $`N`$.
The extremum is a minimum, a* birth*, where
$`J^Q_P\cdot\nabla_P W > 0`$ (the current points from $`W < 0`$ into
$`W > 0`$), and a maximum, an* annihilation*, where it is negative.*

*(d) Near a birth at $`(t_*, X_*, P_*)`$ with $`W \approx \alpha\cdot(P - P_*) + \beta(t - t_*)`$
and $`J^Q_P \approx J_0`$, the line is $`t - t_* = \tfrac12(\alpha\cdot J_0)s^2 + O(s^3)`$,
$`P - P_* = J_0 s`$: read forward in time, a positon and a negaton appear at
one point and separate along $`J_0`$ as $`\sqrt{t - t_*}`$.*

*(e) If $`\deg V \le 2`$ there are no folds: $`J^Q_P = 0`$, $`\Omega_W`$
vanishes on $`N`$, the lines are Cartan's vortex lines, and the nodal set is
carried along and never crossed.*

*Proof.* (a) $`dt/ds = W`$ changes sign at a transversal crossing. (b) On
$`N`$ both $`W\partial_t`$ and $`(P/m)W\cdot\partial_X`$ vanish, and so does
$`-\nabla V\,W`$. (c) $`d^2t/ds^2 = d W/ds = X_W(W)`$, which on $`N`$ is
$`J^Q_P\cdot\nabla_P W`$ by (b). (d) Integrate $`dt/ds = W`$, $`dP/ds = J_0`$
(Part A, normal form). (e) $`R`$, and so $`J^Q_P`$, vanishes for quadratic
$`V`$ (CA2(b)). $`\square`$

(e) is G2 and V1 again: negativity held in a harmonic trap is transported,
not made. (b) and (d) are the continuous counterpart of an emission under
WC6(c): there two worlds leave the parent's momentum row at $`P' \pm \xi_q`$,
at the parent's position, with a finite separation at once; here they leave
one point of the nodal set with zero separation, at infinite initial speed in
momentum. The differences are where the vertex is (a parent's point in WPMW,
an empty point here, since $`W = 0`$ on $`N`$) and how wide the fold opens.

**Proposition FL8 (the balance of folds).** *Let
$`M(t) = \int\max(-W, 0)\,\mu`$ be the negative mass of $`W`$ in the slice at
$`t`$, $`N_t`$ the nodal set in that slice, and $`n`$ its unit normal pointing
into $`W > 0`$. Then*

```math
\frac{dM}{dt} = B - A,\qquad
B = \int_{N_t}(J\cdot n)_+\,d\sigma ,\qquad
A = \int_{N_t}(J\cdot n)_-\,d\sigma ,
```

*with $`J\cdot n = J^Q_P\cdot\nabla_P W/\lvert\nabla W\rvert`$ on $`N_t`$. $`B`$ is
the flux of lines through births and $`A`$ through annihilations. At each
point the lines have one direction, so the unsigned density of lines is
$`\lvert W\rvert`$ and no positon and negaton ever share a point: the line
picture is minimal at every instant, and its net creation equals the growth
of $`M`$, the equality case of Proposition V2.*

*Proof.* Differentiate under the integral over $`\{W < 0\}`$ (Reynolds); the
moving boundary contributes nothing because $`W = 0`$ on it. Then
$`\int_{W < 0}\partial_t W = -\int_{W < 0}\nabla\cdot J = -\oint J\cdot n_{\rm in}`$,
with $`n_{\rm in} = -n`$. The sign of $`J\cdot n`$ is that of FL7(c). The flux
of $`\Omega_W`$ through a piece of the hypersurface $`N`$ is
$`(J\cdot n)\,d\sigma\,dt`$, which is why $`B`$ counts lines. $`\square`$

---

## 4. Identity rules

A signed ensemble of worlds, each a curve $`\gamma_w`$ in $`E`$ with a sign
$`\varepsilon_w`$, defines a signed current $`C = \sum_w\varepsilon_w[\gamma_w]`$,
where $`[\gamma]`$ is the oriented curve regarded as the functional that
integrates 1-forms along it (de Rham 1955); the line field of $`\Omega_W`$,
weighted by its flux, is the smooth counterpart. Two worlds of
opposite sign on the same curve cancel: an aligned pair, which in WPMW is one
positon and one negaton co-located with the same momentum, is the zero
current. A realisation of $`W`$ is a current whose slice at each $`t`$ is
$`W\mu`$ (in expectation, for a stochastic one) and which is closed.

**Definition FL9 (identity rule).** *An identity rule is a way of writing a
realisation $`C`$ as a sum of oriented curves with signs, together with a
completion by $`W`$-null currents (pairs of opposite sign on a common curve).
Three rules:*

*(L) line identity: the worlds are the maximal integral curves of
$`\ker\Omega_W`$, oriented by $`X_W`$, each with weight $`+1`$; a world's sign
at time $`t`$ is the sign of $`dt(X_W) = W`$ where it crosses the slice.*

*(T) time-monotone segments: cut each line of (L) at its extrema in $`t`$;
each piece has a constant sign, pieces are born in pairs at minima and
destroyed in pairs at maxima.*

*(P) persistent identity: the pieces of (T), completed so that every birth
is the ionisation of an aligned pair that existed before it and every
annihilation forms an aligned pair that persists after it. The worlds and
their signs are conserved, as WC6(a) states.*

**Proposition FL10.** *(a) The three rules give the same current, hence the
same $`W`$ and every observable; they differ by $`W`$-null completions and by
where curves are joined.*

*(b) In (L) a positon–negaton creation is one world turning in time; its sign
is not a property of the world but of the direction in which it crosses the
current slice. In (P) the same fold is two worlds, and the U is the visible
half of a closed figure whose other half is the dark pair: before the
ionisation the pair's two curves coincide and cancel, after it they separate.
**Persistent identity is the statement that every fold is closed through the
sea.***

*(c) WPMW's realisation under WC6 is a stochastic current whose folds sit at
the parents: an emission at a parent in $`(X, P')`$ opens a fold from
$`P' - \xi_q`$ to $`P' + \xi_q`$ at the parent's position, and an absorption
closes one. Its mean is a closed current with slice $`W\mu`$ and position
current $`(P/m)W`$ (postulate (S)); drawing each jump as a straight segment,
its mean is $`\Omega_W`$ for the generator WPMW realises, the reach-regulated
one (FL5(d)). Folds from parents of both signs cancel in the mean except on
the nodal set.*

*(d) (L) is minimal (FL8) and deterministic, and its births happen only on
$`N`$; but $`J^Q_P`$ is a functional of $`W`$ (through $`\tilde\rho`$ along
whole chords), so the lines cannot be drawn without the state. (P) is
stochastic and not minimal (unpaired-world inflation, step 24), and its
events happen wherever $`\Theta W \ne 0`$; but its rates are read from
$`V`$ at a parent, chord by chord, and its signs are conserved.*

*Proof.* (a) holds by construction. (b) A world of sign $`-1`$
running forward in time and a world of sign $`+1`$ running backward are the
same current. (c) is WC6(c) read as currents, with FL5(c), (d) for the mean.
(d) collects FL5, FL7, FL8 and V2. $`\square`$

So the line picture and persistent identity are not rival dynamics but two
ways of naming the parts of one current. What persistent identity adds is the
sea: a place where each U-turn is closed, so that no world ever has to change
its sign or its direction in time. What it costs is that births are no longer
confined to the nodes; most of them are cancelled again, in the mean, by
births of the other orientation nearby. §5 measures how many.

| | (L) lines | (T) segments | (P) persistent (WC6) |
|---|---|---|---|
| a world is | a maximal line of $`\ker\Omega_W`$ | a time-monotone piece | an index, conserved |
| its sign | $`\mathrm{sign}\,W`$ where it is, may change | constant | constant |
| creation | a fold, one world turning | two worlds from nothing | ionisation of an aligned pair |
| where | on $`N`$ only | on $`N`$ only | at every parent, $`\pm\xi_q`$ |
| needs | the state $`W`$ | the state $`W`$ | $`V`$ at the parent, and a sea |
| unsigned count | $`\lvert W\rvert`$, minimal | the same | $`\ge \lvert W\rvert`$ (inflation) |
| deterministic | yes | yes | no |

### 4.1 The same objects in the other readings

| this note | David's slides | the compensated ladder (steps 14–26) |
|---|---|---|
| a line of $`\ker\Omega_W`$ | one particle, forward or reversed in time | a positon and, after a fold, a negaton: two worlds |
| sign of a world: $`\mathrm{sign}\,dt(X_W) = \mathrm{sign}\,W`$ | forward (positon, red) or reversed (negaton, green) | a fixed label $`\pm1`$ (WC6(a)) |
| fold, $`t`$ minimum: birth | (2), (4): a reversed-time particle flipped forward | emission: ionisation of an aligned pair at a parent |
| fold, $`t`$ maximum: annihilation | (2), (4) read the other way in time | absorption: recombination into an aligned pair |
| the fold's vertex, a point of $`N`$ with $`W = 0`$ | the forward-time particle met | the parent world, which does not kink |
| opening of a fold, $`\pm\sqrt{t - t_*}`$ in momentum | the reflected momentum, $`\pm\delta p`$ | $`\pm\xi_q`$, finite at once |
| a $`W`$-null doubled line | bound negaton–positon pairs, (5) | an aligned (sea) pair |
| the chord-mean current $`J^Q_P`$ | rates set by the external potential | the compensated kernel $`\Theta`$ (FL5(d)) |
| P1's clock, $`\int\theta/\hbar`$ along the line | — | P1's clock along a world (FL2) |

The one row without a match in the slides is the vertex. In readings (2) and
(4) a reversed-time particle turns at an encounter with another particle, so
the turn has a mediator, as an event in the ladder has a parent. In this note
the turn happens on the nodal set, where there is no density at all; the
chord-mean current at that point is a reading of whole chords centred there
(FL5), and that reading plays the mediator's part. Whether the two can be
reconciled, a line that turns only where a world of the other direction
passes, is part of FL-SP2.

---

## 5. Results

The runs integrate the Schrödinger equation by the split-step Fourier method
(second order in $`\Delta t`$; $`\hbar = m = 1`$, $`\Delta t = 0.005`$) and evaluate $`W`$ and $`J^Q_P`$ from the wave function
by FL5 at each frame ($`\Delta t = 0.05`$). The chord grid is padded to four
times the box, so $`W`$ is sampled at $`\Delta p = \pi\hbar/8x_{\max}`$, fine
enough to resolve the fringes between parts of the packet at opposite ends of
the box; absorbing edges 4 wide remove what leaves the well.
$`B`$ and $`A`$ are line integrals along the contours $`W = 0`$.
$`\Gamma`$ is WPMW's gross event rate, $`\int\lvert W\rvert\sum_q\lvert K_q(x)\rvert`$,
with step 16's raised-cosine horizon at reach $`y_h`$ and the compensated kernel
built as in the specification (window first, then the discrete first moment
removed); its channel table is within 1 per cent of converged.

| case | $`t`$ | $`\Delta M`$ | $`\int B`$ | $`\int A`$ | $`\int(B - A)`$ | check | $`\int\Gamma`$ at $`\pi`$, $`2\pi`$, $`4\pi`$ |
|---|---|---|---|---|---|---|---|
| harmonic cat, $`x_0 = 3`$ | 12 | $`1\times10^{-4}`$ | $`< 10^{-9}`$ | $`< 10^{-9}`$ | 0 | — | 0, 0, 0 |
| Pöschl–Teller well packet (step 24) | 12 | 0.572 | 2.487 | 1.887 | 0.600 | 0.041 | 14.1, 62.3, 179.4 |
| the same | 24 | 0.417 | 5.25 | 4.66 | 0.592 | — | 28.7, 125.8, 363.3 |
| Eckart summit packet (step 16) | 8 | 0.226 | 0.396 | 0.174 | 0.223 | 0.028 | 2.71, 8.79, 20.1 |

*Check* is the root-mean-square of $`dM/dt - (B - A)`$ divided by that of
$`B - A`$, over the times before much of the packet reaches the absorbing
edges. In the well after $`t = 12`$
the edges remove part of the unbound tail and with it the fringes it made
with the bound part, which is why $`\Delta M`$ falls below $`\int(B - A)`$ by
$`t = 24`$. The harmonic cat's $`\Delta M`$ is the grid's error in $`M`$; its
$`B`$ and $`A`$ are zero to round-off, as FL7(e) requires.

Three things follow.

- **The line rule is far from quiet.** In the well, births by $`t = 12`$ are
  4.3 times the growth of $`M`$: the lines turn back and forth through the
  fringes, and most births are undone by annihilations. On the Eckart summit
  the factor is 1.75.
- **WPMW's events are many times the births.** By $`t = 24`$ in the well,
  5.5, 24 and 69 times at reach $`\pi`$, $`2\pi`$, $`4\pi`$; on the summit 6.8,
  22 and 51 times. The line rule's births are fixed by the state, while
  WPMW's grow with the reach (Theorem G5's census). That growth is the cost of
  persistent identity with state-independent rates: folds everywhere,
  cancelling in the mean.
- **The traced lines confirm FL7.** Three lines through births at
  $`t = 3, 6, 9`$ in the well turn 30 times by $`t = 12`$; every turn lies on
  $`N`$ (at most $`8.5\times10^{-3}`$ of the largest $`\lvert W\rvert`$, the
  interpolation's tolerance), and at all 30 the sign of
  $`J^Q_P\,\partial_P W`$ is the one FL7(c) predicts. The line through the
  birth at $`t = 3`$ reaches back to $`t = 0`$: it begins in the initial,
  everywhere positive packet, and by $`t = 12`$ has been a positon and a
  negaton eight times each.

**How the lines make $`W`$.** The density at time $`t`$ is read off the lines
by counting where they cross the slice $`t =`$ const: on the slice
$`\Omega_W = W\mu`$, and since $`\Omega_W`$ is closed a thin tube of lines carries
the same flux all along its length. If each line carries flux $`\delta`$,

```math
W(t, x, p) \approx \frac{\delta}{\Delta x\,\Delta p}\,(N_+ - N_-) ,
```

where $`N_+`$ and $`N_-`$ count the crossings inside a cell of size
$`\Delta x\,\Delta p`$ around $`(x, p)`$: forward crossings, where
$`dt/ds > 0`$, and backward ones. The count is local. Inside $`0 \le t \le T`$ a line does one of
three things, since lines do not end where $`X_W \ne 0`$: it enters at
$`t = 0`$ where $`W(0) > 0`$; it enters at $`t = T`$ where $`W(T) < 0`$, running
backward (reading (4) of the slides: a negaton from the future); or it closes
on itself between a birth and a later annihilation. A line of the first kind
crosses every slice once more forward than backward, net $`+1`$, so these lines
carry the normalisation, $`1/\delta`$ of them. Lines of the other two kinds
have net $`0`$ on every slice: they carry no probability, only move it,
putting $`+\delta`$ in one place and $`-\delta`$ in another, and the negative
mass $`M`$ lives in them.

Figure 3 (§7) shows this on the well run. The line of figure 2b is
born at $`t = 4.91`$, has 3 births and 2 annihilations, and leaves through
$`t = 12`$ at both ends; its signed count is 0 on the slices
$`t = 3, 6, 9, 11.5`$. Seven lines started in the initial packet (its centre
and points one width out) have signed count $`+1`$ on every slice; five never
turn and two make one small U each. Their nine crossings of $`t = 9`$:

| # | line | $`x`$ | $`p`$ | crossing | $`W`$ there |
|---|---|---|---|---|---|
| 1 | from $`t = 0`$ | +2.47 | +1.23 | forward (+) | +0.034 |
| 2 | from $`t = 0`$ | −1.25 | +0.68 | forward (+) | +0.144 |
| 3 | fig. 2b | +1.74 | −0.28 | forward (+) | +0.107 |
| 4 | from $`t = 0`$ | +2.37 | −0.31 | forward (+) | +0.133 |
| 5 | fig. 2b | +0.40 | −0.50 | backward (−) | −0.181 |
| 6 | from $`t = 0`$ | −1.04 | −0.52 | forward (+) | +0.160 |
| 7 | from $`t = 0`$ | +1.47 | −1.09 | forward (+) | +0.145 |
| 8 | from $`t = 0`$ | +1.89 | −1.37 | forward (+) | +0.072 |
| 9 | from $`t = 0`$ | −0.51 | −1.83 | forward (+) | +0.077 |

Crossings 3 and 5 belong to the line of figure 2b. In $`(t, p)`$ they are 0.2
apart; in phase space they are 1.35 apart in $`x`$, one running forward in a
positive region and the other backward in the deepest part of the negative
lobe: a dipole. At every crossing the sign of the crossing is the sign of
$`W`$, as FL4(c) requires. Eight lines show the bookkeeping, not $`W`$: the seeds
are chosen by hand rather than with density $`\lvert W(0)\rvert/\delta`$, and
the negative lobe would need many lines like that of figure 2b and many loops,
seeded at births.

The same picture can be run forward in time without knowing the future: start
signed points from $`W(0)`$, move each, of either sign, with
$`dx/dt = J/W`$ (equivalently, in the line's own parameter, which stays finite
at a fold), create a $`\pm`$ pair on the nodal set at the birth rate of FL8,
and remove a pair when its two members meet at an annihilation. The lines from
the future are then the negaton halves of later births. Moving the points
needs $`J/W`$ and placing the births needs the nodal set, both functionals of
$`W`$ (FL10(d)), so this represents $`W`$ exactly but cannot produce it without
the state; estimating $`W`$ and $`J^Q`$ from the ensemble itself, as Donoso and
Martens (2001) do for their trajectories, would be needed to make it a solver,
and is hardest near the nodes. For the decomposition of a closed current into
curves in general, see Smirnov (1993).

---

## 6. Relation to the literature

**Wigner flow.** Writing the Wigner equation as a continuity equation goes
back to Wigner (1932); the current as a flow field was studied by Donoso and
Martens (2001), who propagated an ensemble along $`J/W`$, and by Steuernagel,
Kakofengitis and Ritter (2013), who drew its stagnation points and winding
numbers in the $`(q, p)`$ plane. Oliva, Kakofengitis and Steuernagel (2018)
proved that anharmonic systems have no phase-space trajectories: the velocity
$`J/W`$ is singular where coherences make $`W`$ vanish. FL7 locates that
singularity: it is a fold of a regular line field on $`E`$, a line tangent to
the time slice, so trajectories fail as graphs over $`t`$ and exist as
unparametrised curves of $`\Omega_W`$. I have not found the extended-phase-space
reading in those papers, which work in one slice at a time.

**Lines that turn in time.** For a conserved current on spacetime, the
current lines of a signed density reverse in time where it changes sign; this
is Stueckelberg's (1941) and Feynman's (1949) reading of pair creation. Rule
(L) is that reading applied to $`W`$ on extended phase space, and it is the
reading of interpretations (2) and (4) in David Cyganski's slides. The
compensated ladder has not used it: there negatons are worlds of sign $`-1`$,
not positons running backward, and the October 2026 correction of the sea
against Colin and Struyve's Dirac sea still stands for that ladder. FL10 shows
why the readings never disagree about an observable. The slides end by
pointing to Drummond and Reid's objective quantum field theory, which solves
coupled forward- and backward-time stochastic equations for fields with a
probability given by the Q-function (Drummond and Reid 2020, 2021); a
comparison of its trajectories with the lines of $`\Omega_W`$ is left for
this branch.

**Cartan's form.** FL1 is the weighted form of Cartan's integral invariant
(Cartan 1922; Arnold 1989, §44); the conventions follow the Oziewicz project's
CM tutorial, and the computations in Part A use the representation of forms
described in its
[`cartan_calculus_in_sympy.md`](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_calculus_in_sympy.md).
That project treats a body as a vector field with a clock; here the clock's
value on the line direction, $`dt(X_W) = W`$, is the density, and its sign is
the sign of the world.

---

## 7. Figures

![Nodal fluxes and event rates](https://raw.githubusercontent.com/billpage/wpmw/output/figures/flux_lines_rates.png)

**Figure 1.** *Top: births $`B`$, annihilations $`A`$, their difference and $`dM/dt`$ for
the well packet and the Eckart summit packet. Bottom: cumulative births of
the line rule, WPMW's cumulative events at three reaches, and the negative
mass $`M`$.*

![A field line of the flux form](https://raw.githubusercontent.com/billpage/wpmw/output/figures/flux_lines_portrait.png)

**Figure 2.** *(a) Left: $`W`$ in the well at $`t = 6`$, with $`W = 0`$ in black and the birth
point of the traced line. (b) Right: that line in $`(t, p)`$; red where it runs
forward in time ($`W > 0`$), blue where it runs backward, births and
annihilations marked.*

![Lines crossing one slice](https://raw.githubusercontent.com/billpage/wpmw/output/figures/flux_lines_slice.png)

**Figure 3.** *(a) Left: the line of figure 2b (thick) and seven lines from the initial packet in
$`(t, p)`$, with the slice $`t = 9`$ dashed and its nine crossings numbered from
the top in $`p`$. (b) Right: $`W`$ at $`t = 9`$ with the same numbered crossings;
circles forward, squares backward, the line of figure 2b outlined (§5).*

---

## 8. Numerical verification

`WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_flux_lines.py`
(about five minutes; `--parts A` runs the exact checks alone in about 15 s; Part D's output is in §11).
Captured:

```text
========================================================================
Part A: coordinate-free statements, exact (SymPy)
========================================================================
  n = 1: d(i_X vol) - div_E(X) vol = 0
  n = 1: i_X Omega = 0   (X spans the kernel)
  n = 1: i_(X_H) vol - (-d theta)^n/n! = 0
  n = 1: d(W (-d theta)^n/n!) - X_H(W) vol = 0
  n = 1: theta(X_W) - W L = 0
  n = 2: d(i_X vol) - div_E(X) vol = 0
  n = 2: i_X Omega = 0   (X spans the kernel)
  n = 2: i_(X_H) vol - (-d theta)^n/n! = 0
  n = 2: d(W (-d theta)^n/n!) - X_H(W) vol = 0
  n = 2: theta(X_W) - W L = 0
  chord-mean current - Moyal-series current (degree-11 V): 0
  odd powers of Y in the chord mean: [0, 0, 0, 0, 0]
  FT[Y^2 rho~] + (hbar^2/4) d_P^2 FT[rho~] = 0
  -d_P J_P - [-(i/hbar)(V(x+Y)-V(x-Y))] = 0
  n = 2, quartic V: segment current - chord-mean current = [0, 0]
  fold: t(s) - t* = J0*alpha*s**2/2 + O(s^3)  (a minimum, i.e. a birth, iff alpha J0 > 0)

========================================================================
Part B: negative mass, nodal fluxes and WPMW's event rate (exact runs)
========================================================================

  harmonic cat  (grid 256 x 1024, dx = 0.1250, dp = 0.0245; 27.0 s)
    norm at t = 12: 1.0000 (no absorbing edge)
    negative mass M: t=0 0.3116, max 0.3118, t=12 0.3117
    integrated births B 0.0000, annihilations A 0.0000, B - A -0.0000 vs M(T) - M(0) +0.0000
    max B, max A: 3.7e-11, 3.8e-11  (no folds)
    WPMW events, reach 1 pi:      0.000
    WPMW events, reach 2 pi:      0.000
    WPMW events, reach 4 pi:      0.000
  csv: flux_lines_harmonic.csv

  PT well packet  (grid 512 x 2048, dx = 0.1250, dp = 0.0123; 152.3 s)
    norm at t = 24: 0.9834
    negative mass M: t=0 0.0000, max 0.7549, t=24 0.4173
    integrated births B 5.2516, annihilations A 4.6592, B - A +0.5923 vs M(T) - M(0) +0.4173
    rms |dM/dt - (B - A)| / rms (B - A), t < 12: 0.041
    WPMW events, reach 1 pi:     28.678   (x5.46 the births of the line rule)
    WPMW events, reach 2 pi:    125.757   (x23.9 the births of the line rule)
    WPMW events, reach 4 pi:    363.332   (x69.2 the births of the line rule)
  csv: flux_lines_pt.csv

  Eckart summit packet  (grid 512 x 2048, dx = 0.1250, dp = 0.0123; 48.7 s)
    norm at t = 8: 0.9998
    negative mass M: t=0 0.0000, max 0.2260, t=8 0.2260
    integrated births B 0.3961, annihilations A 0.1737, B - A +0.2225 vs M(T) - M(0) +0.2260
    rms |dM/dt - (B - A)| / rms (B - A), t < 8: 0.028
    WPMW events, reach 1 pi:      2.711   (x6.84 the births of the line rule)
    WPMW events, reach 2 pi:      8.791   (x22.2 the births of the line rule)
    WPMW events, reach 4 pi:     20.138   (x50.8 the births of the line rule)
  csv: flux_lines_eckart.csv
  figure: flux_lines_rates.png

========================================================================
Part C: field lines of Omega through birth points (PT well)
========================================================================
  seed t=3.00 x=+0.875 p=-0.065: t from 0.00 to 11.99; 8 births (t minima), 8 annihilations (t maxima); max |W|/max|W| at turns 8.5e-03
  seed t=6.00 x=-1.625 p=+0.752: t from 4.91 to 12.00; 3 births (t minima), 2 annihilations (t maxima); max |W|/max|W| at turns 5.1e-03
  seed t=9.00 x=+0.500 p=+0.768: t from 8.14 to 12.00; 5 births (t minima), 4 annihilations (t maxima); max |W|/max|W| at turns 4.6e-03
  turns where sign(J_p d_pW) matches birth/annihilation: 30 of 30
  figure: flux_lines_portrait.png
  signed crossings of the slices t = 3, 6, 9, 11.5 by each line:
    the line of fig. 2b      t in [ 4.91, 12.00], births 3, annihilations 2, net [0, 0, 0, 0]
    from t = 0, line 0.0     t in [ 0.00, 12.00], births 0, annihilations 0, net [1, 1, 1, 1]
    from t = 0, line 0.1     t in [ 0.00, 12.00], births 0, annihilations 0, net [1, 1, 1, 1]
    from t = 0, line 0.2     t in [ 0.00, 12.00], births 0, annihilations 0, net [1, 1, 1, 1]
    from t = 0, line 0.3     t in [ 0.00, 12.00], births 0, annihilations 0, net [1, 1, 1, 1]
    from t = 0, line 0.4     t in [ 0.00, 12.00], births 0, annihilations 0, net [1, 1, 1, 1]
    from t = 0, line 0.5     t in [ 0.00, 12.00], births 1, annihilations 1, net [1, 1, 1, 1]
    from t = 0, line 0.6     t in [ 0.00, 12.00], births 1, annihilations 1, net [1, 1, 1, 1]
  crossings of the slice t = 9, numbered from the top in p:
    1: line 0.6  x = +2.466, p = +1.227, forward (+), W there = +0.0335
    2: line 0.1  x = -1.247, p = +0.676, forward (+), W there = +0.1441
    3: line 2b   x = +1.744, p = -0.278, forward (+), W there = +0.1068
    4: line 0.2  x = +2.367, p = -0.310, forward (+), W there = +0.1332
    5: line 2b   x = +0.397, p = -0.500, backward (-), W there = -0.1807
    6: line 0.5  x = -1.039, p = -0.515, forward (+), W there = +0.1601
    7: line 0.3  x = +1.470, p = -1.092, forward (+), W there = +0.1448
    8: line 0.4  x = +1.893, p = -1.370, forward (+), W there = +0.0717
    9: line 0.0  x = -0.512, p = -1.833, forward (+), W there = +0.0768
  figure: flux_lines_slice.png
```

---

## 9. Open items

- **FL-SP1.** In more than one dimension, is the chord-mean current the only
  one that is realised by events (FL5(d)) and covariant under rotations, or
  does a natural condition single it out without reference to events? The
  answer decides whether rule (L) is canonical for two or more particles.
  **Answered** in §11: rotation covariance does not (Proposition FL11); the
  symmetry of the multiplier's derivative does (Theorem FL12, proved in
  Lean). What remains is physical: why the current should be a gradient in
  the chord, beyond its being the current of straight segments.
- **FL-SP2.** Can WPMW's events be realised so that their folds concentrate
  on the nodes, for instance absorption choosing partners along the lines of
  $`\Omega_W`$ of the realised ensemble? That would be population control by
  the line rule's minimality (compare PC-SP4). The other side of the same
  question is the vertex of §4.1: whether a line can be made to turn only
  where a world of the other direction passes, as in readings (2) and (4) of
  David Cyganski's slides. **The first question is answered** in step 30
  ([`interacting_lines.md`](interacting_lines.md)), numerically: when the worlds push
  each other from cell to cell in momentum, pairs are born on the nodes. What turns a
  line there is every world at the same position whose chord covers the point
  (Proposition IL1), whichever way it runs.
- **FL-SP3.** $`\Omega_W`$ is closed, so locally $`\Omega_W = d\alpha`$ with
  $`\alpha`$ linear in $`W`$. Is $`\alpha`$ related to the bilinear action that
  CA-SP2 asks for?
  **Answered for one degree of freedom** in §12: $`\alpha_W = G\,dt - F\,dx`$
  (Proposition FL13), whose vortex lines are the lines of $`\Omega_W`$ and the
  extremals of $`\int\alpha_W`$ (Proposition FL14). It is an action for the
  lines of a given state, not for the state, so CA-SP2 stays open. For
  $`n \ge 2`$, $`\Omega_W`$ is a $`2n`$-form and has no 1-form primitive.
- **FL-SP4.** Two particles: in $`E = \mathbb R^{4+1}`$, does the fold flux in
  the relative coordinates account for Proposition V5 (the sea's cost of
  entanglement is the negativity of the relative motion)?

---

## 10. Sources

- Arnold, V. I. — *Mathematical Methods of Classical Mechanics*, 2nd ed.,
  Springer (1989), §44.
- Cartan, É. — *Leçons sur les invariants intégraux*, Hermann (1922).
- de Rham, G. — *Variétés différentiables*, Hermann (1955).
- Donoso, A.; Martens, C. C. — "Quantum tunneling using entangled classical
  trajectories." *Phys. Rev. Lett.* **87**, 223202 (2001).
- Drummond, P. D.; Reid, M. D. — "Retrocausal model of reality for quantum
  fields." *Phys. Rev. Research* **2**, 033266 (2020).
  https://doi.org/10.1103/PhysRevResearch.2.033266
- Drummond, P. D.; Reid, M. D. — "Objective quantum fields, retrocausality and
  ontology." *Entropy* **23**, 749 (2021). https://arxiv.org/abs/2108.11524
- Feynman, R. P. — "The theory of positrons." *Phys. Rev.* **76**, 749 (1949).
- Oliva, M.; Kakofengitis, D.; Steuernagel, O. — "Anharmonic quantum
  mechanical systems do not feature phase space trajectories." *Physica A*
  **502**, 201–210 (2018). https://doi.org/10.1016/j.physa.2017.10.047
- Steuernagel, O.; Kakofengitis, D.; Ritter, G. — "Wigner flow reveals
  topological order in quantum phase space dynamics." *Phys. Rev. Lett.*
  **110**, 030401 (2013). https://arxiv.org/abs/1208.2970
- Smirnov, S. K. — "Decomposition of solenoidal vector charges into elementary
  solenoids, and the structure of normal one-dimensional flows." *Algebra i
  Analiz* **5**(4), 206–238 (1993); English translation in *St. Petersburg
  Math. J.* **5**(4), 841–867 (1994). https://www.mathnet.ru/eng/aa405
- Stueckelberg, E. C. G. — "Remarque à propos de la création de paires de
  particules en théorie de relativité." *Helv. Phys. Acta* **14**, 588 (1941).
- Wigner, E. — "On the quantum correction for thermodynamic equilibrium."
  *Phys. Rev.* **40**, 749 (1932).
- Cyganski, D. — *Wigner Particle Interactions* (Sozi slides, project files;
  not in this repository).
- Oziewicz project: [`supplement/cartan_mechanics.md`](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_mechanics.md)
  (CM), [`supplement/cartan_calculus_in_sympy.md`](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_calculus_in_sympy.md).
- This ladder: step 4 (P1, Lemma 0, Lemma 1), step 17 (G2, G5), step 22 (L7,
  L8), step 24 (V1, V2, V5), step 25 (WC6), supplement `chord_action.md`
  (CA1 to CA3).

---

## 11. Addendum: what fixes the current in more than one dimension (FL-SP1)

**The question.** In chord variables a momentum current that is linear in the
state, local in the midpoint and unchanged by shifts of momentum (Galilean
covariance) acts on $`\tilde\rho(X, Y)`$ by multiplication: its multiplier
$`m(X, Y)`$ is a covector at each half-chord $`Y`$, and
$`J_P = (\pi\hbar)^{-n}\int dY\,m\,\tilde\rho\,e^{-2iP\cdot Y/\hbar}`$. Since
$`\partial_P`$ acts as $`-2iY/\hbar`$, the continuity equation fixes only the
radial component,

```math
m(X, Y)\cdot Y = -\tfrac12\bigl[V(X + Y) - V(X - Y)\bigr] ,
```

and any $`m + t`$ with $`t(Y)\cdot Y = 0`$ also satisfies it. In one dimension
$`t = 0`$ and nothing is left to choose (FL5(c)). In more than one, the choice
of $`t`$ moves the field lines of $`\Omega_W`$ and with them the folds, so rule
(L) is only canonical if something fixes $`t`$.

**Candidates.** With $`T = V'''(X)`$ the third-derivative tensor at the midpoint:

| candidate | multiplier $`m(X, Y)`$ |
|---|---|
| chord mean (FL5) | $`-\tfrac12\int_{-1}^{1}\nabla V(X + sY)\,ds`$ |
| straight segments (FL5(d)) | $`-\nabla V(X) - \tfrac14\int_{-1}^{1}\nabla_Y R(X, sY)\,ds`$ |
| radial | $`-\tfrac12[V(X + Y) - V(X - Y)]\,Y/\lvert Y\rvert^2`$ |
| endpoint average | $`-\tfrac12[\nabla V(X + Y) + \nabla V(X - Y)]`$ |
| tangential addition | chord mean $`+\,\lvert Y\rvert^2 T(\cdot, Y, Y) - T(Y, Y, Y)\,Y`$ |

The radial multiplier is parallel to $`Y`$, so its current has no curl in
momentum. By Helmholtz's decomposition it is the current of least
$`\int\lvert J_P\rvert^2 dP`$ for the given divergence. The tangential addition
is built from the potential's derivatives at the midpoint alone, is even in
$`Y`$, vanishes at $`Y = 0`$ and is covariant under rotations and reflections.

**Proposition FL11 (the candidates).** *For a generic polynomial potential of
degree 3 to 5, in two and three dimensions:*

| | continuity | smooth, $`m(X, 0) = -\nabla V(X)`$ | symmetric $`\partial_Y m`$ | no curl in momentum | rotation covariant |
|---|---|---|---|---|---|
| chord mean | yes | yes | yes | no | yes |
| straight segments | yes, and equal to the chord mean | | | | |
| radial | yes | **no** | no | yes | yes |
| endpoint average | **no** | yes | yes | no | yes |
| tangential addition | yes | yes | **no** | no | yes |

*(a) The radial (smallest) current is not smooth at $`Y = 0`$: along a
direction $`\hat Y`$ its limit is $`-\hat Y\,(\hat Y\cdot\nabla V(X))`$, which
depends on the direction, so its classical part is not
the force current $`-\nabla V\,W`$ and it would bend even the classical flow
lines. Postulate (S) excludes it. (b) Continuity, smoothness, evenness and
rotation covariance together leave the chord mean undetermined: the tangential
addition satisfies all four. (c) In a polynomial ansatz of degree below that of
$`V`$, continuity alone leaves 3, 6 and 10 free parameters at degrees 3, 4 and 5
(2, 2 and 6 if the multiplier must be even); continuity with a symmetric
derivative leaves none, and the one solution is the chord mean.*

*Checked:* SymPy (demo Part D, two dimensions, degrees 3 to 5) and Sage
(`src/flux_lines_candidates.sage`, two and three dimensions, degrees 3 to 5,
rotation covariance in two: 58 checks, no failures; Sage 10.10, run on
8 December 2026).

**Theorem FL12 (the chord mean is the gradient solution).** *Let $`E`$ be a
finite-dimensional real normed space (configuration space), $`V`$ twice
continuously differentiable on it and $`X \in E`$. If a multiplier
$`m : E \to E^*`$ is differentiable, has a symmetric derivative,
$`\partial_Y m(Y)[Z](W) = \partial_Y m(Y)[W](Z)`$ for all $`Y, Z, W`$, and
satisfies the continuity equation $`m(Y)(Y) = -\tfrac12[V(X + Y) - V(X - Y)]`$,
then $`m`$ is the chord-mean multiplier.*

*Proof.* (i) The chord mean satisfies continuity: along the chord
$`\frac{d}{ds}V(X + sY) = \nabla V(X + sY)\cdot Y`$, integrated from $`-1`$ to
$`1`$. (ii) It is differentiable with
$`\partial_Y m_{\rm cm}(Y)[Z] = -\tfrac12\int_{-1}^{1}s\,V''(X + sY)[Z]\,ds`$
(differentiation under the integral, dominated on a compact neighbourhood),
which is symmetric because $`V''`$ is. (iii) If $`n`$ is differentiable with a
symmetric derivative and $`n(Y)(Y) = 0`$ for every $`Y`$, differentiating gives
$`n(Y)(Z) + \partial n(Y)[Z](Y) = 0`$, and by symmetry
$`n(Y) = -\partial n(Y)[Y]`$; then $`t \mapsto t\,n(tY)`$ has derivative
$`n(tY) + t\,\partial n(tY)[Y] = 0`$, so $`n(Y) = 1\cdot n(Y) = 0\cdot n(0) = 0`$.
Apply (iii) to $`n = m - m_{\rm cm}`$. $`\square`$

On $`E`$, which is star-shaped, a symmetric derivative means that $`m`$ is a
gradient in the chord, and for the chord mean the potential is

```math
\Phi(X, Y) = -\frac12\int_{-1}^{1}\frac{V(X + sY) - V(X)}{s}\,ds ,
\qquad m_{\rm cm} = \nabla_Y\Phi ,
```

so the quantum current, like the classical force, is derived from one scalar.
The Lean proof works with the symmetry directly and does not need this
potential.

**What Lean proves** (`lean/Wpmw/FluxLines.lean`, Lean 4.36.0 with Mathlib
v4.36.0; `lean_build` of commit `639cda6` on 8 December 2026, log
`20261208-120246-build-wpmw`, status `ok`; `#print axioms` of every theorem
below lists only `propext`, `Classical.choice` and `Quot.sound`, run
`20261208-120302-wpmw-flsp1-axioms`):

| Lean theorem | what it says | where it is used |
|---|---|---|
| `current_unique_1d` | two differentiable functions on $`\mathbb R`$ with the same derivative that both tend to 0 at $`+\infty`$ are equal | FL5(c) |
| `chord_continuity` | for $`V`$ of class $`C^1`$ on any real normed space, $`\int_{-1}^{1}V'(X + sY)(Y)\,ds = V(X + Y) - V(X - Y)`$ | FL5(a), FL12(i) |
| `hasFDerivAt_residual` | the derivative in $`Y`$ of $`R(X, Y)`$ is $`V'(X + Y) + V'(X - Y) - 2V'(X)`$ | FL5(d) |
| `segment_eq_chordMean` | $`-\tfrac14\int_{-1}^{1}[V'(X + sY) + V'(X - sY) - 2V'(X)]\,ds = -\tfrac12\int_{-1}^{1}[V'(X + sY) - V'(X)]\,ds`$, any dimension, $`V \in C^1`$ | FL5(d) |
| `multiplier_unique` | two differentiable multipliers with symmetric derivatives and the same radial component are equal | FL12(iii) |
| `chordMean_radial`, `hasFDerivAt_chordMean`, `chordMean_symm` | the chord mean satisfies continuity, is differentiable, and has a symmetric derivative ($`E`$ finite-dimensional, $`V \in C^2`$) | FL12(i), (ii) |
| `chordMean_unique` | Theorem FL12 | FL12 |

A Lean statement is only as good as its formalisation. Here the multiplier is
a function $`E \to (E \to_L \mathbb R)`$, so "a covector at each half-chord";
continuity is stated in chord variables, where $`\nabla_P\cdot`$ has become
$`-2iY\cdot/\hbar`$. Two steps are not formalised: the Fourier dictionary itself
(that multiplication by $`Y`$ in $`\tilde\rho`$ is $`(i\hbar/2)\partial_P`$ on
$`W`$), and the transform of the event kernel from CA3,
$`\int dQ\,\Theta\,Q\,e^{-2iQ\cdot Z/\hbar} = -\tfrac12\nabla R(X, Z)`$, that carries
FL5(d) from momentum to chord variables. Both are standard; the Lean results
start where they end. One-dimensional uniqueness is proved in momentum
variables, with "vanishing at large momentum" as decay at $`+\infty`$.

**Consequences.**

- For any number of particles, rule (L) is canonical once two requirements are
  made: postulate (S), so that positions stream classically and the current's
  classical part is the force current; and that the momentum current be a
  gradient in the chord. The second is equivalent, by FL12 and FL5(d), to
  realising the current by straight momentum segments through the parent.
- The momentum-curl-free current, the natural choice in fluid mechanics, is
  not available: it is not smooth at zero chord and would change the
  classical flow.
- What FL12 does not say is why the gradient condition is the physical one.
  That is the part of FL-SP1 left open (§9).

**Captured output of Part D** (`--parts D`, about one minute):

```text
========================================================================
Part D: FL-SP1, which conditions single out the chord mean (SymPy)
========================================================================
  generic V of degree 3:
    candidate                 continuity  smooth, m(0) = -grad V               symmetric             P-curl-free            = chord mean
    chord                           True                    True                    True                   False                    True
    segment                         True                    True                    True                   False                    True
    radial                          True                   False                   False                    True                   False
    trapezoid                      False                    True                    True                   False                   False
    tangential                      True                    True                   False                   False                   False
  generic V of degree 4:
    candidate                 continuity  smooth, m(0) = -grad V               symmetric             P-curl-free            = chord mean
    chord                           True                    True                    True                   False                    True
    segment                         True                    True                    True                   False                    True
    radial                          True                   False                   False                    True                   False
    trapezoid                      False                    True                    True                   False                   False
    tangential                      True                    True                   False                   False                   False
  polynomial ansatz m_i = sum a Y^alpha, |alpha| < deg (generic V):
    deg 3: continuity             free parameters 3
    deg 3: continuity, even       free parameters 2
    deg 3: continuity, symmetric  free parameters 0
    deg 3: continuity + symmetry solution - chord mean = [0, 0]
    deg 4: continuity             free parameters 6
    deg 4: continuity, even       free parameters 2
    deg 4: continuity, symmetric  free parameters 0
    deg 4: continuity + symmetry solution - chord mean = [0, 0]
    deg 5: continuity             free parameters 10
    deg 5: continuity, even       free parameters 6
    deg 5: continuity, symmetric  free parameters 0
    deg 5: continuity + symmetry solution - chord mean = [0, 0]
```

Sources for this addendum: Helmholtz's decomposition of a vector field into a
gradient and a divergence-free part (H. von Helmholtz, *J. reine angew. Math.*
**55**, 25 (1858)); the Lean and Sage files above.

---

## 12. Second addendum: the lines as vortex lines of a 1-form (FL-SP3, one degree of freedom)

**The question.** $`\Omega_W`$ is closed, so it has primitives, and FL-SP3
asked what they are. In one degree of freedom there is an explicit one,
linear in $`W`$.

**Where it came from.** On 10 December 2026 David Cyganski sent a ChatGPT
session (the attachment "Assess Cartan Model Relevance", not in this
repository). Starting from this note, the session evolved the cumulative
field $`F = \int_{-\infty}^{p}W\,dp'`$ by an equation it called an
autonomous Cartan flux field, and checked it against the Schrödinger
equation for a cosine basin. That equation is the Wigner equation integrated
in momentum, so it is equivalent to the QLE and adds no dynamics. What follows
is this note's reading of it: the field is half of a primitive of
$`\Omega_W`$.

**Notation.** $`n = 1`$, coordinates $`(t, x, p)`$ on $`E`$ ($`x`$ is $`q`$ of
FL0); $`\Omega_W = W\,dx\wedge dp - (p/m)W\,dt\wedge dp + J_P\,dt\wedge dx`$ is
$`i_{X_W}(dt\wedge dx\wedge dp)`$ written out. $`F`$ and $`G`$ are local to this
section. They are not the four-rule functions of step 2.

**Proposition FL13 (a primitive of the flux form, $`n = 1`$).** *Let*

```math
F(t, x, p) = \int_{-\infty}^{p} W\,dp' ,\qquad
G(t, x, p) = \int_{-\infty}^{p} \frac{p'}{m}\,W\,dp' = \frac1m\Bigl(pF - \int_{-\infty}^{p}F\,dp'\Bigr),\qquad
\alpha_W = G\,dt - F\,dx .
```

*Then*

```math
d\alpha_W = W\,dx\wedge dp - \frac{p}{m}W\,dt\wedge dp - (\partial_t F + \partial_x G)\,dt\wedge dx ,
```

*so $`d\alpha_W = \Omega_W`$ if and only if $`\partial_t F + \partial_x G + J_P = 0`$,
which is the Wigner equation integrated in $`p`$ from $`-\infty`$, where
$`J_P`$ vanishes (FL5(c)). Every solution of the Wigner equation therefore has
the primitive $`\alpha_W`$. It is the one with $`\alpha_W(\partial_p) = 0`$ and
$`F, G \to 0`$ as $`p \to -\infty`$; any other is $`\alpha_W + df`$.*

*Proof.* Componentwise:
$`(d\alpha_W)_{xp} = \partial_p F = W`$,
$`(d\alpha_W)_{tp} = -\partial_p G = -(p/m)W`$,
$`(d\alpha_W)_{tx} = -\partial_t F - \partial_x G`$. Differentiating the
last condition in $`p`$ gives back $`\partial_t W + \partial_x(pW/m) + \partial_p J_P = 0`$.
$`\square`$ (Part A1 of `src/demo_vortex_lines.py`, SymPy.)

**Proposition FL14 (vortex lines and an action, $`n = 1`$).** *(a) The lines of
$`\Omega_W`$ are the vortex lines of $`\alpha_W`$, the integral curves of
$`\ker d\alpha_W`$, wherever $`X_W \ne 0`$.*

*(b) They are the curves along which*

```math
S_W[\gamma] = \int_\gamma \alpha_W = \int \bigl(G\,\dot t - F\,\dot x\bigr)\,d\tau
```

*is stationary under variations that fix the ends.*

*(c) $`S_W`$ does not depend on the parametrisation of $`\gamma`$, so its
stationary curves are unparametrised and may turn in $`t`$ freely.*

*(d) $`\alpha_W(X_W) = W(G - pF/m) = -(W/m)\int_{-\infty}^{p}F\,dp'`$, which
vanishes on the nodal set $`N`$. So normalising a line by $`\alpha_W(X) = 1`$
fails on $`N`$, just as $`dt(X) = 1`$ does.*

*Proof.* (a) $`\ker d\alpha_W = \ker\Omega_W = \mathrm{span}\,X_W`$ (FL13,
FL4(b)). (b) For $`\mathcal L = \alpha_i(\gamma)\,\dot\gamma^i`$ the first
variation is $`\delta S = \int d\alpha(\delta\gamma, \dot\gamma)\,d\tau + [\alpha(\delta\gamma)]`$,
and the boundary term vanishes with the ends fixed. The Euler–Lagrange
equations are therefore $`(\partial_i\alpha_j - \partial_j\alpha_i)\dot\gamma^j = 0`$,
that is, $`i_{\dot\gamma}d\alpha = 0`$ (Arnold §44; Part A2). (c)
$`\mathcal L(\gamma, \lambda\dot\gamma) = \lambda\,\mathcal L(\gamma, \dot\gamma)`$.
(d) By FL13 and $`X_W = (W, pW/m, J_P)`$ (Part A3). $`\square`$

**Readings.**

- **Beside FL1.** Classical motions are the vortex lines of
  $`\theta = p\,dx - H\,dt`$ (Arnold §44). The lines of the Wigner flux form
  are the vortex lines of $`\alpha_W = G\,dt - F\,dx`$. In Cartan's sense the
  quantum lines have their own "where" 1-form, but $`\theta`$ is fixed by the
  Hamiltonian, while $`\alpha_W`$ is built from the state.
- **Beside step 28 §8.** There a lapse taken from $`W`$, $`K = W p_t + \Phi`$,
  could not fold. A first-order Lagrangian has no lapse (FL14(c)), and its
  stationary curves fold wherever the lines do. What it does not supply is
  "when" (FL14(d)). Step 28's directed worlds still supply that, with
  $`\sigma`$.
- **Two limits.** With streaming switched off ($`G = 0`$, the Raman–Nath limit of
  step 29), $`\alpha_W = -F\,dx`$, $`d\alpha_W = -dF\wedge dx`$, and the lines are
  the level sets of $`F`$ at fixed $`x`$. That is the toy of step 28 §5 (Part
  A4). One dimension down, the lines of the Schrödinger current
  $`(\lvert\psi\rvert^2, j)`$ on $`(t, x)`$ are the level sets of the
  cumulative of $`\lvert\psi\rvert^2`$, which are Bohm's trajectories.
- **The cosine basin.** For $`V = V_0(1 - \cos kx)`$ the momentum current is
  $`J_P = -\kappa(x)\,[F(p + a) - F(p - a)]`$, with $`\kappa = (V_0/\hbar)\sin kx`$
  and $`a = \hbar k/2`$ (Part A5). This is FL5(d)'s straight segment, written as
  the difference of $`F`$ at its two ends. With it, FL13's condition is a closed
  equation for $`F`$ alone, the form David's session evolved.

**What it does not give.** $`\alpha_W`$ is linear in $`W`$ and built from the
state over the whole interval. So FL14 is a variational principle for the
lines *of a given state*, as Bohm's guidance law is for his trajectories. It
is not an action for the state from which the QLE would follow by variation,
so CA-SP2 stays open. In the terms of step 29 (RL4) it is the "solved
density" answer, not a rule local to worlds.

The construction is also special to $`n = 1`$, where $`\Omega_W`$ is a 2-form.
For $`n \ge 2`$ its primitives are $`(2n - 1)`$-forms. A 1-form whose vortex
lines are the Wigner lines still exists locally (straighten the field), but
nothing makes it linear in $`W`$ or local in the current, as $`\alpha_W`$ is.

FL-SP3 is answered for one degree of freedom (§9).

**Captured output** of `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_vortex_lines.py`
(about 20 s). Part B is numerical. It evolves David Cyganski's cosine basin
($`V_0 = 3`$, $`k = \hbar = m = 1`$, a Gaussian of width $`0.55`$ at
$`x_0 = 1.8`$) on the momentum lattice $`p\in(a/4)\mathbb Z`$, on which its QLE is
exact. B1 builds $`\alpha_W`$ from the run and compares the one component of
$`d\alpha_W - \Omega_W`$ that is not zero by construction. B2 traces the line
through a birth twice, once from $`\Omega_W`$'s field and once from the kernel
of $`d\alpha_W`$:

```text

========================================================================
Part A: the primitive alpha_W = G dt - F dx (SymPy)
========================================================================
  A1 (d alpha - Omega_W) components xp, tp, tx: 0, 0, 0
     QLE residual d_t W + d_x(pW/m) + d_p J_p from the primitive: 0
  A2 Euler-Lagrange of L = a_i(q) qdot^i minus (i_qdot d alpha)_i: [0, 0, 0]
  A3 G = (p F - int_{-inf}^p F)/m has G_p = p F_p/m: 0
     alpha_W(X_W) = W (G - p F/m) = -Derivative(Fh(p), p)*Integral(Fh(u), (u, -oo, p))/m
  A4 G = 0: i_v d alpha = 0 with dx(v) = 0 gives v_p = -v_t*Derivative(F0(t, x, p), t)/Derivative(F0(t, x, p), p) ; then dF(v) = 0
  A5 cosine basin: -d_p J_p with J_p = -kappa[F(p+a) - F(p-a)] = kappa*(-W(-a + p) + W(a + p))

========================================================================
Part B: the cosine basin, the primitive built from a run, and its lines (numerical)
========================================================================
  lattice QLE (exact in p on p in (a/4) Z, spectral in x, RK4 dt = 0.005) to t = 2.300; 81 frames kept; 8.4 s
  B1 (d alpha_W)_tx - (Omega_W)_tx = -F_t - G_x - J_p over the run, t in [1.910, 2.290]: max 4.16e-09 against max|J_p| 7.86e-01
     ((d alpha_W)_xp = W and (d alpha_W)_tp = -(p/m) W hold by construction)
  B2 seed on W = 0 at (t, x, p) = (2.000, 1.1781, 0.8464), J_p dW/dp = 0.0110 > 0: a birth
     line of Omega_W: t runs 2.1450 -> 2.0000 (the fold) -> 2.1495; p from 0.9679 to 0.7025
     max distance to the vortex line of alpha_W over arc length 0.5: 1.53e-09
```

The two lines agree to $`1.5\times10^{-9}`$, which is the accuracy of the
fourth-order time derivative in B1. The line turns at $`t = 2`$ and runs
backward on one side of the node and forward on the other, as FL7 says.

Sources for this addendum: Arnold §44 (vortex lines, the Poincaré–Cartan
integral invariant); D. Cyganski, email "Cartan-Poisson Model" of
10 December 2026 with its attachments (not in this repository).
