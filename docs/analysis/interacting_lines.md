# Interacting lines: worlds that push each other in momentum

> Fourth note of the branch of step 27. Takes the density that a turning line
> needs from the other worlds, by counting them, instead of from a solved field,
> the future or a sea (step 29). Written to be read on its own: §1 defines `W`, a
> world, the line parameter `s`, the path time `tau` and a fold in terms of time,
> position and momentum. **Definition IL0** records two premises of the owner:
> worlds push each other in momentum, and a fold is one world turning in time.
> **Proposition IL1** (Lean): the momentum current at `P` is the push strength
> `Theta_V(X, xi)`, fixed by the potential, times the net number of worlds at the
> same position within `xi` of `P`; so the worlds that turn a line are the parents
> of step 28. **Definition IL2**: equations of motion, `dt/ds = W`,
> `dX/ds = (P/m) W`, `dP/ds = sum Theta_V N_xi`, or `i_v Omega_C = 0` with the flux
> form built from the worlds themselves. **Proposition IL3**: if no world has an
> end inside the interval, `W` obeys the quantum Liouville equation. **Definition
> IL4**: a rule for finitely many worlds, in which a unit of flux is a world
> stepping to the next momentum cell, or two worlds vanishing, or, if there is no
> world to move, a pair born. **Proposition IL5** (Lean): the mean obeys the lattice
> equation, each cell keeps one sign, the population is the least one its net
> counts allow, and a pair is born only where there is nothing to move.
> **Proposition IL6**: why step 2's no-go lemma and Theorem RL3 do not apply, and
> the rule as the one-step form of David Cyganski's four actions (Lean). Measured:
> on step 29's model the births are the exact number of folds (1.111 against 1.110
> per initial world; parent events make 9.5) with no sea; on step 28's run they
> come down to 0.215 against an exact 0.189 (parents 2.1), at a median `abs(W)` of
> 0.017 of its maximum (parents 0.46), and the lines join into exactly `N0` worlds
> that carry probability; a Gaussian barrier transmits 0.488 and 0.494 at two cell
> sizes against 0.500 exact and 0.250 classical.
> Relaxes, in this branch, postulate (S)'s ban on momentum steps (S6). Open: the
> decoherence made by cancelling in cells (IL-SP1), a rule without cells (IL-SP2),
> standard results (IL-SP3), two particles (IL-SP4), an action (IL-SP5), why
> worlds push with this strength (IL-SP6) and whether a world's sign is a parity
> (IL-SP7).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

1. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
2. [Symbols and words, from the start](#1-symbols-and-words-from-the-start)
3. [A world's line and its parameters](#2-a-worlds-line-and-its-parameters)
4. [What a fold is](#3-what-a-fold-is)
5. [The push, and the equations of motion](#4-the-push-and-the-equations-of-motion)
6. [The rule for finitely many worlds](#5-the-rule-for-finitely-many-worlds)
7. [Why the no-go results do not apply](#6-why-the-no-go-results-do-not-apply)
8. [Results](#7-results)
9. [Relation to the other representations](#8-relation-to-the-other-representations)
10. [What this does not do](#9-what-this-does-not-do)
11. [Open items](#10-open-items)
12. [Verification](#11-verification)
13. [Sources](#12-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** Fourth note of the branch started in step 27
([`flux_lines_and_identity.md`](flux_lines_and_identity.md), prefix FL), after
step 28 ([`lines_that_turn_in_time.md`](lines_that_turn_in_time.md), LT) and
step 29 ([`rate_law_in_tau.md`](rate_law_in_tau.md), RL). Step 27 drew the
lines of the Wigner flux form from a known $`W`$. Step 28 gave each world its
own direction in time. Step 29 asked where a turning world finds the density it
needs, and answered with a sea. §8 relates this note's objects to those of the
other representations.

**Asks.** Bill Page, 23 December 2026: can steps 27 and 28 be moved forward to a
microdynamic model of many interacting worlds, usable for a simulation whose
statistics reproduce quantum mechanics?

**Premises.** Two decisions of the owner, 23 December 2026, for this branch:

1. The branch starts from the hypothesis that worlds are pushed in momentum by
   other worlds.
2. A fold is one world turning in time (line identity, rule (L) of FL9).

They are stated as Definition IL0 (§4).

**Inherits.** FL3 to FL8 (the flux form, its current, folds and their fluxes);
FL9, FL10 (identity rules); LT2 to LT5 (directed worlds, the four readings of a
turn, the net crossing, the moving mirror); RL1, RL3 (the flux the turns must
carry; no rule with one rate per world); the no-go lemma of step 2
([`four_rule_microdynamics_equivalence.md`](four_rule_microdynamics_equivalence.md)
§6.2); the event-driven model of
[`../supplement/poisson_kicks_and_pair_branching.md`](../supplement/poisson_kicks_and_pair_branching.md)
for comparison.

**Settles.** Propositions IL1, IL3, IL5 and IL6. It answers the first half of
FL-SP2, numerically: a realisation whose folds sit on the nodes exists.

**Corrects.**

- **RL4 of step 29** listed three places where the density can come from: a
  solved field, the future, a reservoir. There is a fourth, the ensemble of
  worlds itself. RL4 said that it did not exclude many-body rules; this is one.
- **The aim of LT-SP1,** a rate law in $`\tau`$, is not needed for the
  statistics. Worlds interact at equal laboratory time, so the model has an
  ordinary initial-value problem in $`t`$ (§2).

**Relaxes, in this branch only.** The rule that a world's momentum changes only
by the classical force, except at an event that ionises or recombines an aligned
pair: postulate (S), Theorem S6 of step 16, and "jumps only, no hops" in the
algorithm specification. Here worlds step in momentum because other worlds push
them. The compensated ladder (steps 14 to 26) keeps its postulates.

**Leaves open.** IL-SP1 to IL-SP7 (§10).

**Companions.** `src/demo_interacting_lines.py` prints every number and draws
the figures; `src/wpmwlib/interacting_lines.py` is the engine;
`lean/Wpmw/InteractingLines.lean` proves the exact statements marked Lean;
`src/interacting_lines_theta.mpl` checks one formula in Maple.

---

## 1. Symbols and words, from the start

This section repeats definitions from earlier steps so that the note can be read
without them.

One particle of mass $`m`$ moves on a line in a potential $`V`$. Three
quantities say where anything is: laboratory **time** $`t`$, **position**
$`X`$ and **momentum** $`P`$. (Earlier notes also write $`x, p`$; the capitals
recall that $`X`$ is the midpoint of a chord, below.)

**World.** A world is one history of the particle: a curve through
$`(t, X, P)`$. In this branch the curve may turn back in time. At a given time
$`t`$, a world is present wherever its curve crosses the slice of that $`t`$, and
there it has one definite position and one definite momentum. Each crossing has
a sign $`\sigma`$:

- a **positon** is a crossing at which the world runs forward in $`t`$,
  $`\sigma = +1`$;
- a **negaton** is a crossing at which it runs backward, $`\sigma = -1`$.

A world that never turns is one positon at every time. A world that has turned
back and forward again is, for a while, two positons and one negaton (§2,
figure 1a). When the text speaks of "the worlds present at time $`t`$" it means
the crossings, each counted separately. The sign is not an electric charge, a
negaton is neither an antiparticle nor a hole, and no single sign is observable.
(In the ledger notes, where worlds do not turn, positons and negatons are
separate worlds of fixed sign. The counting is the same; §8.)

**$`W(t, X, P)`$, Wigner's function, is the signed density of worlds:** the
number of positons minus the number of negatons, per unit of position and
momentum, as a fraction of the net total. For a small cell $`\Delta X\,\Delta P`$
around $`(X, P)`$, at time $`t`$,

```math
W(t, X, P)\,\Delta X\,\Delta P = \frac{n_+ - n_-}{N_0} ,
```

where $`n_+`$ and $`n_-`$ are the numbers of positons and negatons in the cell and
$`N_0`$ is the net number everywhere, which never changes. (For finitely many
worlds this holds on average.) Three consequences:

- $`W > 0`$ where positons outnumber negatons, $`W < 0`$ where negatons do, and
  $`W = 0`$ where they balance or there are none.
- Summed over all momenta, $`\int W\,dP = \lvert\psi(X, t)\rvert^2`$, the usual
  probability density of position. Summed over positions it gives the momentum
  density. Neither is ever negative, although $`W`$ can be.
- Wigner (1932) defined $`W`$ from the wave function,
  $`W = \frac{1}{\pi\hbar}\int\overline{\psi}(X - Y)\,\psi(X + Y)\,e^{-2iPY/\hbar}\,dY`$,
  the bar being the complex conjugate. Reading it as a count of worlds is this
  project's interpretation.

**Quantum Liouville equation (QLE).** This is Schrödinger's equation written for
$`W`$. It says that the *net* number of worlds is conserved: it can only move
about in $`X`$ and $`P`$.

```math
\frac{\partial W}{\partial t} + \frac{P}{m}\frac{\partial W}{\partial X} + \frac{\partial J_P}{\partial P} = 0 .
```

**$`J_P(t, X, P)`$, the momentum current,** is the net signed flow of worlds, at
position $`X`$, past the momentum value $`P`$ towards larger momentum, per unit
time and per unit of position, as a fraction of $`N_0`$. Classically every world
feels the force $`-V'(X)`$ and $`J_P = -V'(X)\,W`$. Quantum mechanics changes
$`J_P`$ and nothing else.

**Chord and half-width $`\xi`$.** The quantum force depends on $`V`$ at two points
at once, the ends $`X \pm Y`$ of a **chord** centred on $`X`$. Its effect in
momentum is spread out too: a world at $`P'`$ acts over the interval from
$`P' - \xi`$ to $`P' + \xi`$. That interval is the world's *chord in momentum*, and
$`\xi`$ (a momentum) is its half-width.

**$`\Theta_V(X, \xi)`$, the strength of the push** for half-width $`\xi`$, is fixed
by the potential alone:

```math
\Theta_V(X, \xi) = -\frac{1}{\pi\hbar^2}\int_{-\infty}^{\infty}\bigl[V(X + Y) - V(X - Y)\bigr]\sin\frac{2\xi Y}{\hbar}\,dY .
```

For a single sine wave, $`V = V_1\sin kX`$, there is one half-width,
$`\xi = \hbar k/2`$, with strength $`-(V_1/\hbar)\cos kX`$ (Part A1). For the
Gaussian barrier $`V = V_0e^{-X^2/2w^2}`$ of §7 (Maple, §11),

```math
\Theta_V(X, \xi) = \frac{2\sqrt{2\pi}\,V_0\,w}{\pi\hbar^2}\,e^{-2w^2\xi^2/\hbar^2}\,\sin\frac{2\xi X}{\hbar} .
```

Below, $`\sum_\xi`$ runs over the half-widths of the potential's Fourier modes. It
is an integral over $`\xi > 0`$ if they are continuous.

*Beside the earlier notes.* $`\Theta_V`$ includes the classical force. The
$`\Theta(X, Q)`$ of CA3 and [`NOTATION.md`](../NOTATION.md) is what is left when
that force is taken out and applied to worlds in flight; with it, everything
below holds once $`-V'W`$ is added to $`J_P`$. The orientation is that of FL5(d)
(the end $`P' + \xi`$ gains $`\Theta_V`$); RL1 uses the opposite one.

**$`N_\xi(X, P) = \int_{P-\xi}^{P+\xi}W\,dP'`$, the straddle count,** is the net
number of worlds at position $`X`$ (per unit of position, as a fraction of
$`N_0`$) whose momentum is within $`\xi`$ of $`P`$. These are the worlds whose
momentum chord covers $`P`$.

**Other terms**

| term | meaning |
|---|---|
| parent, parent event | In the earlier models a world at $`P'`$, the *parent*, triggers at random the birth of a positon and a negaton at $`P' \pm \xi`$ and is itself unchanged. The two are born $`2\xi`$ apart, not at one point. |
| births (§7) | pairs born per initial world, $`1/N_0`$ of the number of birth folds |
| nodal flux $`\int B\,dt`$ | the exact number of birth folds per initial world, computed from the Schrödinger solution (FL8) |
| unsigned population | positons *plus* negatons, divided by $`N_0`$; its least possible value is $`\lVert W\rVert_1 = \int\lvert W\rvert\,dX\,dP`$ |
| sea pair, hairpin | a positon and a negaton with the same position and momentum; it contributes nothing to $`W`$. A *hairpin* is one read as a single world running out and back along itself. |
| reach | the largest half-chord $`\lvert Y\rvert`$ at which $`V`$ is consulted |
| purity | $`2\pi\hbar\int W^2\,dX\,dP`$, equal to 1 for a pure state; a fall means lost interference |

---

## 2. A world's line and its parameters

**Why a third variable is needed.** Think of a river with density $`\rho`$ and
flow $`j`$. Its velocity is $`j/\rho`$, which is useless where $`\rho = 0`$, although
$`\rho`$ and $`j`$ are perfectly finite there. The remedy is to draw the curve
whose tangent is $`(\rho, j)`$ in space and time. Here the density is $`W`$, and it
really does vanish. So the tangent of a world's line is

```math
\frac{dt}{ds} = W,\qquad \frac{dX}{ds} = \frac{P}{m}\,W,\qquad \frac{dP}{ds} = J_P ,
```

and $`s`$ is the parameter that this choice defines (FL3, FL4).

**What $`s`$ is to $`t`$.** The relation is $`dt = W\,ds`$.

- Where $`W > 0`$, $`t`$ increases as $`s`$ increases. Where $`W < 0`$, $`t`$
  decreases as $`s`$ increases. Where $`W = 0`$, $`t`$ stands still while $`s`$ and
  $`P`$ move on.
- $`s`$ is **not a time**, and no clock reads it. Its unit is time × position ×
  momentum. It orders the points of one line. Rescaling it by a positive factor,
  even one that varies along the line, leaves the line unchanged. The choice
  $`dt/ds = W`$ is made because it keeps the three equations finite and linear in
  the number of worlds.
- $`s`$ is private to each world. "The same $`s`$" on two worlds means nothing.
- Dividing $`s`$ out gives what a world does in laboratory time, wherever
  $`W \ne 0`$:

```math
\frac{dX}{dt} = \frac{P}{m},\qquad \frac{dP}{dt} = \frac{J_P}{W} .
```

The velocity is always the ordinary one. All the physics is in these two
equations, together with what happens at $`W = 0`$ (§3).

**What $`\tau`$ is.** Step 28 uses a second label, $`\tau`$, with
$`dt/d\tau = \sigma = \pm1`$ (LT2). It is the laboratory time spent along the line,
every piece counted as positive whichever way it runs:

```math
d\tau = \sigma\,dt = \lvert dt\rvert = \lvert W\rvert\,ds .
```

So $`s`$ and $`\tau`$ order the points of a line identically and differ only in
rate. In figure 1 the world runs forward to $`t = 4.64`$, back to $`t = 2.33`$ and
forward to $`t = 10`$, so $`\tau = 4.64 + 2.31 + 7.67 = 14.62`$ at its end.

![One world's line and its parameters](https://raw.githubusercontent.com/billpage/wpmw/output/figures/interacting_lines_parameters.png)

**Figure 1.** *One world with two folds, computed from the signed density of step
28 §5 (an illustration, not a particular potential; arbitrary units). (a) Its
line in $`(t, P)`$. Dashed: three slices of fixed $`t`$, which it crosses 1, 3 and
1 times, always with net count 1. (b) $`t`$ against $`s`$: smooth, and flat at each
fold because $`dt/ds = W = 0`$ there. (c) $`t`$ against $`\tau`$: slope $`+1`$ or
$`-1`$, with a corner at each fold. Upward triangle: a birth; downward: an
annihilation.*

**Relation to Stueckelberg's $`\tau`$.** Stueckelberg (1941) described a relativistic
particle by an event whose time and position both change with a parameter
$`\tau`$ that only increases. Its $`t`$ advances or retreats with the sign of its
energy, and a retreating stretch is seen as an antiparticle. The likeness is
geometrical:

| | Stueckelberg | here |
|---|---|---|
| ordering parameter, always increasing | $`\tau`$ | $`s`$, or step 28's $`\tau`$ |
| what makes $`t`$ advance or retreat | the sign of the particle's energy | the sign of $`W`$ at that point |
| what turns the line | a field acting on that particle | the current $`J_P`$, made by the other worlds |
| a retreating stretch is seen as | an antiparticle | a negaton |

In form $`dt/ds = W`$ is the closer match, since his $`dt/d\tau`$ also passes
smoothly through zero. Step 28's $`\tau`$ is the same idea with the rate
normalised to $`\pm1`$. There are three differences:

1. **His $`\tau`$ drives the motion; ours does not.** In his theory the equations
   of motion evolve in $`\tau`$, and Horwitz and Piron (1973) made it one universal
   time shared by all particles. Here worlds interact at the same *laboratory
   time* $`t`$, and neither $`s`$ nor $`\tau`$ appears in the interaction. This is
   why LT-SP1's rate law in $`\tau`$ is not needed.
2. **$`W`$ is not an energy.** A negaton has the ordinary kinetic energy
   $`P^2/2m`$ and velocity $`P/m`$. What is negative is how it counts.
3. **The theory is non-relativistic,** so $`t`$ is the same for all worlds and "at
   the same time" has a meaning.

In this note's reading of David Cyganski's slide 12, "real time" is $`t`$ and
"simulation time" is the order along a line, $`s`$ or $`\tau`$. The *computer
program* of §7 steps in real time $`t`$ only.

---

## 3. What a fold is

**A fold is a point where a world reverses its direction in $`t`$.** Its line is
smooth there. In terms of time, position and momentum (FL7):

- **Time** reaches a maximum or a minimum along the line, because
  $`dt/ds = W`$ passes through zero and changes sign. So folds lie on $`W = 0`$,
  and only at points of it where $`J_P \ne 0`$.
- **Position** does not jump, and the velocity stays $`P/m`$. A fold is not a
  bounce in space.
- **Momentum** is the only thing changing at that point of the line:
  $`dP/ds = J_P \ne 0`$ while $`dt/ds = dX/ds = 0`$.

Near a fold at $`(t_*, X_*, P_*)`$ the line is a parabola in $`(t, P)`$ (Part A5):

```math
t - t_* = \frac{\partial_P W}{2J_P}\,(P - P_*)^2 .
```

There are two kinds, named by what is seen as $`t`$ increases:

- **Birth** (a *minimum* of $`t`$, where $`J_P\,\partial_P W > 0`$). Before
  $`t_*`$ this part of the line does not exist. Just after, there are two
  crossings, a positon and a negaton. Both start at the same position and
  momentum, and their momenta separate as $`\sqrt{t - t_*}`$.
- **Annihilation** (a *maximum* of $`t`$, where $`J_P\,\partial_P W < 0`$). A
  positon and a negaton approach each other, meet at one position and momentum,
  and are gone.

Each fold adds or removes one positon *and* one negaton, so the net count does
not change. "One world that turns back in time" and "two worlds born together"
describe the same curve. No measurement separates them (FL10), and nothing in a
fold sends a signal into the past. This branch adopts the first description, the
owner's decision (Definition IL0). Its advantage is that nothing is created: a
birth needs no aligned pair waiting to be ionised, and so no sea whose depth would
have to be explained.

A **kink** is a step in momentum *without* a reversal: the world carries on.

*A picture of the geometry.* Feynman (1949) compared pair creation to what a
bombardier sees when he flies low over a road. Suddenly there seem to be three roads,
and only when two of them join and end does he see that it was one road doubling back.
The aircraft's position is the present, $`t`$, and the road is the world. The sign of a
crossing is the direction in which the road runs there. This says what a turn is. Why a
world turns is a separate question, taken up in §4.1 once the push is defined.

---

## 4. The push, and the equations of motion

**Definition IL0 (the premises of this branch).** *(a) Worlds act on each other:
at equal time $`t`$ and equal position $`X`$, a world at $`P'`$ pushes the worlds
whose momentum lies within its chord, $`\lvert P - P'\rvert < \xi`$, with a strength
$`\Theta_V(X, \xi)`$ read from the potential and the sign $`\sigma`$ of the pushing
crossing. (b) A fold is one world turning in time: worlds are the lines, rule (L)
of FL9.*

**Proposition IL1 (the straddle form of the current).** *The momentum current is*

```math
J_P(X, P) = \sum_{\xi>0}\Theta_V(X, \xi)\,N_\xi(X, P) = \sum_{\xi>0}\Theta_V(X, \xi)\int_{P-\xi}^{P+\xi}W(X, P')\,dP'
```

*at each time $`t`$: strength times the net number of worlds whose momentum chord
$`[P'-\xi, P'+\xi]`$ covers $`P`$.*

*Proof.* The derivative of the window integral is
$`W(P + \xi) - W(P - \xi)`$ (Lean: `straddle_deriv`, for continuous $`W`$), so

```math
-\partial_P J_P = \sum_\xi\Theta_V\,\bigl[W(P - \xi) - W(P + \xi)\bigr] ,
```

which is the potential term of the QLE. To see that, take the transform of §1: a
shift of $`P`$ by $`\mp\xi`$ multiplies the density matrix by
$`e^{\pm2i\xi Y/\hbar}`$, and the sum over $`\xi`$ gives
$`-(i/\hbar)[V(X + Y) - V(X - Y)]`$ by the definition of $`\Theta_V`$ (Part A1).
The current vanishes at large $`\lvert P\rvert`$, and by FL5(c) it is the only one
in one dimension that does. $`\square`$

*The classical limit.* If $`W`$ hardly varies over the width $`2\xi`$, then
$`N_\xi \approx 2\xi W`$ and the sum is $`-V'(X)\,W`$, the classical force. The next
term is $`(\hbar^2/24)\,V'''\,\partial_P^2W`$, the first Moyal correction (Part A4;
for the Gaussian barrier, Maple). So the classical force is itself the push of
the neighbouring worlds, in the case where they are evenly spread.

IL1 is FL5(d) read from the side of the world that is pushed. It supplies what
step 27 lacked, a vertex: what turns a line is the set of worlds at the same
position whose chords cover it, the parents of step 28. Per unit time, each world
at $`P'`$ delivers to the others the momentum $`2\xi\Theta_V`$ and the energy
$`(P'/m)\,2\xi\Theta_V`$, the values of the moving mirror (LT5). In the pair
potential of LT7 the push acts on the relative momentum only, so the total
momentum is conserved.

**Definition IL2 (equations of motion).** *Along every world,*

```math
\frac{dt}{ds} = W,\qquad \frac{dX}{ds} = \frac{P}{m}\,W,\qquad
\frac{dP}{ds} = \sum_{\xi>0}\Theta_V(X, \xi)\,N_\xi(X, P) ,
```

*where $`W`$ and $`N_\xi`$ are counted, with signs $`\sigma`$, from all the worlds
present at the same time $`t`$.*

In Cartan's form this is a single equation. Let $`\gamma_w(s) = (t, X, P)`$ be the
line of world $`w`$, let $`C = \frac{1}{N_0}\sum_w[\gamma_w]`$ be all the lines taken
together as one flow, and let

```math
\Omega_C = W\,dX\wedge dP + \Bigl(\frac{P}{m}\,W\,dP - J_P\,dX\Bigr)\wedge dt
```

be the flux form of step 27 (FL3), built from the density $`W`$ of $`C`$. Then

```math
i_{\dot\gamma_w}\,\Omega_C = 0 \quad\text{for every world } w ,
```

where $`i_{\dot\gamma}`$ means "insert the tangent of the line". Classical mechanics
has the same form with $`d\theta`$, $`\theta = P\,dX - H\,dt`$, which the
Hamiltonian $`H`$ gives in advance. Here the 2-form is made by the worlds.

**Proposition IL3 (the QLE says that worlds have no ends).** *Let a continuum of
worlds obey IL2, with a smooth density $`W`$ that vanishes at large
$`\lvert P\rvert`$. If none of them starts or stops inside $`0 < t < T`$, then
$`W`$ satisfies the QLE there.*

*Proof.* The flow $`C`$ has density $`W`$, position flux $`(P/m)W`$ and momentum
flux $`J_P`$, the components of the tangent. That no line ends inside the interval
means that the flow has no sources, $`\partial_tW + \partial_X(PW/m) + \partial_PJ_P = 0`$
(FL4(a)). By IL1 this is the QLE. $`\square`$

The converse is step 27: for a solution $`W`$ of the QLE the lines of
$`\Omega_W`$ have no ends where the tangent does not vanish. So, in this reading,
quantum mechanics adds two things to classical flight: a push linear in the number
of worlds, and permission to turn.

IL3 says nothing about existence. IL2 is a self-consistent system, since the lines
make the density that moves them, and for a singular set of finitely many lines
$`W`$ is a sum of points. Either the density is smoothed, or the push is realised by
a rule for finitely many worlds, as in §5.

### 4.1 Why a world turns

A turn needs a cause only in this sense: given the push, could the worlds do anything
else? They could not, for three reasons taken together.

1. **The net count is conserved.** A net current that stopped at one value of $`P`$
   would pile worlds up there, so it has to go on through a place where $`W`$ changes
   sign.
2. **The push is not proportional to $`W`$ at the point pushed.** Classically
   $`J_P = -V'(X)\,W`$, which vanishes wherever $`W`$ does, and no line ever turns. The
   same holds in quantum mechanics when $`V`$ is at most quadratic. In general
   $`N_\xi(X, P)`$ counts worlds up to $`\xi`$ away in momentum, and it can differ from
   zero where $`W(X, P) = 0`$.
3. **No positon and negaton lie side by side uncounted.** This is the choice of IL0(b):
   no sea. With a sea, the current at $`W = 0`$ could be carried by the worlds of
   hidden pairs, positons one way and negatons the other, and nothing would have to be
   born there or vanish.

In a phrase: a classical force acts on the world that is there, while this push acts on
the place, whether or not a net world is there. Turning is the mark of that
non-locality. The third reason is a choice of description and not a fact about $`W`$,
as FL10 requires.

*A picture of the cause.* Think of momentum as a wire. The push fixes the net current
$`J_P`$ along it, and there are two kinds of carrier. A current towards larger $`P`$ is
either positons moving that way or negatons moving the other way:

```text
momentum P  ------------------------------------------>
net current  ==>==============>==============>=========

W > 0 | W < 0        + -->   meet   <-- -     annihilation
W < 0 | W > 0        <-- -   part   + -->     birth
```

Where $`W`$ changes sign the carrier has to change, but the current goes on. So pairs
vanish or are born there, as electrons and holes do at a p–n junction, recombining under
forward bias and being generated under reverse bias. The conditions are those of §3: with
$`J_P > 0`$ a birth has $`\partial_PW > 0`$ and an annihilation $`\partial_PW < 0`$.

*Limits of the picture.* A negaton is not a hole, and its sign is not an electric
charge. In a junction the current follows from the local field and the density of
carriers. Here it is set by worlds elsewhere in momentum, and that is the part the
picture does not explain (IL-SP6).

---

## 5. The rule for finitely many worlds

**Definition IL4.** *Divide momentum into cells of width $`h_p`$ and position into
cells of width $`h_x`$. Between pushes a world keeps its momentum and moves at
$`dX/dt = P/m`$; any part of the classical force may act in flight instead, if it is
taken out of $`J_P`$. Across each* face, *the boundary between two neighbouring
momentum cells at one position, single units of net count cross at the rate
$`N_0h_x\lvert J_P\rvert`$, with $`J_P`$ from IL1 by counting the worlds in the cells.
A unit crossing from the donor cell $`d`$ to the receiver cell $`r`$ is realised by
what is there:*

| present | what happens | $`(\sigma_{\rm in}, \sigma_{\rm out})`$ in LT3(b) |
|---|---|---|
| a positon in $`d`$ and a negaton in $`r`$ | both vanish | fold, an annihilation $`(+,-)`$ |
| a positon in $`d`$ only | it steps to $`r`$ | kink $`(+,+)`$ |
| a negaton in $`r`$ only | it steps to $`d`$ | kink of a world running backward $`(-,-)`$ |
| neither | a pair is born, $`+`$ in $`r`$ and $`-`$ in $`d`$ | fold, a birth $`(-,+)`$ |

*After the flight, positons and negatons in one cell are joined in pairs (contact
recombination, a fold without a push).*

In a time step the number of units crossing a face is the mean count rounded up or
down at random, without bias: a mean of 3.2 gives 3 four times in five and 4
otherwise. A Poisson number has the same mean and more noise.

**Proposition IL5.** *Take one position, cells of any width, half-widths that are
whole numbers of cells, any finite set of half-widths and any strengths.*

*(a) The four realisations change the net count alike, by $`-1`$ in the donor and
$`+1`$ in the receiver. With the straddle flux, the net change of a cell is the
event rule's, $`\sum_\xi\Theta_V\,[n(P - \xi) - n(P + \xi)]`$. Since the rates are
linear in the net counts, the expected net counts obey the lattice QLE at any
population, however few the worlds.*

*(b) If every cell holds worlds of one sign, it still does after a crossing, and the
number of worlds, positons and negatons together, is then the least one that the
net counts allow.*

*(c) A pair is born if and only if the donor holds no positon and the receiver no
negaton. A pair vanishes if and only if the donor holds a positon and the receiver a
negaton.*

*Proof.* (a) `cross_net` and `flux_divergence`; the last sentence is linearity of
the expectation, given the counts at the start of the step. (b) `cross_single`,
`cross_minimal`. (c) Births: `cross_birth`. Annihilations: the first row of the table,
by definition. The theorems are in `lean/Wpmw/InteractingLines.lean`; the
Lean statements are put in words in §11. $`\square`$

So the two kinds of turn have opposite causes. A birth is a push with no world to
carry it. An annihilation is a positon pushed into a negaton, or a negaton into a
positon.

Part (c) is where step 28's freedom goes. LT3(b) showed that the four readings of a turn
have the same effect on $`W`$ and left the choice open. Here the occupancy makes the
choice. It is also why folds go to the nodes. With many worlds per cell, only cells
near $`W = 0`$ are empty of the right sign, and only there do cells of opposite sign
meet.

**What is not exact.** Three things, all inside a cell or a step: worlds pushed and
worlds pushing share a position only to within $`h_x`$; the joining after the flight
removes what $`W`$ does inside a cell (WC10, X5); and the rates are held fixed
during a time step.

**Which world steps,** when several share a cell, is not observable (FL10). The demo
chooses at random. Choosing the one nearest the face would keep the worlds at one
position in order of momentum between folds, as the smooth lines of step 27 are.

---

## 6. Why the no-go results do not apply

**Proposition IL6.** *(a) The rule of IL4 satisfies neither the hypothesis of Theorem
RL3 nor that of step 2's no-go lemma. (b) For a single Fourier mode and
$`h_p = \hbar k/2`$ its flux between neighbouring cells $`k`$ and $`k+1`$ is
$`-\kappa\,(W_k + W_{k+1})`$ in the notation of David Cyganski's memo of August
2026, which is the net flux of his four actions, Focus, Defocus and the two Hops, at
his rates.*

*Proof.* (a) RL3 is about rates that belong to a world and depend only on where it
is. Here the rate at which a given world steps is the flux divided by the number of
worlds that could take the step, so it depends on the others. Step 2's lemma is
about rates of degree two or more in the occupancies; the flux here has degree one.
What moves is one unit, whichever world carries it. (b) `four_actions_flux`: across
the face the Hops contribute $`-\frac{\kappa}{2}(W_{k-1} + W_{k+1}) - \frac{\kappa}{2}(W_k + W_{k+2})`$,
and Focus onto $`k`$ and $`k+1`$ contributes
$`-\frac{\kappa}{2}(W_{k+1} - W_{k-1}) + \frac{\kappa}{2}(W_{k+2} - W_k)`$. The sum is
$`-\kappa(W_k + W_{k+1})`$. $`\square`$

The picture for (a) is a bucket brigade. A parent event moves one unit from
$`P' - \xi`$ to $`P' + \xi`$ in one jump. The same change of $`W`$ is made if every
world on the way hands its place to the next. With many worlds on the way, nobody
has to be created. The picture stops there. It has one kind of carrier, so it says
nothing about turning; for that see §4.1.

Part (b) says that the four actions reduce to one, a step between neighbours. In one
dimension this could not be otherwise: the current is unique (FL5(c)), so two rules
with the same generator have the same net flux through every face. The integer
network in the notebook David sent on 10 December 2026 uses the same window count on
a grid in $`x`$ and $`p`$. In that network the momentum fluxes are rounded with a
remembered remainder and $`x`$ is a grid coordinate; here worlds fly continuously in
$`X`$, no cell has a memory, and the error is sampling error.

---

## 7. Results

All runs have $`\hbar = m = 1`$ and are compared with split-step solutions of the
Schrödinger equation. The exact number of births, $`\int B\,dt`$, is computed by
step 27's code (FL8), independently of the rule tested here.

![Interacting lines](https://raw.githubusercontent.com/billpage/wpmw/output/figures/interacting_lines.png)

**Figure 2.** *(a) The push: worlds at one position, each with its momentum chord;
those whose chord covers $`P`$ push across it. (b) Step 29's model at $`t = 3`$, one
run. (c) The position density behind and in front of a barrier, one run with
$`4\times10^5`$ initial worlds. (d) Pairs born per initial world: the rule of IL4
(circles), one event per parent (squares) and the exact flux of folds through
$`W = 0`$ (bars). For the barrier, the parents' count is that of the compensated
kernel at reach $`2\pi`$.*

### 7.1 Step 29's model, without a sea

The particle is held at one position, and
$`dW_j/dt = \gamma(W_{j+1} - W_{j-1})`$ on the momentum lattice
($`\gamma = 0.5`$, $`t = 3`$, exact solution $`J_{-j}(2\gamma t)`$). $`N_0 = 10^5`$,
16 seeds:

| | $`L^1`$ error of the mean | per seed | births | unsigned population |
|---|---|---|---|---|
| IL4, counts rounded at random | 0.003 | 0.005 | 1.111 | 2.910 |
| IL4, Poisson counts | 0.007 | 0.026 | 1.107 | 2.904 |
| step 29, sea of depth 30, mass action | 0.034 | 0.037 | | |
| step 29, one event per parent | | | 9.54 | |
| exact | | | 1.110 | 2.908 |

There is nothing in this model besides the worlds that are being counted. The
births are the exact ones, and the unsigned population stays at its minimum.

### 7.2 With motion in position: step 28's run

$`V = \omega^2X^2/2 + V_1\sin kX`$ with $`\omega = 0.4`$, $`V_1 = 0.5`$, $`k = 1`$, a
Gaussian at rest at $`X = 6`$, up to $`t = 6`$. The harmonic force acts in flight and
the sine wave by pushes. Cells are $`h_x\times h_p = 0.25\times0.125`$ unless marked:

| | parent events | IL4 |
|---|---|---|
| births, $`N_0 = 4\times10^4`$ | 2.10 | 0.323 |
| births, $`N_0 = 4\times10^5`$ | 2.08 | 0.215 |
| births, exact ($`\int B\,dt`$) | 0.189 | 0.189 |
| $`\lvert W\rvert`$ where a pair is born, over its maximum at that time: median | 0.46 | 0.017 |
| spread of $`\langle X\rangle`$ from seed to seed, $`N_0 = 4\times10^4`$, 100 seeds | 0.0172 | 0.0078 |
| the same for $`\langle X^2\rangle`$ | 0.167 | 0.066 |
| bias of $`W`$ on cells, relative $`L^2`$, $`N_0 = 4\times10^5`$ | 0.051 | 0.067 |
| the same with cells $`0.125\times0.0625`$ | | 0.031 |

- **Folds go to the nodes.** For the parents, the value of $`\lvert W\rvert`$ is that at
  the parent; half of all worlds sit above the same value, 0.46, so parents fire where
  worlds are. Under IL4 half of the pairs are born below 0.017 (figure 3).
- **The number of births approaches the exact one when cells hold many worlds.** With
  few worlds per cell the counts fluctuate through zero and extra pairs are born: 0.323
  at $`N_0 = 4\times10^4`$, and again 0.333 at $`4\times10^5`$ with cells four times
  smaller. Those extra pairs are noise, not folds of $`W`$.
- **The noise is lower.** The variance of $`\langle X\rangle`$ and of
  $`\langle X^2\rangle`$ over seeds is about a fifth and a sixth of the parents' (the
  spreads are known to 7 per cent). Both include the sampling of the initial state,
  which is the same.
- **The bias is not lower.** It comes from the cells, and halving them halves it.
- **The split of the force does not matter for the principle.** With the sine's
  classical force applied in flight and only the rest by pushes, births are 0.192 and the
  bias is 0.104, larger because the rest then contains $`W`$ at a single face.

![Where pairs are born](https://raw.githubusercontent.com/billpage/wpmw/output/figures/interacting_lines_folds.png)

**Figure 3.** *$`W`$ at $`t = 5`$ (colour, exact) with $`W = 0`$ in black. (a) Dots:
pairs born under the rule of IL4 within 0.1 of that time. (b) Dots: the parents of
the pairs born in step 28's run. Under the interacting rule pairs are born along the
black lines; parents fire wherever there are worlds.*

**The joined worlds.** One run with $`N_0 = 40\,000`$ was joined into directed worlds,
as in step 28. It makes exactly 40 000 worlds that run from the first slice to
the last, as many as the initial positons; 2 860 loops that enter and leave at the last
slice, as many as the negatons there; and 395 closed loops. So LT4 holds for the
interacting rule: the number of worlds that carry probability does not change. Of the worlds that carry probability 92 per cent never turn (19 per cent under
step 28's parent events), and the mean number of folds is 0.36 (3.95). This is premise (b)
of IL0 at work: 13 051 births created no new carrier.

### 7.3 Tunnelling

A Gaussian barrier of height 0.75 and width 0.5, a packet of width 1.5 with mean
momentum 1 starting at $`X = -7`$, up to $`t = 14`$. The whole force, classical part
included, acts by pushes, so a world here never feels $`-V'`$ as such.

| $`N_0`$ | cell $`h_x\times h_p`$ | transmission | births | unsigned population |
|---|---|---|---|---|
| $`1\times10^5`$ (4 seeds) | $`0.25\times0.125`$ | $`0.4868\pm0.0005`$ | 1.73 | 1.92 |
| $`2\times10^5`$ | $`0.25\times0.125`$ | 0.488 | 1.51 | 1.80 |
| $`4\times10^5`$ | $`0.25\times0.125`$ | 0.488 | 1.39 | 1.74 |
| $`4\times10^5`$ | $`0.25\times0.0625`$ | 0.485 | 2.07 | 1.79 |
| $`4\times10^5`$ | $`0.125\times0.0625`$ | 0.494 | 2.24 | 1.97 |
| $`2\times10^3`$ (16 seeds) | $`0.5\times0.25`$ | $`0.503\pm0.005`$ | 4.82 | 4.65 |
| exact | | 0.4997 | 1.11 | 1.78 |
| classical | | 0.2501 | | |

The transmission is that of quantum mechanics, twice the classical one, with an error of
0.012 that is systematic. Halving the cell in momentum alone does not reduce it; halving
it in position as well does, to 0.006. The likely cause is that the push is read at the
centre of a position cell half as wide as the barrier. For comparison, the compensated
ladder's parents would make 6.1, 16 and 33 events per initial world at reach $`\pi`$,
$`2\pi`$ and $`4\pi`$ in the same run, by step 27's count for a minimal ensemble. (That
the exact births, 1.111, nearly equal those of §7.1 is a coincidence.)

*The reach.* With cells the reach is $`\pi\hbar/2h_p`$, 12.6 and 25.1 here. Doubling it at
the same number of worlds per cell (the second and fourth rows) left the population at 1.80 and 1.79, where the parents' event count
grows in proportion to the reach (G5). Births rose from 1.51 to 2.07, so part of them
still depends on the grid.

*Few worlds.* With 2 000 worlds the transmission is right within its error, but the
position density is mostly noise ($`L^1`$ error 0.75) and more than half as many worlds as
at the start have been thrown out of the box by pushes in nearly empty cells.

### 7.4 Long times: the weak point

The run of §7.2 continued. The table gives the overlap of two independent ensembles,
$`N_0 = 2\times10^5`$ each, divided by the exact sum of $`W^2`$ over the cells
$`0.25\times0.125`$. It is 1 if the purity is kept.

| | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ |
|---|---|---|---|
| parent events, cells $`0.25\times0.125`$ | 0.966 | 0.857 | 0.735 |
| IL4, the same cells | 0.995 | 0.904 | 0.821 |
| IL4, cells $`0.125\times0.0625`$ | 1.002 | 0.976 | 0.933 |

The interacting rule loses purity too, somewhat more slowly than parent events. The loss
comes from joining positons and negatons in a cell, which erases what $`W`$ does inside it
(X5, WC10). Halving the cell cuts the loss about fourfold at $`t = 12`$ and less at
$`t = 24`$, 2.7-fold. Until this is mended (IL-SP1) the rule is a demonstration, not a
simulation method for long times.

---

## 8. Relation to the other representations

| this note | the compensated ladder (steps 14 to 26) | steps 28 and 29 | David Cyganski's slides and memo |
|---|---|---|---|
| a world: a whole line, which may turn | a world: a point with a fixed sign | a directed world (LT2) | a particle, forward or reversed in time |
| positon, negaton: its forward and backward crossings of a slice | a world of sign $`+1`$ or $`-1`$ | pieces with $`\sigma = \pm1`$ | red and green segments |
| the worlds whose chord covers $`P`$ | parents, one at a time | the parent, as a mirror | the forward particle met, readings (2) and (4) |
| a step to the next cell | not allowed (S6) | a kink, in one jump of $`2\xi`$ | a step between momentum cells |
| a fold, on $`W = 0`$ | an emission or absorption, anywhere $`W \ne 0`$ | a turn at a parent, or a contact turn | a reversal in time |
| nothing | the sea of aligned pairs | a sea of hairpins (RL0) | the uniform background |
| flux $`\Theta_VN_\xi`$ | event rate $`\sum_q\lvert K_q\rvert`$ per parent | $`\lvert\Theta\rvert`$ per parent | rates $`\kappa(\cdot)`$ of the four actions |

The mean is the same in every column (FL10). What differs is how many events carry
it, where they are, and what has to exist besides the worlds that are counted.

Beyond this repository:

- **Hall, Deckert and Wiseman (2014)** let finitely many classical worlds interact by
  a repulsion that depends on the spacing of neighbours in configuration space. Here
  the interaction is in momentum, between worlds at one position, and depends on a
  count, not on a spacing or its derivatives.
- **Donoso and Martens (2001)** move an ensemble with $`J_P/W`$. That is §2's
  laboratory-time equation. Without folds an ensemble of one sign stays of one sign,
  and the velocity diverges at $`W = 0`$. IL4 needs neither a division by $`W`$ nor a
  smooth estimate of it.
- **The signed-particle Wigner methods** (Sellier, Nedjalkov and Dimov 2015) use
  parent events and cancellation in cells, the comparison made in §7.
- **Oliva, Kakofengitis and Steuernagel (2018)** showed that anharmonic systems have
  no trajectories in phase space. The lines here are not graphs over $`t`$, which is
  what their theorem excludes (step 27 §6).

I have not found a published model that combines interacting lines with folds, but I
have made only a short search.

---

## 9. What this does not do

- **It does not beat the dimension.** For $`N`$ particles in $`d`$ dimensions the
  worlds that push each other must share a cell in all of $`X`$ and in every direction
  of $`P`$ except that of the push, a coincidence in about $`2dN`$ coordinates. Two
  particles on a line are within reach. Two in three dimensions are not, with cells.
  A parent event needs no coincidence to happen, but its pairs need the same one to
  cancel (M5, WC10).
- **It is a law of interaction, not an explanation of it.** $`\Theta_V`$ is read from
  the potential across a chord. Why worlds at one position push with that strength is
  the question steps 20 to 23 asked of the kernel.
- **Admissibility (A) stays a separate postulate.** The mean obeys the QLE, so an
  admissible start stays admissible up to the errors of cells and sampling.
- **The cells are parameters,** and the push at a face acts on whichever world is in
  the cell beside it. Until there is a rule without cells (IL-SP2), IL4 is a numerical
  realisation of IL2, not part of the ontology.
- **Energy is not conserved turn by turn,** as in LT6 and LT-SP3.

---

## 10. Open items

- **IL-SP1.** Long times: does a joining rule that keeps the first moments of a cell
  (K1 resampling, step 26) in place of the contact recombination hold the purity, say
  to 1 per cent at $`t = 12`$ and 3 per cent at $`t = 24`$ in the run of §7.4? This
  decides whether the rule can serve as a simulation method.
- **IL-SP2.** A rule without cells: can the push act between nearest neighbours in
  momentum, as in Hall, Deckert and Wiseman, with the position window as the only
  smoothing, and what replaces the joining after the flight?
- **IL-SP3.** Standard results: Eckart transmission against its closed form at several
  energies (step 15), the splitting of a double well, revivals in the Pöschl–Teller
  well (step 24), two slits; each at two cell sizes.
- **IL-SP4.** Two particles on a line with a pair potential: does the rule reproduce
  the entanglement (the one-body purity) of a known case, and how does the number of
  worlds needed compare with M5?
- **IL-SP5.** Is there an action for the ensemble whose extremals are IL2? This is
  CA-SP2 with the equations of motion to aim at.
- **IL-SP6.** What fixes the strength: can $`\Theta_V`$ be derived from a relation
  between the worlds, for instance their clocks (steps 20 to 23, CA3), instead of being
  read from $`V`$?
- **IL-SP7.** Is the sign of a world a *parity*, and a push an *exchange* of signs? This is
  a proposal by Claude (23 December 2026), not adopted. It would replace both premises of
  IL0, which is for the owner to decide. Outline below; developed and simulated in
  step 31 ([`leaning_worlds.md`](leaning_worlds.md)), which starts a branch of its own and also
  finds a second reading, with permanent signs. Step 32
  ([`opposite_worlds.md`](opposite_worlds.md)) gives a different answer: the parity belongs
  to pairs of opposite worlds that carry clocks, and no world has a sign.

**On IL-SP7.** *The sign.* For a normalised state $`W(X, P) = \frac{2}{h}\langle\Pi_{XP}\rangle`$,
where $`\Pi_{XP}`$ is reflection about the point $`(X, P)`$, with eigenvalues $`\pm1`$
(Royer 1977; used in
[`sea_population_equilibrium.md` §2](sea_population_equilibrium.md#2-the-excess-is-not-small-against-the-sea)).
With $`p_\pm`$ the probabilities of the two outcomes, define

```math
n_\pm = \frac{2}{h}\,p_\pm = \frac12\Bigl(\frac{2}{h} \pm W\Bigr) ,\qquad
n_+ - n_- = W ,\qquad n_+ + n_- = \frac{2}{h} .
```

Read as densities of positons ("even") and negatons ("odd"), they are never negative and
fill phase space evenly. Since a constant solves the QLE, $`n_+`$ obeys it too. It is
half the shifted density $`W' = W + 2/h`$ of
[`phase_space_crystal_lattice_algorithm.md`](../algorithm/phase_space_crystal_lattice_algorithm.md).

*The push.* Let a positon in the donor cell and a negaton in the receiver change places.
The net counts change by $`-2`$ and $`+2`$ and the number of worlds in each cell not at
all (Part A9), so half as many exchanges as units of flux give the same change of $`W`$.
Read as two worlds exchanging signs, as two spins do, no world is born, turns in time or
has its momentum changed.

*What it costs or leaves open.* The filled background returns, though with a density set
by $`\hbar`$. Parities about different points do not commute, so a definite sign for
every world is an added assumption. The strength of the push, and where the momentum goes,
are as unexplained as before. Two questions
were left here: whether finite cells run out of worlds to exchange, which would bias the
mean, and whether the noise of a filled phase space is affordable. The supplement answers
both for one particle on a line (its §8).

---

## 11. Verification

`WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_interacting_lines.py`
(seed 20261223; about an hour in all, 22 minutes of it Part E; `--parts A` for the
exact checks alone, `--quick` for fewer seeds and cases). Part A is exact (SymPy); in Part B the
exact births are a quadrature of the Bessel solution; Parts B to E are numerical. The
output below was captured in two runs, Part E separately, at commit
`fb12904`; line A9 was added afterwards, and Part A run again with it:

```text
========================================================================
Part A: exact statements (SymPy)
========================================================================
  A1 V = V1 sin kX: one half-width xi = hbar k/2, strength -(V1/hbar) cos kX;
     its transform minus (i/hbar)[V(X+Y) - V(X-Y)] = 0
  A2 total push of one world, 2 xi Theta_V, plus V'(X) = 0
  A3 (IL1) -dJ/dP - Theta [W(P - xi) - W(P + xi)] = 0
  A4 slowly varying W: J - [-V' W + (hbar^2/24) V''' W_PP] = 0
  A5 fold: dt/ds = alpha (P - P*), dP/ds = J0: t - t* - alpha (P - P*)^2/(2 J0) = 0
  A6 lattice, half-width 1: J_c - J_(c+1) - Theta (n_(c-r) - n_(c+r)) = 0
  A6 lattice, half-width 2: J_c - J_(c+1) - Theta (n_(c-r) - n_(c+r)) = 0
  A6 lattice, half-width 4: J_c - J_(c+1) - Theta (n_(c-r) - n_(c+r)) = 0
  A7 positon steps d -> r : net change (donor, receiver) = (-1, 1)
  A7 negaton steps r -> d : net change (donor, receiver) = (-1, 1)
  A7 both vanish          : net change (donor, receiver) = (-1, 1)
  A7 pair born            : net change (donor, receiver) = (-1, 1)
  A8 four actions: flux across k | k+1 plus kappa (W_k + W_(k+1)) = 0
  A9 parity filling: n+ - n- - W, n+ + n- - B, dJ/dP for a constant = 0 0 0
     one exchange: net change (donor, receiver) = (-2, 2), change of the number (0, 0)

========================================================================
Part B: step 29's model with no sea (stochastic)
========================================================================
  exact: norm L1 2.9077; births 1.1097, annihilations 0.1559,
    births - annihilations 0.9538, negative mass 0.9538
  one event per parent (step 29): (e^(2 gamma T) - 1)/2 = 9.543 births
  rule round  : N0 = 100000, 16 seeds: L1 of the mean 0.0028, per seed 0.0046, births 1.111, unsigned population 2.910
  rule poisson: N0 = 100000, 16 seeds: L1 of the mean 0.0072, per seed 0.0260, births 1.107, unsigned population 2.904

========================================================================
Part C: step 28's run, with motion in position (stochastic)
========================================================================
  exact (step 27's nodal fluxes): births int B dt = 0.1893, annihilations 0.0983,
    difference 0.0910, negative mass at t = 6: 0.0914  (10 s)
  cell 0.25 x 0.125 unless marked; births per initial world
  parent events,     N0 = 4e4: births 2.103, negatons at T 0.0766; L1 of the x, p marginals 0.044, 0.045;
    W on cells, relative L2: bias 0.050, noise 0.104; seed-to-seed spread of <x>, <x^2>: 0.0172, 0.167 (+- 7 per cent)  (100 seeds, 171 s)
  interacting lines, N0 = 4e4: births 0.323, negatons at T 0.0713; L1 of the x, p marginals 0.030, 0.046;
    W on cells, relative L2: bias 0.066, noise 0.078; seed-to-seed spread of <x>, <x^2>: 0.0078, 0.066 (+- 7 per cent)  (100 seeds, 334 s)
  parent events,     N0 = 4e5: births 2.082, negatons at T 0.0658; L1 of the x, p marginals 0.023, 0.030;
    W on cells, relative L2: bias 0.051, noise 0.033; seed-to-seed spread of <x>, <x^2>: 0.0052, 0.058 (+- 41 per cent)  (4 seeds, 95 s)
  interacting lines, N0 = 4e5: births 0.215, negatons at T 0.0610; L1 of the x, p marginals 0.014, 0.035;
    W on cells, relative L2: bias 0.067, noise 0.024; seed-to-seed spread of <x>, <x^2>: 0.0035, 0.032 (+- 41 per cent)  (4 seeds, 176 s)
  interacting lines, N0 = 4e5, cell 0.125 x 0.0625: births 0.333, negatons at T 0.0856; L1 of the x, p marginals 0.010, 0.016;
    W on cells, relative L2: bias 0.031, noise 0.025; seed-to-seed spread of <x>, <x^2>: 0.0024, 0.024 (+- 71 per cent)  (2 seeds, 201 s)
  the same, cell 0.25 x 0.125, sine force in flight: births 0.192, negatons at T 0.0486; L1 of the x, p marginals 0.020, 0.062;
    W on cells, relative L2: bias 0.104, noise 0.024; seed-to-seed spread of <x>, <x^2>: 0.0029, 0.027 (+- 71 per cent)  (2 seeds, 89 s)
  one run joined (N0 = 40000): 13051 pairs born, 3090 vanish at a face, 7101 cancel in a cell;
    directed worlds: 40000 carriers (= N0: True), 2860 loops from the future (= negatons at T: True),
    0 loops from t = 0, 395 closed; folds per carrier: mean 0.36, max 40, with none 0.925
  where pairs are born: |W| there over max |W| at that time (exact W)
    interacting lines, N0 = 4e5: median 0.017, 90th percentile 0.109
    parents (step 28's run): median 0.460, 90th percentile 0.893
    for comparison, half of the unsigned density lies above 0.460

========================================================================
Part D: a Gaussian barrier, every force by pushes (stochastic)
========================================================================
  height 0.75, width 0.5, p0 = 1.0, t = 14: transmission exact 0.4997, classical 0.2501
  exact births int B dt = 1.111, annihilations 0.719, negative mass 0.3908, so |W| has L1 norm 1.782
  parent events of the compensated kernel per initial world, at reach pi, 2 pi, 4 pi: 6.1, 16.3, 32.5
    (minimal ensemble, step 27's count)  (42 s)
  N0 = 100000, cell 0.25 x 0.125 (reach 12.6), 4 seed(s): T = 0.4868 +- 0.0005; births 1.73, population at T 1.92;
    L1 of the x marginal 0.071; left the box 5.0e-02  (110 s)
  N0 = 400000, cell 0.25 x 0.125 (reach 12.6), 1 seed(s): T = 0.4880; births 1.39, population at T 1.74;
    L1 of the x marginal 0.045; left the box 1.5e-02  (148 s)
  N0 = 400000, cell 0.125 x 0.0625 (reach 25.1), 1 seed(s): T = 0.4940; births 2.24, population at T 1.97;
    L1 of the x marginal 0.038; left the box 4.1e-02  (330 s)
  N0 = 200000, cell 0.25 x 0.125 (reach 12.6), 1 seed(s): T = 0.4883; births 1.51, population at T 1.80;
    L1 of the x marginal 0.053; left the box 2.6e-02  (52 s)
  N0 = 400000, cell 0.25 x 0.0625 (reach 25.1), 1 seed(s): T = 0.4853; births 2.07, population at T 1.79;
    L1 of the x marginal 0.045; left the box 1.9e-02  (127 s)
  N0 =   2000, cell 0.5 x 0.25 (reach 6.3), 16 seed(s): T = 0.5029 +- 0.0045; births 4.82, population at T 4.65;
    L1 of the x marginal 0.745; left the box 5.9e-01  (11 s)

========================================================================
Part E: long times, the cell's decoherence (stochastic)
========================================================================
  overlap of two independent ensembles over the exact sum of W^2 on 0.25 x 0.125 cells
  (1 = purity kept)
  t =    6: parent events, N0 = 2e5, cell 0.25 x 0.125: 0.966
     lines, N0 = 2e5, cell 0.25 x 0.125: 0.995
     lines, N0 = 2e5, cell 0.125 x 0.0625: 1.002
  t =   12: parent events, N0 = 2e5, cell 0.25 x 0.125: 0.857
     lines, N0 = 2e5, cell 0.25 x 0.125: 0.904
     lines, N0 = 2e5, cell 0.125 x 0.0625: 0.976
  t =   24: parent events, N0 = 2e5, cell 0.25 x 0.125: 0.735
     lines, N0 = 2e5, cell 0.25 x 0.125: 0.821
     lines, N0 = 2e5, cell 0.125 x 0.0625: 0.933

========================================================================
Part F: figures
========================================================================
  the line F = 0.4: max |F - 0.4| along it 2.6e-15; ends at t = 10.00, s = 50.46, tau = 14.62
    fold at t = 4.6372, P = 0.3288, s = 17.96, tau = 4.64, |W| = 1e-16
    fold at t = 2.3276, P = -0.6237, s = 32.59, tau = 6.95, |W| = 2e-16
  figure: interacting_lines_parameters.png
  figure: interacting_lines_folds.png
  figure: interacting_lines.png
```

Part E ran at commit `4002dcf`, whose engine and Part E are those of `fb12904`. Figure 2 was
drawn again afterwards with the same seeds, to move a legend.

An independent program in C, written before the engine above and not kept in the
repository, gave the same births (0.32 and 0.215), transmissions (0.488 and 0.494) and
purities, and spreads of $`\langle X\rangle`$ over 100 seeds of 0.0149 (parents) and 0.0075
(IL4).

**Maple.** `src/interacting_lines_theta.mpl`, Maple 2022, 23 December 2026 (run
`20261223-140202-wpmw_interacting_lines_theta`): the closed form of $`\Theta_V`$ for the
Gaussian, its total push $`-V'`$, the next term $`(\hbar^2/24)V'''`$ and one value by
quadrature. `CHECKS 4`, `FAILURES []`.

**Lean.** `lean/Wpmw/InteractingLines.lean`. In words:

- `straddle_step`, `flux_divergence`: for net counts on the integers, in any
  commutative ring, moving one face up changes the count within $`r`$ cells of the
  face by the count of the cell gained minus that of the cell lost; so with the flux
  "strength times straddle count", summed over any finite set of half-widths, what
  enters a cell minus what leaves it is
  $`\sum_q\theta_q\,[n(f - r_q) - n(f + r_q)]`$ (IL1 on the lattice, IL5(a)).
- `straddle_deriv`: for continuous $`W`$ the derivative of
  $`\int_{P-\xi}^{P+\xi}W`$ in $`P`$ is $`W(P + \xi) - W(P - \xi)`$ (IL1).
- `cross_net`, `cross_single`, `cross_minimal`, `cross_birth`: a crossing, defined on
  the four numbers of positons and negatons in the two cells by the cases of IL4,
  changes the net counts by $`-1`$ and $`+1`$; keeps one sign per cell; leaves
  $`\lvert n_d - 1\rvert + \lvert n_r + 1\rvert`$ worlds in all; and increases their
  number exactly when the donor has no positon and the receiver no negaton (IL5).
- `four_actions_flux`: the sum in the proof of IL6(b), in any field of characteristic
  zero.

Not formalised: that the expectation of the random rule obeys the linear equation
(linearity, IL5(a)); IL3; the transform that identifies the potential term of the QLE
(SymPy, Part A1). Recorded result: `lean_build("wpmw", "claude/interacting-lines")` of commit
`fb12904` returned `ok` with no `sorry` on 23 December 2026 (Lean 4.36.0, Mathlib v4.36.0;
log `20261223-141847-build-wpmw/build.out`). The lines of `lean/Axioms.lean` for the eight
theorems (run `20261223-141855-wpmw-interacting-lines-axioms`) list `propext`,
`Classical.choice` and `Quot.sound`, except `cross_net`, which does not use
`Classical.choice`. No CI job builds Lean.

---

## 12. Sources

- Hall, M. J. W.; Deckert, D.-A.; Wiseman, H. M. — "Quantum Phenomena Modeled by
  Interactions between Many Classical Worlds." *Phys. Rev. X* **4**, 041013 (2014).
  https://doi.org/10.1103/PhysRevX.4.041013
- Donoso, A.; Martens, C. C. — "Quantum tunneling using entangled classical
  trajectories." *Phys. Rev. Lett.* **87**, 223202 (2001).
- Oliva, M.; Kakofengitis, D.; Steuernagel, O. — "Anharmonic quantum mechanical systems
  do not feature phase space trajectories." *Physica A* **502**, 201–210 (2018).
  https://doi.org/10.1016/j.physa.2017.10.047
- Sellier, J. M.; Nedjalkov, M.; Dimov, I. — "An introduction to applied quantum
  mechanics in the Wigner Monte Carlo formalism." *Phys. Rep.* **577**, 1–34 (2015).
  https://doi.org/10.1016/j.physrep.2015.03.001
- Stueckelberg, E. C. G. — *Helv. Phys. Acta* **14**, 322–323 and 588–594 (1941). Read
  here through M. Land, "Discrete Symmetries of Off-Shell Electromagnetism",
  https://arxiv.org/abs/hep-th/0603213, whose §1.1 redraws Stueckelberg's figure.
- Feynman, R. P. — "The Theory of Positrons." *Phys. Rev.* **76**, 749–759 (1949).
  https://doi.org/10.1103/PhysRev.76.749
- Royer, A. — "Wigner function as the expectation value of a parity operator."
  *Phys. Rev. A* **15**, 449–450 (1977). https://doi.org/10.1103/PhysRevA.15.449
- Horwitz, L. P.; Piron, C. — "Relativistic dynamics." *Helv. Phys. Acta* **46**,
  316–326 (1973).
- Wigner, E. — "On the quantum correction for thermodynamic equilibrium." *Phys. Rev.*
  **40**, 749–759 (1932).
- Cyganski, D. — *Bohm to Nelson and four action Wigner* (August 2026), *Wigner
  Collisions Diagram* (Sozi slides) and the email "Cartan-Poisson Model" of 10 December
  2026 with its notebooks; project files, not in this repository.
- This ladder: steps 2, 15, 16, 20 to 29; supplements
  [`chord_action.md`](../supplement/chord_action.md) and
  [`poisson_kicks_and_pair_branching.md`](../supplement/poisson_kicks_and_pair_branching.md).
