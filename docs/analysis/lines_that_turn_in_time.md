# Lines that turn in time: directed worlds (a tutorial step)

> Second note of the branch started in step 27, and a tutorial step: it
> explains step 27's folds before it extends them. Why a line of the Wigner flux
> form can run backward in time, told three ways: as Stueckelberg's (1941) and
> Feynman's (1949) reading of pair creation, as readings (2) and (4) of David
> Cyganski's slides, and from Cartan's equations of motion. **Lemma LT1**: on a
> slice of fixed time `i_X vol_E` restricts to `dt(X) mu`, so a line turns in time
> exactly where the form, seen in one slice, vanishes; the classical form
> `(-d theta)^n/n!` never does, the Wigner form does on `W = 0`, where the quantum
> current still flows. Relativity is not needed, only a density that can change
> sign. Two worked examples: a toy on the `(t, p)` plane whose lines are the level
> sets of the cumulative distribution, so that a fold is Feynman's switchback, and
> the first excited oscillator state with a cubic term, whose node circle has
> three birth arcs and three annihilation arcs with equal fluxes
> `kappa (4 - sqrt 2) e^(-1/2) / (18 pi)`. Then each world is given its own
> direction in time. **Definition LT2**: a directed world, with
> `sigma = dt/dtau = +-1` and P1's clock. **Proposition LT3**: equations of motion
> in Stueckelberg's form, Hamilton's equations for `K = sigma (H + p_t)` on
> `K = 0` between events (a lapse taken from `W` instead cannot fold), and at an
> event of the ladder a reflection about the parent's momentum, `P -> 2P' - P`,
> with `sigma` kept (a kink) or flipped (a birth or an annihilation); the four
> choices change `W` alike, and in the parent's frame a fold is the time reversal
> of the world's relative motion; the law is the Galilean limit of the point
> reflection `2 gamma Y - X` of 4-velocities. **Proposition LT4**: a directed
> world's net crossing of a slice depends only on its ends, so the worlds that
> carry probability are conserved and every extra positon–negaton pair is a loop.
> LT3(b), (c) and LT4 are proved in Lean. Numerical: a signed-particle run of
> 40 000 worlds and 84 675 births joins into exactly 40 000 carriers and 3 275
> loops from the future. The clock is Oziewicz's, a body `(X, alpha)` read by the
> laboratory. Open: a rate law that runs in `tau` itself (LT-SP1), and turns at
> parents only (LT-SP2).
> Addendum (§13), a turn as a moving mirror: **Proposition LT5**: a turn moves
> the momentum by `2(P' - P_in)`, `hbar k` for a single mode, is elastic in
> the parent's frame and changes the kinetic energy by `v' . Delta P` in the
> laboratory, kink or fold; **Proposition LT6**: in the mean the turns deliver
> the classical force and its power `-v' . grad V`, the potential energy the
> parent loses in flight (with the compensated kernel, neither); **Proposition
> LT7**: with a pair potential every turn and every line conserves `P1 + P2`
> exactly, and the energy `Delta P1 . (v1' - v2')` is stored in `V` in the
> mean. Proved in Lean; measured in David Cyganski's cosine basin, `+0.320`
> from events against `-0.315` in flight. Open: an energy ledger per turn
> (LT-SP3).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [The short answer](#1-the-short-answer)
2. [Stueckelberg and Feynman](#2-stueckelberg-and-feynman)
3. [David Cyganski's slides](#3-david-cyganskis-slides)
4. [Cartan's equations of motion: where and when](#4-cartans-equations-of-motion-where-and-when)
5. [A toy: lines as level sets of the cumulative distribution](#5-a-toy-lines-as-level-sets-of-the-cumulative-distribution)
6. [A Wigner function: the first excited state with a cubic term](#6-a-wigner-function-the-first-excited-state-with-a-cubic-term)
7. [The analogy and where it stops](#7-the-analogy-and-where-it-stops)
8. [A world with a direction: equations of motion](#8-a-world-with-a-direction-equations-of-motion)
9. [Conclusion](#9-conclusion)
10. [Open items](#10-open-items)
11. [Verification](#11-verification)
12. [Sources](#12-sources)
13. [Addendum: a turn as a moving mirror](#13-addendum-a-turn-as-a-moving-mirror)

## 0. What this note asks, settles and leaves open

**A tutorial step on the branch.** Step 27
([`flux_lines_and_identity.md`](flux_lines_and_identity.md), prefix FL) started a
branch that follows the time-reversed reading of David Cyganski's slides. This
note continues it. Its first half (§1 to §7) is a tutorial: it explains step
27's folds through Stueckelberg and Feynman, the slides and Cartan's equations
of motion, with two worked examples, for a reader who has not met them. Its
second half (§8, §9) is a new step: it gives each world a direction in time and
finds equations of motion for the ladder's events. The relation to the other
readings is kept in the table of §7 and in the readings of a turn, LT3(b).

**Asks.** Two questions of Bill Page, 9 December 2026: the folds of FL7 look
surprising, the more so in a non-relativistic setting, so how do they come out
of Cartan's equations of motion? And can the lines be given Stueckelberg-like
equations of motion in a monotonic parameter, a "simulation time"?

**Inherits.** FL1, FL4 to FL10 of step 27; P1 of step 4; the emissive and
absorptive realisations of an event
([`../supplement/emission_and_absorption.md`](../supplement/emission_and_absorption.md));
the event-driven model and Proposition X5 of
[`../supplement/poisson_kicks_and_pair_branching.md`](../supplement/poisson_kicks_and_pair_branching.md);
the conventions of [`docs/NOTATION.md`](../NOTATION.md):
$`E = \mathbb R_t\times T^*Q`$, $`\theta = p\,dq - H\,dt`$,
$`\omega = \sum_i dq^i\wedge dp_i`$, $`\mu = \omega^n/n!`$,
$`\mathrm{vol}_E = dt\wedge\mu`$.

**Settles.** Lemma LT1 and its corollary (a restatement of FL4(c) in the
language of slices); the two examples of §5 and §6; Definition LT2 and
Propositions LT3 and LT4 (§8); in the addendum (§13), Propositions LT5 to LT7, the
energy and momentum of a turn.

**Corrects** one framing. That a *world* reverses its direction in time is not
a conclusion of step 27 but one of its three identity rules, rule (L) of FL9.
What step 27 derives is that the *line field* of $`\Omega_W`$ folds; FL10(a)
shows that rules (L), (T) and (P) give the same current, so no observable
decides between them. §8 makes the same point for discrete events: the four
readings of a turn change $`W`$ alike (LT3(b)).

**Leaves open.** LT-SP1 to LT-SP3 (§10). LT3 takes up FL-SP2 for discrete
events: with the ladder's events, the vertex of a turn is the parent.

**Companions.** `src/demo_flux_lines_tutorial.py` prints every number in §1 to
§7 and draws figures 1 to 4; `src/demo_directed_worlds.py` does the same for §8
and figure 5; `lean/Wpmw/DirectedWorlds.lean` proves the statements of §8 that
do not depend on a run.

---

## 1. The short answer

Three points carry most of the surprise away.

1. **Relativity is not the ingredient.** Stueckelberg's picture needs a
   conserved current on a space that contains time, and a density that can
   change sign. The Klein–Gordon density has both; the Schrödinger density
   $`\lvert\psi\rvert^2`$ does not, which is why ordinary non-relativistic
   quantum mechanics shows nothing like it. The Wigner function, on extended
   phase space, has both again.
2. **A line is a curve, not a motion.** The equation of motion fixes a
   direction at each point. Saying *when* the line is at each point is a second
   step, the choice of a clock, and it fails exactly where the line lies in a
   slice of fixed time. §4 shows that this happens where $`W = 0`$ and the
   quantum current does not vanish.
3. **The reversal is a reading.** "One world that turns back" and "two worlds
   born at one point" are two names for the same fold (FL10).

Feynman's own picture for point 2 is a road seen from a low-flying aircraft.
The pilot first sees one road, then three, then two of the three meet and
vanish and one is left; only then does he realise he has crossed a single road
that doubles back on itself (Feynman 1949, §1). Laboratory time is the pilot's
heading. The road is the line; the slices of fixed time are what the pilot sees
below him at each moment.

---

## 2. Stueckelberg and Feynman

**Stueckelberg (1941).** Stueckelberg described a classical charged particle
by an event $`x^\mu(\tau)`$ in spacetime, moved by a parameter $`\tau`$ that
is *not* the coordinate time $`t = x^0/c`$. Along the path, $`dt/d\tau`$ is
proportional to the particle's energy, and nothing in the equations stops
that energy from changing sign when the particle is driven by a strong enough
field. Where it does, $`t(\tau)`$ has an extremum and the path turns back in
$`t`$. Read in laboratory time, a minimum of $`t`$ is the creation of a pair
and a maximum is an annihilation; the piece of path between them, run
backward in $`t`$, is seen as the antiparticle, its charge read with the
opposite sign because the path crosses each slice the other way. One path
accounts for three particles on a slice that crosses the doubled part.
Figure 1 is a drawing of such a path.

![A Stueckelberg line](https://raw.githubusercontent.com/billpage/wpmw/output/figures/tutorial_stueckelberg_line.png)

**Figure 1.** *One line in $`(t, x)`$, parametrised by $`\tau`$: red where
$`dt/d\tau > 0`$, blue where it is negative. The three dashed slices cross it
1, 3 and 1 times; on the middle one, two crossings run forward and one
backward, a net count of 1. Read forward in $`t`$: a pair is born at the
minimum of $`t`$ (upward triangle), and its backward member meets the
original particle at the maximum (downward triangle) and both disappear.*

**Feynman (1949).** Feynman made the same reading the basis of a calculus. A
positron is an electron whose path runs backward in time; one solution of the
Dirac equation, carried by the propagator forward for positive energies and
backward for negative ones, describes scattering, pair creation and
annihilation together. He credited the idea to a telephone call from Wheeler in
1940, in which Wheeler suggested that all electrons might be one electron
running back and forth in time (Feynman 1965). Feynman kept only the part he
could use: a positron is the backward section of an electron's world line.

**What the picture needs.** Write a conserved current on spacetime as
$`(\rho, j)`$ with $`\partial_t\rho + \nabla\cdot j = 0`$. Its field lines are
the integral curves of the vector field $`\rho\,\partial_t + j\cdot\nabla`$,
and along a line $`dt/ds = \rho`$. So a line turns in time only where
$`\rho`$ changes sign while $`j`$ does not vanish.

| theory | density $`\rho`$ | sign | lines turn in time? |
|---|---|---|---|
| Schrödinger, on $`(t, x)`$ | $`\lvert\psi\rvert^2`$ | $`\ge 0`$ | never: lines are graphs over $`t`$ (Bohm trajectories) |
| Klein–Gordon, on $`(t, x)`$ | $`\frac{i\hbar}{2mc^2}(\phi^*\partial_t\phi - \phi\,\partial_t\phi^*)`$ | sign of the energy | yes: Stueckelberg and Feynman |
| Wigner, on $`E = (t, q, p)`$ | $`W`$ | either | yes: step 27 |

For a Klein–Gordon plane wave with energy $`E`$ the density is
$`(E/mc^2)\lvert\phi\rvert^2`$, so its sign is the sign of the energy, which is
Stueckelberg's $`dt/d\tau`$ again. Relativity supplies the negative densities
in the second row. In the third row they come from interference: $`W`$ is
negative wherever coherences between parts of the state outweigh the
populations. The mechanism of the turn is the same in both rows.

---

## 3. David Cyganski's slides

The slides *Wigner Particle Interactions* (the Sozi presentation *Wigner
Collisions Diagram* in the project files, not in this repository) read one
diagram in five ways. What follows is this note's reading of them.

- **Slide 4, the diagram.** Time runs to the right and position up. Two red
  lines (positons) enter and two leave; between them a green segment
  (a negaton) is drawn, and the slide counts the measurable particles on four
  vertical slices as $`2`$, $`3 - 1`$, $`3 - 1`$, $`2`$. This is the count of
  figure 1, one line per particle and a sign per crossing.
- **Readings (1) and (3), slides 5 to 9.** The green segment is a world of
  sign $`-1`$ running forward in time: in (1) a parent spawns a positon and a
  negaton with momenta $`\pm\delta p`$; in (3) an existing pair has one member
  diverted. These are the readings the compensated ladder followed (steps 2
  to 26).
- **Reading (2), slide 7.** A particle running backward in time meets a
  forward particle and is flipped into a forward particle, its momentum
  reflected about the other's. The green segment is a red line drawn with its
  arrow reversed.
- **Reading (4), slides 12 and 13, and 18 to 23.** The backward particle
  "edits the time line": slide 12 sets a *simulation time*, along which the
  reversed particle's path loops back, beside a *real time*, in which an
  observer sees only a jump in the forward particle's momentum. Slide 13
  redraws the whole diagram as edits made by negatons that travel from the
  future to the past; slides 18 to 23 explain how such a negaton is launched,
  by time-reversing the spawning diagram.
- **Reading (5), slides 14 and 15,** the phase-space crystal, is the one
  followed in [`phase_space_crystal_lattice_supplement.md`](../supplement/phase_space_crystal_lattice_supplement.md).
- **Slide 28** points to Drummond and Reid's objective field theory, in which
  forward- and backward-time stochastic equations are solved together.

Slide 12's two clocks are Stueckelberg's two times. *Simulation time* is the
parameter $`\tau`$ of §2, and the parameter $`s`$ along a line of step 27;
*real time* is $`t`$. A loop in simulation time is a fold in real time.

Between readings (1) and (2) only the arrow on the green segment changes.
The count on every slice is the same, because a world of sign $`-1`$ running
forward and a world of sign $`+1`$ running backward are the same current
(FL10(b)). The slides draw that statement; step 27 proves it for $`W`$.

What the slides have and step 27 lacks is the *vertex*. In readings (2) and (4)
the backward particle turns where it meets another particle; in step 27 a
line turns on the nodal set, where there is no density at all (FL §4.1,
open item FL-SP2).

---

## 4. Cartan's equations of motion: where and when

**Cartan's form of mechanics, recalled.** On extended phase space $`E`$, of
dimension $`2n + 1`$, Cartan's equation of motion for a vector field $`X`$ is

```math
i_X\,d\theta = 0 .
```

The 2-form $`d\theta`$ has rank $`2n`$, so its kernel is one line at each
point: the equation fixes the *direction* of the motion and nothing else. A
second condition, the clock,

```math
dt(X) = 1 ,
```

fixes the *length* of $`X`$, so that its integral curves are parametrised by
$`t`$. In the words of the Oziewicz project's tutorial
([CM §1](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_mechanics.md#1-the-idea-in-one-picture)),
$`d\theta`$ says where and $`dt`$ says when. The clock can be imposed only
where $`dt(X) \ne 0`$, that is, where the line is not tangent to the slice of
fixed time. Everything in this section is about when that fails.

**Volume forms.** On phase space $`T^*Q`$, with coordinates
$`q^1, \dots, q^n, p_1, \dots, p_n`$, the symplectic form
$`\omega = \sum_i dq^i\wedge dp_i`$ has the top power

```math
\mu = \frac{\omega^n}{n!} = dq^1\wedge dp_1\wedge\cdots\wedge dq^n\wedge dp_n ,
```

the Liouville volume form (the $`n!`$ cancels the $`n!`$ orderings of the
commuting factors $`dq^i\wedge dp_i`$). Integrated over a region of phase space,
$`\mu`$ gives its volume: it is the measure $`dq\,dp`$ against which a Wigner
function is normalised, $`\int W\mu = 1`$. On extended phase space $`E`$, of
dimension $`2n + 1`$, the volume form is $`\mathrm{vol}_E = dt\wedge\mu`$, the
element $`dt\,dq\,dp`$. A slice $`t = \mathrm{const}`$ has dimension $`2n`$, so
any $`2n`$-form restricted to it is a multiple of $`\mu`$, and that multiple is
the density an observer at that time sees.

**The equation as a flux form.** The kernel of $`d\theta`$ is also the kernel
of the $`2n`$-form $`(-d\theta)^n/n!`$, and by FL1(a) that form is
$`i_{X_H}\mathrm{vol}_E`$, with
$`X_H = \partial_t + \partial_p H\cdot\partial_q - \partial_q H\cdot\partial_p`$.
Any $`2n`$-form $`i_X\mathrm{vol}_E`$ with $`X \ne 0`$ has the line of $`X`$ as
its kernel (FL4(b)), so the classical motions, the Liouville density
$`W(-d\theta)^n/n!`$ and the Wigner flux form $`\Omega_W = i_{X_W}\mathrm{vol}_E`$
are all of one kind: a vector field folded into a $`2n`$-form whose lines are
its integral curves. The forms differ only in the vector field.

**Lemma LT1 (the slice lemma).** *For any vector field $`X`$ on $`E`$, the
restriction of $`i_X\mathrm{vol}_E`$ to a slice $`t = \mathrm{const}`$ is*

```math
\bigl(i_X\mathrm{vol}_E\bigr)\big|_{t = \mathrm{const}} = dt(X)\,\mu .
```

*Proof.* $`i_X(dt\wedge\mu) = dt(X)\,\mu - dt\wedge i_X\mu`$, and the second
term contains $`dt`$, which vanishes on the slice. $`\square`$ (Part A1 checks
it for $`n = 1, 2`$ and a general $`X`$.)

**Corollary.** *A line of $`i_X\mathrm{vol}_E`$ is tangent to the slice at a
point where $`X \ne 0`$ exactly when the form, restricted to the slice,
vanishes there. Where it changes sign along the line, the line turns in time.*

In words: an observer who sees only one slice sees the form as a density
$`dt(X)\,\mu`$; the line turns where that density is zero but the form is not.

**Classical: never.** For $`X = X_H`$ the restriction is $`\mu`$ itself
(Part A2), which is nowhere zero. No classical motion is ever tangent to a time
slice, which is why Cartan could always choose the clock $`dt(X) = 1`$. With a
density, $`W(-d\theta)^n/n!`$ restricts to $`W\mu`$, which does vanish on the
nodal set $`N = \{W = 0\}`$; but there the whole form vanishes, the vector
field $`W X_H`$ is zero, and there is no line to turn. A classical node is
carried along the motions and no line crosses it (FL1, FL7(e)).

**Wigner: on the nodal set.** By FL5,

```math
X_W = W\,X_H + J^Q_P\cdot\partial_P ,\qquad
\Omega_W = W\,\frac{(-d\theta)^n}{n!} + i_{J^Q_P\cdot\partial_P}\,\mathrm{vol}_E ,
```

where $`J^Q_P`$ is the quantum part of the momentum current. The added form
$`i_{J^Q_P\cdot\partial_P}\mathrm{vol}_E = -dt\wedge i_{J^Q_P\cdot\partial_P}\mu`$
has $`dt`$ in every term, so the slice still sees only $`W\mu`$ (Lemma LT1, with
$`dt(X_W) = W`$). On $`N`$ the first term of $`\Omega_W`$ is zero and the second
is not, wherever $`J^Q_P \ne 0`$. So on $`N`$ a line exists and lies in the
slice, moving purely in momentum (FL7(b)). Crossing $`N`$ transversally,
$`dt(X_W) = W`$ changes sign and the line turns in time (FL7(a)).

Figure 2 draws this in an exact local model. Near a point of $`N`$, at fixed
$`X`$, take $`W = \alpha\,u`$ with $`u = P - f\,t`$, so that the node moves with
the classical force $`f`$, and a constant quantum current $`J^Q_P = J_0`$. Then
$`X_W = W(\partial_t + f\,\partial_P) + J_0\,\partial_P`$ satisfies the
continuity equation exactly, and $`t - \alpha u^2/(2J_0)`$ is constant along it:
every line is a parabola with its vertex on $`N`$, a minimum of $`t`$ when
$`J_0\,\partial_P W = J_0\alpha > 0`$. Without the quantum current, $`u`$ is
constant along the flow and the lines run parallel to $`N`$ (Part D of the
first demo).

![The anatomy of a fold](https://raw.githubusercontent.com/billpage/wpmw/output/figures/tutorial_fold_anatomy.png)

**Figure 2.** *The derivation in one picture, in the $`(t, P)`$ plane at fixed
$`X`$ ($`\alpha = 1`$, $`f = 0.6`$, $`J_0 = 0.25`$). Shading: the sign of $`W`$;
black: the nodal line $`N`$; dashed: a slice $`t = \mathrm{const}`$, with the
density it sees, $`W\mu`$, drawn sideways (red where $`W > 0`$, blue where
$`W < 0`$). Arrows at sample points: the classical part $`W X_H`$ (grey), the
quantum part $`J^Q_P\,\partial_P`$ (green) and their sum $`X_W`$ (black,
dashed). (a) Classical: $`X = W X_H`$ shrinks to zero on $`N`$; the lines run
parallel to $`N`$, forward where $`W > 0`$ and backward where $`W < 0`$, and
never meet it. (b) Wigner: on $`N`$ only the green arrow is left, so $`X_W`$
points along $`\partial_P`$, inside the slice. The heavy line has its vertex
exactly there: it is tangent to the slice, and on either side $`dt(X_W) = W`$
has opposite signs, so it turns in time.*

That is the whole derivation. Cartan's equation still says *where*: the
kernel of $`\Omega_W`$ is a regular line field wherever $`X_W \ne 0`$. What
fails is *when*. Normalising the line by $`dt(X) = 1`$ would divide by $`W`$,
which is the singular velocity $`J/W`$ of Oliva, Kakofengitis and Steuernagel
(2018). The natural parameter is instead $`s`$ with $`dt/ds = W`$: Stueckelberg's
$`\tau`$, slide 12's simulation time.

**Why the quantum current does not vanish where $`W`$ does.** The classical
current $`W(\partial_p H, -\partial_q H)`$ is a density times a velocity, like
the flow of traffic: where there are no cars, nothing flows. The quantum part
is not of that form. In one dimension its first term is

```math
J^Q_P = \frac{\hbar^2}{24}\,V'''(X)\,\partial_P^2 W + O(\hbar^4) ,
```

a current set by the *curvature* of $`W`$ in momentum, as Fick's current is set
by a slope: it flows through a point where the density is zero as long as the
density is curved there. The exact form makes the same point without a series:
$`J_P`$ is the Wigner transform of the force averaged along the whole chord
from $`X - Y`$ to $`X + Y`$ (FL5), so it reads the density matrix away from the
point and does not see that $`W`$ happens to vanish at it. Two consequences:
there are no folds when $`V''' = 0`$, that is for $`\deg V \le 2`$ (FL7(e));
and a fold is a quantum effect of the same order as the first Moyal correction.

**Which way it turns.** Near a point of $`N`$ where the line crosses, expand
$`t`$ along the line:

```math
t - t_* = \frac{\partial_P W}{2\,J^Q_P}\,(P - P_*)^2 + O\bigl((P - P_*)^3\bigr)
```

(Part A4, from the toy of §5; FL7(d) in another parametrisation). It is a
minimum of $`t`$, a *birth*, when $`J^Q_P\,\partial_P W > 0`$, that is when
the current carries lines from $`W < 0`$ into $`W > 0`$, and a maximum, an
*annihilation*, otherwise (FL7(c)). Read forward in $`t`$, the two halves of
a line leave the birth point as $`P - P_* = \pm\sqrt{2J^Q_P(t - t_*)/\partial_P W}`$:
a positon on the side $`W > 0`$ and a negaton on the side $`W < 0`$, at the
same position and with the same phase (FL6).

---

## 5. A toy: lines as level sets of the cumulative distribution

The geometry of a fold is easiest to see with one coordinate fewer. Take any
signed density $`W(t, p)`$ on the plane of time and momentum with
$`\int W\,dp = 1`$ at every $`t`$, and let

```math
F(t, p) = \int_{-\infty}^{p} W(t, p')\,dp' ,\qquad J = -\partial_t F .
```

Then $`\partial_t W + \partial_p J = 0`$ identically: $`F`$ is a stream
function, and $`F`$ is the cumulative distribution of $`W`$. Along the vector
field $`X = W\partial_t + J\partial_p`$, $`dF(X) = W\,\partial_t F + J\,\partial_p F = -WJ + JW = 0`$,
so **the lines are the level sets $`F = c`$**.

- If $`W \ge 0`$, $`F(t, \cdot)`$ increases from 0 to 1, each level is reached
  once, and the line $`F = c`$ is the curve of the $`c`$-quantile: a graph over
  $`t`$. (Bohm trajectories in one dimension are such quantile curves of
  $`\lvert\psi\rvert^2`$, which is why they never cross or turn.)
- If $`W`$ dips below zero, $`F(t, \cdot)`$ rises, falls and rises again, and
  a level in the dip is reached three times: twice where $`F`$ increases (the
  line runs forward, $`W > 0`$) and once where it decreases (backward,
  $`W < 0`$). These are Feynman's three roads.
- The net count of crossings of any level $`0 < c < 1`$ is $`+1`$ on every
  slice, because $`F`$ goes from 0 to 1. So a line that enters at $`t = 0`$
  carries one unit of probability through every slice, however often it turns.
- A line turns where it has a vertical tangent in the $`(t, p)`$ plane:
  $`\partial_p F = W = 0`$, on the nodal set. Expanding
  $`F = c + F_t\,\delta t + \tfrac12 F_{pp}\,\delta p^2`$ with $`F_t = -J`$ and
  $`F_{pp} = \partial_p W`$ gives the fold formula of §4.

The example drawn in figure 3 is

```math
W = \frac{e^{-p^2/2}}{\sqrt{2\pi}} - a(t)\,(1 - u^2)\,e^{-u^2/2},\qquad
F = \Phi(p) - a(t)\,(p - p_0(t))\,e^{-u^2/2},\qquad
u = \frac{p - p_0(t)}{s} ,
```

with $`\Phi`$ the standard normal distribution function,
$`a(t) = 0.75\sin(\pi t/10)`$, $`p_0(t) = -0.6 + 0.12\,t`$ and $`s = 0.6`$.
The negative region opens at $`t = 1.61`$ and closes at $`t = 8.39`$.

![Lines as level sets](https://raw.githubusercontent.com/billpage/wpmw/output/figures/tutorial_quantile_lines.png)

**Figure 3.** *(a) $`W(t, p)`$ with $`W = 0`$ in black and the 40 lines
$`F = (k - \tfrac12)/40`$; red where a line runs forward, blue where it runs
backward, births (upward triangles, minima of $`t`$) on the lower edge of the
negative region and annihilations (downward triangles) on the upper edge.
(b) $`F`$ on the slice $`t = 5`$ with three levels: the lowest and highest
are crossed once, the middle one three times, two forward (circles) and one
backward (square).*

Read figure 3a forward in time, line by line. A line enters from the left in
$`W > 0`$ and runs on to the upper edge of the negative region (an
annihilation). Earlier, on the lower edge, the same line was born: one half
runs forward, below, and carries on to the right; the other half, blue, runs
up through the negative region, *forward in laboratory time as a negaton*,
and meets the incoming half at the upper edge, where both end. It is figure 1
drawn in $`(t, p)`$, and slide 4 drawn in momentum rather than position.

The numbers (Part B): 24 folds among the 40 lines, 12 births and 12
annihilations; at every fold $`\lvert W\rvert`$ is below
$`2.7\times10^{-3}`$ of its maximum (the contour tracer's tolerance), and at
all 24 the sign of $`J\,\partial_p W`$ is the one §4 predicts. On the slices
$`t = 1, 3, 5, 7, 9`$ every level has net count $`+1`$, and 0, 3, 6, 3 and 0
levels are crossed three times. The negative mass $`M(t) = \int\max(-W, 0)\,dp`$
satisfies $`dM/dt = B - A`$ (FL8) to a relative error of $`1.4\times10^{-3}`$,
and the two halves leaving a birth separate as $`(t - t_*)^{0.4999}`$, with the
prefactor of §4 good to $`10^{-5}`$ at $`t - t_* = 10^{-6}`$.

**What the toy is and is not.** It is not a Wigner function evolving under a
Hamiltonian; it is any signed density with a fixed integral, and that is all
the geometry of a fold uses. It is the local picture of step 27, though: on
$`N`$ the line of $`\Omega_W`$ moves purely in $`P`$ at fixed $`X`$ (FL7(b)),
so near a fold the line lives in a $`(t, P)`$ plane, as here. The momentum
*marginal* $`\int W\,dX = \lvert\tilde\psi(P)\rvert^2`$ is never negative, so
folds need the full phase space: they are not visible in any one marginal.

---

## 6. A Wigner function: the first excited state with a cubic term

A real case, exact. With $`\hbar = m = 1`$, the first excited state of the
oscillator has

```math
W_1(x, p) = \frac{1}{\pi}\bigl(2(x^2 + p^2) - 1\bigr)\,e^{-(x^2 + p^2)} ,
```

negative inside the node circle $`x^2 + p^2 = \tfrac12`$. Put it in the
potential $`V = x^2/2 + \kappa x^3/6`$ at $`t = 0`$. Since $`V''' = \kappa`$
and every higher derivative vanishes, the Moyal current stops after one term
and the quantum current is exactly
$`J^Q_P = (\kappa/24)\,\partial_p^2 W_1`$. On the node, with
$`(x, p) = (\cos\varphi, \sin\varphi)/\sqrt2`$ (Part A5):

```math
J^Q_P = \frac{\kappa\,e^{-1/2}}{6\pi}\cos 2\varphi ,\qquad
J^Q_P\,\partial_p W_1 = \frac{2\kappa\,e^{-1}}{3\pi^2}\,p\,(1 - 4p^2) .
```

The current on the node is vertical and not zero, so lines cross the node
there, and by §4 the crossings are births where $`p(1 - 4p^2) > 0`$ and
annihilations where it is negative (for $`\kappa > 0`$). The birth flux and
the annihilation flux are equal,

```math
B = A = \frac{\kappa\,(4 - \sqrt2)\,e^{-1/2}}{18\pi} = 0.0277\,\kappa ,
```

so $`dM/dt = 0`$ at $`t = 0`$ while lines are born on three arcs of the node and
annihilated on the other three. With $`\kappa = 0`$ the state is stationary and nothing crosses its node,
the statement G2/V1 that negativity held in a harmonic trap is transported,
not made.

![Births and annihilations on a node circle](https://raw.githubusercontent.com/billpage/wpmw/output/figures/tutorial_fock_cubic.png)

**Figure 4.** *$`W_1`$ with its node circle coloured by the sign of
$`J^Q_P\,\partial_p W_1`$ for $`\kappa = 1`$: green arcs are births, purple
arcs annihilations. Arrows: the quantum current on the node, vertical
everywhere; it points out of the negative disc on the birth arcs and into it
on the annihilation arcs.*

For lines traced through a time-dependent case, a packet in the
Pöschl–Teller well that turns 30 times in 12 time units, see figures 2 and 3
of step 27.

---

## 7. The analogy and where it stops

| Stueckelberg and Feynman | step 27 |
|---|---|
| spacetime $`(t, x)`$ | extended phase space $`E = (t, q, p)`$ |
| conserved current $`(\rho, j)`$ | flux form $`\Omega_W`$, closed (FL4) |
| parameter $`\tau`$, not the coordinate time | parameter $`s`$ of a line; slide 12's simulation time |
| $`dt/d\tau`$ proportional to the energy | $`dt/ds = W`$ (FL4(c)) |
| the field that turns the path | the quantum current $`J^Q_P`$, set by $`V'''`$ and the chord (FL5) |
| pair creation at a minimum of $`t`$ | birth: $`J^Q_P\,\partial_P W > 0`$ on $`N`$ (FL7(c)) |
| positron, the backward section | negaton in rule (L), the backward section |
| phase $`e^{-iEt/\hbar}`$ continuous along the path | P1's clock continuous along the line, winding at $`L/\hbar`$ per unit $`t`$ on both halves (FL6) |
| three particles on a slice, net one | three crossings on a slice, net one (§5) |

Where it stops:

- **A negaton is not an antiparticle.** The sign of $`W`$ is not a charge and
  is not observed on its own; a negaton is a world of sign $`-1`$
  ([glossary](../GLOSSARY.md#positon-negaton)). The analogy is between the
  *geometry* of the currents, not between what is conserved.
- **No vertex.** In quantum electrodynamics the path turns at an interaction
  with the field; in step 27 it turns at an empty point of $`N`$, and the
  chord-mean current there plays the part of the mediator (FL §4.1, FL-SP2).
- **No dynamics in the parameter.** Stueckelberg gave $`\tau`$ its own
  equations of motion. Here $`s`$ is only a parameter of an unparametrised
  curve; the lines are drawn from a state that is already known (FL10(d)).
  §8 gives the ladder's discrete events such equations, with the vertex at the
  parent.
- **The reading is optional.** Rules (L), (T) and (P) of FL9 give one current
  (FL10). "A world runs backward in time" is rule (L); "two worlds are born" is
  rule (T); "an aligned pair is ionised" is rule (P), the compensated ladder's.

---

## 8. A world with a direction: equations of motion

§7 leaves two gaps, the vertex and the dynamics in the parameter. Both close if
the sign of $`dt/d\tau`$ belongs to the world, as it belongs to the particle in
Stueckelberg's model (its energy) and to the body in the Oziewicz project (an
observer's reading of the body's clock), and not to the field $`W`$ where the
world happens to be.

**Why the sign must belong to the world.** The lines of §4 can be written as a
flow in a parameter $`\tau`$ with Stueckelberg's construction: add a momentum
$`p_t`$ conjugate to $`t`$ and take a Hamiltonian $`K`$ on its zero set. With
the field as the factor in front, $`K = W p_t + \Phi(t, q, p)`$, Hamilton's
equations on $`K = 0`$ give $`W`$ times the Hamiltonian flow of $`\Phi/W`$
(Part A of the second demo). That flow stops where $`W = 0`$, so it cannot fold:
it is the density-times-velocity current of §4 again. A fold needs a direction
in time that is a variable of the world.

**Definition LT2 (directed world).** *A directed world is a curve in $`E`$ with
a parameter $`\tau`$ that always increases, a direction $`\sigma = dt/d\tau`$
equal to $`+1`$ or $`-1`$ and constant between turns, and P1's clock
$`\theta^w`$. A piece with $`\sigma = +1`$ is a positon run forward; a piece
with $`\sigma = -1`$ is a negaton, read as a positon running backward (FL10(b)).*

**Stueckelberg's construction, in four steps.** (1) The parameter $`\tau`$ is
not the time, so $`t`$ becomes a coordinate like $`q`$ and needs a conjugate
momentum, written $`p_t`$. The world then lives on a space with coordinates
$`(t, q, p_t, p)`$, one dimension more than $`E`$, and moves by Hamilton's
equations in $`\tau`$ for a function $`K`$ on that space:

```math
\frac{dt}{d\tau} = \frac{\partial K}{\partial p_t},\qquad
\frac{dp_t}{d\tau} = -\frac{\partial K}{\partial t},\qquad
\frac{dq}{d\tau} = \frac{\partial K}{\partial p},\qquad
\frac{dp}{d\tau} = -\frac{\partial K}{\partial q} .
```

(2) The choice $`K = \sigma(H + p_t)`$, with $`\sigma = \pm1`$, makes
$`dt/d\tau = \sigma`$: $`\sigma`$ is the factor in front of $`H + p_t`$ (the
*lapse*, as in reparametrisation-invariant mechanics), and it sets how fast
and in which direction $`t`$ advances along $`\tau`$. (3) $`K`$ is constant
along the motion, and only its zero set is used: $`K = 0`$ means
$`p_t = -H`$, so $`p_t`$ is minus the energy and
$`p\,dq + p_t\,dt = p\,dq - H\,dt = \theta`$, the Poincaré–Cartan form. Another
constant value would only add a constant to the energy. (4) Dividing the
equations by $`dt/d\tau = \sigma`$ gives Hamilton's equations in $`t`$ whatever
$`\sigma`$ is.

**Proposition LT3 (equations of motion).** *(a) Between turns a directed world
moves by the Hamiltonian*

```math
K = \sigma\,(H + p_t)
```

*on the surface $`K = 0`$, that is, with $`p_t = -H`$:*

```math
\frac{dt}{d\tau} = \sigma,\qquad \frac{dq}{d\tau} = \sigma\,\frac{p}{m},\qquad
\frac{dp}{d\tau} = -\sigma\,\nabla V(q),\qquad \frac{dp_t}{d\tau} = 0,\qquad
\hbar\,\frac{d\theta^w}{d\tau} = \sigma L .
```

*In laboratory time, $`dq/dt = p/m`$ and $`dp/dt = -\nabla V`$ for either sign:
a piece with $`\sigma = -1`$ follows an ordinary classical trajectory, and
$`\sigma`$ fixes only the order in which $`\tau`$ visits its points. Two maps
flip $`\sigma`$ and take solutions to solutions, both keeping $`K = 0`$:*

- *reversing the parameter, $`(t, q, p)(\tau) \mapsto (t, q, p)(-\tau)`$ with
  $`\sigma \mapsto -\sigma`$: the same points visited in the opposite order. A
  negaton running forward is a positon running backward in this sense
  (FL10(b));*
- *time reversal, $`(t, q, p_t, p, \sigma) \mapsto (-t, q, p_t, -p, -\sigma)`$ at
  the same $`\tau`$: a mirror-image trajectory. It sends $`K`$ to $`-K`$ (because
  $`H`$ is even in $`p`$) and keeps $`dq/d\tau`$.*

*(b) At an event of the ladder, with parent at $`(t_e, X, P')`$ and channel
$`\xi`$, the world arrives (in $`\tau`$) at the momentum where the event puts
$`-1`$ and leaves at the one where it puts $`+1`$:*

```math
P_{\rm out} = 2P' - P_{\rm in},\qquad \sigma_{\rm out} = \pm\,\sigma_{\rm in} .
```

*All four choices of $`(\sigma_{\rm in}, \sigma_{\rm out})`$ change $`W`$ by
$`-1`$ at $`P_{\rm in}`$ and $`+1`$ at $`P_{\rm out}`$: a kink $`(+, +)`$, a
birth $`(-, +)`$, an annihilation $`(+, -)`$ (the absorptive realisation) and a
kink of a world running backward $`(-, -)`$.*

*(c) The reflection commutes with Galilean boosts. In the parent's rest frame a
fold ($`\sigma_{\rm out} = -\sigma_{\rm in}`$) reverses the direction in time and
the momentum relative to the parent together,
$`(\sigma, P - P') \mapsto (-\sigma, -(P - P'))`$: at the event point the
world's direction of motion in $`\tau`$ changes as under the time reversal of
(a), applied in the parent's frame, and the position moves on in $`\tau`$
without a kink. The clock $`\theta^w`$, an integral along the world, is
continuous through the turn; at a birth both halves start with the same phase
(FL6).*

*(d) $`P \mapsto 2P' - P`$ is the Galilean limit of the point reflection of the
world's 4-velocity $`X`$ through the parent's $`Y`$ in velocity space,
$`2\gamma_{XY}Y - X`$ with $`\gamma_{XY} = -g(X, Y)/c^2`$: the result is again a
unit 4-velocity, and its velocity is $`2u - v - 2u(u - v)^2/c^2 + O(c^{-4})`$
for incoming velocity $`v`$ and parent velocity $`u`$.*

*Proof.* (a) Hamilton's equations for $`K`$ with the pairs $`(t, p_t)`$ and
$`(q, p)`$, on $`K = 0`$, where $`p_t = -H`$; the clock rate is FL6 with
$`dt(X) = \sigma`$. For the two maps, write a solution's derivatives at a point;
reversing $`\tau`$ negates all of them at the same point, time reversal negates
$`dt/d\tau`$ and $`dp/d\tau`$ at the point $`(-t, q, -p)`$, and in both cases they
satisfy the equations with $`-\sigma`$ (Part A of the second demo). (b) to (d) are checked in Part A of
`src/demo_directed_worlds.py` (SymPy), and (b), (c) are proved in
`lean/Wpmw/DirectedWorlds.lean` (`four_readings`, `reflect_boost`,
`fold_smooth_in_parent_frame`). For (b), a piece before the turn lies before
$`t_e`$ if $`\sigma_{\rm in} = 1`$ and after it if $`\sigma_{\rm in} = -1`$, a
piece after the turn the other way round, and each contributes its $`\sigma`$
where it lies; the four cases are then a table. $`\square`$

The physical picture is a mirror. The parent is a mirror that moves with the
parent's velocity, and it reflects a world's momentum as a wall reflects a
ball. A fold reflects the world's arrow of time as well, so that in the
parent's frame the world simply continues along the time-reverse of its own
motion. Whether the arrow turned (a fold) or not (a kink) is invisible in
$`W`$: that is FL10, and it is why the slides can read one event in several
ways. In (d), $`2\gamma_{XY}Y - X`$ is the image $`BY`$ of MC1(3) in the
Oziewicz project, with $`B`$ the boost that carries $`X`$ to $`Y`$.

**Proposition LT4 (what a directed world carries).** *The net count of crossings
of a slice by a directed world depends only on its two ends. A world from
$`t = 0`$ to $`t = T`$ carries $`+1`$ through every slice between, however often
it turns; a world with both ends at $`t = T`$ (a loop launched from the future)
or with no ends (a closed loop) carries $`0`$. So if $`W(0) \ge 0`$ is sampled
by $`N_0`$ positons, the directed worlds are exactly $`N_0`$ carriers and some
loops, the loops from the future are as many as the negatons at $`T`$, and the
positons at $`T`$ number $`N_0`$ plus that.*

*Proof.* A piece run from $`t_k`$ to $`t_{k+1}`$ crosses the slice $`t = s`$
with the count $`[t_k < s] - [t_{k+1} < s]`$, and the sum over the pieces
telescopes (`net_crossing` in Lean). A carrier starts at $`t = 0`$ on a positon
of the initial sample. Every other end is at $`t = T`$, a positon if the world
leaves forward and a negaton if it arrives backward, and a loop from the future
has one of each. $`\square`$

So the signed population can grow while the number of worlds that carry
probability does not change: every extra positon–negaton pair is the two ends
of one loop. This is the bookkeeping of FL §5 for the smooth lines, now for the
ladder's discrete events.

**The run.** Part B of `src/demo_directed_worlds.py` takes the event-driven
model of [`poisson_kicks_and_pair_branching.md`](../supplement/poisson_kicks_and_pair_branching.md):
$`V = \omega^2x^2/2 + V_1\sin kx`$ with $`\omega = 0.4`$, $`V_1 = 0.5`$, $`k = 1`$,
$`\hbar = m = 1`$, a Gaussian at rest at $`x_0 = 6`$, and $`N_0 = 40\,000`$
positons. A parent fires at rate $`V_1\lvert\cos kx\rvert`$ and two children of
opposite sign are born at $`P' \pm k/2`$; opposite signs in one cell of
$`0.25\times0.125`$ are cancelled every $`0.05`$. Every birth and cancellation is
logged with the worlds it joins. At $`t = 6`$ the ensemble's position and
momentum marginals are within $`0.030`$ and $`0.035`$ (in $`L^1`$) of the exact
Schrödinger ones, against a sampling floor of $`0.017`$ and $`0.018`$; the excess is
the cancellation bias of Proposition X5. Part C joins every birth at the start
of its two children and every cancellation at the end of its two worlds:

- 84 675 births and 81 400 cancellations join 209 350 signed pieces into
  43 280 directed worlds, every one consistently oriented: 40 000 carriers,
  as many as the initial positons $`N_0`$; 3 275 loops from the future, as many
  as the negatons at $`t = 6`$; and 5 closed loops.
- On six slices the directed worlds reproduce the signed ensemble cell by cell
  exactly, with net count $`+1`$ for every carrier and $`0`$ for every loop.
- A carrier turns 3.95 times on average (at most 28); 81 per cent turn at least
  once; on average a carrier spends 1.9 per cent of its $`\tau`$ running
  backward, at most 37 per cent.
- At every birth $`P_{\rm in} + P_{\rm out} = 2P'`$ to $`9\times10^{-16}`$, and
  $`\sigma(P - P')`$ is unchanged to $`4\times10^{-16}`$.
- A cancellation is a turn with no parent: a maximum of $`t`$ at which the world
  jumps within one cell (mean $`\lvert\Delta p\rvert = 0.042`$). Of the
  carriers' 79 098 backward pieces, 73 351 are shorter than one
  synchronisation interval: a cancellation followed at once by a birth, which
  seen from outside is a kink, reading (4)'s "discontinuous momentum change".

![Directed worlds](https://raw.githubusercontent.com/billpage/wpmw/output/figures/directed_worlds.png)

**Figure 5.** *Directed worlds joined from the run. (a) A carrier with six turns
in $`(t, p)`$, its pieces numbered in $`\tau`$ order (the short pieces 2, 4 and
5 are not numbered): it runs forward to $`t = 5.6`$, back to $`t = 1.4`$ and
forward again to $`t = 6`$. Dots are parents at births, with the reflection
drawn dotted; crosses are cancellations. (b) The same world in $`(t, x)`$: no
jump in position at a birth. (c) A loop from the future: it arrives backward at
$`t = 6`$, turns forward at a birth at $`t = 0.35`$, makes a kink near
$`t = 1.35`$ (a cancellation and at once a birth), and leaves at $`t = 6`$.
(d) The momentum marginal at $`t = 6`$ against Schrödinger's.*

**The clock.** In the Oziewicz project a body is a pair $`(X, \alpha)`$ with
$`\alpha(X) = 1`$ (CM §12), and an observer with clock $`\beta`$ reads one tick of
the body as $`\beta(X)`$; for two bodies this is the groupoid factor
$`\gamma_{YX} = \mathrm{clock}_Y(X)`$ of MC0. So $`\sigma = dt(X)/\alpha(X)`$ is
that factor for the laboratory's clock, here allowed to be negative. A body
enters Oziewicz's algebra of observers as the idempotent
$`X\otimes\mathrm{clock}_X`$, and since the clock is linear in $`X`$ the pair
$`(-X, -\alpha)`$ gives the same idempotent: his algebra does not tell a body
from its time reverse, as FL10(b) does not tell a positon running backward from
a negaton running forward. For a free world, CM §8 gives
$`-mc^2\alpha = \theta - mc^2\,dt + O(v^3)`$, so P1's clock is
$`\hbar\,\theta^w = mc^2(t - t_{\rm proper})`$ to that order: the ladder's phase
clock is Oziewicz's proper-time clock with the rest-energy term removed.

**What this completes, and what it does not.** One world now has an equation of
motion in $`\tau`$ (LT3(a)), a local law at an event with a vertex at the parent
(LT3(b) to (d)), and a conserved charge (LT4); the readings of the slides are
choices of $`\sigma`$ at a turn, and the "vertex" row of FL §4.1 is filled by the
parent. What it does not give is a rate in $`\tau`$. A parent fires at
$`\lvert\Theta(X, \xi)\rvert`$ per unit of laboratory time. In $`\tau`$ order, a
world running backward would have to reach the parent's position at the event
time with momentum exactly $`P' - \xi`$, which has probability zero unless the
event itself launched it. So the histories are generated in laboratory time and
only read in $`\tau`$. A dynamics that runs in $`\tau`$ alone would have to be
consistent across the whole interval, retrocausally: the "edits" of slides 12
and 13, and the structure of Drummond and Reid's forward–backward equations
(open item LT-SP1, §10). And half the turns of the run are cancellations, which have
no parent; realising the maxima of $`t`$ as catalysed absorptions would make
every turn a reflection at a parent (LT-SP2).

---

## 9. Conclusion

The fold of step 27 is Stueckelberg's turn in time, and it needs no
relativity: a conserved current whose density changes sign is enough, and the
Wigner function supplies one on extended phase space. Cartan's equation of
motion fixes the line; the clock $`dt`$ cannot be imposed where the form, seen
in a slice, vanishes while the current does not, and there the line turns
(LT1). Given to each world as its own variable, the direction in time gives the
ladder's events equations of motion in Stueckelberg's form:

```math
\frac{dt}{d\tau} = \sigma,\quad \frac{dq}{d\tau} = \sigma\,\frac{p}{m},\quad
\frac{dp}{d\tau} = -\sigma\,\nabla V,\quad \hbar\,\frac{d\theta^w}{d\tau} = \sigma L;
\qquad\text{at a parent: } P \mapsto 2P' - P,\ \ \sigma \mapsto \pm\sigma .
```

A world is a classical particle that carries its own arrow of time and its own
clock. Where the potential's residual is not zero, another world, the parent,
acts as a mirror moving with the parent's velocity: it reflects the world's
momentum about its own, and may reflect its arrow of time too. The observable
cannot tell whether the arrow turned, so the slides' readings of one event are
labellings of one history. What carries probability is the number of worlds
that run from the first slice to the last, and that number does not change.
What is still missing is a rule that produces these histories while running in
$`\tau`$ rather than in laboratory time.

---

## 10. Open items

- **LT-SP1.** A rate law in $`\tau`$: can a directed world's turns be drawn while
  following it in $`\tau`$, from quantities local to it and its parent, so that
  the histories are consistent over the whole interval and reproduce the
  ladder's statistics? A backward world meets a given parent at the parent's
  position only with probability zero (compare Lemma CX3 of
  [`../supplement/world_crossings.md`](../supplement/world_crossings.md)), so the
  rule would have to launch worlds and keep them consistent. This is FL-SP2 for
  discrete events, and the question behind slides 12, 13 and 28. Taken up
  in step 29, [`rate_law_in_tau.md`](rate_law_in_tau.md). Step 30
  ([`interacting_lines.md`](interacting_lines.md)) finds that the statistics do not
  need it, because the worlds there interact at equal laboratory time.
- **LT-SP2.** Turns at parents only: with the absorptive realisation of
  [`../supplement/emission_and_absorption.md`](../supplement/emission_and_absorption.md)
  for the maxima of $`t`$ in place of cell cancellation, is every turn a
  reflection at a parent, and how does the count of carriers' turns change?
- **LT-SP3.** An energy ledger per turn: a turn changes the world's kinetic
  energy by $`v'\cdot\Delta P`$ (LT5), which is balanced only in the mean, by
  the potential energy lost in flight (LT6, LT7). Can a reservoir, such as
  step 29's sea of hairpins, hold that imbalance turn by turn without changing
  $`W`$? If so, energy would be conserved at every turn, as momentum already
  is for a pair.

---

## 11. Verification

`WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_flux_lines_tutorial.py`
(about a minute; `--parts A` runs the exact checks alone). Part A is exact
(SymPy); Part B is numerical; Part D is exact (SymPy) with one numerical line.
Captured:

```text
========================================================================
Part A: exact statements (SymPy)
========================================================================
A1-A2: the slice lemma, and why classical lines never turn
  n = 1: (i_X vol)|slice - dt(X) mu = 0
  n = 1: ((-d theta)^n/n!)|slice - mu = 0   (never zero)
  n = 1: (Omega_W)|slice - W mu = 0
  n = 1: on W = 0, Omega_W = i_(J^Q.d_p) vol: 1 nonzero components, all with dt: True
         i_(J^Q.d_p) Omega_W = 0   (the line lies in the slice)
  n = 2: (i_X vol)|slice - dt(X) mu = 0
  n = 2: ((-d theta)^n/n!)|slice - mu = 0   (never zero)
  n = 2: (Omega_W)|slice - W mu = 0
  n = 2: on W = 0, Omega_W = i_(J^Q.d_p) vol: 2 nonzero components, all with dt: True
         i_(J^Q.d_p) Omega_W = 0   (the line lies in the slice)

A3: the toy, a signed density on (t, p) and its cumulative F
  d_p F - W = 0
  d_t W + d_p J = 0
  F(-oo) = 0, F(+oo) = 1   (so int W dp = 1 at every t)
  J at p -> +-oo: 0, 0

A4: the fold of a level line of F at a point of W = 0
  t - t* = W_p*delta_p**2/(2*J)   (a minimum, a birth, iff J W_p > 0; FL7(c))

A5: the first excited state, V = x^2/2 + kappa x^3/6, hbar = m = 1, at t = 0
  int W1 dx dp = 1; node: 2(x^2 + p^2) = 1
  J^Q_P - (kappa/24) d_p^2 W1 = 0   (the series stops: V''''' = 0)
  on the node, J^Q_P = kappa*exp(-1/2)*cos(2*phi)/(6*pi)
  on the node, J^Q_P d_p W1 = sqrt(2)*kappa*exp(-1)*sin(phi)*cos(2*phi)/(3*pi**2)
    = -2*kappa*p_n*(2*p_n - 1)*(2*p_n + 1)*exp(-1)/(3*pi**2)
    in the node's momentum p_n; for kappa > 0, births for p_n in (0, 1/2)
    and (-1/sqrt 2, -1/2), annihilations for p_n in (-1/2, 0) and (1/2, 1/sqrt 2)
  B - A = int J.n ds = 0  (dM/dt = 0 at t = 0)
  B = A = kappa*(4 - sqrt(2))*exp(-1/2)/(18*pi) = 0.0277347 kappa

========================================================================
Part B: the toy, numerical (values before figures)
========================================================================
  grid 2001 x 4001; min W = -0.3511; norm at t = 0, 5, 10: 0.999999, 0.999999, 0.999999
  max |d_t W + d_p J| (finite differences) = 3.25e-04
  40 lines at quantiles (k - 1/2)/40; 0 do not span 0 <= t <= 10
  folds: 12 births (t minima), 12 annihilations (t maxima); max |W|/max|W| at a fold 2.7e-03
  folds where sign(J d_p W) matches birth/annihilation (A4): 24 of 24
  crossings of each quantile level on slices t = 1, 3, 5, 7, 9:
    t = 1: net count over all 40 levels [1]; levels crossed three times: 0
    t = 3: net count over all 40 levels [1]; levels crossed three times: 3
    t = 5: net count over all 40 levels [1]; levels crossed three times: 6
    t = 7: net count over all 40 levels [1]; levels crossed three times: 3
    t = 9: net count over all 40 levels [1]; levels crossed three times: 0
  negative mass M: max 0.1704 at t = 5.00; W < 0 for 1.61 < t < 8.39
  rms |dM/dt - (B - A)| / rms (B - A) = 1.4e-03; int B dt = 0.3162, int (B - A) dt = +0.0000
  birth of the line c = 0.3625 at t* = 1.8856, p* = -0.6026: J = -0.0815, d_p W = -0.5061
    separation of the two halves ~ (t - t*)^0.4999; ratio to
    2 sqrt(2 J (t - t*)/d_p W) at t - t* = 1e-6, 1e-2: 1.00000, 0.99818

========================================================================
Part C: figures
========================================================================
  figure: tutorial_stueckelberg_line.png
  figure: tutorial_quantile_lines.png
  figure: tutorial_fock_cubic.png

========================================================================
Part D: the anatomy of a fold (exact local model, then figure)
========================================================================
  continuity d_t W + d_P (W f + J0) = 0
  X_W(t - alpha u^2/(2 J0)) = 0  (every line is a parabola with its vertex on N)
  on N (u = 0): W X_H = (0, 0), X_W = (0, J_0)
  classical (J0 = 0): X_W(u) = 0  (lines parallel to N, never meeting it)
  numerical line from (t, P) = (0.9, +0.04): turns at t = 0.40000,
    W there = -2.7e-14; predicted t = 0.40000
  figure: tutorial_fold_anatomy.png
```

§8: `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_directed_worlds.py`
(about ten seconds; seed 20261209; `--parts A` for the exact checks alone).
Part A is exact (SymPy); Parts B and C are numerical. Captured:

```text
========================================================================
Part A: Stueckelberg's Hamiltonian with lapse sigma (SymPy, exact)
========================================================================
  on K = 0: dt/dtau, dp_t/dtau, dx/dtau, dp/dtau =
    [sigma, 0, p*sigma/m, -sigma*Derivative(V(x), x)]
  (a world with sigma = -1 runs Hamilton's equations backward in t)
  in laboratory time: dx/dt = p/m, dp/dt = -Derivative(V(x), x)  (either sigma)
  reverse tau, sigma -> -sigma: residuals [0, 0, 0]
  time reversal (t, p, sigma) -> (-t, -p, -sigma): residuals [0, 0, 0]
  and K -> -sigma*(2*m*p_t + 2*m*V(x) + p**2)/(2*m)
    (= -K, so K = 0 is kept)
  lapse W(t, x, p) instead: K = W p_t + Phi on K = 0 gives
    dx/dtau - W d_p(Phi/W) = 0, dp/dtau + W d_x(Phi/W) = 0
  (W times a Hamiltonian flow: it stops where W = 0, so it cannot fold)
  fold P -> 2P' - P, sigma -> -sigma: sigma (P - P') after - before = 0
  4-velocity X through Y: g(R, R) + c^2 = 0;
    velocity of R = 2*u - v + (-2*u*(u - v)**2)/c^2 + O(1/c^4)
  lab frame: dx/dtau jumps by -2*P'*sigma/m  (zero in the parent's frame, P' = 0)

========================================================================
Part B: the run (numerical)
========================================================================
  N0 = 40000, T = 6.0, sync every 0.05, cell (0.25, 0.125); 2 s
  births (events at parents): 84675; contact cancellations: 81400; signed worlds in all: 209350
  at T: 43275 positons, 3275 negatons, net 40000
  x marginal at T against Schroedinger: L1 = 0.030; p marginal: L1 = 0.035
  noise floor, 40000 exact samples in the same bins: x 0.017, p 0.018
    (the signed ensemble has 46550 members, and cell cancellation biases it: supplement X, X5)

========================================================================
Part C: joining the run into directed worlds (numerical)
========================================================================
  directed worlds: 43280; inconsistent orientations: 0
    carrier       40000
    future loop    3275
    start loop        0
    closed            5
  carriers = N0: True; loops from the future = negatons at T: True;
    positons at T = N0 + loops: True
  turns per carrier: mean 3.95, max 28, with at least one turn 0.806
  backward pieces of carriers: 73351 shorter than one sync interval
    (a contact turn then a birth: from outside, a kink), 5747 longer
  share of a carrier's tau spent running backward: mean 0.019, max 0.371
  pieces per loop from the future: mean 3.40, max 22
  births: max |P_in + P_out - 2 P_parent| = 8.9e-16;
    max change of sigma (P - P') across the fold = 4.4e-16
  contact turns (no parent): mean |dx| 0.085, mean |dp| 0.042 (cell (0.25, 0.125))
  slice counts, directed worlds against the signed ensemble (on a 0.5 x 0.5 mesh):
    t = 1: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]
    t = 2: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]
    t = 3: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]
    t = 4: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]
    t = 5: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]
    t = 6: max cell difference 0; net count per world: carrier [1], future loop [0], closed [0]

========================================================================
Part D: figure
========================================================================
  figure: directed_worlds.png
```

**Lean.** `lean/Wpmw/DirectedWorlds.lean` proves `net_crossing`,
`net_crossing_carrier` and `net_crossing_loop` (LT4), `four_readings`
(LT3(b)), and `reflect_involutive`, `reflect_boost` and
`fold_smooth_in_parent_frame` (LT3(c)). In words: the signed count of crossings
of a slice, summed over the pieces of a chain, equals that of a single piece
from the chain's first end to its last; the change in `W` across an event, in
the four cases of $`(\sigma_{\rm in}, \sigma_{\rm out})`$, is $`-1`$ at the
incoming momentum and $`+1`$ at the outgoing one; and the reflection
$`P \mapsto 2P' - P`$ is an involution, commutes with a shift of all momenta,
and keeps $`\sigma(P - P')`$ when $`\sigma`$ flips. Recorded result: `lean_build("wpmw", "claude/lines-that-turn-in-time")` of
commit `7bae5f6` returned `ok` on 9 December 2026 (Lean 4.36.0, Mathlib
v4.36.0; log `20261209-114022-build-wpmw/build.out`), and the lines of
`lean/Axioms.lean` for these theorems (run `20261209-114033-wpmw-axioms`) list
`propext`, `Classical.choice` and `Quot.sound`, except `four_readings`, which
uses no axioms. No CI job builds Lean.


---

## 12. Sources

- Feynman, R. P. — "The theory of positrons." *Phys. Rev.* **76**, 749–759
  (1949). https://doi.org/10.1103/PhysRev.76.749 (the road seen from the air
  is in §1).
- Feynman, R. P. — "The development of the space-time view of quantum
  electrodynamics." Nobel lecture, 11 December 1965.
  https://www.nobelprize.org/prizes/physics/1965/feynman/lecture/ (Wheeler's
  telephone call).
- Stueckelberg, E. C. G. — "La signification du temps propre en mécanique
  ondulatoire." *Helv. Phys. Acta* **14**, 322–323 (1941).
- Stueckelberg, E. C. G. — "Remarque à propos de la création de paires de
  particules en théorie de relativité." *Helv. Phys. Acta* **14**, 588–594
  (1941).
- Land, M. — "Pair production in classical
  Stueckelberg–Horwitz–Piron electrodynamics" (2016).
  https://arxiv.org/abs/1604.01625 (a modern account of Stueckelberg's
  classical model, with his figure of world lines).
- Oliva, M.; Kakofengitis, D.; Steuernagel, O. — "Anharmonic quantum
  mechanical systems do not feature phase space trajectories." *Physica A*
  **502**, 201–210 (2018). https://doi.org/10.1016/j.physa.2017.10.047
- Cartan, É. — *Leçons sur les invariants intégraux*, Hermann (1922).
- Cyganski, D. — *Wigner Particle Interactions* (Sozi slides *Wigner
  Collisions Diagram*, project files; not in this repository), slides 4, 5 to
  9, 12 to 13, 18 to 23 and 28.
- Drummond, P. D.; Reid, M. D. — "Retrocausal model of reality for quantum
  fields." *Phys. Rev. Research* **2**, 033266 (2020).
  https://doi.org/10.1103/PhysRevResearch.2.033266
- Oziewicz project: [`supplement/cartan_mechanics.md`](https://github.com/billpage/oziewicz/blob/main/supplement/cartan_mechanics.md)
  (CM; §8 the free relativistic body whose clock is its action form, §12 a
  body as a pair $`(X, \alpha)`$), and
  [`analysis/mass_centre.md`](https://github.com/billpage/oziewicz/blob/main/analysis/mass_centre.md)
  (MC0, the groupoid factor $`\gamma_{XY}`$; MC1(3), $`BY = 2\gamma Y - X`$; MC6,
  the idempotent $`X\otimes\mathrm{clock}_X`$).
- Supplements of this repository:
  [`poisson_kicks_and_pair_branching.md`](../supplement/poisson_kicks_and_pair_branching.md)
  (the event-driven model of §8, Proposition X5) and
  [`emission_and_absorption.md`](../supplement/emission_and_absorption.md).
- This ladder: step 27, [`flux_lines_and_identity.md`](flux_lines_and_identity.md)
  (FL1, FL4 to FL10); steps 17 and 24 (G2, V1).

---

## 13. Addendum: a turn as a moving mirror

**The question.** On 10 December 2026 David Cyganski sent a ChatGPT session
that asked three questions of the Cartan picture (attachment "Assess Cartan
Model Relevance", not in this repository):

- (2a) Are energy and momentum conserved where a world turns in time?
- (2b) Are the turns the marked-Poisson events of the earlier analyses?
- (2c) How does the momentum of a "virtual photon" enter the balance?

The session's answers were partly right. It computed the per-event transfers
$`(\Delta E, \Delta P) = (v'\cdot Q, Q)`$, but it looked for the missing energy in
a mediator. This addendum answers the three questions with LT3's directed
worlds. The answer to (2b) is yes: the events are the turns of LT3(b), births,
annihilations and kinks alike, and FL5(d) makes their mean the current of step
27's smooth lines.

**Notation.** As in §8. A turn at a parent $`(t_e, X, P')`$ on channel
$`\xi`$ takes the world from $`P_{\rm in}`$ to
$`P_{\rm out} = 2P' - P_{\rm in}`$, with $`P_{\rm in}, P_{\rm out} = P' \mp \xi`$.
$`T(P) = \lvert P\rvert^2/2m`$, $`v' = P'/m`$. For a single mode
$`\cos kx`$, $`\xi = \hbar k/2`$.

**Proposition LT5 (a turn as a moving mirror).** *At every turn, kink or fold:*

*(a) $`\Delta P = P_{\rm out} - P_{\rm in} = 2(P' - P_{\rm in}) = \pm 2\xi`$,
which is $`\pm\hbar k`$ for a single mode;*

*(b) $`\lvert P_{\rm out} - P'\rvert = \lvert P_{\rm in} - P'\rvert`$: in the
parent's frame the turn is elastic;*

*(c) $`\Delta T = T(P_{\rm out}) - T(P_{\rm in}) = v'\cdot\Delta P`$;*

*(d) in $`(t, x)`$, $`v_{\rm out} - v' = -(v_{\rm in} - v')`$: the parent's
line bisects the world's two velocities. At a fold the outgoing piece is the
same line run back in $`t`$.*

*Proof.* (a), (d) are LT3(b) rewritten. (b) and (c) follow from
$`P_{\rm out} - P' = P' - P_{\rm in}`$ and
$`\lvert P_{\rm out}\rvert^2 - \lvert P_{\rm in}\rvert^2 = (P_{\rm out} - P_{\rm in})\cdot(P_{\rm out} + P_{\rm in}) = 2P'\cdot\Delta P`$.
None of them involves $`\sigma`$. $`\square`$ (Lean: `mirror_elastic`,
`mirror_energy_mass`, in any dimension; Part A1 of the demo.)

So the parent acts as a mirror moving with velocity $`v'`$. In its own
frame it reverses the world's relative momentum, and a fold reverses the
world's arrow of time as well (LT3(c)). In the laboratory its work on the
world is $`v'\cdot\Delta P`$, which is the work a moving wall does on a ball
it turns. The transfers $`(v'\cdot\Delta P, \Delta P)`$ are exactly the
"virtual photon" kinematics of David's session, so (2c) has a mechanical
reading. They also settle the $`Q`$ versus $`Q/2`$ question of the 17 November
call: the dipole's ends sit $`\pm\xi`$ from the parent, but the world that
turns there jumps by the full $`2\xi = \hbar k`$.

**Proposition LT6 (where the energy goes).** *Per unit weight of a parent at
$`(X, P')`$:*

*(a) with the full kernel, the turns it parents move the mean momentum at
$`-\nabla V(X)`$ and the mean kinetic energy at
$`v'\cdot(-\nabla V(X)) = -\tfrac{d}{dt}V(X(t))`$ along the parent's flight.
So the kinetic energy the turns deliver is, in the mean, the potential energy
the parent loses between them;*

*(b) with the compensated kernel (the residual of CA3), both rates vanish. The
classical force does the work continuously in flight, and the turns exchange
no energy in the mean;*

*(c) in either case $`\Delta T`$ varies from turn to turn: energy is conserved
in the mean, not turn by turn;*

*(d) along a smooth line of step 27, $`dH/ds = (P/m)\cdot J^Q_P`$. At a fold
$`dt/ds = 0`$ while $`dH/ds`$ need not vanish, and over FL5(d)'s straight
segment from $`P' - \xi`$ to $`P' + \xi`$ the same integrand gives
$`v'\cdot 2\xi`$, the mean of (c) of LT5.*

*Proof.* For any channels, the mean kinetic power is
$`\sum_q\theta_q\,[T(P' + \xi_q) - T(P' - \xi_q)] = v'\cdot\sum_q\theta_q\,2\xi_q`$,
the parent's velocity dotted into the mean momentum transfer (Lean:
`mean_energy`). The full kernel's first moment is $`-\nabla V`$, because its
classical part is $`\nabla V\cdot\nabla_P\delta(Q)`$ (CA3). The residual's first
moment is zero, because $`R = O(\lvert Y\rvert^3)`$. Both kernels are odd, so
their second moments vanish. Part A2 checks (a) and (b) on the Moyal series to
order $`\hbar^6`$ for any $`V`$, with $`n = 1`$. (d) is $`dH(X_W)`$ with
$`X_W = W X_H + J^Q_P\partial_P`$ and $`dH(X_H) = 0`$ (Part A4). $`\square`$

**Proposition LT7 (two worlds with a pair potential).** *Let
$`V = V(x_1 - x_2)`$. Then:*

*(a) the kernel $`\Theta(X, Q)`$ vanishes off $`Q_1 + Q_2 = 0`$, so every turn
moves $`P_1`$ and $`P_2`$ by opposite amounts and conserves $`P_1 + P_2`$
exactly. Along every line of $`\Omega_W`$, $`J_{P_1} + J_{P_2} = 0`$;*

*(b) the turn changes the kinetic energy by
$`\Delta T_1 + \Delta T_2 = \Delta P_1\cdot(v_1' - v_2')`$, which depends on the
relative velocity only and so is the same in every Galilean frame. It is not
zero in general;*

*(c) in the mean it equals $`-\nabla V(r)\cdot(v_1' - v_2') = -\tfrac{d}{dt}V(r(t))`$:
the energy is stored in the pair potential, which no world carries.*

*Proof.* (a) $`R`$ depends on $`Y_1 - Y_2`$ only, so its transform in $`Y`$ is
supported on $`Q_1 = -Q_2`$. In chord form, the forces on the two particles
cancel pointwise (Lean: `pair_force_cancel`, one dimension per particle), so
the chord means of FL5 do too. (b) is LT5(c) applied to each particle with
$`\Delta P_2 = -\Delta P_1`$ (Lean: `two_body_energy`, `rel_velocity_boost`).
(c) is LT6(a) for the pair. Part A3 checks (a) and (c) on the Moyal series.
$`\square`$

**Answers to David's questions.**

- **(2a) Conservation at a turn.** Momentum is conserved exactly at every turn
  of an isolated pair (LT7(a)). Kinetic energy is conserved only in the
  parent's frame (LT5(b)). In the laboratory it changes by $`v'\cdot\Delta P`$,
  or by $`\Delta P_1\cdot v_{\rm rel}`$ for a pair. In the mean, that change is
  exactly the potential energy lost in flight (LT6, LT7(c)). This is also all
  that quantum mechanics conserves. In the momentum-space Schrödinger equation
  each term $`V_k\tilde\psi(p - \hbar k)`$ changes the kinetic energy too, and
  only $`\langle T + V\rangle`$ is constant.
- **(2b) The turns are the events.** Births, annihilations and kinks are the
  four readings of one event (LT3(b)).
- **(2c) The virtual photon.** One quantum carries $`\hbar k`$, and the rate
  $`\lvert\kappa\rvert = \lvert V'\rvert/\hbar k`$ times $`\hbar k`$ is the
  classical force. The quantum's energy is $`v'\cdot\hbar k`$ because the
  transfer is evaluated at the midpoint, the parent. Its four-momentum
  $`(v'\cdot\hbar k/c, \hbar k)`$ is spacelike for every $`\lvert v'\rvert < c`$,
  so non-relativistically that is automatic and is no evidence for a photon.
  A ledger that conserved energy turn by turn would have to hold the
  imbalance somewhere. That is a reservoir, and so it is a question for step
  29's sea (LT-SP3).

**Numerical.** Part B evolves David's cosine basin with the full kernel:
signed-particle events at rate $`\lvert\kappa\rvert`$, children at
$`P' \mp \xi`$, and exact flight. Part C evolves two worlds with
$`V_0(1 - \cos k(x_1 - x_2))`$. Figure 6 draws a turn both ways and the energy
split.

![A turn as a moving mirror](https://raw.githubusercontent.com/billpage/wpmw/output/figures/moving_mirror.png)

**Figure 6.** *(a) A turn in $`(t, P)`$: the world arrives at $`P_{\rm in}`$
and leaves at $`2P' - P_{\rm in}`$, run forward (a kink, red) or back in $`t`$
(a fold, dashed blue). (b) The same turn in $`(t, x)`$: the parent's line
bisects the incoming and outgoing velocities, as a mirror moving with the
parent would. (c) Part B: the kinetic energy the events deliver (blue), the
potential energy the parents lose in flight (orange) and their sum (black),
per initial world, against $`t`$.*

Captured output of `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_moving_mirror.py`
(about 20 s):

```text

========================================================================
Part A: a turn as a moving mirror (SymPy)
========================================================================
  A1 |P_out - P'|^2 - |P_in - P'|^2 = 0
     T(P_out) - T(P_in) - (P'/m).Delta P = 0
     Delta P = 2 (P' - P_in): True ; the law does not involve sigma, so kinks and folds alike
  A2 full generator, per unit weight at P':  d<P>/dt = -V1 ;  d<T>/dt = -Pp1*V1/m
     residual (compensated) part:           d<P>/dt = 0 ;  d<T>/dt = 0
     (V1 = V'(X); so the mean kinetic power is -(P'/m) V'(X) = -dV/dt along the parent's flight)
  A3 pair potential, per unit weight at (p1, p2): d<P1 + P2>/dt = 0
     d<T1 + T2>/dt = V1*p2/m2 - V1*p1/m1  = -V'(r)(v1 - v2)
     single-mode dipole (p1 +- a, p2 -+ a): Delta T - Delta P1 (v1' - v2') = 0
  A4 along a line of Omega_W: dH/ds - (P/m) J^Q = 0 ; over a straight segment P' -+ Q: int (P/m) dP = 2*Pp1*Q/m

========================================================================
Part B: the cosine basin, events' kinetic energy against flight (numerical)
========================================================================
  V0 = 3, k = hbar = m = 1, Gaussian at x0 = 1.8 of width 0.55, N0 = 200000, t = 0.3, dt = 5e-4
  events 368795, final unsigned population 937590 (4.69 N0), 8.0 s
  max |P_in + P_out - 2P'| over all events: 8.9e-16
  signed <H>: 3.99940 -> 4.00435  (change +0.00495)
  kinetic energy delivered by events  / N0: +0.32002
  potential energy change in flight   / N0: -0.31506
  sum                                     : +0.00495   (statistical error of the event sum ~ 0.0030)
  per event, signed Delta T: mean +0.1735, standard deviation 1.0036

========================================================================
Part C: two bodies, V0 (1 - cos k(x1 - x2)), full kernel (numerical)
========================================================================
  N0 = 100000, two Gaussians approaching, t = 0.5: events 56762, population 213524 (2.14 N0), 4.8 s
  max over events of |(P1 + P2) at one end - at the other|: 8.9e-16
  signed <P1 + P2>: 0.501314569736 -> 0.501314569736
  kinetic energy delivered by events / N0: +0.62183
  pair potential change in flight    / N0: -0.62673
  sum                                    : -0.00490   (statistical error of the event sum ~ 0.0042)

========================================================================
Part D: figure
========================================================================
  figure: moving_mirror.png
```

In both runs the reflection law holds to rounding at every event, and the sum
of the two energy columns is within about 1.6 and 1.2 standard errors of
zero. In the pair run the signed total momentum does not change in its twelve
printed digits.

**Lean.** `lean/Wpmw/MovingMirror.lean` proves `mirror_elastic` and
`mirror_energy_mass` (LT5(b), (c)), `mean_energy` (LT6), and
`pair_force_cancel`, `two_body_energy` and `rel_velocity_boost` (LT7). Momenta
are in a real inner product space of any dimension. In words:

- the reflected momentum is as far from the parent's as the incoming one;
- the kinetic energy changes by the parent's velocity dotted into the
  transfer, and the mean over any finite set of channels by the parent's
  velocity dotted into the mean transfer;
- the two partial derivatives of $`V(x_1 - x_2)`$ cancel;
- with opposite transfers the energy change is the relative velocity dotted
  into the first transfer, and a boost leaves the relative velocity unchanged.

Not formalised: the Fourier statements that the full kernel's first moment is
$`-\nabla V`$ and that a pair kernel lives on $`Q_1 + Q_2 = 0`$ (SymPy, Part A).
Recorded result: `lean_build("wpmw", "claude/moving-mirror")` of commit
`6c79bc9` returned `ok` on 10 December 2026 (Lean 4.36.0, Mathlib v4.36.0; log
`20261210-213407-build-wpmw/build.out`). The lines of `lean/Axioms.lean` for
these seven theorems (run `20261210-213423-wpmw-moving-mirror-axioms`) list
`propext`, `Classical.choice` and `Quot.sound`. No CI job builds Lean.

**Leaves open** LT-SP3 (§10).
