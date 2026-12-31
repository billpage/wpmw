# Signs as parities: what the Wigner function measures at a point

**The Wigner function at a point of phase space is the chance that the state
is even about that point, minus the chance that it is odd, times 2/h (Royer
1977). Both chances lie between 0 and 1, so nothing negative is left except a
difference. This note summarises Royer's three papers and what later authors
made of them, and uses them to say what sits in the gap of D. Cyganski's zero-gap
state and why a kick by Q shows up at Q/2.**

---

## 0. Status, and how to read this

A summary of published work, written so that it can be read without the ladder. Everything here is established physics, or follows from it in a line or two. Companion demo:
`src/demo_signs_as_parities.py`, Parts A and I; for §9, `src/demo_several_particles.py`, Part A.

**What it is for.** Royer's yes and no suggest a model in which worlds give those answers. That model was developed in this note from 24 to 27 December 2026. It is now step 31 of the ladder,
[`leaning_worlds.md`](../analysis/leaning_worlds.md), a proposal of its own standing. §6 says how the two connect.

**What was read.** Royer's three papers (1977, 1985, 1989), in full. Of the later work by
others, the open versions, in part or through extracts, and of Grossmann's paper the
abstract only. The statements about other authors here are this note's reading of them.

**Labels** RP1 (§2.3), RP8 (§2.6), RP2 (§4), RP9 (§5), and RP17 to RP19 in the addendum on several particles (§9). The labels RP3 to RP7, RP10 to RP16 and RP-SP1 to RP-SP8 were used here for the model. They are retired, and
[step 31 §12](../analysis/leaning_worlds.md#12-how-the-conclusions-changed) lists what replaced them.
**Corrects nothing** in the ladder.

**Words used.** Only these, each explained where it first matters.

| word | meaning |
|---|---|
| phase space | the plane of position $`X`$ and momentum $`P`$ of one particle on a line |
| $`W(X, P)`$ | Wigner's function, normalised so that $`\int W\,dX\,dP = 1`$ |
| half turn | rotation of phase space by 180° about a chosen point |
| even, odd | unchanged, or changed only in sign, by the half turn |
| yes, no | the two outcomes, even and odd, of a measurement of parity about a point |
| QLE | the quantum Liouville equation, Schrödinger's equation written for $`W`$ |

---

## 1. A question to start with: what is in the gap?

On 10 November 2026 David Cyganski proposed this state: two raised-cosine pulses
centred at $`x = \pm d`$, with a stretch between them where the wave function is
*exactly* zero ([`zero_gap_superposition.md`](zero_gap_superposition.md)). The
particle is never found in the gap. Yet $`W`$ is not zero there. It has a band of
stripes, positive and negative, as strong as $`W`$ can ever be.

What is that band a property *of*? It is not a probability of being there. Royer's
paper gives a direct answer. Take the middle of the gap and turn the state through half
a turn about it. The two pulses change places. If they are in phase the state looks
exactly as before, and it is even about that point. If they are in opposite phase it
comes back reversed, and it is odd.

![The half turn, and the zero-gap state turned about the middle of the gap](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_mirror.png)

**Figure 1.** *(a) The operation. (b), (c) Two raised-cosine pulses with an empty gap,
turned about the middle of the gap. Solid: the state. Dashed: the same state after the
half turn. (d) About a point with the state on one side only, the two do not overlap.*

So the band records a relation between the two pulses, their relative phase, and it is
stored at their midpoint because the midpoint is where the half turn carries one onto the
other. In numbers (Part A2 of the demo), with $`p_+`$ the chance of finding the state even
about the point, $`p_-`$ odd, and $`\theta`$ the relative phase:

| turned about | $`\theta`$ | $`p_+`$ | $`p_-`$ |
|---|---|---|---|
| middle of the gap, $`P = 0`$ | $`0`$ | 1 | 0 |
| middle of the gap, $`P = 0`$ | $`\pi`$ | 0 | 1 |
| middle of the gap, $`P = 0`$ | $`\pi/2`$ | 0.5 | 0.5 |
| middle of the gap, $`P = \pi\hbar/4d`$ | $`\pi/2`$ | 0.990 | 0.010 |
| centre of one pulse | $`\pi/2`$ | 0.75 | 0.25 |
| a point with nothing around it | $`\pi/2`$ | 0.5 | 0.5 |

---

## 2. Royer (1977, 1985, 1989)

Sections 2.1 to 2.4 follow the first paper: A. Royer, "Wigner function as the expectation value of a parity operator," *Phys. Rev. A*
**15**, 449–450. Two pages. The equation numbers below are his. He writes $`r, p`$ for the
point and $`f(r, p)`$ for the function. Here they are $`X, P`$ and $`W`$.

### 2.1 His question

Wigner's function was introduced in 1932 by the formula (1),

```math
W(X, P) = \frac{2}{h}\int dY\, e^{-2iPY/\hbar}\,\psi^*(X - Y)\,\psi(X + Y) .
```

Royer remarks that this form, and its twin in momentum (2), look arbitrary. Moyal's
expression (3), which presents $`W`$ as the Fourier transform of a "characteristic
function", is better motivated, but still indirect. His point is that $`W`$ has a much
more direct meaning.

### 2.2 The half turn

He rewrites the formula as a mean value (4), and reads off the operator (5):

```math
W(X, P) = \frac{2}{h}\,\langle\psi|\Pi_{XP}|\psi\rangle ,\qquad
\Pi_{XP} = \int dY\, e^{-2iPY/\hbar}\,|X - Y\rangle\langle X + Y| .
```

On a wave function this is

```math
(\Pi_{XP}\,\psi)(x) = e^{2iP(x - X)/\hbar}\,\psi(2X - x) .
```

- At the origin, $`\Pi`$ takes $`\psi(x)`$ to $`\psi(-x)`$ (6), and reverses both the
  position and the momentum operator (7). It is the ordinary parity operator.
- At another point it is the same operator carried there by a displacement,
  $`\Pi_{XP} = D\,\Pi\,D^{-1}`$ (8), where $`D`$ is Glauber's shift of phase space (9), (10).
- It reflects position about $`X`$ *and* momentum about $`P`$ (11). In phase space, two
  reflections at once are a half turn.
- Done twice it does nothing (12).

His first conclusion is that $`W`$ at a point is $`2/h`$ times the mean parity about that
point. Equivalently, it is proportional to the overlap of $`\psi`$ with its own mirror
image, and so it measures how well the state is *centred* there.

### 2.3 Even and odd parts

The second half of the paper matters most for us. Because $`\Pi_{XP}^2 = 1`$, its only
values are $`\pm1`$ (13). Any state splits, about any point, into an even and an odd part,
$`\psi = \psi^+ + \psi^-`$ with $`\psi^\pm = \tfrac12(1 \pm \Pi_{XP})\psi`$ (15), (19),
(20). Then

```math
W(X, P) = \frac{2}{h}\Bigl(\lVert\psi^+\rVert^2 - \lVert\psi^-\rVert^2\Bigr) \quad (22) ,\qquad
\lVert\psi^+\rVert^2 + \lVert\psi^-\rVert^2 = 1 \quad (23) .
```

From this he draws three consequences.

- **The bound.** $`-2/h \le W \le 2/h`$ (24). It was known before from Schwarz's
  inequality.
- **When it is reached.** At the lower end if and only if $`\psi`$ is odd about the
  point, at the upper end if and only if it is even.
- **Any value is possible.** For any point and any number in that range there is a state
  with that value of $`W`$ there (25).

*A misprint.* The sentence after (24) says "antisymmetric" for both ends. The upper end
needs a *symmetric* state, as (22) shows.

**Proposition RP1 (Royer's identity).** *Let $`p_\pm(X, P) = \lVert\psi^\pm\rVert^2`$ be
the probabilities of finding the state even or odd about $`(X, P)`$. Then*

```math
W = \frac{2}{h}(p_+ - p_-) ,\qquad p_+ + p_- = 1 ,\qquad
p_\pm = \frac12\Bigl(1 \pm \frac{h}{2}W\Bigr) ,
```

*and $`p_+ = 1`$ ($`p_- = 1`$) exactly when the state is even (odd) about the point.*

*Proof.* (22) and (23), read with Born's rule for the two outcomes of $`\Pi_{XP}`$. The
algebra is proved in Lean for any norm-preserving linear map on a complex inner-product
space, including both cases of equality (`royer_difference`, `royer_sum`, `royer_bound`,
`royer_upper_iff`, `royer_lower_iff`), and so is the step from the half turn to Wigner's
integrand (`halfTurn_wigner`). $`\square`$

### 2.4 What the first paper does not say

- It calls $`\lVert\psi^\pm\rVert^2`$ squared norms, not probabilities. That word is a
  short step, and others took it (§3).
- It does not discuss negative values. They need no discussion once (22) is seen: "odd" is
  then more likely than "even".
- It has nothing on how $`W`$ changes in time, or on more than one particle.
- It does not say how to measure $`W`$. He came back to that eight years later.
- Worlds do not appear in it.

### 2.5 The experiment (1985)

"Measurement of the Wigner Function," *Phys. Rev. Lett.* **55**, 2745–2748. The longer paper of
1989 (*Found. Phys.* **19**, 3–32) repeats the argument and reviews earlier proposals.

**What can be measured.** Not the state of one particle, because one measurement tells too little and
spoils the rest. What can be measured is the state that a given *procedure* prepares, by repeating it
many times.

**The classical recipe.** How often is a particle at position $`X`$ with momentum $`P`$?

1. Give it a sudden kick $`-P`$.
2. At once, switch on a potential well with its bottom at $`X`$.
3. If the particle now lies at rest at the bottom, it was at $`(X, P)`$. A charged one would show it by not
   radiating.

**What the recipe gives in quantum mechanics.** The chance of finding the particle in the lowest level
of the well. As a function of $`(X, P)`$ this is a true probability, but a blurred one: a smoothed
$`W`$, which Royer calls Husimi's distribution when the well is harmonic (1985, p. 2747; the smoothing is
his (8)). In step 32 it is the density of worlds
([§17](../analysis/opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function)). Royer imagines a classical physicist
who believes in a sharp distribution behind the blur and calculates it. He gets $`W`$, and
finds "to his dismay" that it is negative in places.

**The complete experiment.** Read *which* level the particle is in, not only whether it is the lowest. The levels
of a symmetric well are even and odd in turn, so the level answers the question of §2.2:

```math
W(X, P) = \frac{2}{h}\sum_n (-1)^n\,q_n ,
```

with $`q_n`$ the chance of level $`n`$ after the kick (1989, (64); Lean for finitely many levels: `royer_levels`).
*An even level is a yes, an odd level a no.* Nothing has to be unblurred.

![Royer's experiment on the zero-gap state](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_well.png)

**Figure 2.** *Royer's experiment on David's zero-gap state, calculated. (a) The levels of the well. (b) The chance of
each level when the well stands in the middle of the gap ($`P = 0`$), for the two phases $`\theta = 0`$ (up) and
$`\theta = \pi`$ (down). (c) The same for $`\theta = 0`$ and any $`P`$: all levels against the lowest one alone.*

- **Any symmetric well will do,** as he points out. Two harmonic wells and a quartic one give very different chances
  for each level, and the same chances of yes and no to four digits (Part I1).
- **The blurred function misses the stripes.** In the middle of the gap the lowest level is found less than 2 per cent of the time.
- **A harmonic well does the turning itself.** In half a period everything in it goes to the opposite point, and the
  wave function becomes $`-i\,\Pi_{X0}\psi`$, the half turn about $`(X, 0)`$ (Lean: `half_period`; Part I2). So the half turn is not only a mathematical
  operation. It is what happens if one waits.

**What he says it means.** $`W`$ and the blurred function each have half of what a classical distribution has.
$`W`$ is sharp, but it is not a probability of being in any state. The blurred one is a probability, but it is not
sharp. He adds a warning that matters for step 31 (§10 there): to be *found* in a state does not mean having been in it before.

### 2.6 Two slits (1989)

One remark in the longer paper bears directly on this project. Royer mentions another way to measure $`W`$, and leaves it
for the simpler one above. Let the particle pass two narrow slits at equal distances either side of $`X`$, and measure its
momentum. The count at momentum $`P`$, added over all distances between the slits, is proportional to

```math
\frac{1}{\pi\hbar} + W(X, P) \;=\; \frac{2}{h} + W(X, P)
```

(his p. 27, where the momentum is printed as $`-p`$; with his own (44) and (53) it should be $`+p`$). This is the
combination that David Cyganski pointed out as a non-negative solution of the QLE (call of 10 November 2026). Here it is the count of an experiment, so it *cannot* be negative. With $`Y`$ for the
half-distance, the same calculation gives both chances separately.

**Proposition RP8 (yes and no as two-slit counts).** *Let $`a = e^{-iPY/\hbar}\psi(X + Y)`$ and
$`b = e^{iPY/\hbar}\psi(X - Y)`$ be the amplitudes that reach a distant detector in the direction of $`P`$ from slits at
$`X \pm Y`$. Then*

```math
p_+ = \int_0^\infty dY\;\tfrac12\lvert a + b\rvert^2 ,\qquad
p_- = \int_0^\infty dY\;\tfrac12\lvert a - b\rvert^2 .
```

*Proof.* The sum of the two integrands is $`\lvert\psi(X + Y)\rvert^2 + \lvert\psi(X - Y)\rvert^2`$, and its integral is 1. The
difference is $`2\,\mathrm{Re}(b^* a)`$ (Lean: `two_slits_sum`, `two_slits_diff`). It is even in $`Y`$ and is
the integrand of Wigner's formula plus its conjugate, so its integral is $`\tfrac h2 W`$. RP1 does the rest. $`\square`$

So *yes* is what a pair of slits passes with nothing in the way, and *no* is what it passes with a half-wave plate behind one of
them. Wigner's half-chord $`Y`$ is half the distance between the slits.

![Yes and no as two-slit counts](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_slits.png)

**Figure 3.** *(a) The arrangement. (b) What each distance contributes for the zero-gap state, about the centre of one pulse. Narrow
pairs have both slits on that pulse, in phase, and say yes. Wide pairs have one slit on the other pulse and the other on nothing,
and are undecided. In all, 0.75 and 0.25, as in the table of §1.*

---

## 3. What others made of it

Measurements in the spirit of Royer's proposal were made from 1996 on, by several routes. The works used here, by subject:

| who | what they did | what it adds here |
|---|---|---|
| Grossmann 1976 | found the same operators in the same year, from the mathematics of quantisation: the half turn is what a spike at one point of phase space becomes | the name *Grossmann–Royer operators* |
| Leibfried et al. 1996, 1998 | measured $`W`$ of a trapped ion; explained it to a general audience with mirrors | the clearest popular account; a negative value was measured |
| Banaszek & Wódkiewicz 1996; Banaszek et al. 1999 | measured $`W`$ of light point by point: shift the state, count photons, compare even with odd counts | each point of $`W`$ is an experiment of its own |
| Lutterbach & Davidovich 1997; Bertet et al. 2002 | the same for a microwave field in a cavity, one atom reading the parity | one atom, one answer: yes or no |
| Mukamel et al. 2003; Smith et al. 2005 | an interferometer that turns a beam over and recombines it with itself | a machine that sorts even from odd (figure 4) |
| Ozorio de Almeida 1998, 2006 | built phase-space mechanics on half turns and shifts | states the reading of step 31 almost in words |
| Winkelmann et al. 2022 | worked out, in simulations, a direct measurement for single atoms in a light trap: shift the trap in position and velocity, then map even and odd levels to two internal states | the closest to Royer's own recipe |
| Tilma et al. 2016; Rundle & Everitt 2021 | extended "mean of a displaced parity" to spins and to any quantum system | the idea is not special to position and momentum |
| Koczor et al. 2023 | described other phase-space functions by other parity operators | $`W`$ is the one built on the plain half turn |
| Banaszek & Wódkiewicz 1998 | Bell's inequality with parities at chosen points | §3.3 |
| Wang et al. 2016 | one superposition shared by two cavities; measured the joint parity | §3.3 |
| Booth, Chabaud & Emeriau 2022 | what negative $`W`$ implies for hidden variables | §3.3 |

### 3.1 It is measured, one answer at a time

The laboratory methods share Royer's plan. Shift the state so that the chosen point sits at the
origin, then ask for its parity. For light in one mode, or an ion in a trap, the level $`n`$ of §2.5 is the
number of quanta, so an even count is a yes and an odd count a no. Banaszek and
co-workers scanned 800 points this way with 8000 counting intervals at each. Leibfried and
co-workers used about 24 million preparations for one state of the ion. For that state, the
first excited one, the mirror image about the origin is the state reversed, so $`W`$ is
negative there.

The interferometer is the most literal version. It splits a beam, turns one copy over and
recombines the two. The even part of the light leaves by one port and the odd part by the
other. The difference of the two counts is $`W`$.

![An interferometer that sorts the even part from the odd part](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_sorter.png)

**Figure 4.** *Schematic of the parity-sorting interferometer (after Mukamel et al. and
Smith et al.). A real one is folded into a loop so that both copies share one path.*

Two things are worth noting. Each run gives a single yes or no, never a
fraction and never a negative number. And at a point where $`W = 0`$ the counters are not
silent: they click equally often.

### 3.2 A field of probabilities

Ozorio de Almeida makes the half turns $`R_x`$ and the shifts of phase space the two basic
operations, and finds their algebra: two half turns make a shift. He writes the
projections $`P_\pm = \tfrac12(1 \pm R_x)`$, calls their mean values the probabilities of the two
outcomes, and gets

```math
W = \frac{1}{\pi\hbar}\,(\mathrm{Pr}_+ - \mathrm{Pr}_-) ,
```

which is RP1, since $`1/\pi\hbar = 2/h`$. He describes $`W`$ as a "field of probabilities for
parity decompositions". Of a superposition of two packets he notes, as in §1, that the value at
the midpoint is the largest or the least possible, because the state is even or odd about it.

That phrase is as near as this literature comes to the model of step 31. The probabilities are
there, at every point. What is missing is anything for them to be fractions *of*.

### 3.3 Three warnings from the foundations

**One sign for two particles.** For two particles the half turn acts on both at once, and

```math
W(X_1, P_1, X_2, P_2) = \Bigl(\frac{2}{h}\Bigr)^2\,\langle\Pi_{X_1P_1}\otimes\Pi_{X_2P_2}\rangle .
```

It is the *joint* parity that counts, the product of the two answers. Wang and co-workers prepared
two cavities in a shared superposition. The parity of each cavity alone was random, while the joint
parity was nearly certain (measured mean $`-0.81`$). So a sign belongs to the
pair and not to either member. In this project's terms it belongs to the world and not to a
particle, the conclusion reached for phase in step 25 (Proposition WC8).

**Positive is not the same as classical.** Bell had argued that a state with $`W \ge 0`$ everywhere
allows a local classical model for measurements of position and momentum. Banaszek and Wódkiewicz took such a state, a squeezed pair close to that
of Einstein, Podolsky and Rosen, and let the two observers ask about parity, each at one of two
points. The four mean values combine to $`2.19`$, above Bell's limit of 2. Part A6 repeats this with the
chances of a joint yes: $`1`$, $`0.897`$, $`0.897`$ and $`0.698`$.

**Negative means contextual.** Booth, Chabaud and Emeriau proved that, for two or more modes and for
measurements of position, momentum and their combinations, a state fits a hidden-variable model that
ignores the context of measurement exactly when its $`W`$ is integrable and nowhere negative. Parity itself lies outside
their theorem, which is how it fits with the previous result.

The mathematics for several particles is in the addendum, §9. What this means for a model with worlds is said in [step 31 §10](../analysis/leaning_worlds.md#10-what-this-does-not-explain).

---

## 4. Why a kick by $`Q`$ appears at $`Q/2`$

On 17 November David asked why a potential $`\cos kx`$ moves the wave function
$`\psi(p)`$ by whole steps $`Q = \hbar k`$, while $`W`$ changes at half a step. The parity reading answers
this in one line.

**Proposition RP2.** *A half turn about $`(X, P)`$ exchanges the momenta $`P + K`$ and $`P - K`$. So
when a state holds two momenta $`Q`$ apart, their relation is recorded midway, and as $`X`$ varies the
answer there alternates between yes and no with period $`2\pi\hbar/Q`$.*

*Proof.* $`\Pi_{XP}`$ takes the plane wave of momentum $`P + K`$ to that of $`P - K`$ times
$`e^{2iKX/\hbar}`$ (Lean: `halfTurn_planeWave`). With $`K = Q/2`$ the phase turns once as $`X`$ advances
by $`2\pi\hbar/Q`$. $`\square`$

![Two positions apart, and two momenta apart](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_midpoints.png)

**Figure 5.** *The chance of a yes, over phase space. (a) The zero-gap state with $`\theta = \pi/2`$.
(b) A packet in equal parts at rest and kicked by $`Q`$. The two pictures are the same thing, turned
by a quarter.*

- **The particle is never found with momentum $`Q/2`$.** For a packet with a small kicked part of amplitude $`c = 0.1`$, the
  probability of a momentum near $`Q/2`$ is $`5\times10^{-14}`$, and near $`Q`$ it is $`0.0092 \approx c^2`$. But the
  mean parity at $`Q/2`$ swings between $`+0.198`$ and $`-0.186`$, which is first order in $`c`$ (Part A3).
- **That is why $`W`$ responds first at the half step.** The relation between the old and the new momentum
  appears before the new momentum has any noticeable probability.
- **It is the cross-term of signal analysis.** In the Wigner–Ville distribution of a signal, two
  tones have an oscillating term midway between them. It is often called an artefact. Here it is the
  definite answer to a definite question.

---

## 5. Points on opposite sides agree

For a pure state, how *definite* the parity is at one point can be read from $`W`$ at pairs of other points.

**Proposition RP9 (opposite points).** *Let the state be pure. For any point $`Z`$ of phase space, write $`z'`$ for the point opposite
$`z`$ about $`Z`$. Then*

```math
\bigl(p_+(Z) - p_-(Z)\bigr)^2 \;=\; h\int W(z)\,W(z')\,dz .
```

*Proof.* The right side is $`\mathrm{tr}(\rho\,\Pi_Z\,\rho\,\Pi_Z)`$, because an overlap of two states is $`h`$ times the integral of the
product of their $`W`$'s. For $`\rho = |\psi\rangle\langle\psi|`$ it equals $`\langle\Pi_Z\rangle^2`$ (Lean, for matrices: `mirror_pairs`), and
RP1 gives the left side. $`\square`$

The identity is known. Saraceno and Ozorio de Almeida (2015) have it as their (84), and credit it to Chountasis and Vourdas (1998) and to Ozorio de Almeida, Vallejos and
Saraceno (2005).

- **It gives the strength of the answer and not its direction.** Where $`W`$ has the same sign at most opposite points, the parity at the centre is definite. Part I5 confirms it by sampling 23 million pairs.
- **It holds for pure states only.** For an even mixture of the two pulses of §1, the right side at the middle of the gap is 0.48, while the parity there is undecided (Part I4). So it is a test for purity.

---

## 6. Where this leads: step 31

Royer's two numbers are chances, at every point of phase space. Add them and nothing is left of the state: $`p_+ + p_- = 1`$ everywhere. Subtract them and one has $`W`$.

Step 31 ([`leaning_worlds.md`](../analysis/leaning_worlds.md)) takes the chances to be fractions of *worlds* that fill phase space evenly, each with its own answer, yes or no. That is a step which none of the authors above
takes, and Royer would not have taken it: for him an outcome does not tell what was there before (§2.5). The step asks what the QLE then says about the worlds, and tests the result by simulation. It is a proposal and has not been adopted. It carries over three things from here:

- the background, $`2/h`$, which is the sum of the two densities and not a free number;
- the warnings of §3.3, that one sign belongs to all particles together, and that a positive $`W`$ does not make a state classical;
- an open question: how does one yes or no in the laboratory (§2.5) relate to worlds at that point?

Step 32 ([`opposite_worlds.md`](../analysis/opposite_worlds.md)) goes from Royer in another direction. No world gives an answer there. Worlds carry clocks, and the parity about a point is read from the angle between the clocks of worlds opposite each other about it. That gives RP9 with its sign: the parity itself is a sum over opposite places, of amplitudes in place of $`W`$ (OW6).

---

## 7. Verification

**Lean** (4.36.0, Mathlib v4.36.0): `lean/Wpmw/ParityWorlds.lean`, built with `lean_build` at commit
`8fb8f85` on 24 December 2026, status ok (log `20261224-131928-build-wpmw/build.out`). The axioms of the
cited theorems are at most `propext`, `Classical.choice` and `Quot.sound` (run
`20261224-131943-wpmw-parity-worlds-axioms-2`). What is proved is the algebra of RP1, RP2 and RP8, the sum over levels of §2.5, and RP9 for matrices. The
integrals over $`Y`$ and the completeness of the levels are not formalised.

**Demo.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_signs_as_parities.py --parts AI`, which takes seconds (it needs `numba`). Part A was run at commit `e04fd3a`; Part I was added after Royer's later papers were read. They are exact or by
quadrature, except I5, which is sampled. Parts B to H, and lines A4 and A5, belong to step 31. "Worlds" in I5 are sampled points of phase space with the chances of RP1.

```text
=== Part A: exact checks ===
  A1 p+ - p- against (h/2) W, and p+ + p- = 1, zero-gap state, 20 points: 3.0e-12
  A2 zero-gap state (d = 2.2 a, phase theta) turned about a point:
       theta = 0,    centre of the gap, P = 0       : p+ = 1.0000, p- = 0.0000
       theta = pi,   centre of the gap, P = 0       : p+ = 0.0000, p- = 1.0000
       theta = pi/2, centre of the gap, P = 0       : p+ = 0.5000, p- = 0.5000
       theta = pi/2, centre of the gap, P = pi hbar/4d: p+ = 0.9899, p- = 0.0101
       theta = pi/2, centre of one pulse            : p+ = 0.7500, p- = 0.2500
       theta = pi/2, X = 5 a (nothing on either side): p+ = 0.5000, p- = 0.5000
  A3 packet plus a copy of amplitude 0.1 kicked by Q = 6, turned about (X, Q/2):
       Q X/pi = 0.0: p+ - p- = +0.1980, first order in c 2c exp(-X^2/2s^2) cos(QX) =
           +0.1980
       Q X/pi = 0.5: p+ - p- = +0.0000, first order in c 2c exp(-X^2/2s^2) cos(QX) =
           +0.0000
       Q X/pi = 1.0: p+ - p- = -0.1863, first order in c 2c exp(-X^2/2s^2) cos(QX) =
           -0.1863
       probability of a momentum near 0, Q/2, Q (+-0.6): 0.9540, 4.7e-14, 0.0092
  A6 squeezed pair (r = 3), W > 0 everywhere: fractions of yes at the four joint
      settings 1.0000, 0.8968, 0.8968, 0.6984
     E1 + E2 + E3 - E4 = 2.1905  (local bound 2; 1 + 3/2^(4/3) = 2.1906)

=== Part I: Royer's experiment on the zero-gap state ===
  I1 chance of level 0, of an even level, of an odd level:
     theta = 0,    middle of the gap, P = 0       : (h/2) W = +1.0000
         harmonic, omega = 1 : 0.0185, 1.0000, 0.0000; even - odd = +1.0000
         harmonic, omega = 2 : 0.0008, 1.0000, 0.0000; even - odd = +1.0000
         quartic, x^4/4      : 0.0076, 1.0000, 0.0000; even - odd = +1.0000
     theta = pi/2, middle of the gap, P = pi hbar/4d: (h/2) W = +0.9798
         harmonic, omega = 1 : 0.0181, 0.9899, 0.0101; even - odd = +0.9798
         harmonic, omega = 2 : 0.0007, 0.9899, 0.0101; even - odd = +0.9798
         quartic, x^4/4      : 0.0074, 0.9899, 0.0101; even - odd = +0.9798
     theta = pi/2, centre of one pulse, P = 0      : (h/2) W = +0.5000
         harmonic, omega = 1 : 0.3320, 0.7500, 0.2500; even - odd = +0.5000
         harmonic, omega = 2 : 0.4187, 0.7500, 0.2500; even - odd = +0.5000
         quartic, x^4/4      : 0.3345, 0.7500, 0.2500; even - odd = +0.5000
     theta = pi/2, X = 0.4 a, P = 1.1 hbar/a       : (h/2) W = -0.2949
         harmonic, omega = 1 : 0.0110, 0.3526, 0.6474; even - odd = -0.2949
         harmonic, omega = 2 : 0.0021, 0.3526, 0.6474; even - odd = -0.2949
         quartic, x^4/4      : 0.0100, 0.3526, 0.6474; even - odd = -0.2949
  I2 half a period of the harmonic well against -i times the half turn: 3e-04 (grid edge)
  I3 two slits at X -+ Y seen at momentum P, summed over Y: distance from p+ and p- 3e-16
  I4 strength of the vote (p+ - p-)^2 at a point, and h int W(z) W(opposite z) dz about it:
     superposition             : 0.9600, 0.9600; 0.2500, 0.2500; 0.0869, 0.0869
     mixture of the two pulses : 0.0000, 0.4800; 0.2500, 0.2500; 0.0000, 0.0442
  I5 superposition, 22,914,876 pairs of worlds opposite about (0, pi hbar/4d), N0 = 1e+06: 4
       (agree - disagree)/N0 = 0.980 +- 0.019; (p+ - p-)^2 = 0.960
```

---

## 8. Sources

Full entries are in [`../../references/bibliography.md`](../../references/bibliography.md).

- **Royer, A.** *Phys. Rev. A* **15**, 449 (1977), https://doi.org/10.1103/PhysRevA.15.449; *Phys. Rev. Lett.* **55**, 2745
  (1985), https://doi.org/10.1103/PhysRevLett.55.2745; *Found. Phys.* **19**, 3 (1989), https://doi.org/10.1007/BF00737764
- Banaszek, K.; Wódkiewicz, K. *Phys. Rev. Lett.* **76**, 4344 (1996); *Phys. Rev. A* **58**, 4345
  (1998), https://arxiv.org/abs/quant-ph/9806069
- Banaszek, K.; Radzewicz, C.; Wódkiewicz, K.; Krasiński, J. S. *Phys. Rev. A* **60**, 674 (1999).
  https://arxiv.org/abs/quant-ph/9903027
- Bertet, P. et al. *Phys. Rev. Lett.* **89**, 200402 (2002).
  https://doi.org/10.1103/PhysRevLett.89.200402
- Booth, R. I.; Chabaud, U.; Emeriau, P.-E. *Phys. Rev. Lett.* **129**, 230401 (2022).
  https://arxiv.org/abs/2111.13218
- Chountasis, S.; Vourdas, A. *Phys. Rev. A* **58**, 848 (1998). Cited through Saraceno and Ozorio de Almeida.
- Grossmann, A. *Commun. Math. Phys.* **48**, 191 (1976). https://doi.org/10.1007/BF01617867
- Koczor, B.; vom Ende, F.; de Gosson, M.; Glaser, S. J.; Zeier, R. *Ann. Henri Poincaré* (2023).
  https://arxiv.org/abs/1811.05872
- Leibfried, D. et al. *Phys. Rev. Lett.* **77**, 4281 (1996); Leibfried, D.; Pfau, T.; Monroe, C.
  "Shadows and Mirrors," *Physics Today*, April 1998, 22–28.
- Lutterbach, L. G.; Davidovich, L. *Phys. Rev. Lett.* **78**, 2547 (1997).
- Lvovsky, A. I.; Raymer, M. G. *Rev. Mod. Phys.* **81**, 299 (2009). A review that covers the
  parity-sorting interferometer. https://arxiv.org/abs/quant-ph/0511044
- Mukamel, E.; Banaszek, K.; Walmsley, I. A.; Dorrer, C. *Opt. Lett.* **28**, 1317 (2003).
  https://arxiv.org/abs/quant-ph/0302126
- Ozorio de Almeida, A. M. *Phys. Rep.* **295**, 265 (1998); "Entanglement in phase space" (2006),
  https://arxiv.org/abs/quant-ph/0612029
- Ozorio de Almeida, A. M.; Vallejos, R. O.; Saraceno, M. *J. Phys. A* **38**, 1473 (2005). https://arxiv.org/abs/quant-ph/0410129
- Rundle, R. P.; Everitt, M. J. *Adv. Quantum Technol.* (2021). https://arxiv.org/abs/2102.11095
- Saraceno, M.; Ozorio de Almeida, A. M. "Representation of superoperators in double phase space" (2015).
  https://arxiv.org/abs/1509.05286
- Smith, B. J. et al. *Opt. Lett.* **30**, 3365 (2005). https://arxiv.org/abs/quant-ph/0507142
- Tilma, T. et al. *Phys. Rev. Lett.* **117**, 180401 (2016). https://arxiv.org/abs/1601.07772
- Wang, C. et al. *Science* **352**, 1087 (2016). https://arxiv.org/abs/1601.05505
- Winkelmann, F.-R. et al. "Direct measurement of the Wigner function of atoms in an optical trap" (2022).
  https://arxiv.org/abs/2205.15248

---

## 9. Addendum: several particles

*Addendum of 30 December 2026, asked for by Bill Page.* Royer's 1977 paper has nothing on more than one particle. The extension is standard and is used by several of the papers of §3. It is written out here because step 32 needs it, and because it shows what a parity belongs to. This section speaks of particles and wave functions only. What it means for worlds is in [step 32 §10](../analysis/opposite_worlds.md#10-more-than-one-particle).

Every particle $`i`$ has a phase plane of its own, with places $`Z_i = (X_i, P_i)`$. For $`N`$ particles on a line, $`Z = (Z_1, \dots, Z_N)`$ is one place in a phase space of $`2N`$ dimensions. (In space, let $`i`$ count the $`3N`$ coordinates. One particle in space then has one half turn that reverses three coordinates and three momenta, and still one answer.)

### 9.1 The half turn of some of the particles

Choose a set $`A`$ of particles. Turn these, and leave the others alone:

```math
(\Pi_A\psi)(x_1, \dots, x_N) = \exp\Bigl(\frac{2i}\hbar\sum_{i\in A}P_i\,(x_i - X_i)\Bigr)\;\psi(\dots, 2X_i - x_i, \dots, x_k, \dots) ,
\qquad i \in A,\ k \notin A .
```

**Proposition RP17 (half turns of several particles).** *(a) $`\Pi_A^2 = 1`$, so its values are $`\pm1`$: the question "even or odd?" about $`(Z_i)_{i\in A}`$ has one answer, whatever the number of particles in $`A`$.*

*(b) Half turns of different particles commute, and done one after the other they are the half turn of all of them: $`\Pi_A\Pi_B = \Pi_{A\cup B}`$ when $`A`$ and $`B`$ have no particle in common.*

*(c) The mean of $`\Pi_A`$ is the Wigner function of the particles in $`A`$, whatever the others do:*

```math
E_A = \langle\Pi_A\rangle = \Bigl(\frac h2\Bigr)^{|A|}\,W_A(Z_A) .
```

*For all the particles, $`W(Z) = (2/h)^N\,\langle\Pi_1\Pi_2\cdots\Pi_N\rangle`$.*

*Proof.* (a) and (b) are proved in Lean for any number of coordinates (`halfTurnOn_involutive`, `halfTurnOn_union`, `halfTurnOn_comm`). (c) is §2.2 for each particle in $`A`$, with the others summed over. That sum is what defines the reduced state, whose Wigner function is $`W_A`$. Equivalently $`W_1(Z_1) = \int W(Z_1, Z_2)\,dZ_2`$, because $`\int\Pi_Z\,dZ = h/2`$ (Part A4 of the demo). $`\square`$

So a value of $`W`$ is still a chance of *even* less a chance of *odd*, and there is still one sign. For two particles the sign belongs to neither. It is the sign of the two together.

### 9.2 Joint answers

Since half turns of different particles commute, every particle can be asked at once, each about its own place. Let $`s_i = \pm1`$ be the answer of particle $`i`$, even or odd.

**Proposition RP18 (joint answers).** *The chance of the answers $`s_1, \dots, s_N`$ is*

```math
p(s_1, \dots, s_N) = \frac1{2^N}\sum_A E_A\prod_{i\in A}s_i ,\qquad E_\varnothing = 1 ,
```

*where the sum runs over all sets of particles. For two particles*

```math
p(s_1, s_2) = \tfrac14\,(1 + s_1E_1 + s_2E_2 + s_1s_2E_{12}) ,
\qquad |E_1 + E_2| \le 1 + E_{12} ,\quad |E_1 - E_2| \le 1 - E_{12} .
```

*Proof.* The chance is the mean of $`\prod_i\frac12(1 + s_i\Pi_i)`$. Multiply out and use RP17(b). For two particles the two bounds say that no chance is negative (Lean: `joint_answers`, `joint_bounds`). $`\square`$

So the values of $`W`$ and of all the reduced Wigner functions at $`Z_1, \dots, Z_N`$ are together the same thing as a table of the chances of $`2^N`$ joint answers. Nothing in that table is negative.

**The empty gap with two particles.** Take the pulses of §1, one on the left and one on the right with nothing between. Let one particle be on the left and the other on the right, without its being settled which:

```math
\psi = \tfrac1{\sqrt2}\bigl(\lvert\text{left, right}\rangle + e^{i\theta}\,\lvert\text{right, left}\rangle\bigr) .
```

Ask both particles about the middle of the gap, at rest (Part A1):

| $`\theta`$ | particle 1 alone, $`E_1`$ | particle 2 alone, $`E_2`$ | together, $`E_{12}`$ | even, even | even, odd | odd, even | odd, odd |
|---|---|---|---|---|---|---|---|
| $`0`$ | 0 | 0 | 1 | 0.5 | 0 | 0 | 0.5 |
| $`\pi/3`$ | 0 | 0 | 0.5 | 0.375 | 0.125 | 0.125 | 0.375 |
| $`\pi/2`$ | 0 | 0 | 0 | 0.25 | 0.25 | 0.25 | 0.25 |
| $`\pi`$ | 0 | 0 | −1 | 0 | 0.5 | 0.5 | 0 |

**Each particle alone answers like a tossed coin, whatever $`\theta`$ is.** With one particle, the band in the gap recorded the relative phase (§1). Now neither particle has such a band: $`W_1 = 0`$ in the middle of the gap. The phase is recorded only in the *joint* parity, $`E_{12} = \cos\theta`$. This is what Wang and co-workers measured (§3.3).

It goes on in the same way. For three particles in $`\lvert\text{left, left, left}\rangle - \lvert\text{right, right, right}\rangle`$ the parity of any one is 0, that of any two is 0, and that of all three is $`-1`$ (Part A2). A question that leaves out even one of the particles sees nothing.

**What this says about interference.** It does not vanish when particles become entangled. It moves to a question about all of them. Someone who can ask only some of the particles finds even and odd equally often, which is the same as if there were no interference. This is the core of what is called decoherence.

### 9.3 Exchange is a parity

**Proposition RP19 (exchange).** *Let $`F`$ exchange two particles, $`(F\psi)(x_1, x_2) = \psi(x_2, x_1)`$. Then $`F`$ is the half turn of their relative motion about rest at distance zero, and it leaves the motion of the centre alone. Its mean is*

```math
\langle F\rangle = \frac h2\,W_{\rm rel}(0, 0) = h\int W(z, z)\,dz ,
```

*where $`W_{\rm rel}`$ is the Wigner function of the distance $`x_1 - x_2`$ and its momentum $`\tfrac12(p_1 - p_2)`$. (In three dimensions: $`(h/2)^3`$ and $`h^3`$.)*

*Proof.* Write $`\psi`$ in terms of the centre $`(x_1 + x_2)/2`$ and the distance $`x_1 - x_2`$. The exchange leaves the first and reverses the second (Lean: `swap_eq_relative_halfTurn`). RP1 for the relative motion gives the first equation. For the second, sum over the motion of the centre: at distance zero and relative momentum zero both particles are at one place $`z = (x, p)`$, and $`dX\,dP = 2\,dz`$ for the centre $`X = x`$ and the total momentum $`P = 2p`$. $`\square`$

So for two identical particles, whose wave function is symmetric or antisymmetric, the relative motion is *certainly even* or *certainly odd* about rest at distance zero. $`W_{\rm rel}`$ has there the largest or the smallest value it can have, $`\pm2/h`$. Bosons and fermions are the two answers to one of Royer's questions. (Part A5: $`+1`$ and $`-1`$. For two different packets that are not symmetrised, 0.12. With spin this holds for the part of the wave function that depends on position.)

### 9.4 What is new here, and what is not

Nothing in this section is offered as new physics. RP17 is how the Wigner function of several particles is used by Banaszek and Wódkiewicz (1998) and by Wang et al. (2016). RP18 is two lines of algebra. RP19 is a textbook fact, that exchange reverses the relative coordinate, put into Royer's words. We have not searched for earlier statements of RP18 and RP19 in this form.

**A Bell test** needs only $`E_{12}`$ at four pairs of places (§3.3). It is carried out for two colliding particles in [`worlds_benchmarks.md` §3.4](worlds_benchmarks.md#34-where-the-entanglement-is-and-a-bell-test).

### 9.5 Verification of the addendum

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/SeveralParticles.lean`, commit `65d9998`, 30 December 2026, target `Wpmw.SeveralParticles`, status ok (build log `20261230-143821-build-wpmw/build.out`). The theorems named above depend on `propext`, `Classical.choice` and `Quot.sound` only (`20261230-143829-several-particles-axioms`). Not in Lean: RP17(c), RP18 for more than two particles, and the integral in RP19.

**Demo.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_several_particles.py --parts A`, commit `65d9998`, in Claude's workspace, a minute. By quadrature. Long lines are broken. The chances of the joint answers are computed from the projections on the even and odd parts, and then compared with RP18.

```text
=== Part A: several particles, by quadrature ===
  A1 two particles, |left, right> + e^{i theta} |right, left>, raised cosines with
     an empty gap; turned about the middle
       theta = 0     parity of particle 1 alone +0.0000, of 2 alone +0.0000,
                     joint +1.0000; chances ++ +- -+ --  0.5000 0.0000 0.0000 0.5000
       theta = pi/3  parity of particle 1 alone +0.0000, of 2 alone +0.0000,
                     joint +0.5000; chances ++ +- -+ --  0.3750 0.1250 0.1250 0.3750
       theta = pi/2  parity of particle 1 alone +0.0000, of 2 alone +0.0000,
                     joint +0.0000; chances ++ +- -+ --  0.2500 0.2500 0.2500 0.2500
       theta = pi    parity of particle 1 alone +0.0000, of 2 alone +0.0000,
                     joint -1.0000; chances ++ +- -+ --  0.0000 0.5000 0.5000 0.0000
       mixture of the two   joint +0.0000
  A2 three particles, |left, left, left> - |right, right, right>:
     parity of one +0.0000, of two +0.0000, of all three -1.0000
  A3 chances from the projections and from RP18, these states and a random one:
     largest difference 3.9e-16
       random state: |E1 + E2| = 0.5218 <= 1 + E12 = 0.9873;
                     |E1 - E2| = 0.4880 <= 1 - E12 = 1.0127
  A4 particle 1 alone, (2/h) int (joint parity) dZ2 against
     its own parity: 0.016905, 0.016905
  A5 exchange as a parity (RP19): mean of the exchange; h int W(z, z) dz
       symmetric              +1.000000; +1.000000
       antisymmetric          -1.000000; -1.000000
       neither, u(x1) v(x2)   +0.119433; +0.119433
```
