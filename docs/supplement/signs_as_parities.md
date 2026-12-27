# Signs as parities: what the Wigner function measures at a point, and a model of worlds that answer yes or no

**The Wigner function at a point of phase space is the chance that the state
is even about that point, minus the chance that it is odd, times 2/h (Royer
1977). Both chances lie between 0 and 1, so nothing negative is left except a
difference. This note summarises Royer's three papers and what later authors
made of them, uses them to say what sits in the gap of D. Cyganski's zero-gap state and
why a kick by Q shows up at Q/2, and then takes a step that none of those
authors take: worlds fill phase space evenly, and each carries one answer,
yes or no. The quantum Liouville equation then has two readings with nothing
born, destroyed or turned in time. In one, worlds follow Newton's paths and
exchange signs. In the other, signs are permanent and a finite quantum force
bends the paths. Both can keep the interference that the interacting lines of
step 30 lose, the first when each world has a site on a lattice (§13). In a double
well the first then follows two full tunnelling periods at Royer's 2/h. The
second fails there after half a period, because nothing keeps its filling even,
unless the background is about twice as deep. The price of both is a background that fills all of phase space.**

---

## 0. Status, and how to read this

Supplement to step 30
([`../analysis/interacting_lines.md`](../analysis/interacting_lines.md)), where
the idea is open item IL-SP7. Companion demo:
`src/demo_signs_as_parities.py`, which produces every number and figure below, except in the two studies
of §8 and in §13 (`src/demo_parity_bits.py`).

**Two parts of different standing.** Sections 1 to 4 are established physics, or
follow from it in a line or two. Sections 5 to 8, and 13, are a proposal by Claude (December
2026), tested on three problems with one particle on a line; the third shows a limit of one of its two readings (§8). It has not been adopted
as part of the WPMW ontology. That is Bill Page's decision.

**What was read.** Royer's three papers (1977, 1985, 1989), in full. Of the later work by
others, the open versions, in part or through extracts, and of Grossmann's paper the
abstract only. The statements about other authors here are this note's reading of them.

**Labels** RP1 to RP16 (RP8 and RP9 appear in §2.6 and §5, RP10 in §8, RP11 to RP16 in §13) and open items RP-SP1 to RP-SP8 (RP-SP8 in §13.5) belong to this supplement.
**Corrects nothing** in the ladder.

**Addendum.** §13 gives each world a site on a lattice and one bit. It corrects what §8 says of reading A, whose loss of interference was an error of
the cells, and it follows the double well at Royer's $`2/h`$, where reading B needs a deeper background.

**Words used.** Only these, each explained where it first matters.

| word | meaning |
|---|---|
| phase space | the plane of position $`X`$ and momentum $`P`$ of one particle on a line |
| $`W(X, P)`$ | Wigner's function, normalised so that $`\int W\,dX\,dP = 1`$ |
| half turn | rotation of phase space by 180° about a chosen point |
| even, odd | unchanged, or changed only in sign, by the half turn |
| world | one copy of the system, in which the particle has one position and one momentum |
| sign | a world's answer. A "yes" world has the sign $`+1`$ and is elsewhere in this project called a *positon*; a "no" world has $`-1`$ and is a *negaton* |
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
$`W`$, known as Husimi's function when the well is harmonic. Royer imagines a classical physicist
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
sharp. He adds a warning that matters in §10: to be *found* in a state does not mean having been in it before.

### 2.6 Two slits (1989)

One remark in the longer paper bears directly on this project. Royer mentions another way to measure $`W`$, and leaves it
for the simpler one above. Let the particle pass two narrow slits at equal distances either side of $`X`$, and measure its
momentum. The count at momentum $`P`$, added over all distances between the slits, is proportional to

```math
\frac{1}{\pi\hbar} + W(X, P) \;=\; \frac{2}{h} + W(X, P)
```

(his p. 27, where the momentum is printed as $`-p`$; with his own (44) and (53) it should be $`+p`$). This is the
combination that David pointed out as a non-negative solution of the QLE (§9). Here it is the count of an experiment, so it *cannot* be negative. With $`Y`$ for the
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
| Ozorio de Almeida 1998, 2006 | built phase-space mechanics on half turns and shifts | states the reading of §5 almost in words |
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

Two things are worth noting for the model. Each run gives a single yes or no, never a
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

That phrase is as near as this literature comes to the model of §5. The probabilities are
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

What this means for the model is said in §10.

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

- **Nobody has momentum $`Q/2`$.** For a packet with a small kicked part of amplitude $`c = 0.1`$, the
  probability of a momentum near $`Q/2`$ is $`5\times10^{-14}`$, and near $`Q`$ it is $`0.0092 \approx c^2`$. But the
  mean parity at $`Q/2`$ swings between $`+0.198`$ and $`-0.186`$, which is first order in $`c`$ (Part A3).
- **That is why $`W`$ responds first at the half step.** The relation between the old and the new momentum
  appears before the new momentum has any noticeable probability.
- **It is the cross-term of signal analysis.** In the Wigner–Ville distribution of a signal, two
  tones have an oscillating term midway between them. It is often called an artefact. Here it is the
  definite answer to a definite question.

---

## 5. The model: worlds that answer yes or no

*From here on, a proposal.*

Royer's $`p_\pm`$ are chances. The model takes them to be *fractions of worlds*.

**Definition RP3 (parity worlds).** *Phase space is filled evenly with worlds, at a density
$`N_0 \times 2/h`$, where $`N_0`$ is a large number. Each world has a position, a momentum and a
sign. Of the worlds near $`(X, P)`$, the fraction $`p_+(X, P)`$ says yes and $`p_-(X, P)`$ says no.
With $`n_\pm`$ the densities of the two kinds per unit $`N_0`$,*

```math
n_\pm = \frac{2}{h}\,p_\pm = \frac12\Bigl(\frac{2}{h} \pm W\Bigr) ,\qquad
n_+ - n_- = W ,\qquad n_+ + n_- = \frac{2}{h} .
```

*The probability of finding the particle in a region is the number of yes minus the number of no
there, divided by $`N_0`$.*

$`W`$ is then no longer a number of worlds that can go negative. It says how the worlds
*answer*. $`W = 0`$ does not mean "nothing here". It means that opinion is evenly divided.

A stadium is a fair picture. Every seat is taken, and everyone holds up a blue or an orange
card. From a distance one sees an image. Grey areas are not empty; they are half blue and half
orange.

![The model](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_model.png)

**Figure 6.** *(a) Three regions with equal numbers of worlds. (b) The elementary step: a "yes" world and
a "no" world, neighbours in momentum at one position, exchange signs. (c) The two readings of §7.*

**The question refers to the state, not to the world.** "Is the state unchanged by half a turn
about *me*?" A sign is a relation between one world and all the others. It is not a private
property like a charge.

For a pure state that relation can be written with worlds alone.

**Proposition RP9 (opposite worlds).** *Let the state be pure. For any point $`Z`$ of phase space, write $`z'`$ for the point opposite
$`z`$ about $`Z`$. Then*

```math
\bigl(p_+(Z) - p_-(Z)\bigr)^2 \;=\; h\int W(z)\,W(z')\,dz .
```

*Proof.* The right side is $`\mathrm{tr}(\rho\,\Pi_Z\,\rho\,\Pi_Z)`$, because an overlap of two states is $`h`$ times the integral of the
product of their $`W`$'s. For $`\rho = |\psi\rangle\langle\psi|`$ it equals $`\langle\Pi_Z\rangle^2`$ (Lean, for matrices: `mirror_pairs`), and
RP1 gives the left side. $`\square`$

The identity is known. Saraceno and Ozorio de Almeida (2015) have it as their (84), and credit it to Chountasis and Vourdas (1998) and to Ozorio de Almeida, Vallejos and
Saraceno (2005). Its reading in terms of worlds is this:

- Pair every world with one at the opposite point about $`Z`$, and count pairs that agree minus pairs that disagree. Four times
  that number, divided by $`N_0`$, is $`(p_+ - p_-)^2`$ at $`Z`$. **How strongly the worlds at a place are of one mind is set by how well the
  worlds on either side of it agree.** Sampling 23 million pairs confirms the count (Part I5).
- It gives the strength of the vote and not its direction.
- It holds for pure states only. For an even mixture of the two pulses, opposite worlds about the middle of the gap still agree (0.48), while the
  vote there is evenly split (Part I4). So it is a test for purity that a set of worlds can be put to without a wave function.

**Each world answers only its own question.** Parities about different points do not commute, so no single system has
definite answers to all of them. The model does not need that. It needs only that the worlds at one
point split in the proportion $`p_+ : p_-`$.

---

## 6. Interference without interaction

When no force acts, the QLE says only that $`W`$ is carried along straight lines, so $`n_+`$ and
$`n_-`$ are too. **Every world keeps its sign and moves at its own velocity $`P/m`$, and nothing else
happens** (Remark RP4; in zero-gap terms, Proposition ZG6). Bill Page made this point about superpositions on
10 November. What parity adds is what the stripes are.

![David's zero-gap state, carried by worlds in straight lines](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_free.png)

**Figure 7.** *The zero-gap state, sampled with 7.8 million worlds ($`N_0 = 10^5`$; time in units
$`ma^2/\hbar`$). (a), (d) Fraction of worlds saying yes. (b), (e) The two counts. (c), (f) Their
difference, and the exact density of Proposition ZG2. Dotted in (f): the same run with the worlds
of the gap dealt half and half.*

- **At $`t = 0`$ the gap holds as many worlds as anywhere else.** They answer in stripes. At any one
  position the "yes" and the "no" stripes balance, so the probability there is zero.
- **Then the stripes separate.** They lie at different momenta, so they travel different distances. By
  $`t = 1.5`$ they are side by side in position, and *that* is the fringe pattern.
- **Without the stripes there are no fringes.** If the worlds of the gap answer at random, the
  two pulses spread and merely overlap. That is a mixture.
- **The match is as good as counting allows.** The distance from the exact density is $`0.175`$, and
  counting noise alone would give $`0.176`$ (Part B). Panels (b) and (e) show why it is noisy.

So interference needs no wave travelling with the particle and no interaction between worlds. It
needs a particular pattern of answers to begin with, and motion.

---

## 7. With a force: what becomes of the trajectory

Classically a force $`-V'(X)`$ carries every world. Quantum mechanics adds a further current of
net sign in momentum. Call it $`J_q`$. At a given position it is fixed by the potential and by the signs
of the worlds there (step 30, IL1, less its classical part). It vanishes when the potential is at most
quadratic. The QLE is

```math
\frac{\partial W}{\partial t} + \frac{P}{m}\frac{\partial W}{\partial X}
+ \frac{\partial}{\partial P}\bigl(-V'(X)\,W + J_q\bigr) = 0 .
```

**Proposition RP5 (two populations).** *Let half of $`J_q`$ be carried by "yes" worlds one way and half
by "no" worlds the other way. Then*

```math
\frac{\partial n_\pm}{\partial t} + \frac{P}{m}\frac{\partial n_\pm}{\partial X}
+ \frac{\partial}{\partial P}\Bigl(-V'(X)\,n_\pm \pm \frac{J_q}{2}\Bigr) = 0 ,
```

*the difference of the two equations is the QLE, and the total stays at $`2/h`$ everywhere.*

*Proof.* The two currents differ by $`-V'W + J_q`$ and add up to $`-V'(X)\,(2/h)`$, which does not
depend on $`P`$ (Lean: `cur_diff`, `cur_sum`; Part A4). $`\square`$

These equations say how many worlds of each kind go where. They do not say which. There are two
natural choices.

**Reading A: Newton's paths, changing signs.** Every world obeys Newton's law for ever. The quantum
current consists of exchanges: a "yes" world and a "no" world, neighbours in momentum at one position,
swap signs (Lean: `exchange_net`, `exchange_number`). In this reading nothing ever tunnels. A
world stopped by a barrier hands its yes to a neighbour with enough momentum to cross.

**Reading B: permanent signs, bent paths.** Each kind of world flows at its own velocity,

```math
\frac{dX}{dt} = \frac{P}{m} ,\qquad
\frac{dP}{dt} = -V'(X) \pm \frac{J_q}{2n_\pm} = -V'(X) \pm \frac{J_q}{2/h \pm W} .
```

The last term is a quantum force that all the worlds at $`X`$ exert together, in opposite
directions on "yes" and "no" worlds. This reading keeps a rule the ladder already has, that no event
changes a world's sign (step 25, Proposition WC6). Reading A gives it up.

**Proposition RP6 (the force is finite).** *The quantum force on a "yes" ("no") world is finite except where
$`p_+`$ ($`p_-`$) is zero, that is, where the state is exactly odd (even) about that very point.*

*Proof.* RP1 with the formula above (Lean: `force`, `dens_pos`). $`\square`$

A special state can have such points: the centre of a Gaussian packet is one, for "no" worlds. The usual
way to give $`W`$ trajectories is $`dP/dt = J/W`$ (Donoso and Martens 2001), which is infinite on whole
curves, wherever $`W = 0`$. For that reason Oliva, Kakofengitis and Steuernagel (2018) conclude that
anharmonic systems have no trajectories in phase space. There is no conflict. Their trajectories
would belong to $`W`$. These belong to $`n_+`$ and $`n_-`$, which do not vanish where $`W`$ does.

![The same four worlds in the two readings](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_tracks.png)

**Figure 8.** *Four worlds meeting a barrier, the same four in both panels, chosen to show the
effect. In (b) the two "yes" worlds cross although Newton would turn them back, and the two "no" worlds are
held back although Newton would let them cross.*

Among 4000 worlds followed from the region of the incoming packet (Part F):

| | cross under Newton | cross in reading B |
|---|---|---|
| "yes" worlds (2809) | 25.2 % | 32.0 % |
| "no" worlds (1191) | 32.6 % | 20.2 % |

That is tunnelling in reading B: "yes" worlds are helped over and "no" worlds are hindered, and both
raise the excess on the far side.

**Remark RP7 (two of three).** *Of Newton's paths, permanent signs and quantum mechanics, one can
have any two. All three hold together only when $`J_q = 0`$, for instance in free or harmonic
motion.*

So the trajectory does not disappear, but it is not unique either. More than that: some or all of the
classical force can be moved from the motion into the push, and $`W`$ and the even filling stay the
same. No observation picks out *the* path of a world, much as none picks out a gauge. This agrees
with Proposition FL10 of step 27.

---

## 8. Do the simulations work?

Both readings were run on step 30's two test problems. The push is counted from the worlds
themselves in cells of phase space. Schrödinger's equation is used only to deal the first signs and to
check the end result.

![Results](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_results.png)

**Figure 9.** *(a) A packet after meeting a barrier. (b) An anharmonic well: the purity
$`2\pi\hbar\int W^2`$ relative to its exact value; a fall means lost interference. The lines for step 30's
rule and for parent events, its predecessor, are taken from step 30 §7.4; all use cells
$`0.25\times0.125`$. (c), (d) $`W`$ in that well after 24 time units, exact and simulated;
only the oval region was filled with worlds.*

**Barrier** (Part C). Exact transmission 0.4997, Newton alone 0.251.

| | transmission | runs |
|---|---|---|
| B, classical force in flight | $`0.504 \pm 0.003`$ | 16 |
| B, whole force by push | $`0.513 \pm 0.003`$ | 16 |
| A, classical force in flight | $`0.484 \pm 0.006`$ | 8 |
| A, whole force by exchange | $`0.495 \pm 0.006`$ | 8 |

These use $`N_0 = 10^4`$ and cells $`0.25\times0.0625`$.

**Anharmonic well** (Part D). Purity divided by its exact value.

| | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ |
|---|---|---|---|
| **B**, sine force by push | $`0.993 \pm 0.001`$ | $`0.998 \pm 0.001`$ | $`1.001 \pm 0.001`$ |
| B, classical force in flight | $`1.004 \pm 0.002`$ | $`1.004 \pm 0.002`$ | $`1.003 \pm 0.002`$ |
| A, classical force in flight | $`0.962 \pm 0.007`$ | $`0.875 \pm 0.008`$ | $`0.783 \pm 0.003`$ |
| A, sine force by exchange | $`0.858 \pm 0.006`$ | $`0.754 \pm 0.006`$ | $`0.628 \pm 0.009`$ |
| step 30's rule, from that note | 0.995 | 0.904 | 0.821 |

Here $`N_0 = 2\times10^4`$, with 8 runs for B and 4 for A.

- **Reading B keeps the interference.** Step 30's rule loses it because a positon and a negaton that
  share a cell are removed, along with whatever $`W`$ does inside the cell (open item IL-SP1). In reading B nothing is
  ever removed, and cells are used only for counting.
- **Reading A, on these cells, does not.** Each exchange passes a sign to a partner chosen at random in the next
  cell, which is a small random step. *Corrected on 26 December 2026:* the loss is an error of the cells and not a property of the
  reading. It falls when the cells shrink, and it is gone when worlds sit on a lattice (§13.3).
- **Purity alone could hide a wrong state,** so the overlap with the exact $`W`$ was measured too:
  0.997 at $`t = 24`$ for B with the sine
  force by push, and 0.974 with it in flight.

- **The filling stays even, for this long.** After 24 time units the number of worlds per patch of phase space was still
  uniform, to better than random counting would give.

**Two faults, both real.**

- **Noise.** One barrier run with $`N_0 = 10^4`$ has 830 000 worlds, and its transmission scatters by
  about 0.013. Step 30's rule at $`N_0 = 10^5`$ uses about a fifth as many worlds and scatters by
  about 0.001.
- **Error at finite size.** Reading B divides by $`2/h \pm W`$, which is estimated by counting in cells.
  With finite cells and finitely many worlds its mean is therefore not exact, while that of step 30's
  rule is, apart from its cells.

### The error at finite size

A separate study (`src/study_parity_worlds_bias.py`) measured this error at the barrier for reading B. Part of it runs without any noise, by putting on
each point of a regular lattice a "yes" world of weight $`p_+`$ and a "no" world of weight $`p_-`$. The exact transmission is
0.4997.

| cells | whole force by push | classical force in flight |
|---|---|---|
| $`0.25\times0.0625`$ | 0.5130 | 0.5051 |
| $`0.125\times0.03125`$ | 0.5034 | 0.4930 |
| $`0.0625\times0.015625`$ | 0.5007 | 0.4983 |

**Whole force by push.** The error has two parts, and both can be removed by extrapolation.

- *Cells.* It falls nearly as the square of the cell width. The time step has no effect (0.5129 to 0.5130 for steps from 0.04 to 0.005).
- *Few worlds.* With random worlds there is an extra error that depends only on the number $`n`$ of worlds per cell. It falls as
  $`n^{-1.03 \pm 0.06}`$, the same for two cell sizes, and is about 0.027 at $`n = 5`$ and 0.003 to 0.004 at $`n = 40`$.

With $`s`$ the cell area in units of the coarse cell, 2352 runs with random worlds fit $`T = T_0 + 0.012\,s + 0.14/n`$, and give
$`T_0 = 0.5008 \pm 0.0008`$. The noise-free runs give 0.4998. *More worlds at fixed cells would settle at 0.513, not at 0.4997.*

**Classical force in flight.** The table has each value at a step small enough to matter no more. On the finest cells that takes a step of 0.005 or less: at 0.02 the
result is 0.4625. An earlier version of this section gave such a number (0.4640) as a sign that this version gets worse with finer cells. That was an error of the time step. The error
does shrink on the finest cells, but it changes sign on the way, so it cannot be extrapolated from these three.

### A limit of reading B: the double well

The barrier and the well above were followed for short times. A harder test (`src/study_double_well.py`) puts a packet at the bottom of the left well of
$`V = \tfrac12\omega^2x^2 + b\,e^{-x^2/2w^2}`$, with $`\omega = 0.8`$, $`b = 3`$, $`w = 0.6`$, and follows it for two tunnelling periods of 59.8. The exact chance
of finding it on the right swings between 0.02 and 0.97. Under Newton's law it stays below 0.14.

**Reading B, as defined in §5, fails this test.** It is right for about half a period. Then the filling becomes uneven, $`\lvert W\rvert`$ exceeds $`2/h`$ in places, and at the end the
packet is in the wrong well. The reason can be seen in the equations.

**Proposition RP10 (an uneven filling).** *Let the worlds have density $`B + \sigma`$ instead of $`B = 2/h`$, so that $`n_\pm = \tfrac12(B + \sigma \pm W)`$, while the force on them is that of
RP6, $`\pm J_q/(B \pm W)`$. Then*

```math
\text{net current} = J_q\Bigl(1 + \frac{B\,\sigma}{B^2 - W^2}\Bigr) ,\qquad
\frac{\partial\sigma}{\partial t} + (\text{classical flow}) = \frac{\partial}{\partial P}\Bigl[\frac{J_q\,W}{B^2 - W^2}\,\sigma\Bigr] .
```

*Proof.* Multiply densities by forces and add or subtract (Lean: `uneven_net`, `uneven_sum`). $`\square`$

So $`\sigma = 0`$ is a solution, but nothing restores it. An unevenness is carried along and squeezed together, and most strongly where $`\lvert W\rvert`$ is close to
$`B`$. A packet at rest in a well is at that limit all the time. Four times as many lattice points only delay the failure.

*This limit belongs to reading B.* With one world on each site of a lattice, and answers that change, depth 1 is enough (§13.4). The rest of this section asks what permanent signs with smooth paths need.

**A deeper background helps reading B.** Let the worlds fill phase space at $`\nu\cdot 2/h`$, with a fraction $`\tfrac12(1 + \tfrac{h}{2}W/\nu)`$ of yes. Then $`B`$ is replaced by $`\nu B`$ above, and $`W`$ never comes near it. Without noise, on cells
$`0.125\times0.1`$:

| depth $`\nu`$ | rms error of the chance on the right, two periods | the same, 4 times the lattice points |
|---|---|---|
| 1 (Royer) | 0.28 | 0.30 |
| 1.5 | 0.096 | |
| 2 | 0.026 | 0.018 |
| 4 | 0.016 | 0.016 |
| 8 | 0.017 | |

- The run at depth 1 is chaotic: a repeat on another machine gave 0.36. At depth 2 and 4 the two machines agree to four digits.
- **It costs part of the reading.** At depth 2 only half of the worlds answer Royer's question, and the rest in effect toss a coin. Royer's $`2/h`$ is the least background
  with non-negative counts, and for reading B it proves too shallow. This is the question of the depth of the sea again (step 24), but only for those who want permanent signs with smooth paths. That choice is Bill Page's.
- Counting $`n_\pm`$ from the worlds, in place of $`\tfrac12(2/h \pm W)`$, does not cure depth 1 (0.47).

**Finer cells.** At depth 2 the force of RP6 holds when the cells are made finer, if there are enough worlds in each. The counted force does not. Without noise, rms error over two periods:

| cells | worlds per cell | force of RP6 | counted $`n_\pm`$ |
|---|---|---|---|
| $`0.125\times0.1`$ | 72 | 0.022 | 0.025 |
| $`0.0625\times0.05`$ | 18 | 0.043 | 0.24 |
| $`0.0625\times0.05`$ | 72 | **0.012** | 0.14 |
| $`0.0625\times0.05`$ | 162 | | 0.091 |

At depth 4 the counted force gives 0.010 on the finer cells with 72 worlds in each. *An earlier version of this section said that depth 2 fails again on finer cells. That was the counted force only.*

![The double well](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_double_well.png)

**Figure 10.** *The chance of being in the right well, with random worlds ($`N_0 = 2\times10^4`$). (a) Reading B at depth 1 leaves the exact curve after half a period and then gives values
that no probability can have. At depth 2 it follows the curve for two periods. (b) Reading A with worlds at free positions, on the same cells. The interference is lost. The loss
shrinks with the cells (§13.3) and is not a property of the reading; on a lattice it follows the curve (figure 13.3b).*

**Random worlds in reading B.** Cells $`0.125\times0.1`$, 180 runs, of which 108 are in the table. The first two columns of errors are for the mean of the runs, over all times. An overlap or purity of 1 is exact.

| depth, force | $`N_0`$ | runs | rms error | largest error | overlap at $`t = 120`$ | purity at $`t = 120`$ |
|---|---|---|---|---|---|---|
| 1, RP6 | 20 000 | 12 | 0.24 | 0.78 | 0.54 | $`5 \pm 3`$ |
| 2, RP6 | 10 000 | 24 | 0.028 | 0.089 | 0.868 | $`0.836 \pm 0.008`$ |
| 2, RP6 | 40 000 | 16 | 0.016 | 0.049 | 0.916 | $`0.916 \pm 0.004`$ |
| 2, counted | 10 000 | 24 | 0.065 | 0.17 | 0.920 | $`0.980 \pm 0.006`$ |
| 2, counted | 40 000 | 16 | 0.021 | 0.074 | 0.985 | $`1.013 \pm 0.002`$ |
| 4, counted | 20 000 | 16 | 0.012 | 0.040 | 0.987 | $`1.008 \pm 0.004`$ |

- **At depth 2 or more, permanent signs with bent paths reproduce two full periods of tunnelling,** with noise and with the push counted from the worlds. The errors shrink as worlds are added.
- **A deeper background is not a waste of worlds.** With the counted force, depth 4 at $`N_0 = 20\,000`$ has as many worlds as depth 2 at 40 000, and about half the error.
- **Reading A,** in the same program with free positions, gave an error of 0.22 and a purity of 0.20 (8 runs, $`N_0 = 20\,000`$). The error falls to 0.11 on cells a quarter as wide (§13.3). On a lattice the error is 0.0077 at best, at depth 1 (§13.4).
- So the double well does not force a deeper background on the parity model. It asks for one only if signs are permanent and paths are smooth.

---

## 9. How this relates to earlier models

The three models differ mainly in what they put where $`W = 0`$.

| | David's fixed sea | step 30 | this note |
|---|---|---|---|
| where $`W = 0`$ | positons at the level of the sea | empty | as many yes as no |
| negatons | a fixed, uniform background | worlds that move | worlds that move |
| the elementary step | a pair moves by joining an occupied cell; rate goes as a product of two occupancies | one unit steps between neighbouring cells | two worlds exchange signs, or paths bend |
| rate linear in the net count | only for a deep sea | yes | yes in A; B divides by $`2/h \pm W`$ |
| births and annihilations | none | on $`W = 0`$ | none |
| level of the background | a free number $`B`$ | none | $`2/h`$, set by $`\hbar`$, but too shallow for reading B over long times (§8, §13.4) |

The first column is this note's reading of David Cyganski's August memo, slides and call of 10
November. His observation that $`W + 2/h`$ is a non-negative solution of the QLE is the root of this
model: $`W + 2/h = 2n_+`$. Royer came upon the same sum in 1989, as a two-slit count (§2.6). What is new here is that parity gives the background a
meaning, that the negatons take part, and that both kinds have regular paths. Hall, Deckert and
Wiseman (2014) also have permanent worlds with a force between them, but in ordinary space and without signs.
A short search found no published model in which the even and odd populations have
trajectories of their own.

---

## 10. What remains mysterious

- **Why is probability an excess?** The rule "yes minus no" is a postulate. David's
  objection to a sea of worlds that "don't count" is softened here, since background worlds take
  part and answer the same question as all the others, but it is not removed.
- **What is a world asked, and by whom?** The laboratory asks one question at one point, and one
  system gives one answer. The model has every world hold its answer ready, whether or not anyone
  asks. That is an addition to quantum mechanics, and Royer would not have made it: for him the outcome does not tell what
  was there before (§2.5).
- **Does it explain Bell's inequality?** No. The four settings of §3.3 are four points of the
  space of two particles, so they concern four different groups of worlds, and each group has the right
  fraction of yes. Nothing contradicts the $`2.19`$. But a pair in the laboratory chooses its answer
  after the settings are chosen, and the model has no account yet of how a measurement picks a world.
- **Where does the push come from?** Its strength is still read from the potential
  across a chord (IL-SP6).
- **Not every pattern of answers is a quantum state.** The start has to be admissible, as in every model of this project.

### Open items

- **RP-SP1.** *The leanest background.* Most of the noise comes from worlds far from the state. How much
  of phase space has to be filled?
- **RP-SP2.** *The finite-size error of reading B.* Settled for the whole force by push (§8): the square of the cell width plus one over the number of worlds
  per cell. Open: why the error of the other version changes sign with the cells, and whether there is an estimate of the force that avoids cells.
- **RP-SP3.** *Harder tests of reading B.* The double well is done (§8). It shows the limit of RP10 at depth 1, and two periods of tunnelling at depth 2 and more. For reading A on a lattice see §13.4. Open: two slits, still longer times, and step 30's rule at equal cost.
- **RP-SP4.** *More particles.* In $`n`$ dimensions the background has density $`(2/h)^n`$ and fills the
  whole space, which is worse than step 30. Two particles on a line are the first test, with one sign per pair (§3.3).
- **RP-SP5.** *An action for reading B.* Permanent worlds with a finite force are a natural setting for
  the one sought in IL-SP5.
- **RP-SP6.** *Measurement.* How does one yes or no in the laboratory relate to the worlds at that point? Royer's experiment (§2.5) is the
  case to work out. The kick moves all worlds alike. In a harmonic well they then circle $`(X, P)`$ with their signs fixed, since there is no quantum force. The
  chance of level $`n`$ is an excess of yes over no, weighted by the $`W`$ of that level. But no world *has* a level, so the model does not yet say what
  happens in a single run that ends in level 3.
- **RP-SP7.** *A stable filling.* What keeps the filling even? In §13 the lattice does, because no world moves in momentum. RP10 shows that reading B has no restoring force. Is there one for permanent signs with smooth
  paths at depth 1? If not, how deep must their background be, and is there a reason for that depth? Depth 1.5 is not enough over two periods. Why does the counted force fail on finer cells at depth 2?

---

## 11. Verification

**Lean** (4.36.0, Mathlib v4.36.0): `lean/Wpmw/ParityWorlds.lean`, built with `lean_build` at commit
`8fb8f85` on 24 December 2026, status ok (log `20261224-131928-build-wpmw/build.out`). The axioms of the
cited theorems are at most `propext`, `Classical.choice` and `Quot.sound` (run
`20261224-131943-wpmw-parity-worlds-axioms-2`). What is proved is the algebra of RP1, RP2, RP5, RP6 and RP8, the sum over levels of §2.5, and RP9 for matrices. The
integrals over $`Y`$, the completeness of the levels, the QLE itself and everything numerical are not formalised.

RP10 was added on 26 December: build at commit `cebd229`, status ok (log `20261226-153102-build-wpmw/build.out`), axioms of `uneven_net` and `uneven_sum` as above (run
`20261226-153131-wpmw-uneven-axioms`).

**Demo.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_signs_as_parities.py`, on two
cores (it needs `numba`). Parts A to F were run at commit `e04fd3a` and Part H at `284f9ad`; the changes
in between do not touch the earlier parts. Part I was added after Royer's later papers were read. Part A is exact or by quadrature. Parts B to F are
numerical, with fixed seeds, and Parts H and I are numerical without chance, except I5; the errors are one standard error, by jackknife for the purity. In Part H the last line, 0.4640, is an error of the time step (§8).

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
  A4 two fluids: current difference - (-V'W + Jq), current sum + V'B = 0 0
     force on a yes world - [-V' + Jq/(B + W)], on a no world - [-V' - Jq/(B - W)] = 0 0
  A5 one exchange of signs: net change (donor, receiver) = (-2, 2) , change in the
      number of worlds = (0, 0)
  A6 squeezed pair (r = 3), W > 0 everywhere: fractions of yes at the four joint
      settings 1.0000, 0.8968, 0.8968, 0.6984
     E1 + E2 + E3 - E4 = 2.1905  (local bound 2; 1 + 3/2^(4/3) = 2.1906)

=== Part B: the zero-gap state, straight lines and fixed signs ===
  7,826,574 worlds, N0 = 100000, |p| < 6 (probability beyond: 5.3e-04)
  t = 0.0: L1 distance of (yes - no) from |psi|^2 = 0.203 (counting noise alone: 0.176);
      at X = 0: 38325 yes, 38232 no; largest |psi|^2 in the gap: 0.000, counted 0.018
  t = 1.5: L1 distance of (yes - no) from |psi|^2 = 0.175 (counting noise alone: 0.176);
      at X = 0: 39595 yes, 36660 no; largest |psi|^2 in the gap: 0.208, counted 0.222

=== Part C: a Gaussian barrier (height 0.75, width 0.5; t = 14) ===
  exact transmission 0.4997; Newton alone 0.2507
  B, classical force in flight  : T = 0.5040 +- 0.0032 (16 runs, spread of one 0.013);
      worlds 83 N0; L1 of the mean density 0.153; floored 6e-07 of the kicks [267 s]
  B, whole force by push        : T = 0.5128 +- 0.0031 (16 runs, spread of one 0.012);
      worlds 83 N0; L1 of the mean density 0.129; floored 7e-07 of the kicks [197 s]
  A, classical force in flight  : T = 0.4838 +- 0.0057 (8 runs, spread of one 0.016);
      worlds 83 N0; L1 of the mean density 0.279; exchanges 45.3 N0, blocked 4.5% [43 s]
  A, whole force by exchange    : T = 0.4946 +- 0.0056 (8 runs, spread of one 0.016);
      worlds 83 N0; L1 of the mean density 0.243; exchanges 25.3 N0, blocked 6.0% [24 s]

=== Part D: the anharmonic well (omega = 0.4, V1 = 0.5, k = 1), N0 = 2e4 ===
  at t = 6, 12, 24
  B, classical force in flight  : purity/exact 1.004 +- 0.002, 1.004 +- 0.002, 1.003 +-
      0.002; overlap with exact 1.000, 0.992, 0.974 (8 runs, 40 N0 worlds) [253 s]
      worlds per 0.5 x 0.25 patch at t = 24: mean 1.0002 of the start, spread 2.9%
          (independent throws 3.5%)
  B, whole force by push        : purity/exact 0.993 +- 0.001, 0.998 +- 0.001, 1.001 +-
      0.001; overlap with exact 0.995, 0.997, 0.997 (8 runs, 40 N0 worlds) [170 s]
      worlds per 0.5 x 0.25 patch at t = 24: mean 1.0000 of the start, spread 2.0%
          (independent throws 3.5%)
  A, classical force in flight  : purity/exact 0.962 +- 0.007, 0.875 +- 0.008, 0.783 +-
      0.003; overlap with exact 0.978, 0.933, 0.867 (4 runs, 40 N0 worlds) [80 s]
  A, whole force by exchange    : purity/exact 0.858 +- 0.006, 0.754 +- 0.006, 0.628 +-
      0.009; overlap with exact 0.917, 0.846, 0.752 (4 runs, 40 N0 worlds) [24 s]

=== Part E: the barrier with few worlds, reading B ===
  cells 0.25 x 0.0625; exact 0.4997
  classical force in flight:     5 worlds per cell, 60 runs: T = 0.4787 +- 0.0041 [111 s]
  classical force in flight:    15 worlds per cell, 40 runs: T = 0.5064 +- 0.0029 [167 s]
  classical force in flight:   199 worlds per cell, 12 runs: T = 0.5030 +- 0.0013 [780 s]
  whole force by push      :     5 worlds per cell, 60 runs: T = 0.5355 +- 0.0052 [131 s]
  whole force by push      :    15 worlds per cell, 40 runs: T = 0.5252 +- 0.0033 [166 s]
  whole force by push      :   199 worlds per cell, 12 runs: T = 0.5130 +- 0.0021 [686 s]

=== Part F: 4000 worlds followed through the barrier (N0 = 2e4, classical force in
    flight) ===
  yes worlds (2809): cross under Newton 25.2%, with permanent signs 32.0%; cross only
      then: 191, only under Newton: 0
  no  worlds (1191): cross under Newton 32.6%, with permanent signs 20.2%; cross only
      then: 1, only under Newton: 149
  reading A: exchanges per followed world, mean 5.2

=== Part H: reading B at the barrier without noise (weighted lattice) ===
  exact 0.4997; points per 0.25 x 0.0625 in brackets
  whole force by push      : cells 0.25 x 0.0625 (6 x 6): T = 0.5129 [39 s]
  whole force by push      : cells 0.25 x 0.0625 (12 x 12): T = 0.5130 [127 s]
  whole force by push      : cells 0.125 x 0.03125 (6 x 6): T = 0.5049 [37 s]
  whole force by push      : cells 0.125 x 0.03125 (12 x 12): T = 0.5034 [124 s]
  whole force by push      : cells 0.0625 x 0.015625 (6 x 6): T = 0.5156 [106 s]
  whole force by push      : cells 0.0625 x 0.015625 (12 x 12): T = 0.5007 [188 s]
  classical force in flight: cells 0.25 x 0.0625 (6 x 6): T = 0.5031 [33 s]
  classical force in flight: cells 0.25 x 0.0625 (12 x 12): T = 0.5048 [130 s]
  classical force in flight: cells 0.125 x 0.03125 (6 x 6): T = 0.4874 [40 s]
  classical force in flight: cells 0.125 x 0.03125 (12 x 12): T = 0.4930 [138 s]
  classical force in flight: cells 0.0625 x 0.015625 (6 x 6): T = 0.4584 [110 s]
  classical force in flight: cells 0.0625 x 0.015625 (12 x 12): T = 0.4640 [215 s]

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

"Classical force in flight" means that the whole classical force acts on every world as it moves, and only
$`J_q`$ is pushed. "By push" (or "by exchange") means that the force of the barrier, or of the sine wave in
the well, is carried entirely by the push. "Floored" counts the kicks where $`2/h \pm W`$ was below 2 per cent of
$`2/h`$ and was raised to that.

**The two studies of §8** ran on Bill Page's server (i7-6800K, 12 threads) on 26 December 2026, in double precision, as background jobs from pinned commits.

*Error at finite size:* `src/study_parity_worlds_bias.py`, jobs `20261226-122111-parity-bias-study` (`27bfe3d`) and `20261226-142356-parity-bias-study-3` (`e782e13`), 2392
runs with seeds 0, 1, 2, ... Summary printed at `cebd229` (part):

```text
  exact 0.4997
  Set 1, no noise: push, hx, hp, dt, reach, lattice: T, T - exact
    remainder 0.25    0.0625    0.005  20    12: 0.5051 +0.0053
    remainder 0.125   0.03125   0.0025 20    12: 0.4930 -0.0068
    remainder 0.0625  0.015625  0.02   20    12: 0.4625 -0.0372
    remainder 0.0625  0.015625  0.01   20    12: 0.4940 -0.0057
    remainder 0.0625  0.015625  0.005  20    12: 0.4981 -0.0016
    remainder 0.0625  0.015625  0.0025 20    12: 0.4983 -0.0014
    whole     0.25    0.0625    0.04   0     12: 0.5129 +0.0132
    whole     0.25    0.0625    0.02   0     12: 0.5130 +0.0133
    whole     0.25    0.0625    0.005  0     12: 0.5130 +0.0133
    whole     0.125   0.03125   0.02   0     12: 0.5034 +0.0036
    whole     0.0625  0.015625  0.02   0     12: 0.5007 +0.0010
  Set 2, random worlds: hx, hp, N0, worlds per cell, runs: mean T, minus the noise-free
      value; spread of one run
    0.25   0.0625     1000     5.0  960: 0.5399 +- 0.0013, +0.0266; 0.0408
    0.25   0.0625     2000     9.9  480: 0.5262 +- 0.0012, +0.0129; 0.0273
    0.25   0.0625     4000    19.9  240: 0.5182 +- 0.0012, +0.0049; 0.0186
    0.25   0.0625     8000    39.8  120: 0.5175 +- 0.0012, +0.0042; 0.0129
    0.25   0.0625    16000    79.6   60: 0.5131 +- 0.0016, -0.0002; 0.0121
    0.25   0.0625    32000   159.2   36: 0.5133 +- 0.0013, +0.0000; 0.0076
    0.125  0.03125    4000     5.0  240: 0.5311 +- 0.0012, +0.0276; 0.0183
    0.125  0.03125    8000     9.9  120: 0.5172 +- 0.0011, +0.0137; 0.0123
    0.125  0.03125   16000    19.9   60: 0.5112 +- 0.0010, +0.0076; 0.0078
    0.125  0.03125   32000    39.8   36: 0.5068 +- 0.0009, +0.0032; 0.0052
  fit to set 2, T = T0 + a s + c/n (s: cell area, coarse = 1; n: worlds per cell):
      T0 = 0.5008 +- 0.0008, a = 0.0117 +- 0.0010, c = 0.1361 +- 0.0056; chi2 = 3.8 for 7
  excess over the noise-free value = c n^-a: c = 0.141 +- 0.016, a = 1.03 +- 0.06
  noise-free, cells to zero as the square of the width: 0.4998 from the two finest
```

*Double well:* `src/study_double_well.py --sets XDS`, job `20261226-145411-double-well-depth` (`ea0ee36`); the 0.36 is from a run of the same script in Claude's workspace. Summary (part; "even" is
the force of RP6, "counted" uses the counted $`n_\pm`$):

```text
  wells at x = -+1.359, barrier 2.178 above them; packet width 0.371
  levels above the bottom [0.749  0.854  2.0484 2.4397], weights [0.442  0.4435 0.0018
      0.0424]; tunnelling period 59.81
  P(x > 0): exact between 0.019 and 0.972; Newton between 0.019 and 0.137
  rms error of P over 0 < t < 120, cells 0.125 x 0.1, dt 0.02
    even, depth 1, lattice 6 x 6: 0.2837, to t = 60 0.0992
    even, depth 1.5, lattice 6 x 6: 0.0958, to t = 60 0.0307
    even, depth 2, lattice 6 x 6: 0.0255, to t = 60 0.0126
    even, depth 4, lattice 6 x 6: 0.0164, to t = 60 0.0087
    even, depth 8, lattice 6 x 6: 0.0165, to t = 60 0.0101
    counted, depth 1, lattice 6 x 6: 0.4651, to t = 60 0.4814
    counted, depth 2, lattice 6 x 6: 0.0396, to t = 60 0.0122
    counted, depth 4, lattice 6 x 6: 0.0161, to t = 60 0.0095
    even, depth 1, lattice 12 x 12: 0.3010, to t = 60 0.0560
    even, depth 2, lattice 12 x 12: 0.0184, to t = 60 0.0114
    even, depth 4, lattice 12 x 12: 0.0156, to t = 60 0.0085
```

*Double well, finer cells and random worlds:* `--sets XN12S`, job `20261226-150634-double-well-worlds` (`596fb4c`), 91 minutes, seeds 0, 1, 2, ...; the errors over all times are from `--sets M`
at `f1bd0f3`. Summary (part):

```text
  no noise, dt 0.05: rms error of P over 0 < t < 120
    even, depth 2, cells 0.125 x 0.1, lattice 6 x 6: 0.0220
    counted, depth 2, cells 0.125 x 0.1, lattice 6 x 6: 0.0247
    even, depth 2, cells 0.0625 x 0.05, lattice 6 x 6: 0.0431
    even, depth 2, cells 0.0625 x 0.05, lattice 12 x 12: 0.0115
    counted, depth 2, cells 0.0625 x 0.05, lattice 6 x 6: 0.2368
    counted, depth 2, cells 0.0625 x 0.05, lattice 12 x 12: 0.1424
    counted, depth 2, cells 0.125 x 0.1, lattice 12 x 12: 0.0109
    counted, depth 2, cells 0.0625 x 0.05, lattice 18 x 18: 0.0913
    counted, depth 4, cells 0.0625 x 0.05, lattice 12 x 12: 0.0099
  random worlds: error of the mean of P over 0 < t < 120
    B, even, depth 1, N0 20000, 12 runs: rms 0.2374, largest 0.7819
    B, even, depth 2, N0 10000, 24 runs: rms 0.0278, largest 0.0894
    B, even, depth 2, N0 20000, 24 runs: rms 0.0177, largest 0.0715
    B, even, depth 2, N0 40000, 16 runs: rms 0.0156, largest 0.0485
    B, counted, depth 2, N0 10000, 24 runs: rms 0.0647, largest 0.1721
    B, counted, depth 2, N0 20000, 24 runs: rms 0.0376, largest 0.1192
    B, counted, depth 2, N0 40000, 16 runs: rms 0.0208, largest 0.0737
    B, counted, depth 4, N0 10000, 24 runs: rms 0.0156, largest 0.0538
    B, counted, depth 4, N0 20000, 16 runs: rms 0.0115, largest 0.0397
    A, even, depth 1, N0 20000, 8 runs: rms 0.2225, largest 0.4422
```

*Double well, reading A by size of cell* (the table of §13.3): jobs `20261227-104016-double-well-reading-a` (`--sets X3SM` at `b90a4d4`, 46 minutes) and `20261227-113718-double-well-reading-a-steps` (`--sets X4SM` at
`9cf14f5`, 2 h 25 min). Summary (part; every line has 80 worlds per cell but the third, which has 318):

```text
  error of the mean of P over 0 < t < 120
    cells 0.25 x 0.2, dt 0.02, N0 5000, 4 runs: rms 0.2659, largest 0.4764
    cells 0.125 x 0.1, dt 0.02, N0 20000, 4 runs: rms 0.2197, largest 0.4513
    cells 0.125 x 0.1, dt 0.02, N0 80000, 4 runs: rms 0.2241, largest 0.4291
    cells 0.125 x 0.1, dt 0.01, N0 20000, 4 runs: rms 0.2255, largest 0.4407
    cells 0.125 x 0.1, dt 0.005, N0 20000, 4 runs: rms 0.2226, largest 0.4479
    cells 0.0625 x 0.05, dt 0.02, N0 80000, 4 runs: rms 0.1714, largest 0.3721
    cells 0.0625 x 0.05, dt 0.01, N0 80000, 4 runs: rms 0.1646, largest 0.3572
    cells 0.0625 x 0.05, dt 0.005, N0 80000, 4 runs: rms 0.1634, largest 0.3609
    cells 0.03125 x 0.025, dt 0.02, N0 320000, 4 runs: rms 0.1514, largest 0.3033
    cells 0.03125 x 0.025, dt 0.01, N0 320000, 3 runs: rms 0.1195, largest 0.2727
    cells 0.03125 x 0.025, dt 0.005, N0 320000, 3 runs: rms 0.1093, largest 0.2544
  purity / exact at t = 15, 30, 45, 60, 75, 90, 105, 120
    0.25 x 0.2, dt 0.02:      0.4281 0.2239 0.1622 0.1964 0.1744 0.1577 0.1426 0.1532
    0.125 x 0.1, dt 0.005:    0.5707 0.3853 0.3051 0.2543 0.2323 0.2072 0.2088 0.1955
    0.0625 x 0.05, dt 0.005:  0.7223 0.5628 0.4674 0.3890 0.3462 0.3105 0.2880 0.2650
    0.03125 x 0.025, dt 0.01: 0.7964 0.6790 0.6018 0.5270 0.4796 0.4375 0.4049 0.3749
    0.03125 x 0.025, dt 0.005: 0.8352 0.7158 0.6304 0.5494 0.4979 0.4488 0.4199 0.3793
```

A lattice of 6 x 6 is counted per $`0.125\times0.1`$ and for each sign. Figure 10 shows three runs of each kind repeated in Claude's workspace (`--sets XGF`).

---

## 12. Sources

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
- Donoso, A.; Martens, C. C. *Phys. Rev. Lett.* **87**, 223202 (2001).
- Grossmann, A. *Commun. Math. Phys.* **48**, 191 (1976). https://doi.org/10.1007/BF01617867
- Hall, M. J. W.; Deckert, D.-A.; Wiseman, H. M. *Phys. Rev. X* **4**, 041013 (2014).
- Koczor, B.; vom Ende, F.; de Gosson, M.; Glaser, S. J.; Zeier, R. *Ann. Henri Poincaré* (2023).
  https://arxiv.org/abs/1811.05872
- Leibfried, D. et al. *Phys. Rev. Lett.* **77**, 4281 (1996); Leibfried, D.; Pfau, T.; Monroe, C.
  "Shadows and Mirrors," *Physics Today*, April 1998, 22–28.
- Lutterbach, L. G.; Davidovich, L. *Phys. Rev. Lett.* **78**, 2547 (1997).
- Lvovsky, A. I.; Raymer, M. G. *Rev. Mod. Phys.* **81**, 299 (2009). A review that covers the
  parity-sorting interferometer. https://arxiv.org/abs/quant-ph/0511044
- Mukamel, E.; Banaszek, K.; Walmsley, I. A.; Dorrer, C. *Opt. Lett.* **28**, 1317 (2003).
  https://arxiv.org/abs/quant-ph/0302126
- Oliva, M.; Kakofengitis, D.; Steuernagel, O. *Physica A* **502**, 201 (2018).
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

## 13. Addendum (26 December 2026): one bit for each world

Bill Page asked whether the model could be held in memory as an array of bits, and what its evolution would then look like. It can. Trying it
also showed that §8 drew a wrong conclusion about reading A. Companion demo: `src/demo_parity_bits.py`.

### 13.1 The rule

Give every world a site on a lattice, and one bit for its answer: 0 for yes, 1 for no. Row $`j`$ of the lattice, $`j`$ negative or positive, has the momentum
$`p_j = j\,h_p`$. Along a row the sites are $`h_x = h_p\,\Delta t/m`$ apart. The first bits are dealt from $`W`$ with the chances of RP1, as evenly as possible, like
the dots of a printed grey. After that $`W`$ is not used again.

For counting, 64 neighbours in a row form a *word*, and the words at one position form a *column*. The boundaries of the words stay where they are, and the worlds move through them.

**Definition RP11 (worlds as bits).** *One step $`\Delta t`$ consists of a push and a drift.*

1. *Vote.* $`N_j`$ is the number of yes minus the number of no in the word of row $`j`$.
2. *Flow.* Through the face between rows $`f - 1`$ and $`f`$ passes the amount $`z_f = \sum_{j} g(f - j)\,N_{j}`$ of yes, counted in flips. The sum is over
   all rows of the column. Positive is towards larger momentum.
3. *Gain.* The word of row $`j`$ gains $`z_j - z_{j+1}`$, which is added to its *remainder* $`r_j`$.
4. *Flip.* When $`r_j`$ passes $`+\tfrac12`$, a no of the word becomes a yes and $`r_j`$ falls by 1. When it passes $`-\tfrac12`$, a yes becomes a no and $`r_j`$ rises by 1.
   If several flips are due, several are made.
5. *Drift.* The whole row $`j`$ moves by $`j`$ sites, which is exactly $`p_j\Delta t/m`$.

The weights are fixed by the potential. With $`n`$ rows, half-chords $`Y_k = \pi\hbar k/(n h_p)`$, $`0 < \lvert k\rvert < n/2`$, and a small step,

```math
g(u) \approx -\frac{\Delta t}{4\hbar\,n}\sum_{k}\frac{V(X + Y_k) - V(X - Y_k)}{\sin(\pi k/n)}\,\cos\frac{(2u - 1)\pi k}{n} .
```

The program uses the expression that is exact for a step of any length (Part A1). The *whole* force is in the push. If $`V`$ is at most quadratic the difference is
$`2Y_kV'(X)`$, and the push only shifts the pattern of votes by $`-V'(X)\Delta t`$, as Newton would (A2). What is quantum mechanical is the reach: at a barrier, rows far from
the face count too (figure 13.1b).

![A column of words, the weights, and a remainder](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_push.png)

**Figure 13.1.** *The barrier of §8 at $`t = 7`$, position $`x = -0.52`$. (a) Rows near $`p = 1`$. (b) The weights $`g`$, each curve divided by its largest value. (c) The
remainder of the marked word.*

**The remainder is a debt.** In the column of figure 13.1 no word gains more than 0.12 of a flip in that step (Part B). Leap years work the same way: a quarter of a day is owed each year, and
a whole day is inserted when enough is owed. In this rule the debt belongs to the *place*: the worlds drift on and leave it behind. §13.7 tries other rules.

**Proposition RP12 (what a push keeps).** *(a) The number of worlds at a site is always one. (b) In each column $`\sum_j (N_j + 2r_j)`$ does not change. (c) The flips made in a word
up to any time equal the gains it received, up to the change of its remainder, which is at most one flip as long as no word is full.*

*Proof.* (a) No step moves a world to an occupied site. (b) A flip changes $`N_j`$ by 2 and $`r_j`$ by $`-1`$, and the gains of a column add up to zero (Lean: `push_conserves`). (c) Lean: `flips_track`,
`remainder_le_half`. $`\square`$

Note that yes minus no *alone* is not conserved exactly. The remainders belong to the state.

### 13.2 Does it work?

![The well at t = 24 from the bits](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_well.png)

**Figure 13.2.** *The anharmonic well of §8 at $`t = 24`$. (a) Counted from the bits of one run (0.77 MB). (b) Exact. (c) The bits themselves.*

**Barrier** (Part C, 16 runs each). The exact transmission is 0.4997.

| | transmission | scatter of one run |
|---|---|---|
| $`h_p = 0.0625`$, $`\Delta t = 0.02`$ | $`0.5006 \pm 0.0002`$ | 0.0008 |
| the same, $`\Delta t = 0.01`$ | $`0.4998 \pm 0.0001`$ | 0.0004 |
| first bits dealt independently | $`0.508 \pm 0.008`$ | 0.031 |
| no remainders, flow rounded at random | $`0.495 \pm 0.002`$ | 0.009 |
| remainders thrown away | $`0.9233 \pm 0.0001`$ | 0.0003 |

- *Without the remainder the barrier disappears.* In the last row no world ever flips, and the packet moves freely.
- *A memory is not strictly needed.* Whole flips drawn at random with the right mean also give the barrier, with ten times the scatter.
- *The low noise is a technique.* It comes from the even start, not from the model.

**On a GPU** each word can be updated independently. The same integer arithmetic on a GTX 980 Ti gives the same bits as on the processor (Part G), at about $`10^{11}`$ worlds times steps per
second. That is about 20 times as fast as all twelve threads of that machine's processor: 2400 steps of the finest double well take 0.22 s. *Corrected on 27 December 2026:* the first version of the program gave the same bits, but it
started 256 times too many threads and read each column from slow memory once for every row, so that it was about 25 times slower.

### 13.3 The correction: reading A does keep the interference

In this rule every world coasts for ever at constant momentum, and only answers change. The flips of a column balance, up to the remainders. So it is a form of reading A, with the whole force in the
exchange. By §8 it should lose purity quickly. It does not (Part D, 8 runs each, purity divided by its exact value):

| | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ | $`t = 48`$ |
|---|---|---|---|---|
| bits, words 0.16 wide, $`h_p = 0.125`$ | $`0.993 \pm 0.008`$ | $`0.988 \pm 0.015`$ | $`0.974 \pm 0.015`$ | $`0.849 \pm 0.015`$ |
| bits, 0.08, 0.125 | $`1.014 \pm 0.005`$ | $`1.011 \pm 0.004`$ | $`0.995 \pm 0.006`$ | $`0.964 \pm 0.005`$ |
| bits, 0.08, 0.0625 | $`1.001 \pm 0.002`$ | $`0.995 \pm 0.002`$ | $`0.984 \pm 0.002`$ | $`0.936 \pm 0.004`$ |
| bits, 0.04, 0.0625 | $`1.004 \pm 0.001`$ | $`1.002 \pm 0.002`$ | $`1.001 \pm 0.003`$ | $`0.988 \pm 0.001`$ |

The overlap with the exact $`W`$ is 0.999 at $`t = 24`$ for the last row. As a control, §8's own program for reading A, with worlds at free positions, was run again with nothing changed but the cells
and the number of worlds (Part E, 4 runs each):

| cells | worlds per cell | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ |
|---|---|---|---|---|
| $`0.25\times0.125`$ (§8) | 199 | $`0.859 \pm 0.004`$ | $`0.756 \pm 0.005`$ | $`0.637 \pm 0.009`$ |
| $`0.25\times0.125`$ | 796 | $`0.860 \pm 0.003`$ | $`0.756 \pm 0.001`$ | $`0.642 \pm 0.002`$ |
| $`0.125\times0.0625`$ | 199 | $`0.917 \pm 0.002`$ | $`0.846 \pm 0.001`$ | $`0.757 \pm 0.001`$ |
| $`0.0625\times0.03125`$ | 199 | $`0.9505 \pm 0.0002`$ | $`0.9066 \pm 0.0003`$ | $`0.844 \pm 0.001`$ |

**So the loss is an error of the cells.** More worlds do not reduce it. Smaller cells do, by about a third for each halving. The cause named in §8 is right: a sign goes to a partner at a random place in the
next cell. But that is a fault of the simulation. The conclusion "reading A does not keep the interference" was wrong. That the loss goes all the way to zero with
free positions has not been shown.

**The same in the double well** (added on 27 December 2026). The packet of §8, two tunnelling periods, worlds at free positions, 80 in each cell, so that only the size of the cells changes (`src/study_double_well.py`, sets 3 and 4):

| cells | runs | purity at $`t = 15`$ | at $`t = 60`$ | at $`t = 120`$ | rms error of the chance on the right |
|---|---|---|---|---|---|
| $`0.25\times0.2`$ | 4 | $`0.43 \pm 0.04`$ | $`0.20 \pm 0.03`$ | $`0.15 \pm 0.02`$ | 0.27 |
| $`0.125\times0.1`$ (figure 10) | 4 | $`0.571 \pm 0.015`$ | $`0.254 \pm 0.013`$ | $`0.196 \pm 0.014`$ | 0.22 |
| $`0.0625\times0.05`$ | 4 | $`0.722 \pm 0.002`$ | $`0.389 \pm 0.005`$ | $`0.265 \pm 0.003`$ | 0.16 |
| $`0.03125\times0.025`$ | 3 | $`0.835 \pm 0.002`$ | $`0.549 \pm 0.002`$ | $`0.379 \pm 0.009`$ | 0.11 |

- **The loss shrinks with every halving of the cells, but recovery is not reached.** Two periods is a long time, and even the finest cells lose most of the purity by the end. At $`t = 15`$ the logarithm of the purity falls by 42 to 45 per cent for each of the last two
  halvings, close to the half that a loss proportional to the width would give.
- **More worlds do not help.** Four times as many on the second row give 0.224 in place of 0.220 at the same step.
- **The step must shrink with the cells.** A cell cannot exchange more worlds than it holds, so the steepest force must move less than a cell of momentum in one step. The table has a step of 0.005, except for 0.02 in the first row; the force then moves at most 0.6
  of a cell. At a step of 0.02 it moves 2.4 of the finest cells, and the error there is 0.15 in place of 0.11.
- **Free positions are an expensive way to compute this.** The finest cells took 11 million worlds and more than two hours for each run, and reach 0.11. The lattice of §13.4 with 0.07 MB of bits reaches 0.053.

On the lattice a sign cannot land at a wrong momentum. It can still land at a wrong place within its word, and this is what remains: the last loss shrinks with the width of the word. With a real number at each site in place of a bit,
on the same lattices, nothing is lost up to $`t = 48`$ (the ratio is 1.016 to 1.032, an error of the grid).

![Purity by cell, and the double well](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_results.png)

**Figure 13.3.** *(a) The first two tables of this section. (b) The double well of §8.*

### 13.4 The double well at Royer's depth

Reading B fails in the double well because nothing restores an even filling (RP10), and §8 had to double the background. Here the filling cannot become uneven, by RP12(a). Part F follows the same packet for
the same two tunnelling periods with a background of $`2/h`$, 4 runs for each lattice:

| width of a word | $`h_p`$ | bits | rms error of the chance on the right |
|---|---|---|---|
| 0.16 | 0.125 | 0.07 MB | 0.053 |
| 0.08 | 0.125 | 0.14 MB | 0.026 |
| 0.08 | 0.0625 | 0.27 MB | 0.023 |
| 0.04 | 0.0625 | 0.54 MB | 0.013 |
| 0.02 | 0.0625 | 1.08 MB | 0.0077 |

For comparison, reading B without noise has 0.28 at this depth and 0.016 at depth 4. **The error halves with the width of the word, and Royer's $`2/h`$ is enough.** The need for a deeper background was a
property of reading B and not of the parity model. This answers a part of RP-SP7.

### 13.5 What it says about the worlds

**Remark RP13 (two readings, one operation).** *Two bits of a column that are exchanged can be read as two worlds that swap answers, or as two worlds that swap places. The array cannot tell the difference.*
The second is reading B with jumps in place of a bent path. So the choice between the readings is a choice of what a world *is*, and the numbers do not make it. They do say that the simple version, straight paths and changing
answers, passes the test that permanent signs with a smooth force fail.

What remains open or costly:

- **RP-SP7, in part.** A rule that keeps the filling even at depth 1 exists: answers change, and no world moves in momentum. For permanent signs with a smooth force the question stays open.
- **RP-SP8.** *Which world changes its mind?* The rule says how many worlds of a word flip, and a pseudo-random choice picks them. If every world has a definite answer, what decides? And is
  the remainder part of the state of the worlds, or only of the simulation? §13.7 and §13.8 take up both questions.
- **A flip depends on a whole column at once,** over all momenta. That is the reach of the quantum term of the QLE, and no reading removes it.
- **Only one particle on a line, in three problems.** For two particles the array is squared, about $`10^{13}`$ bits at the resolution of the barrier run.
- **A lattice in momentum needs care.** Here the rows form a ring, so that nothing piles up at the largest momentum.

### 13.6 Verification

**Lean** (4.36.0, Mathlib v4.36.0): `lean_build` at commit `7b94f11` on 26 December 2026, status ok (log `20261226-183343-build-wpmw/build.out`). The axioms of `push_conserves`, `flips_track` and
`remainder_le_half` are at most `propext`, `Classical.choice` and `Quot.sound` (run `20261226-183359-wpmw-parity-bits-axioms`). They cover the bookkeeping of RP12 and nothing numerical.

**Demo.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_parity_bits.py`, all parts, on Bill Page's server at commit `7b94f11`, job `20261226-183342-parity-bits-demo`, 24 minutes on 12 threads. Seeds are fixed.
Times, and most rows of Part B, are left out below. Part A is exact to rounding. The rest is numerical, with one standard error, by jackknife for the purity. The times in Part G are
those of the slow first version (§13.2). Later commits change only the wording of labels ("with particles" in Part E now reads "with worlds at free positions").

```text
=== Part A: exact checks ===
  A1 votes after one push against the exact propagator in the half-chord: 6.7e-16
     weights against their small-step formula: 5.2e-03 of the largest
  A2 straight-line potential: the push moves a smooth profile by -V' dt, to 1.2e-13
  A3 barrier run, 700 steps: 2^20 (yes - no) + 2 (remainders) = 42148560896 before, 42148560896
      after
     yes - no alone: 39922; worlds 3993600, one per site; largest remainder 0.5000 flips; flips
         refused because a word was full: 9 of 104105
  A4 100 steps of drift alone: row j moved by 100 j sites: True

=== Part B: one column of the barrier run at t = 7 ===
  column at x = -0.52, V = 0.437
       p     N   z below   z above      gain   r before    sum  flips   r after
   0.750    44    -1.578    -1.514    -0.064      0.218  0.154      0     0.154
   0.812    52    -1.514    -1.439    -0.075     -0.463 -0.537     -1     0.463
   0.875    48    -1.439    -1.355    -0.085     -0.118 -0.203      0    -0.203
  gains of the column add up to 0e+00; largest gain in any one word 0.122

=== Part C: the barrier of section 8 (t = 14) ===
  exact transmission 0.4997
  halftone    start, remainder: T = 0.5006 +- 0.0002 (16 runs, one scatters by 0.0008); flips 2.59
      N0; hp 0.0625, dt 0.02: 96 x 650 words, 0.50 MB of bits, N0 40212
  halftone    start, remainder: T = 0.4998 +- 0.0001 (16 runs, one scatters by 0.0004); flips 2.60
      N0; hp 0.0625, dt 0.01: 96 x 1300 words, 1.00 MB of bits, N0 80425
  independent start, remainder: T = 0.5083 +- 0.0077 (16 runs, one scatters by 0.0306); flips 9.36
      N0; hp 0.0625, dt 0.02: 96 x 650 words, 0.50 MB of bits, N0 40212
  halftone    start, random   : T = 0.4948 +- 0.0022 (16 runs, one scatters by 0.0087); flips 29.33
      N0; hp 0.0625, dt 0.02: 96 x 650 words, 0.50 MB of bits, N0 40212
  halftone    start, dropped  : T = 0.9233 +- 0.0001 (16 runs, one scatters by 0.0003); flips 0.00
      N0; hp 0.0625, dt 0.02: 96 x 650 words, 0.50 MB of bits, N0 40212

=== Part D: the anharmonic well of section 8, at t = 6, 12, 24, 48 ===
  bits, halftone start: hp 0.125, dt 0.02: 80 x 150 words, 0.10 MB of bits, N0 10053; word 0.16
      wide; 8 runs
     purity / exact   0.993 +- 0.008  0.988 +- 0.015  0.974 +- 0.015  0.849 +- 0.015
     overlap / exact  1.000 +- 0.001  0.995 +- 0.001  0.973 +- 0.001  0.906 +- 0.003
  a real number per site: hp 0.125, dt 0.02: 80 x 150 words, 0.10 MB of bits, N0 10053; word 0.16
      wide; 1 runs
     purity / exact   1.008  1.017  1.018  1.030
     overlap / exact  1.004  1.008  1.008  1.007
  bits, halftone start: hp 0.125, dt 0.01: 80 x 300 words, 0.19 MB of bits, N0 20106; word 0.08
      wide; 8 runs
     purity / exact   1.014 +- 0.005  1.011 +- 0.004  0.995 +- 0.006  0.964 +- 0.005
     overlap / exact  1.004 +- 0.000  1.001 +- 0.000  0.997 +- 0.001  0.982 +- 0.001
  bits, independent start: hp 0.125, dt 0.01: 80 x 300 words, 0.19 MB of bits, N0 20106; word 0.08
      wide; 8 runs
     purity / exact   1.004 +- 0.008  0.999 +- 0.008  0.984 +- 0.009  0.959 +- 0.010
     overlap / exact  1.000 +- 0.002  0.994 +- 0.003  0.988 +- 0.002  0.975 +- 0.003
  a real number per site: hp 0.125, dt 0.01: 80 x 300 words, 0.19 MB of bits, N0 20106; word 0.08
      wide; 1 runs
     purity / exact   1.008  1.017  1.019  1.032
     overlap / exact  1.004  1.008  1.009  1.015
  bits, halftone start: hp 0.0625, dt 0.02: 160 x 300 words, 0.38 MB of bits, N0 40212; word 0.08
      wide; 8 runs
     purity / exact   1.001 +- 0.002  0.995 +- 0.002  0.984 +- 0.002  0.936 +- 0.004
     overlap / exact  1.000 +- 0.000  0.999 +- 0.001  0.990 +- 0.000  0.966 +- 0.001
  a real number per site: hp 0.0625, dt 0.02: 160 x 300 words, 0.38 MB of bits, N0 40212; word 0.08
      wide; 1 runs
     purity / exact   1.004  1.008  1.009  1.016
     overlap / exact  1.002  1.004  1.005  1.007
  bits, halftone start: hp 0.0625, dt 0.01: 160 x 600 words, 0.77 MB of bits, N0 80425; word 0.04
      wide; 8 runs
     purity / exact   1.004 +- 0.001  1.002 +- 0.002  1.001 +- 0.003  0.988 +- 0.001
     overlap / exact  1.002 +- 0.000  1.000 +- 0.000  0.999 +- 0.001  0.993 +- 0.001
  a real number per site: hp 0.0625, dt 0.01: 160 x 600 words, 0.77 MB of bits, N0 80425; word 0.04
      wide; 1 runs
     purity / exact   1.004  1.008  1.010  1.016
     overlap / exact  1.002  1.004  1.005  1.008

=== Part E: reading A with particles in the same well, by size of cell (t = 6, 12, 24) ===
  cells 0.25 x 0.125, N0 = 20000, 199 worlds per cell; exchanges 51 N0, blocked 3.7%
     purity / exact   0.859 +- 0.004  0.756 +- 0.005  0.637 +- 0.009
     overlap / exact  0.918 +- 0.001  0.850 +- 0.001  0.758 +- 0.003
  cells 0.25 x 0.125, N0 = 80000, 796 worlds per cell; exchanges 40 N0, blocked 2.1%
     purity / exact   0.860 +- 0.003  0.756 +- 0.001  0.642 +- 0.002
     overlap / exact  0.918 +- 0.001  0.851 +- 0.001  0.760 +- 0.002
  cells 0.125 x 0.0625, N0 = 80000, 199 worlds per cell; exchanges 92 N0, blocked 3.1%
     purity / exact   0.917 +- 0.002  0.846 +- 0.001  0.757 +- 0.001
     overlap / exact  0.953 +- 0.001  0.912 +- 0.001  0.851 +- 0.001
  cells 0.0625 x 0.03125, N0 = 320000, 199 worlds per cell; exchanges 170 N0, blocked 2.6%
     purity / exact   0.951 +- 0.000  0.907 +- 0.000  0.844 +- 0.001
     overlap / exact  0.967 +- 0.000  0.945 +- 0.000  0.909 +- 0.001

=== Part F: the double well of section 8, two tunnelling periods, background 2/h ===
  chance on the right: exact between 0.019 and 0.972
  hp 0.125, dt 0.02: 96 x 88 words, 0.07 MB of bits, N0 10053; word 0.16 wide: rms error 0.0534
      (runs 0.0521 to 0.0552), to t = 60 0.0385; refused 2.7e-05 of the flips
  hp 0.125, dt 0.01: 96 x 176 words, 0.14 MB of bits, N0 20106; word 0.08 wide: rms error 0.0256
      (runs 0.0253 to 0.0263), to t = 60 0.0209; refused 1.3e-04 of the flips
  hp 0.0625, dt 0.02: 192 x 176 words, 0.27 MB of bits, N0 40212; word 0.08 wide: rms error 0.0226
      (runs 0.0208 to 0.0244), to t = 60 0.0172; refused 1.3e-05 of the flips
  hp 0.0625, dt 0.01: 192 x 350 words, 0.54 MB of bits, N0 80425; word 0.04 wide: rms error 0.0127
      (runs 0.0113 to 0.0139), to t = 60 0.0106; refused 4.8e-05 of the flips
  hp 0.0625, dt 0.005: 192 x 700 words, 1.08 MB of bits, N0 160850; word 0.02 wide: rms error 0.0077
      (runs 0.0074 to 0.0083), to t = 60 0.0072; refused 1.1e-04 of the flips

=== Part G: the same step on a GPU ===
  NVIDIA GeForce GTX 980 Ti
  barrier: 700 steps, GPU 0.47 s (6.0e+09 worlds x steps per s), CPU 0.48 s; bits equal True,
      remainders equal True
  well: 1200 steps, GPU 0.16 s (5.9e+09 worlds x steps per s), CPU 0.14 s; bits equal True,
      remainders equal True
  well, fine: 2400 steps, GPU 3.03 s (4.9e+09 worlds x steps per s), CPU 3.19 s; bits equal True,
      remainders equal True
  64 barriers at once (32 MB of bits): 29.6 s
```

"T" is the transmission. "Flips refused" counts flips that were due when a word had no bit left to flip; they stay in the remainder.

### 13.7 Does the remainder belong to the worlds? (27 December 2026)

Bill Page suspects that the remainder belongs to the worlds in some way, perhaps as a potential energy or a pressure. In the rule of §13.1 it does not: it is *silent*, because the
flow is made by the votes $`N`$ alone, and it *stays* at its place while the worlds drift past. Both can be changed, which gives four rules.

- **It acts:** the flow is made by $`N_j + 2r_j`$, so that the remainders push on other words as votes do.
- **It is carried:** at each drift every world takes $`1/64`$ of the remainder of its word along.

Every rule conserves $`\sum(N + 2r)`$ exactly. Part I runs all four, 16 runs each. "Finest" is $`h_p = 0.0625`$ with $`\Delta t = 0.01`$ for the well and $`0.005`$ for the double well.

| the remainder | barrier, $`h_p, \Delta t`$ = 0.125, 0.02 | 0.0625, 0.02 | 0.0625, 0.01 | well: purity at $`t = 48`$, finest | double well: rms error, finest |
|---|---|---|---|---|---|
| is silent and stays (§13.1) | $`0.5003 \pm 0.0004`$ | $`0.5006 \pm 0.0002`$ | $`0.4998 \pm 0.0001`$ | $`0.988 \pm 0.001`$ | $`0.0079 \pm 0.0002`$ |
| acts and stays | $`0.4975 \pm 0.0007`$ | $`0.4974 \pm 0.0002`$ | $`0.4971 \pm 0.0001`$ | $`0.991 \pm 0.001`$ | $`0.0083 \pm 0.0001`$ |
| is silent and is carried | $`0.4977 \pm 0.0004`$ | $`0.4986 \pm 0.0002`$ | $`0.4984 \pm 0.0001`$ | $`1.055 \pm 0.001`$ | $`0.0111 \pm 0.0001`$ |
| acts and is carried | $`0.4978 \pm 0.0004`$ | $`0.4990 \pm 0.0001`$ | $`0.4994 \pm 0.0001`$ | $`0.992 \pm 0.001`$ | $`0.0077 \pm 0.0001`$ |
| *a real number at each site* | 0.4992 | 0.4997 | 0.4997 | 1.016 | |

The exact values are 0.4997, 1 and 0.

**Both or neither.** The two half-way rules have an error at the barrier that finer lattices do not remove, and the third row also gains purity that it should not have. The first and the last rule approach the exact values,
and these tests do not choose between them: the first is closer at the barrier, and the last is slightly better in the well. A plausible reason, not proved, is that a remainder that acts but stays pushes from a place its worlds have left, and
one that travels in silence is missing from the force where its worlds now are.

So the remainder *can* belong to the worlds, if it does so completely. What it then is, follows from a line of algebra.

**Proposition RP14 (when the remainder acts, the flips do not).** *Let the flow be made by the totals $`a_j = N_j + 2r_j`$. Then a push changes $`a_j`$ to $`a_j + 2(z_j - z_{j+1})`$, whichever flips are made.*

*Proof.* A flip adds 2 to $`N_j`$ and takes 1 from $`r_j`$ (Lean: `flips_invisible`). $`\square`$

- **It is a fraction of an answer.** The remainder counts in the same way as a vote and in the same units. Nothing in the rule makes it an energy or a pressure of another kind.
- **The answers then lose part of their role.** The push sees only the totals, which are not whole numbers. The bits still matter in the drift, where a world moves whole and a remainder moves in shares.
- **It is not yet a property of one world.** The program averages the share over the 64 worlds of a word at every step. §13.8 removes this.

So there are two consistent pictures: a silent debt that belongs to a place, or a fraction of an answer that worlds carry and that acts. Which to adopt is Bill Page's decision (RP-SP8).

**Verification.** Lean: `lean_build` of `Wpmw.ParityWorlds` at `4fb728c` on 27 December 2026, status ok (log `20261227-112214-build-wpmw/build.out`). `flips_invisible` uses at most `propext`,
`Classical.choice` and `Quot.sound` (run `20261227-112246-wpmw-flips-invisible-axioms`). Numbers: `src/demo_parity_bits.py --parts AGI` at `4fb728c`, job `20261227-112214-parity-bits-remainder`, 9 minutes on the GTX 980 Ti; numerical, with one standard error.
Part A repeats the output of §13.6. The rule of §13.1 gives the same bits as before the change of program (one barrier run). Summary (part):

```text
=== Part G: the same step on a GPU ===
  NVIDIA GeForce GTX 980 Ti against 12 threads
  barrier: 700 steps, GPU 0.026 s (1.1e+11 worlds x steps per s), CPU 0.48 s, 18 times; bits equal
      True, remainders equal True
  well, fine: 2400 steps, GPU 0.153 s (9.6e+10 worlds x steps per s), CPU 3.28 s, 21 times; bits
      equal True, remainders equal True
  double well, finest: 2400 steps, GPU 0.224 s (9.2e+10 worlds x steps per s), CPU 5.15 s, 23 times;
      bits equal True, remainders equal True
  64 barriers: 700 steps, GPU 0.991 s (1.8e+11 worlds x steps per s), CPU 23.36 s, 24 times; bits
      equal True, remainders equal True
  barrier, r acts: 700 steps, GPU 0.045 s (6.3e+10 worlds x steps per s), CPU 0.58 s, 13 times; bits
      equal True, remainders equal True
  barrier, r acts and is carried: 700 steps, GPU 0.045 s (6.2e+10 worlds x steps per s), CPU 1.48 s,
      33 times; bits equal True, remainders equal True

=== Part I: does the remainder act, and does it travel? ===
  barrier, hp 0.125, dt 0.02: 48 x 324 words, 0.12 MB of bits, N0 10053, 16 runs; exact 0.4997, with
      real numbers on this lattice 0.4992
     silent, stays (the model)  T = 0.5003 +- 0.0004, one run scatters by 0.0016
     acts, stays                T = 0.4975 +- 0.0007, one run scatters by 0.0026
     silent, carried            T = 0.4977 +- 0.0004, one run scatters by 0.0016
     acts, carried              T = 0.4978 +- 0.0004, one run scatters by 0.0016
  barrier, hp 0.0625, dt 0.02: 96 x 650 words, 0.50 MB of bits, N0 40212, 16 runs; exact 0.4997,
      with real numbers on this lattice 0.4997
     silent, stays (the model)  T = 0.5006 +- 0.0002, one run scatters by 0.0008
     acts, stays                T = 0.4974 +- 0.0002, one run scatters by 0.0008
     silent, carried            T = 0.4986 +- 0.0002, one run scatters by 0.0006
     acts, carried              T = 0.4990 +- 0.0001, one run scatters by 0.0006
  barrier, hp 0.0625, dt 0.01: 96 x 1300 words, 1.00 MB of bits, N0 80425, 16 runs; exact 0.4997,
      with real numbers on this lattice 0.4997
     silent, stays (the model)  T = 0.4998 +- 0.0001, one run scatters by 0.0004
     acts, stays                T = 0.4971 +- 0.0001, one run scatters by 0.0004
     silent, carried            T = 0.4984 +- 0.0001, one run scatters by 0.0003
     acts, carried              T = 0.4994 +- 0.0001, one run scatters by 0.0002
  well, hp 0.0625, dt 0.01: 160 x 600 words, 0.77 MB of bits, N0 80425, 16 runs, t = 6, 12, 24, 48
     silent, stays (the model)
     purity / exact   1.004 +- 0.000  1.002 +- 0.001  1.000 +- 0.001  0.988 +- 0.001
     overlap / exact  1.002 +- 0.000  1.000 +- 0.000  0.999 +- 0.000  0.993 +- 0.001
     acts, stays
     purity / exact   1.003 +- 0.000  1.005 +- 0.001  1.002 +- 0.001  0.991 +- 0.001
     overlap / exact  1.001 +- 0.000  1.003 +- 0.000  1.001 +- 0.000  0.995 +- 0.000
     silent, carried
     purity / exact   1.012 +- 0.000  1.017 +- 0.001  1.027 +- 0.001  1.055 +- 0.001
     overlap / exact  1.006 +- 0.000  1.008 +- 0.000  1.013 +- 0.000  1.026 +- 0.001
     acts, carried
     purity / exact   1.004 +- 0.000  1.006 +- 0.001  1.003 +- 0.001  0.992 +- 0.001
     overlap / exact  1.002 +- 0.000  1.003 +- 0.000  1.001 +- 0.000  0.995 +- 0.000
  double well, hp 0.0625, dt 0.005: 192 x 700 words, 1.08 MB of bits, N0 160850, 16 runs
     silent, stays (the model)  rms error 0.0079 +- 0.0002, of the mean of the runs 0.0027
     acts, stays                rms error 0.0083 +- 0.0001, of the mean of the runs 0.0027
     silent, carried            rms error 0.0111 +- 0.0001, of the mean of the runs 0.0078
     acts, carried              rms error 0.0077 +- 0.0001, of the mean of the runs 0.0021
```

### 13.8 A large and a small answer for each world (27 December 2026)

Bill Page leans towards the second picture of §13.7, and asked whether a world can have its own remainder with only one more bit. It can. No storage is added: the shared remainder already takes one 64-bit number for each word of 64 worlds.

**Definition RP15 (two bits).** *Each world has a large answer $`s = \pm1`$ and a small one $`c = \pm1`$, its* leaning. *Its value is $`v = s + c/K`$, with $`K`$ a power of 2. Both bits drift with the world, and the
sum of the values in a word makes the flow, as votes do in RP11. The flow through each face is rounded at random to whole changes of a small answer. There is no other remainder.*

What happens when leanings add up? Two kinds of rule were tried.

- **Trade in the word.** $`K`$ small changes are exchanged for one change of a large answer, like coins for a note. The trade is made *late*, when all 64 small answers are used up, or *when paid*, as soon as the small answers of the word are
  $`K`$ changes away from balance.
- **The ladder.** With $`K = 2`$ the four values are $`-\tfrac32, -\tfrac12, +\tfrac12, +\tfrac32`$, evenly spaced (figure 13.4a). A world can then step up or down *for itself*, and no trade is needed.

**Proposition RP16 (the ladder).** *A step up changes the small answer, and it changes the large one if and only if the world says no and leans to yes. It adds exactly 1 to $`v`$. The step down is the mirror image.*

*Proof.* This is adding one in binary; there are three cases (Lean: `rung_stepUp`, `answer_changes`). $`\square`$

One choice is left: which worlds of a word take the steps that are due. It can be *any* world, or *leaning worlds first*: for steps up, those that say no and lean to yes.

![The ladder, and the double well by rule](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_two.png)

**Figure 13.4.** *(a) The ladder. (b) The double well of §8 at depth $`2/h`$, 16 runs for each point.*

The finest lattice, with words 0.02 wide (Part J, 16 runs; the "shared remainder" acts and is carried, as in the last row of §13.7):

| rule | barrier (exact 0.4997) | scatter of one run | well: purity at $`t = 48`$ | double well: rms error |
|---|---|---|---|---|
| one bit, shared remainder | $`0.4996 \pm 0.0001`$ | 0.0002 | $`1.011 \pm 0.001`$ | $`0.0077 \pm 0.0001`$ |
| 1/32, traded late | $`0.4996 \pm 0.0001`$ | 0.0005 | $`0.950 \pm 0.001`$ | $`0.0299 \pm 0.0001`$ |
| 1/8, traded late | $`0.4996 \pm 0.0003`$ | 0.0012 | $`1.001 \pm 0.001`$ | $`0.0064 \pm 0.0001`$ |
| 1/8, traded when paid | $`0.4999 \pm 0.0003`$ | 0.0013 | $`1.005 \pm 0.001`$ | $`0.0121 \pm 0.0002`$ |
| 1/8, when paid, leaning first | $`0.4998 \pm 0.0003`$ | 0.0012 | $`1.006 \pm 0.001`$ | $`0.0101 \pm 0.0001`$ |
| ladder, any world | $`0.4985 \pm 0.0008`$ | 0.0033 | $`0.943 \pm 0.004`$ | $`0.0387 \pm 0.0004`$ |
| **ladder, leaning first** | $`0.4984 \pm 0.0009`$ | 0.0036 | $`1.007 \pm 0.002`$ | $`0.0130 \pm 0.0003`$ |

- **One more bit is enough.** With a small answer of 1/8, traded late, two bits do as well as the shared remainder, and slightly better in the double well.
- **On the ladder the leaning decides.** With any world, the error in the double well *grows* on the finest lattice (0.0163 to 0.0387) and interference is lost. With leaning worlds first it falls at each refinement (0.036, 0.016, 0.013).
- **Where words trade, the leaning matters little.** With the late trade it could hardly matter at all, because by then all worlds of the word lean the same way.
- **The smaller bit is not the better one.** At 1/32 the purity stays about five per cent low on every lattice tried, and the error in the double well hardly falls.

*Why "any world" fails* is only partly understood. In a separate check (one run each, to $`t = 20`$, in Claude's workspace) the noise in the empty part of phase space grew faster with any world, to 15.0 against 10.8 out of 96 per word, and more steps were lost because a word was on its
last rung, 557 against 32. In both cases the noise was still growing, so much longer times need a test.

**What it costs.** One run of the ladder scatters by 0.004 at the barrier, more than ten times as much as with the shared remainder, because the flow is rounded to half answers.

**Why not a whole number of bits more?** If each world had a private remainder without rounding, a real number, its value would change only by the gains, and the gains depend only on the values (RP14). The answers would then influence nothing, and each world would in
effect carry a value of $`W`$. That is the row "a real number at each site" of §13.7: an ordinary calculation with a wave function. With one coarse bit more, the answers still do most of the work.

**What it says about RP-SP8.** The remainder *can* be a property of a single world: which way it leans. And the choice of the world that changes its mind is no longer arbitrary: it is one that already leans the new way. What remains arbitrary is the choice among several
that do, which is still pseudo-random, and the rounding of the flow. The ladder is the version closest to Bill Page's idea. The late trade is the more accurate one. Neither has been adopted.

**Verification.** Lean: `lean_build` of `Wpmw.ParityWorlds` at `32c5414` on 27 December 2026, status ok (log `20261227-124952-build-wpmw/build.out`). `rung_stepUp` uses at most `propext`, `Classical.choice` and `Quot.sound`, and `answer_changes` only `propext`
(run `20261227-125005-wpmw-ladder-axioms`). Numbers: `src/demo_parity_bits.py --parts GJ` at `32c5414`, job `20261227-124952-parity-two-bits`, 24 minutes on the GTX 980 Ti; numerical, with one standard error. An error printed as 0.0000 is below 0.00005.
Times are left out, since other work ran on the machine. Summary (part):

```text
=== Part G: the same step on a GPU ===
  NVIDIA GeForce GTX 980 Ti against 12 threads
  well, two bits, 1/8, traded late: bits equal True, small answers equal True
  well, two bits, 1/8, traded when paid: bits equal True, small answers equal True
  well, two bits, 1/8, paid, leaning first: bits equal True, small answers equal True
  well, two bits, ladder, any world: bits equal True, small answers equal True
  well, two bits, ladder, leaning first: bits equal True, small answers equal True

=== Part J: a large and a small answer for each world ===
  hp 0.125, dt 0.01, word 0.08 wide, 16 runs.  Barrier: T (one run scatters by).  Well: purity /
      exact at t = 24, 48; overlap / exact at 48.  Double well: rms error; share of worlds whose two
      answers agree at t = 120
     one bit, shared remainder  T 0.4992 +- 0.0002 (0.0008);  1.002 +- 0.003  0.978 +- 0.004;  0.989
         +- 0.001;  0.0260 +- 0.0005
     1/32, traded late          T 0.4991 +- 0.0003 (0.0013);  0.962 +- 0.002  0.943 +- 0.003;  0.971
         +- 0.001;  0.0394 +- 0.0003;  0.50
     1/8, traded late           T 0.4986 +- 0.0010 (0.0039);  0.999 +- 0.001  0.933 +- 0.002;  0.964
         +- 0.001;  0.0212 +- 0.0004;  0.49
     1/8, traded when paid      T 0.4996 +- 0.0010 (0.0038);  1.004 +- 0.003  0.978 +- 0.004;  0.988
         +- 0.002;  0.0292 +- 0.0005;  0.50
     1/8, paid, leaning first   T 0.4980 +- 0.0010 (0.0039);  0.999 +- 0.003  0.961 +- 0.005;  0.979
         +- 0.002;  0.0283 +- 0.0004;  0.61
     ladder, any world          T 0.4952 +- 0.0022 (0.0088);  1.006 +- 0.008  0.990 +- 0.015;  0.996
         +- 0.004;  0.0425 +- 0.0011;  0.55
     ladder, leaning first      T 0.4945 +- 0.0017 (0.0068);  1.002 +- 0.004  0.938 +- 0.007;  0.965
         +- 0.004;  0.0360 +- 0.0013;  0.74
  hp 0.0625, dt 0.01, word 0.04 wide, 16 runs.  Barrier: T (one run scatters by).  Well: purity /
      exact at t = 24, 48; overlap / exact at 48.  Double well: rms error; share of worlds whose two
      answers agree at t = 120
     one bit, shared remainder  T 0.4994 +- 0.0001 (0.0002);  1.003 +- 0.001  0.992 +- 0.001;  0.995
         +- 0.000;  0.0123 +- 0.0002
     1/32, traded late          T 0.4995 +- 0.0001 (0.0004);  0.956 +- 0.001  0.948 +- 0.001;  0.973
         +- 0.000;  0.0321 +- 0.0002;  0.51
     1/8, traded late           T 0.4990 +- 0.0003 (0.0012);  1.004 +- 0.001  0.986 +- 0.001;  0.992
         +- 0.000;  0.0094 +- 0.0001;  0.50
     1/8, traded when paid      T 0.4992 +- 0.0003 (0.0012);  1.002 +- 0.001  0.993 +- 0.001;  0.996
         +- 0.001;  0.0141 +- 0.0002;  0.50
     1/8, paid, leaning first   T 0.4991 +- 0.0003 (0.0012);  1.002 +- 0.001  0.987 +- 0.001;  0.993
         +- 0.000;  0.0138 +- 0.0002;  0.71
     ladder, any world          T 0.4978 +- 0.0010 (0.0040);  1.004 +- 0.002  1.007 +- 0.003;  1.003
         +- 0.001;  0.0163 +- 0.0004;  0.53
     ladder, leaning first      T 0.4967 +- 0.0011 (0.0043);  1.004 +- 0.001  0.989 +- 0.002;  0.994
         +- 0.001;  0.0156 +- 0.0003;  0.76
  hp 0.0625, dt 0.005, word 0.02 wide, 16 runs.  Barrier: T (one run scatters by).  Well: purity /
      exact at t = 24, 48; overlap / exact at 48.  Double well: rms error; share of worlds whose two
      answers agree at t = 120
     one bit, shared remainder  T 0.4996 +- 0.0000 (0.0002);  1.009 +- 0.000  1.011 +- 0.001;  1.005
         +- 0.000;  0.0077 +- 0.0001
     1/32, traded late          T 0.4996 +- 0.0001 (0.0005);  0.953 +- 0.001  0.950 +- 0.001;  0.974
         +- 0.000;  0.0299 +- 0.0001;  0.50
     1/8, traded late           T 0.4996 +- 0.0003 (0.0012);  1.006 +- 0.000  1.001 +- 0.001;  1.000
         +- 0.000;  0.0064 +- 0.0001;  0.50
     1/8, traded when paid      T 0.4999 +- 0.0003 (0.0013);  1.002 +- 0.001  1.005 +- 0.001;  1.002
         +- 0.000;  0.0121 +- 0.0002;  0.50
     1/8, paid, leaning first   T 0.4998 +- 0.0003 (0.0012);  1.005 +- 0.001  1.006 +- 0.001;  1.003
         +- 0.000;  0.0101 +- 0.0001;  0.62
     ladder, any world          T 0.4985 +- 0.0008 (0.0033);  0.971 +- 0.003  0.943 +- 0.004;  0.971
         +- 0.001;  0.0387 +- 0.0004;  0.55
     ladder, leaning first      T 0.4984 +- 0.0009 (0.0036);  1.007 +- 0.001  1.007 +- 0.002;  1.004
         +- 0.001;  0.0130 +- 0.0003;  0.74
```
