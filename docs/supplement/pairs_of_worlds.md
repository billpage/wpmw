# Pairs of worlds: a tutorial for step 32

**In most of this project a world has a sign, and the Wigner function at a point is the
number of positive worlds there minus the number of negative ones. In step 32 a world has a
clock instead of a sign, and the Wigner function at a point is obtained from the pairs of worlds
that have this point midway between them. This tutorial leads from the first picture to the
second. It explains how pairs are represented, how they are initialised, how they evolve and how
they are counted, and it goes through a program that does this. The main surprise: no program
ever stores a pair.**

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/pairs_of_worlds.pdf)

0. [How to read this](#0-how-to-read-this)
1. [From one signed world to two worlds with clocks](#1-from-one-signed-world-to-two-worlds-with-clocks)
2. [How a pair is represented](#2-how-a-pair-is-represented)
3. [How pairs start](#3-how-pairs-start)
4. [How a pair evolves](#4-how-a-pair-evolves)
5. [How pairs are counted](#5-how-pairs-are-counted)
6. [The algorithm](#6-the-algorithm)
7. [Reading results from a run](#7-reading-results-from-a-run)
8. [Questions a reader may have](#8-questions-a-reader-may-have)
9. [What was known before](#9-what-was-known-before)
10. [Verification](#10-verification)

## 0. How to read this

A companion to step 32, [`opposite_worlds.md`](../analysis/opposite_worlds.md), written on 29 December 2026 after Bill Page reviewed that note. No other step of the ladder is needed. Labels OW refer to step 32; PW1 to PW3 are defined here. Like step 32, this is a proposal. PW1 to PW3 are mathematical results about it and correct nothing. Section 9, added on the same day together with PW3, says how much of this was already known.

**One particle, many worlds.** A world is a single point in the phase space of the whole configuration: a position and a momentum for each of its world-particles. It has one clock. In this tutorial there is one particle, moving on a line, so every world has just one world-particle and its point is $`z = (q, p)`$. We call this point the world's *place*. With several particles, pairs of worlds are formed in the same way; see [step 32, §10](../analysis/opposite_worlds.md#10-more-than-one-particle).

**Four different things have been called a pair or a partner in this project.** Only the first is the subject of this tutorial.

| term | what it is | do the two act on each other? |
|---|---|---|
| **pair of worlds**, or opposite pair | any two worlds, considered in relation to the point half way between them | no; the pair is only a way of obtaining $`W`$ |
| worlds in contact | worlds at the same *position* with different momenta | yes, by the exchange of OW7 |
| sea pair | a positive and a negative world that travel together (steps 4 to 24) | not used in step 32 |
| partner packet | a fixed bell-shaped function $`g`$, about one cell $`h`$ in size, that every world adds to the wave function | not a world at all |

The first two are easy to confuse. *Pairs of worlds opposite each other about a point* give $`W`$. *Worlds at the same position* push each other. These are different pairings, and only the second enters the dynamics.

---

## 1. From one signed world to two worlds with clocks

**The signed picture.** Take many worlds, each with a place and a sign $`\varepsilon = \pm1`$. Then

```math
W(Z) \approx \frac{\text{positive worlds near } Z\ -\ \text{negative worlds near } Z}{\text{normalisation}} .
```

One world is one entry in the sum. The sign belongs to the world, and the world is *at* the place where it counts.

**The pair picture.** Now a world has a place and a clock, but no sign. A sign appears only when two worlds $`j`$ and $`k`$ are compared. It is the cosine of the angle $`\varphi`$ between their clocks, and it contributes at the point *half way between* the two worlds, which need not be the place of any world.

![One signed world, and one pair](https://raw.githubusercontent.com/billpage/wpmw/output/figures/pairs_of_worlds_idea.png)

**Figure 1.** *The same entry in the sum for $`W`$, held in two ways.*

The two pictures correspond as follows.

| signed worlds | pairs of worlds with clocks |
|---|---|
| a world at $`Z`$ | two worlds with $`Z`$ half way between them |
| its sign, $`+1`$ or $`-1`$ | $`\cos\varphi`$, anything between $`+1`$ and $`-1`$ |
| the sign is stored | the sign is worked out from two clocks |
| $`M`$ worlds give $`M`$ entries | $`N`$ worlds give $`N(N-1)/2`$ pairs |
| a world contributes at one place | a world takes part in $`N - 1`$ pairs, at $`N - 1`$ different places |
| where $`W`$ is negative there must be negative worlds | a point where $`W`$ is negative need not be the place of any world |

The last two rows show the change of thinking required. **A signed world is one entry in the sum for $`W`$. A world with a clock is not an entry; it is one half of many entries.**

![The same state three times](https://raw.githubusercontent.com/billpage/wpmw/output/figures/pairs_of_worlds_count.png)

**Figure 2.** *Two pulses with an empty gap, in opposite phase. (a) Signed worlds. About four in ten have to sit in the gap, in stripes of both signs. (b) The same state as 100 worlds with clocks, shown by their hands. The gap is empty. (c) The middles of all 4950 pairs of the worlds in (b), coloured by the sign of $`\cos\varphi`$. The stripes are back, though none of the 100 worlds is in the gap. They come from pairs with one world on each side.*

---

## 2. How a pair is represented

**What is stored.** A list of worlds. For each world $`k`$ there are three numbers: $`q_k`$, $`p_k`$ and the reading $`\theta_k`$ of its clock. (A fourth, $`n_k`$, is the density of worlds at its place. It is computed from the others at every step.) That is all. There is no list of pairs, and no world knows which pairs it belongs to.

**What is computed.** For any two worlds $`j`$ and $`k`$:

```math
\text{the middle:}\quad Z_{jk} = (X, P) = \Bigl(\frac{q_j + q_k}2,\ \frac{p_j + p_k}2\Bigr) ,
\qquad
\text{the angle:}\quad \varphi_{jk} = \theta_k - \theta_j - \frac{P\,(q_k - q_j)}{\hbar} .
```

The last term is needed to compare clocks located at different positions. The phase of a wave of momentum $`P`$ advances by $`P\,(q_k - q_j)/\hbar`$ between $`q_j`$ and $`q_k`$, even when nothing is out of step. (This is the [lever](../GLOSSARY.md#lever) of the ladder.) Exchanging $`j`$ and $`k`$ only reverses the sign of $`\varphi`$, so $`\cos\varphi`$ belongs to the pair.

**What a pair contributes to $`W`$.** In §16 of step 32 the worlds together make up a wave function, called their *company*: each contributes one packet, with a phase given by its clock and a weight $`1/\sqrt{n_k}`$,

```math
\hat\psi(x) = \frac1N\sum_k \frac{e^{i\theta_k}}{\sqrt{n_k}}\;g(x - q_k)\,e^{ip_k(x - q_k)/\hbar} .
```

$`W`$ is a product of two wave functions, so it is a sum over two worlds at a time.

**Proposition PW1 (the sum over pairs).** *Let $`g`$ be real and even, and let $`G(u, v)`$ be its own Wigner function, a peak of the size of a cell $`h`$ centred at the origin. Then the Wigner function of $`\hat\psi`$ is exactly*

```math
W(Z) = \frac1{\mathcal N}\Bigl[\;\sum_j \frac{G(Z - z_j)}{n_j}
\;+\; \sum_{j < k} \frac{2\,G(Z - Z_{jk})}{\sqrt{n_j n_k}}\,
\cos\Bigl(\varphi_{jk} + \frac{u\,(p_k - p_j) - v\,(q_k - q_j)}\hbar\Bigr)\Bigr] ,
```

*with $`(u, v) = Z - Z_{jk}`$ the distance from the middle, and $`\mathcal N`$ the number that makes $`\int W = 1`$.*

*Proof.* By Royer's formula $`\tfrac h2 W(Z) = \langle\Pi_Z\rangle`$, and $`\hat\psi`$ is a sum of packets, so $`W(Z)`$ is a double sum of $`\langle g_j|\Pi_Z|g_k\rangle`$. The half turn takes the packet at $`z_k`$ to the packet at the opposite place $`2Z - z_k`$, times $`e^{2iP(X - q_k)/\hbar}`$ (Lean: `packet_halfTurn`). Its overlap with the packet at $`z_j`$ depends only on the distance between the two places, which is $`2(Z - Z_{jk})`$. For an even real $`g`$ that overlap is $`\tfrac h2 G(Z - Z_{jk})`$ times a phase. The two phases add up to the angle in the formula (Lean: `pair_phase`). The entries $`(j, k)`$ and $`(k, j)`$ are complex conjugates, so together they give twice the cosine. $`\square`$

SymPy confirms the whole of it for a Gaussian $`g`$, with the integral (Part A1).

In words:

- **A pair is like a smeared-out signed world.** Its contribution is a peak $`G`$ centred half way between the two worlds, with the sign of $`\cos\varphi_{jk}`$ at the centre.
- **The contribution has stripes.** Away from the centre the cosine oscillates. The stripes run parallel to the line joining the two worlds, and they are finer the farther apart the worlds are. So the contribution of a distant pair is negative about as much as it is positive.
- **It extends over one cell.** "Exactly opposite" in OW6 referred to places on a filled lattice. For individual worlds, *opposite about $`Z`$* means that the midpoint of the pair lies within a packet's width of $`Z`$.
- **Every world is also paired with itself.** These terms form the first sum, with $`Z_{jj} = z_j`$ and $`\varphi = 0`$. They are always positive, and their share falls as $`1/N`$. So in the limit of many worlds all of $`W`$, including its positive peaks, comes from pairs of distinct worlds; the positive peaks come from pairs of near neighbours.

### An example with four worlds

Two pulses at $`-3`$ and $`+3`$ in opposite phase, $`\hbar = 1`$, two worlds on each side (Part B):

| world | $`q`$ | $`p`$ | clock $`\theta/\pi`$ | $`n`$ |
|---|---|---|---|---|
| 1 | −3.3 | +0.4 | −0.019 | 0.439 |
| 2 | −2.8 | −0.5 | −0.016 | 0.451 |
| 3 | +2.7 | +0.3 | +0.986 | 0.447 |
| 4 | +3.2 | −0.2 | +0.994 | 0.476 |

Four worlds form six pairs. What does each pair contribute to $`\tfrac h2 W`$ at the middle of the gap, $`(0, 0)`$?

| pair | middle $`(X, P)`$ | $`\varphi/\pi`$ | $`\cos\varphi`$ | adds at $`(0, 0)`$ |
|---|---|---|---|---|
| 1, 2 | (−3.05, −0.05) | +0.011 | +0.999 | 0.000 |
| 1, 3 | (−0.30, +0.35) | +0.336 | +0.492 | −0.220 |
| 1, 4 | (−0.05, +0.10) | +0.806 | −0.820 | −0.269 |
| 2, 3 | (−0.05, −0.10) | −0.823 | −0.850 | −0.273 |
| 2, 4 | (+0.20, −0.35) | −0.322 | +0.531 | −0.232 |
| 3, 4 | (+2.95, +0.05) | 0.000 | +1.000 | 0.000 |
| each with itself | at the four worlds | 0 | +1 | 0.000 |
| **sum** | | | | **−0.994** |

The exact value is $`-1`$, as negative as $`W`$ can be.

- The negative value comes from the pairs that span the gap, although there is no world in the gap. The pairs lying on one side have their midpoints far away and contribute nothing here; they produce the positive peaks at $`\pm3`$.
- Consider the pair 1, 3. At its own midpoint its sign is positive, yet its contribution at $`(0, 0)`$ is negative. This is the effect of the stripes: half a unit from the midpoint the cosine has changed sign. That is why a pair cannot be given a fixed sign, and its contribution must be evaluated at the point $`Z`$ in question.

(These four were placed by hand near the centres of the pulses. Four worlds drawn at random do much worse, see §5.)

---

## 3. How pairs start

**Pairs are not prepared.** Only worlds are prepared, one at a time and independently:

1. Work out the amplitude of the initial state, $`\Phi(q, p) = \int g(s)\,\psi_0(q + s)\,e^{-ips/\hbar}\,ds`$ (Definition OW3).
2. Draw $`N`$ places at random with the density $`n(q, p) = |\Phi(q, p)|^2`$. This is never negative, so it is ordinary sampling.
3. Set the clock of each world to $`\theta_k = \arg\Phi(q_k, p_k)`$.

This creates all $`N(N-1)/2`$ pairs, with the correct angles. Every world is paired with every other; no choice of partners is needed.

| | signed worlds | worlds with clocks |
|---|---|---|
| density to draw from | $`\lvert W\rvert`$ | $`n = \lvert\Phi\rvert^2`$ |
| then give each | the sign of $`W`$ at its place | the phase of $`\Phi`$ at its place |
| the initial interference is in | the signs, and the worlds that sit in the stripes | the clocks alone |

Can setting the clocks of individual worlds really give every pair the correct angle? Yes, because the angles are not independent: $`\varphi_{jk}`$ is a difference of two readings. There are $`N`$ clocks and about $`N^2/2`$ angles. This is also what limits the picture. Angles that are *not* differences of single readings belong to no wave function (compare R1 of step 6).

---

## 4. How a pair evolves

**A pair has no equation of motion of its own.** Each world moves, and the pair is determined by where its two worlds are. It is still useful to see how the pair's contribution to $`W`$ changes, for comparison with a signed world, whose contribution simply moves along a Newtonian path and keeps its sign.

**While the worlds are not in contact,** each moves by Newton, and its clock runs at the rate $`\mathcal L/\hbar = (p^2/2m - V(q))/\hbar`$.

**Proposition PW2 (the turning of a pair).** *Then the middle of the pair moves by $`\dot X = P/m`$, $`\dot P = -\tfrac12[V'(q_j) + V'(q_k)]`$, and the angle turns at the rate*

```math
\dot\varphi_{jk} = -\frac1\hbar\Bigl[V(q_k) - V(q_j) - (q_k - q_j)\,\frac{V'(q_j) + V'(q_k)}2\Bigr] .
```

*For a potential that is at most quadratic the middle moves by Newton's equations and the angle does not change.* (Known in this form or another, see §9.)

*Proof.* Differentiate the definitions in §2 and put in Newton's equations and the rate of the clocks (Lean: `pair_turning`; Part A2). For a quadratic $`V`$, $`V'`$ is linear, so the mean of the two forces is the force at the middle, and the bracket is zero (Lean: `trapezoid_quadratic`). $`\square`$

- **The angle of a pair changes at a rate equal to an error of the trapezoidal rule.** The bracket is the difference between the true change of the potential from one world to the other and the change estimated from the forces at the two ends. To lowest order $`\dot\varphi = V'''\,(q_k - q_j)^3/12\hbar`$ (Part A3). So the angle hardly changes for close pairs and changes rapidly for distant ones.
- **In free flight and in a harmonic well a pair behaves just like a signed world.** Its middle follows Newton's path and its sign is constant. The two pictures cannot be told apart there.
- **For other potentials it differs in two ways.** The midpoint departs from the Newtonian path, and the sign changes *gradually*, passing through zero. A signed world cannot do this. Its sign is permanent, so the compensated ladder has to create and remove worlds to change $`W`$. Here nothing is created: there are $`N`$ worlds and $`N(N-1)/2`$ pairs from beginning to end.

![One pair in motion](https://raw.githubusercontent.com/billpage/wpmw/output/figures/pairs_of_worlds_motion.png)

**Figure 3.** *Two worlds (blue), their middle (dashed), and the Newton path that starts at the middle (gray), without contact. Black lines join the two worlds at three times. (a) In a harmonic well the middle follows Newton. (b) In the double well one world crosses the top of the barrier and the other turns back. (c) The angle stays constant in the first case and turns in the second.*

**When worlds are in contact** (at the same position, with different momenta), two more things happen to each world: it is pushed to another momentum, and its clock is turned (OW7, and OW12 for the rate). Both change the pair. If $`F_j`$ and $`F_k`$ are the pushes and $`\dot\theta^{c}`$ the turning by contact, the angle turns in addition by $`\dot\theta^{c}_k - \dot\theta^{c}_j - \tfrac12(F_j + F_k)(q_k - q_j)/\hbar`$.

**None of this is caused by the pairing.** Worlds $`j`$ and $`k`$ are in general far apart and do not act on each other. Each interacts only with the worlds at *its own* position. Figure 3b shows the motion without contact. If contact were omitted altogether, the angles would change at the wrong total rate and $`W`$ would be that given by Newtonian paths with clocks, which fails in the double well (an rms error of 0.33, compared with 0.0001 for the full rule, in the first table of §8 of step 32).

### The kicks of half a quantum

This section is for readers who know the spawning rule for a cosine potential ([`poisson_kicks_and_pair_branching.md`](poisson_kicks_and_pair_branching.md)). In that rule a signed world at $`(x, p)`$ creates worlds of both signs at $`p \pm \hbar k/2`$. Where does the *half* quantum come from, when the potential can only transfer a whole quantum $`\hbar k`$?

Let the whole effect of $`V = V_0\cos kx`$ be carried by the exchange (no Newtonian force and $`\kappa = 0`$, as on the ring in §16.5 of step 32). The cosine is the sum of two exponentials, $`\tfrac12V_0(e^{ikx} + e^{-ikx})`$, and each has a simple effect on a world.

**Proposition PW3 (half a quantum).** *(a) The wave $`e^{\pm ikx}`$ takes the packet of a world from $`(q, p)`$ to $`(q, p \pm \hbar k)`$ and turns its clock by $`\pm kq`$. (b) If one world of a pair is kicked in this way and the other is not, the pair counts for $`W`$ as before, but moved by $`\pm\hbar k/2`$ in momentum, with its angle turned by $`\pm kX`$ or $`\mp kX`$, depending on which of the two was kicked. (c) The four possible kicks of a pair add up to*

```math
\partial_t W\big|_V = \frac{V_0}\hbar\,\sin kX\,\Bigl[W\bigl(X, P - \tfrac{\hbar k}2\bigr) - W\bigl(X, P + \tfrac{\hbar k}2\bigr)\Bigr] ,
```

*which is the potential term of Wigner's equation for this potential.*

*Proof.* (a) $`e^{ikx} = e^{ikq}\,e^{ik(x - q)}`$, and the second factor adds $`\hbar k`$ to the momentum of the packet (Lean: `packet_kick`). (b) Put this into PW1 (Lean: `pair_kick`; SymPy, Part A5). (c) By Schrödinger's equation a kick of world $`k`$ comes with the factor $`-iV_0/2\hbar`$ and one of world $`j`$ with its conjugate. The sum is Lean's `kick_sum`, and Part A6 compares (c) with Schrödinger's equation. $`\square`$

- **A world takes a whole quantum, and its pairs move by half of it,** because the other end stays where it is.
- **The two signs come from the two ends.** Each kick turns the angle by $`kX`$ one way or the other, and the difference of the two is $`\sin kX`$. In the spawning rule the same term is made by a pair of signed worlds. Here no world is created.
- **This describes the picture with jumps.** With pushes, or when the Newtonian force carries part of the effect, the individual worlds move differently but $`W`$ changes in the same way.

---

## 5. How pairs are counted

Three rules, all contained in PW1.

**1. Every pair counts once, and none is left out.** $`N`$ worlds have $`N(N-1)/2`$ pairs. A world is not used up by being in one.

**2. A pair counts near its midpoint.** To find $`W(Z)`$, sum over all pairs, weighting each by how close its midpoint is to $`Z`$, that is by $`G(Z - Z_{jk})`$, and multiplying by the cosine.

**3. Each pair has the weight $`1/\sqrt{n_j n_k}`$.** Why? Suppose there are 4 worlds at a place $`z`$ and 9 at the opposite place $`z'`$, with all clocks in step. These form $`4\times9 = 36`$ pairs. Each has the weight $`1/\sqrt{4\times9} = 1/6`$, and together they count

```math
36 \times \tfrac16 = 6 = \sqrt{4 \times 9} .
```

So two groups of worlds together count as the *geometric mean* of their numbers, the square root of the product. This is the rule of OW6 for places, $`\sqrt{n\,n'}\cos\varphi`$, and is why the two forms agree. It is also what one finds for two slits: with amplitudes 2 and 3 the intensity at the bright output is $`(2 + 3)^2/4 = 6.25`$ and at the dark output $`(3 - 2)^2/4 = 0.25`$. Their sum, $`6.5 = (4 + 9)/2`$, is half the number of worlds present, because in the sum over all places this pair of places occurs twice. Their difference is again 6.

**In step 32 both ways are used:**

| | the worlds | a pair is | it counts |
|---|---|---|---|
| by places (OW6; `Clocks.parity`) | a lattice of places, each with a number $`n`$ and one clock | two *places* exactly opposite about $`Z`$ | $`\sqrt{n\,n'}\cos\varphi`$ |
| one by one (PW1; `pair_terms`) | a list of single worlds | two *worlds* | $`G(Z - Z_{jk})\cos(\ldots)/\sqrt{n_j n_k}`$ |

**How many worlds does it take?** The two pulses again, worlds drawn at random as in §3, $`\tfrac h2 W`$ in the middle of the empty gap. The exact value is $`-1`$ (Part C):

| worlds | pairs | mean over many draws | scatter of one draw | worlds with $`\lvert q\rvert < 1`$ |
|---|---|---|---|---|
| 4 | 6 | −0.32 | 0.26 | 0.01 |
| 10 | 45 | −0.53 | 0.22 | 0.02 |
| 100 | 4950 | −0.86 | 0.10 | 0.24 |
| 1000 | 499 500 | −0.980 | 0.009 | 2.5 |

With few worlds the magnitude comes out too small, because the terms in which a world is paired with itself take up part of the total. Their share falls as $`1/N`$.

---

## 6. The algorithm

**The dynamics does not use pairs of opposite worlds.** It treats worlds individually, together with the contact between worlds at the same position. The table describes one time step of length $`dt`$ (with $`\hbar = m = 1`$).

| | what happens | to each world | rule |
|--|------|---------------|----|
| 1 | half a step of Newton | $`q`$ and $`p`$ move; $`\theta`$ grows by $`\tfrac12 dt\,\mathcal L`$ | OW4, P1 |
| 2 | look at the company | from *all* $`(q_k, p_k, \theta_k)`$ make $`\hat\psi`$, and from it the amplitude $`\Phi_0`$ on a grid | OW11 |
| 3 | contact | $`\Phi_1 = e^{-i\,dt\,R_\kappa}\,\Phi_0`$: at each position separately, what the exchange makes of the amplitude in $`dt`$ | OW4, OW7 |
| 4 | push | at each position the numbers change from $`\lvert\Phi_0\rvert^2`$ to $`\lvert\Phi_1\rvert^2`$. Each world moves to the momentum where it has the same rank as before | OW9(a) |
| 5 | turn the clock | $`\theta`$ grows by the change of $`\arg\Phi`$, from $`\Phi_0`$ at the old momentum to $`\Phi_1`$ at the new one | OW12(b) |
| 6 | half a step of Newton | as 1, in the opposite order | OW4, P1 |

The grid used in steps 2 and 3 only serves to tabulate the functions. Worlds are not confined to it, and $`\hat\psi`$, $`\Phi_0`$ and $`\Phi_1`$ are discarded at the end of the step. Only the list of worlds is carried to the next step.

![The push, and a run](https://raw.githubusercontent.com/billpage/wpmw/output/figures/pairs_of_worlds_algorithm.png)

**Figure 4.** *(a) Step 4 at the top of the barrier of the double well, for a contact lasting 0.2 (ten time steps, to make it visible). The curves are cumulative distributions: the fraction of worlds with less than a given momentum. Each world moves horizontally from one curve to the other. (b) The minimal program below: the chance of finding the particle on the right.*

**The whole program** is [`src/opposite_worlds_minimal.py`](../../src/opposite_worlds_minimal.py), about a hundred lines of NumPy. Here it is in full, in four parts.

*(i) The potential, the grids for looking things up, the partner packet $`g`$ and the exchange $`R_\kappa`$.*

```python
import numpy as np
from numpy.fft import fft, ifft, fftfreq, fftshift, ifftshift

# the potential, its slope, and the wave function at the start (hbar = m = 1)
V    = lambda x: 0.32 * x * x + 3 * np.exp(-x * x / 0.72)
dV   = lambda x: 0.64 * x - 3 * x / 0.36 * np.exp(-x * x / 0.72)
psi0 = lambda x: np.exp(-(x + 1.5) ** 2)

# grids for looking things up (no world sits on them)
KAPPA, DT, dx, dp = 4.0, 0.02, 0.125, 0.2
x, p_ = -8 + dx * np.arange(128), dp * np.arange(-64, 64)
s = 2 * np.pi * fftfreq(128, dp)              # the distance s = x - q, conjugate to p
C = 0.25 * KAPPA * DT                         # chirp of the packet in mid-step
# the partner packet, and the exchange R_kappa(q, s) of OW4
g = lambda s, c=0.0: (2 / np.pi) ** 0.25 * np.exp(-s * s - 1j * c * s * s)
R = V(x[:, None] + s) - V(x)[:, None] - dV(x)[:, None] * s - 0.5 * KAPPA * s * s
```

*(ii) The formulas.* `amplitude` *is OW3,* `company` *is OW11 and* `start` *is §3. The small chirp* `c` *allows for the change of the packet itself during half a step.*

```python
def amplitude(psi, c=0.0):
    """OW3: Phi(q, p) = int g(s) psi(q + s) e^{-ips} ds; sum |Phi|^2 dx dp / 2pi = 1"""
    k = 2 * np.pi * fftfreq(len(x), dx)
    f = g(s, c) * ifft(np.exp(1j * k[:, None] * s) * fft(psi)[:, None], axis=0)
    F = fftshift(fft(f, axis=1), axes=1)
    return F / np.sqrt((abs(F) ** 2).sum() * dx * dp / (2 * np.pi))

def at(F, q, p, p0=p_[0]):
    """A grid F looked up at the places (q, p) of the worlds (linear interpolation)."""
    a, b = (q - x[0]) / dx, np.clip((p - p0) / dp, 0, F.shape[1] - 1.001)
    i, j = a.astype(int), b.astype(int)
    a, b = a - i, b - j
    return ((1 - a) * ((1 - b) * F[i, j] + b * F[i, j + 1])
            + a * ((1 - b) * F[i + 1, j] + b * F[i + 1, j + 1]))

def company(q, p, th, n, c=0.0):
    """OW11: the wave function of all worlds, one packet each, turned by its clock."""
    a = np.exp(1j * th) / np.sqrt(np.maximum(n, 1e-3 * n.max()))
    psi = np.zeros(len(x), complex)
    for k in np.array_split(np.arange(len(q)), len(q) // 2000 + 1):   # in portions
        u = x[:, None] - q[k]
        psi += (a[k] * np.conj(g(u, c)) * np.exp(1j * p[k] * u)).sum(1)
    return psi

def start(N, rng):
    """N worlds, drawn one by one from n = |Phi|^2, each clock set to arg Phi."""
    F = amplitude(psi0(x))
    w = (abs(F) ** 2).ravel()
    i, j = np.unravel_index(rng.choice(w.size, N, p=w / w.sum()), F.shape)
    q, p = x[i] + dx * (rng.random(N) - 0.5), p_[j] + dp * (rng.random(N) - 0.5)
    f = at(F, q, p)
    return q, p, np.angle(f), abs(f) ** 2
```

*(iii) One step, with the numbers of the table.*

```python
def step(q, p, th, n):
    # 1. every world for itself: Newton, and the clock at the rate L
    q, th = q + 0.5 * DT * p, th + 0.25 * DT * p * p
    p, th = p - 0.5 * DT * dV(q), th - 0.5 * DT * V(q)
    # 2. look at the company
    F0 = amplitude(company(q, p, th, n, C), C)
    # 3. contact: what the exchange makes of the amplitude in one step
    f = np.exp(-1j * DT * R) * ifft(ifftshift(F0, axes=1), axis=1)
    F1 = fftshift(fft(f, axis=1), axes=1)
    # 4. pushes: at each q the worlds keep their order in momentum
    #    while the numbers go from |F0|^2 to |F1|^2
    cum = lambda n: np.insert(np.cumsum(n, axis=1) / n.sum(1)[:, None], 0, 0, axis=1)
    C0, C1, edges = cum(abs(F0) ** 2), cum(abs(F1) ** 2), dp * (np.arange(129) - 64.5)
    rank, a = at(C0, q, p, edges[0]), (q - x[0]) / dx
    i, a = a.astype(int), a % 1
    new = np.array([np.interp(r, (1 - b) * C1[k] + b * C1[k + 1], edges)
                    for r, k, b in zip(rank, i, a)])
    # 5. the clock turns with the phase of the company, from the old place to the new
    f0, f1 = at(F0, q, p), at(F1, q, new)
    th, n, p = th + np.angle(f1 * np.conj(f0)), abs(f1) ** 2, new
    # 6. the second half of 1, backwards
    p, th = p - 0.5 * DT * dV(q), th - 0.5 * DT * V(q)
    q, th = q + 0.5 * DT * p, th + 0.25 * DT * p * p
    return q, p, th, n
```

*(iv) The exact solution, for comparison, and a run.*

```python
def exact(t):
    """Schroedinger's equation by diagonalisation, for the comparison only."""
    X, k = -8 + 0.03125 * np.arange(512), 2 * np.pi * fftfreq(512, 0.03125)
    T = ifft(0.5 * k[:, None] ** 2 * fft(np.eye(512), axis=0), axis=0).real
    e, v = np.linalg.eigh(T + np.diag(V(X)))
    return ((v * np.exp(-1j * e * t)) @ (v.T @ psi0(X)))[::4]

if __name__ == "__main__":
    right = lambda f: (abs(f[x > 0]) ** 2).sum() / (abs(f) ** 2).sum()
    norm2 = lambda f: np.vdot(f, f).real
    q, p, th, n = start(5000, np.random.default_rng(1))
    for i in range(1, 501):
        q, p, th, n = step(q, p, th, n)
        if i % 100 == 0:
            a, b = company(q, p, th, n), exact(i * DT)
            overlap = abs(np.vdot(b, a)) ** 2 / norm2(a) / norm2(b)
            print(f"t = {i * DT:4.1f}: overlap with the exact state {overlap:.4f}; "
                  f"chance on the right {right(a):.4f}, exact {right(b):.4f}; "
                  f"worlds there {(q > 0).mean():.4f}")
```

With 5000 worlds and 500 steps the run takes about half a minute, and at $`t = 10`$ the overlap with the exact state is still 0.992. The time step makes no use of the exact solution of Schrödinger's equation, which the program computes separately for comparison.

**Step 32 uses four programs,** and not all of them move individual worlds.

| program | what is stored | who moves | used in step 32 for |
|---|---|---|---|
| `Clocks.run` | the amplitude $`\Phi`$ on a grid of places: infinitely many worlds | numbers and clocks at the places; no single worlds | first table of §8, two particles (§10), parities (§5) |
| `counts_only` | a whole number of worlds and one clock at each place | the same, rounded to whole numbers after each step | second table of §8 |
| `follow` | $`\Phi`$ on a grid, and 20 000 single worlds beside it | the single worlds follow $`\Phi`$ by pushes or jumps, and do not act back on it | paths of single worlds, §9 |
| `study_own_clocks.run`, and the minimal program | only the list of worlds | worlds with their own clocks. They make the company, and the company moves them | §16 |

The first three are in `src/wpmwlib/opposite_worlds.py`. The last is the model that §16 of step 32 prefers, and the one described above.

---

## 7. Reading results from a run

At the end of a run there is a list of worlds. What can be obtained from it?

- **The probability of the particle's position.** Not by counting worlds: $`q_k`$ is the position of a *world*, which differs from that of the particle by the blur of the packet. Use $`|\hat\psi(x)|^2`$ instead. In figure 4b, at $`t = 2`$, counting worlds gives 0.052 and $`\hat\psi`$ gives 0.032, where the exact value is 0.039. The error of $`\hat\psi`$ shrinks with more worlds and smaller steps; the error due to counting does not.
- **$`W`$ at a point, from pairs.** Sum over all pairs as in §5.
- **The same from the wave function.** Construct $`\hat\psi`$ and use Wigner's formula. By PW1 this gives exactly the same number, with about $`N`$ operations instead of $`N^2`$. Programs therefore do this when they need $`W`$. The pairs give the *meaning* of the result rather than a practical way to compute it.

After the run of the minimal program ($`t = 10`$, 5000 worlds, 12.5 million pairs; Part E):

| $`Z`$ | $`\tfrac h2 W`$ by pairs | exact | worlds within 0.5 of $`Z`$ |
|---|---|---|---|
| (−1.5, 0) | +0.772 | +0.737 | 461 |
| (+1.5, 0) | +0.222 | +0.233 | 132 |
| (0, +0.4) | +0.756 | +0.796 | 97 |
| (0, −0.4) | −0.654 | −0.658 | 43 |
| (+0.25, −0.4) | −0.580 | −0.582 | 36 |
| (0, 0) | +0.025 | +0.011 | 61 |
| (+3.5, +2.0) | −0.004 | +0.001 | 5 |

Near the barrier, large values of both signs occur where there are few worlds. These values were not present at the start: they were produced by the motion of the worlds and the advance of their clocks. This is a run with a single random seed, and errors of a few hundredths are to be expected with 5000 worlds.

---

## 8. Questions a reader may have

**Is a pair two halves of one thing, created together?** No. A pair is like the distance between two people: any two people have one, and it changes when either of them moves.

**Which world is the partner of world 17?** All the others, each about a different point. For a given $`Z`$, those that are near the opposite place $`2Z - z_{17}`$.

**Do opposite worlds act on each other?** No. Contact is between worlds at the same position. An opposite pair is at the same position only if $`Z`$ is there too.

**Where are the negative worlds?** There are none. Only the *sum* over pairs is negative at some points. For example, when two groups of worlds have clocks half a turn apart, $`W`$ is negative half way between them.

**What replaces creation and annihilation?** The turning of clocks (PW2) and the pushes. The number of worlds is constant.

**Why does a world with a clock need another world before it has a sign?** The reading of a single clock has no meaning by itself: if all clocks are turned by the same angle, nothing changes. Only differences matter.

**Does each world need to know about all the others?** It needs only its company, the part of $`\hat\psi`$ within about one cell of its own place (§16 of step 32). That requirement is the weak point of the picture as physics. It is also why the picture remains a reformulation of quantum mechanics rather than a derivation of it (§12 there).

---

## 9. What was known before

**Obtaining $`W`$ from pairs of trajectories is not a new idea.** Two groups have used it as an approximation. The statements about their papers are this note's interpretation.

- **Rios and Ozorio de Almeida (2002)** move the two ends of a chord by Newton, and not its middle (§7 of step 32).
- **Dittrich, Viviescas and Sandoval (2006)** turn this into a propagator, for any initial state. Each pair of Newton trajectories contributes at the point half way between them, with a cosine. They note that in a harmonic potential all these middles fall on Newton's path.
- **Dittrich, Gómez and Pachón (2010)** test it in a Morse potential and in a double well. For their program (§IV B) they take *all* $`N(N-1)/2`$ pairs of $`N`$ trajectories.

So PW2 is not new. The rate of change of the phase of a pair in their equation (11) is exactly that of PW2 (Part A4), and they made the same remark about the harmonic well. Their program also follows rule 1 of §5, that every pair counts. We found these papers after this tutorial was written.

(On A4: the area in their (11) is taken with the sign for which the part linear in the chord cancels, as they say it does below their (14).)

**What differs:**

| | Dittrich et al. | here |
|---|---|---|
| the trajectories | Newton's, each by itself | Newton's, and pushes by worlds at the same position |
| at the start | each *pair* is given the value of $`W`$ at its middle | each *world* is given a clock |
| the sign of a pair | from $`W`$ at the start and the action gathered since | from two clocks, at any time |
| the weight of a pair | from the stability of the two trajectories | $`1/\sqrt{n_j n_k}`$ |
| standing | a semiclassical approximation | an exact rule, sampled with finitely many worlds |

The first and last rows are connected. With Newtonian trajectories alone the method is an approximation; in step 32 the exchange makes the rule exact. In the double well, at energies below the top of the barrier, they do find tunnelling, arising from pairs whose two trajectories start far apart. Their text states that the revivals of the initial state come out too strong, whereas in their figure 16, as we read it, the two highest peaks come out too low (0.68 and 0.55, exact 0.72 and 0.62). An earlier version of this section said that their method gives "too much tunnelling"; neither of these observations supports that. The benchmarks of the 2010 paper are run with worlds in [`worlds_benchmarks.md`](worlds_benchmarks.md).

**A caution from the same paper.** They conclude that there is no "quantum trajectory" along which values of $`W`$ are transported. Nothing here contradicts this. A pushed world carries a clock, not a value of $`W`$, and $`W`$ arises from relations between worlds.

A brief search found no exact rule of this kind. That does not show that it is new.

**Sources.** Full entries are in [`references/bibliography.md`](../../references/bibliography.md).

- **Royer, A.** *Phys. Rev. A* **15**, 449 (1977). https://doi.org/10.1103/PhysRevA.15.449
- **Rios, P. P. de M.; Ozorio de Almeida, A. M.** *J. Phys. A* **35**, 2609 (2002). https://arxiv.org/abs/math-ph/0111012
- **Dittrich, T.; Viviescas, C.; Sandoval, L.** "Semiclassical propagator of the Wigner function." *Phys. Rev. Lett.* **96**, 070403 (2006). https://arxiv.org/abs/quant-ph/0508057. Read in full.
- **Dittrich, T.; Gómez, E. A.; Pachón, L. A.** "Semiclassical propagation of Wigner functions." *J. Chem. Phys.* **132**, issue 21 (2010). https://arxiv.org/abs/0911.3871. Read in full, as arXiv version 2; equations and sections are numbered as there.

---

## 10. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/PairsOfWorlds.lean`, commit `746aea6`, 29 December 2026, status ok (build log `20261229-153932-build-wpmw/build.out`). All seven theorems depend on `propext`, `Classical.choice` and `Quot.sound` at most (`20261229-153940-pairs-kicks-axioms`).

| result | theorem | what it says |
|---|------|-----------|
| PW1 | `packet_halfTurn` | the half turn takes a packet at $`(q, p)`$ to one at the opposite place, times a phase, for any even function $`g`$ |
| PW1 | `pair_phase` | the two phases add up to $`\varphi_{jk}`$ plus chord times distance from the middle |
| PW2 | `pair_turning` | the rate of $`\varphi`$ along two Newton paths, for any $`V`$ |
| PW2 | `trapezoid_quadratic` | it is zero for a quadratic $`V`$ |
| PW3 | `packet_kick` | the wave $`e^{ikx}`$ takes the packet at $`(q, p)`$ to $`(q, p + \hbar k)`$, times $`e^{ikq}`$ |
| PW3 | `pair_kick` | with one world kicked, the phase of the pair at $`P`$ is the old one at $`P - \hbar k/2`$, turned by $`\pm kX`$ |
| PW3 | `kick_sum` | the four kicks add up to $`\sin kX`$ times the difference |

Not in Lean: the overlap integral of PW1. It is argued in the text, and SymPy does it for a Gaussian $`g`$.

**Numbers.** In the programs the weights use $`n_k`$ or a thousandth of the largest $`n`$, whichever is greater. `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_pairs_of_worlds.py`, commit `746aea6`, 29 December 2026, in Claude's workspace, about three minutes. Part A is exact except A6. A6 and the other parts are numerical. Seeds are fixed. Long lines are broken.

```text
=== Part A: exact checks (SymPy) ===
  A1 pair formula for a Gaussian packet: prefactor 1 ; exponent minus formula: 0
  A2 turning of a pair + [V_k - V_j - (q_k - q_j)(V'_j + V'_k)/2]: 0
  A3 the turning about the midpoint, V to fourth order: 2*d**3*(c3 + c4*y)/3  (d: half the distance)
  A4 their rate (area of middle and chord, less H_k - H_j) minus the rate of PW2: 0
  A5 pair with one world kicked by k, minus e^{+-ikX} times the old pair moved by k/2: 0 0
  A6 (numerical) kicks of k/2 against the potential term of the Schroedinger equation, 15 points: 
        largest difference 1e-16
=== Part B: four worlds, ten entries ===
  two pulses at -3 and +3 in opposite phase; four worlds:
    world 1: q = -3.3, p = +0.4, clock -0.019 pi, n = 0.439
    world 2: q = -2.8, p = -0.5, clock -0.016 pi, n = 0.451
    world 3: q = +2.7, p = +0.3, clock +0.986 pi, n = 0.447
    world 4: q = +3.2, p = -0.2, clock +0.994 pi, n = 0.476
    pair   midpoint (X, P)   phi / pi   sign cos phi   weight 1/sqrt(n n')   adds to (h/2)W at (0, 
        0)
    1 1    (-3.30, +0.40)      +0.000     +1.000         2.278                 +0.0000
    1 2    (-3.05, -0.05)      +0.011     +0.999         2.247                 -0.0000
    1 3    (-0.30, +0.35)      +0.336     +0.492         2.258                 -0.2200
    1 4    (-0.05, +0.10)      +0.806     -0.820         2.188                 -0.2687
    2 2    (-2.80, -0.50)      +0.000     +1.000         2.216                 +0.0000
    2 3    (-0.05, -0.10)      -0.823     -0.850         2.227                 -0.2732
    2 4    (+0.20, -0.35)      -0.322     +0.531         2.158                 -0.2323
    3 3    (+2.70, +0.30)      +0.000     +1.000         2.238                 +0.0000
    3 4    (+2.95, +0.05)      +0.000     +1.000         2.169                 +0.0000
    4 4    (+3.20, -0.20)      +0.000     +1.000         2.103                 +0.0000
    sum of the ten: -0.9941; exact -1.0000
  4 worlds at z, 9 at z', clocks in step: 36 pairs, each with the weight 1/sqrt(4 x 9) = 0.1667, 
        make 6.0 = sqrt(4 x 9); bright 6.25, dark 0.25, together 6.5
=== Part C: W in an empty gap, from pairs ===
  two pulses, opposite phase: (h/2) W at (0, 0), exact -1.000, and at (0, pi/12), exact +0.000
        4 worlds,      6 pairs: -0.316 (scatter 0.264), -0.008 (scatter 0.140); worlds with |q| < 1:
         0.01
       10 worlds,     45 pairs: -0.526 (scatter 0.215), +0.003 (scatter 0.114); worlds with |q| < 1:
         0.02
      100 worlds,   4950 pairs: -0.861 (scatter 0.098), +0.006 (scatter 0.042); worlds with |q| < 1:
         0.24
     1000 worlds, 499500 pairs: -0.980 (scatter 0.009), -0.000 (scatter 0.010); worlds with |q| < 1:
         2.50
  two pulses, a quarter turn apart: (h/2) W at (0, 0), exact +0.000, and at (0, pi/12), exact +0.966
        4 worlds,      6 pairs: -0.013 (scatter 0.128), +0.301 (scatter 0.261); worlds with |q| < 1:
         0.01
       10 worlds,     45 pairs: +0.004 (scatter 0.096), +0.517 (scatter 0.219); worlds with |q| < 1:
         0.02
      100 worlds,   4950 pairs: +0.003 (scatter 0.028), +0.832 (scatter 0.094); worlds with |q| < 1:
         0.23
     1000 worlds, 499500 pairs: +0.001 (scatter 0.003), +0.946 (scatter 0.016); worlds with |q| < 1:
         2.50
=== Part D: one pair in motion, without exchange ===
  harmonic well, omega = 0.8: phi goes from -1.200 to -1.200; by the formula -1.200; largest 
        distance of the midpoint from a Newton path that starts there 0.000
  double well: phi goes from -1.200 to -0.010; by the formula -0.010; largest distance of the 
        midpoint from a Newton path that starts there 3.219
=== Part E: W by pairs after a run of the minimal program ===
  minimal program, 5000 worlds, t = 10: 12497500 pairs
    (h/2) W(-1.50, +0.00): by pairs +0.772, exact +0.737; worlds within 0.5 of the point: 461
    (h/2) W(+1.50, +0.00): by pairs +0.222, exact +0.233; worlds within 0.5 of the point: 132
    (h/2) W(+0.00, +0.40): by pairs +0.756, exact +0.796; worlds within 0.5 of the point: 97
    (h/2) W(+0.00, -0.40): by pairs -0.654, exact -0.658; worlds within 0.5 of the point: 43
    (h/2) W(+0.25, -0.40): by pairs -0.580, exact -0.582; worlds within 0.5 of the point: 36
    (h/2) W(+0.00, +0.00): by pairs +0.025, exact +0.011; worlds within 0.5 of the point: 61
    (h/2) W(+3.50, +2.00): by pairs -0.004, exact +0.001; worlds within 0.5 of the point: 5
=== Part F: figures ===
  wrote pairs_of_worlds_idea.png
  wrote pairs_of_worlds_count.png
  wrote pairs_of_worlds_motion.png
  wrote pairs_of_worlds_algorithm.png
```

The minimal program (`src/opposite_worlds_minimal.py`, commit `b7adbe4`; Parts E and F above use it):

```text
t =  2.0: overlap with the exact state 0.9983; chance on the right 0.0324, exact 0.0388; worlds 
        there 0.0516
t =  4.0: overlap with the exact state 0.9968; chance on the right 0.0530, exact 0.0675; worlds 
        there 0.0790
t =  6.0: overlap with the exact state 0.9949; chance on the right 0.0854, exact 0.1116; worlds 
        there 0.1064
t =  8.0: overlap with the exact state 0.9931; chance on the right 0.1506, exact 0.1738; worlds 
        there 0.1710
t = 10.0: overlap with the exact state 0.9919; chance on the right 0.2257, exact 0.2487; worlds 
        there 0.2322
```
