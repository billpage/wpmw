# Opposite worlds: parity as a relation between worlds that carry clocks

> A second step from Royer's parity, in a different direction from step 31.
> There a world at a point holds the answer, yes or no, to whether the state is
> unchanged by half a turn about that point. Here no world holds the answer:
> parity is a relation between two worlds opposite each other about the point,
> and what a world carries is the clock of postulate P1. A proposal.
> **Proposition OW1** (Lean): along Newton's path the parity about the moving
> point changes only through the part of the potential that is odd about it,
> beyond the force. **Proposition OW2** (Lean): no flow can carry parity
> unchanged unless `V''' = 0`, so there must be an interaction. **Definition
> OW3**: the worlds at `(q, p)` are described by their number and their clock
> reading, combined in `Phi(q, p)`; `Phi` is built from the wave function and a
> partner packet. **Proposition OW4** (Lean, Maple): Schrödinger's equation is
> then exactly Newton's motion, clocks that run at the Lagrangian rate, and an
> exchange between worlds at the same position. The exchange vanishes when the
> potential is at most quadratic (**Corollary OW5**). **Proposition OW6**
> (Lean): the parity at `Z`, and so `W(Z)`, is obtained from exactly opposite
> worlds. Phase space need not be filled, and no world has a sign. **Proposition
> OW7** (Lean): the exchange moves number between two groups at a rate that is
> the sine of the angle between their clocks, and turns the clocks at a rate
> that is its cosine. **Proposition OW8** (Lean): the clocks of an opposite pair
> differ by the chord action of CA1, which gives equation (21) of Rios and
> Ozorio de Almeida. Single worlds can be moved by pushes or by jumps
> (**Proposition OW9**), and the same rule holds for `N` particles
> (**Proposition OW10**). Numerical results, with no use of Schrödinger's
> equation in the rule: step 30's barrier transmits 0.4996 (exact 0.4997); two
> tunnelling periods of a double well have an rms error of 0.0001, and 0.0028
> with ten million whole worlds and nothing else; two particles become entangled
> as quantum mechanics requires (purity 0.5382, exact 0.5382). The rule is
> equivalent to Schrödinger's equation and does not derive it. **Addendum**
> (§16): with pushes every world can own its clock (**Definition OW11**),
> because worlds at one place have always been together (**Proposition OW12**),
> and an error of a clock neither heals nor grows (**Proposition OW13**, Lean).
> This is the preferred version; with jumps a newly arrived world has to adopt
> the clock reading of its company. A hundred thousand worlds that share nothing
> keep an overlap of 0.955 with the exact state over two tunnelling periods.
> With two particles every world holds two world-particles and has one clock,
> and parity belongs to a pair of worlds (§10); a question about one particle is
> answered by pairs of worlds in which the other world-particles are at the same
> place (**Proposition OW14**, Lean in part). **Addendum** (§17): the density of
> worlds is Husimi's function, `W` blurred by one cell (**Proposition OW15**).
> It corresponds to the lowest energy level in Royer's well, while all the
> levels together give the parity (**Proposition OW16**); for a pure state it
> fixes the clocks (**Proposition OW17**); and counting worlds gives Born's
> probabilities for an amplified result (**Proposition OW18**). Open: what the
> partner is (OW-SP2), and how fast such errors build up (OW-SP9).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/opposite_worlds.pdf)

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [From Royer, in another direction](#1-from-royer-in-another-direction)
2. [Can particles carry parity?](#2-can-particles-carry-parity)
3. [Worlds with clocks](#3-worlds-with-clocks)
4. [The rule](#4-the-rule)
5. [Reading parity](#5-reading-parity)
6. [The law of exchange](#6-the-law-of-exchange)
7. [Two tips of a chord](#7-two-tips-of-a-chord)
8. [Does it work?](#8-does-it-work)
9. [What one world does](#9-what-one-world-does)
10. [More than one particle](#10-more-than-one-particle)
11. [Relation to the other representations](#11-relation-to-the-other-representations)
12. [What this does not explain](#12-what-this-does-not-explain)
13. [Open items](#13-open-items)
14. [Verification](#14-verification)
15. [Sources](#15-sources)
16. [Addendum: worlds that own their clocks](#16-addendum-worlds-that-own-their-clocks)
17. [Addendum: the density of worlds is Husimi's function](#17-addendum-the-density-of-worlds-is-husimis-function)

## 0. What this note asks, settles and leaves open

**On the branch.** Step 31 ([`leaning_worlds.md`](leaning_worlds.md)) and this note both start from A. Royer's interpretation of $`W`$ as the expected value of parity (1977), which the supplement
[`signs_as_parities.md`](../supplement/signs_as_parities.md) summarises. They are two directions from one source, not two stages of one model. §11 compares the two with each other and with the rest of the ladder.

**Asks.** Bill Page, 28 December 2026: is there a general principle by which particles that move according to the Liouville equation carry the parity information with them, perhaps with some interaction, so that the parity given by $`W`$ remains correct as $`W`$ evolves? And if so, is that interaction a simple rule between neighbouring worlds?

**Standing.** A proposal by Claude, developed in answer to those questions. Bill Page finds this direction more promising than step 31 (28 December 2026). That preference does not make it part of the ontology of WPMW; that remains his decision. Within this direction he prefers pushes, with a clock for each world, to jumps (§16). Mathematically it is a reformulation of quantum mechanics, and parts of it are already known (§15).

**Inherits.** Royer's identity (RP1 of the supplement). The phase clock that winds at the Lagrangian rate: postulate P1 of step 4, given to the world and not to the particle by WC1 of step 25. The chord action (CA1, CA2). From step 30, the premise that worlds at the same position push each other in momentum (Definition IL0(a)). The test problems of steps 30 and 31.

**Settles.** Definitions OW3 and OW11, Propositions OW1, OW2, OW4, OW6 to OW10 and OW12 to OW18, Corollary OW5. It gives IL-SP7 a second answer: the sign of $`W`$ is a parity, but it belongs to pairs of worlds. It answers IL-SP4 for this rule (§10), and IL-SP6 in part: the flow depends on clocks, though its strength is still read from $`V`$.

**Relaxes, in this direction only.** The rule that a world has a sign (WC0, WC6). Here every world counts as one.

**Does not use** the fold of step 30, the sea of steps 4 to 24, or the filled phase space of step 31.

**Corrects nothing** in the other notes. The addendum corrects one sentence of this one, on newcomers (§6).

**Leaves open.** OW-SP2 to OW-SP9 (§13). OW-SP1 is answered in §16.

**Companions.** For §17: `src/demo_density_of_worlds.py`, `lean/Wpmw/DensityOfWorlds.lean`. `src/demo_opposite_worlds.py`; engine `src/wpmwlib/opposite_worlds.py`; Maple script `src/opposite_worlds_check.mpl`; Lean file `lean/Wpmw/OppositeWorlds.lean`. For §16: `src/study_own_clocks.py`. A tutorial on pairs and on the algorithm, with a short program printed in full: [`pairs_of_worlds.md`](../supplement/pairs_of_worlds.md). For §10: `src/demo_several_particles.py`, `lean/Wpmw/SeveralParticles.lean`.

**Symbols.** $`(q, p)`$ is the place of a world, the position and momentum of its one world-particle. For several particles, $`q`$ and $`p`$ stand for all of them (§10). $`Z = (X, P)`$ is a point about which parity is asked. $`x`$ is the position of the particle in the sense of quantum mechanics. $`s`$ is a distance from $`q`$, conjugate to $`p`$. $`m`$ is the mass, $`V`$ the potential, $`h = 2\pi\hbar`$. $`\kappa`$ is the stiffness of the partner (§4), a new sense of that letter.

---

## 1. From Royer, in another direction

Rotate a state by half a turn about a point $`Z`$ of phase space. If the state is unchanged, it is even about $`Z`$. If it changes sign, it is odd. Royer showed that

```math
W(Z) = \frac{2}{h}\,\langle\Pi_Z\rangle = \frac{2}{h}\,(p_+ - p_-) ,
```

where $`\Pi_Z`$ is the operator that performs the half turn, and $`p_\pm`$ are the probabilities of finding the state even or odd.

![Three pictures of a parity](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_idea.png)

**Figure 1.** *(a) Royer's question. (b) In step 31 a world at $`Z`$ holds the answer. (c) Here two worlds opposite each other about $`Z`$ hold it jointly, in the angle between their clocks, and no world need be at $`Z`$.*

A half turn compares what is on one side of $`Z`$ with what is on the other. Step 31 stores the result of this comparison at $`Z`$. Since the question can be asked about any point, the price is that phase space must be filled everywhere, and that worlds must change their answers.

This note stores nothing at $`Z`$. It asks what the worlds on the two sides must carry so that the comparison can be made whenever it is wanted. A parity is then like the distance between two people: a fact about both, owned by neither.

---

## 2. Can particles carry parity?

Consider first the obvious idea. Let a particle move according to Newton's equations and carry the parity about its own place in phase space. How does that parity change?

**Proposition OW1 (the rate of parity along a path).** *Let $`Z(t) = (X, P)`$ move by Newton's equations. Then*

```math
\frac{d}{dt}\langle\Pi_{Z(t)}\rangle = \frac{2i}{\hbar}\,\bigl\langle R\,\Pi_Z\bigr\rangle ,\qquad
R(Y) = \tfrac12\bigl[V(X + Y) - V(X - Y)\bigr] - Y\,V'(X) ,
```

*with $`Y`$ the distance from $`X`$.*

*Proof.* A half turn applied twice is the identity. If the energy is $`E + O`$, a part even about $`Z`$ and a part odd about it, then $`[E + O, \Pi_Z] = 2\,O\,\Pi_Z`$ (Lean: `odd_rate`). The odd part of $`\hat p^2/2m + V`$ is $`\tfrac{P}{m}(\hat p - P) + V'(X)(\hat x - X) + R`$. Moving the point changes $`\Pi_Z`$ at the rate $`\tfrac{2i}{\hbar}\bigl[\dot P(\hat x - X) - \dot X(\hat p - P)\bigr]\Pi_Z`$. With $`\dot X = P/m`$ and $`\dot P = -V'(X)`$ this cancels the first two terms, and only $`R`$ remains. $`\square`$

- **Newton's equations are derived here, not assumed.** They are the only motion of the point that cancels all the linear terms.
- **The even part of the potential never matters.** If, after the linear term due to the force is removed, the potential is the same on both sides of $`X`$, then the parity is carried along unchanged. This is the case in free flight and in a harmonic well.
- **$`2R`$ is the residual** of step 14 and of CA2, $`V(X + Y) - V(X - Y) - 2Y\,V'(X)`$.
- **The parity about a fixed point is not conserved,** and need not be. What matters is that the worlds remain consistent with $`W`$.

Could another motion do better than Newton's?

**Proposition OW2 (parity cannot simply be carried).** *Suppose that $`W`$ is carried along one and the same flow of phase space for every state, with or without a factor that depends on the place. Then $`V''' = 0`$ everywhere.*

*Proof.* To be carried by a flow, with a factor, means $`\partial_t W = -v\cdot\nabla W + cW`$, with $`v`$ and $`c`$ independent of the state. The QLE has instead

```math
\partial_t W = -\frac{P}{m}\,\partial_X W + V'\,\partial_P W - \frac{\hbar^2}{24}\,V'''\,\partial_P^3 W + \cdots
```

Both right-hand sides are linear in $`W`$, and sums of Wigner functions approximate every smooth rapidly decreasing function, so the two must agree on all such functions. Take one that equals $`(P - P_0)^3`$ near $`(X_0, P_0)`$. At that point any first-order operator gives zero (Lean: `flow_kills_cube`), and the QLE gives $`-\tfrac{\hbar^2}{4}V'''(X_0)`$ (Lean: `third_derivative_cube`; Part A6). $`\square`$

So the answer to the first question has two parts. Parity itself can be carried unchanged only when the third derivative of the potential vanishes. In general there must be an interaction, and it is better to have the worlds carry something other than parity.

---

## 3. Worlds with clocks

**Definition OW3 (worlds with clocks).** *Each world has a position $`q`$, a momentum $`p`$ and a clock, an angle $`\theta`$. Worlds that share a place $`(q, p)`$ share the reading of their clocks. The number of worlds per cell of area $`h`$, as a fraction of all, is $`n(q, p)`$. Together they make the* amplitude

```math
\Phi(q, p) = \sqrt{n(q, p)}\;e^{i\theta(q, p)} ,\qquad \int|\Phi|^2\,\frac{dq\,dp}{h} = 1 .
```

*For a pure state with wave function $`\psi`$, and an even function $`g`$ with $`\int|g|^2ds = 1`$, the* partner packet,

```math
\Phi(q, p) = \int g(s)\,\psi(q + s)\,e^{-ips/\hbar}\,ds .
```

That worlds at the same place share a clock reading is assumed here. In the version with pushes, where each world has its own clock, this can be derived (Proposition OW12, §16).

What is $`g`$? A wave function depends on one variable while phase space has two, so something more must be specified. Mathematically, functions of $`(q, p)`$ describe *two* systems with one coordinate each. The operators of the first, the *system*, are

```math
\hat x = q + \hat s ,\qquad \hat P = -i\hbar\,\partial_q ,\qquad\text{with}\quad \hat s = i\hbar\,\partial_p ,
```

and those of the second, the *partner*, are $`\hat s`$ and $`p - \hat P`$. Each pair has the commutator $`i\hbar`$, and each operator of one pair commutes with each of the other (Lean: `functions_commutators`, `system_partner_commute`; Part A1). So a world's place relates the system to the partner: $`q = \hat x - \hat s`$ and $`p = \hat P + (p - \hat P)`$. The partner serves as a reference, like a ruler. No measurable quantity depends on the choice of partner:

- Any $`g`$ can be used, and indeed any $`\Phi`$. If $`\Phi`$ is not of the product form, the system is in a mixed state. Part B3 runs a mixture.
- When $`g`$ is a Gaussian, $`n`$ is Husimi's function, which is never negative. The significance of this is discussed in §17. For any $`g`$, $`n`$ is at most 1, by the Cauchy–Schwarz inequality.

**Position.** To obtain the probability of finding the particle at $`x`$, one adds amplitudes over the momenta at each $`q`$, and then adds the resulting densities over $`q`$:

```math
\rho(x) = \int\bigl|f(x - s, s)\bigr|^2\,ds ,\qquad f(q, s) = \frac1h\int\Phi(q, p)\,e^{ips/\hbar}\,dp .
```

Simply counting the worlds at $`q`$ gives $`\rho`$ blurred by $`|g|^2`$. In practice the clocks are needed to remove the blur (§17.3).

---

## 4. The rule

Let the system obey Schrödinger's equation. We are free to choose the evolution of the partner. Give it the energy $`(p - \hat P)^2/2m + \tfrac12\kappa\hat s^2`$, a harmonic well of stiffness $`\kappa`$, and let it run *backwards* in time. This has no effect on the system, and it makes the kinetic energies cancel. If $`g`$ is the ground state of that well, a Gaussian with $`\langle s^2\rangle = \hbar/2\sqrt{m\kappa}`$, it keeps its shape. The runs below use it.

**Proposition OW4 (the rule).** *Then, exactly and for every potential,*

```math
\Bigl(\partial_t + \frac{p}{m}\,\partial_q - V'(q)\,\partial_p\Bigr)\Phi
= \frac{i}{\hbar}\Bigl[\frac{p^2}{2m} - V(q) - R_\kappa(q, \hat s)\Bigr]\Phi ,
```

```math
R_\kappa(q, s) = V(q + s) - V(q) - V'(q)\,s - \tfrac12\kappa s^2 .
```

*Conversely, if any $`\Phi(q, p)`$ obeys this equation, the $`W`$ of its system obeys the quantum Liouville equation.*

*Proof.* The generator is $`\hat P^2/2m + V(q + \hat s) - (p - \hat P)^2/2m - \tfrac12\kappa\hat s^2`$. Since $`p`$ and $`\hat P`$ commute, $`\hat P^2 - (p - \hat P)^2 = 2p\hat P - p^2`$ (Lean: `kinetic_split`). That is the drift $`\tfrac pm\hat P`$ and the number $`-p^2/2m`$, with nothing left over. In the potential, $`q`$ and $`\hat s`$ commute, so $`V(q + \hat s)`$ is $`V(q) + V'(q)\,\hat s`$ plus the rest, and the term $`V'(q)\,\hat s = i\hbar V'(q)\,\partial_p`$ is Newton's force. The converse holds because the generator is a sum of one operator for the system and one for the partner. So the system by itself obeys Schrödinger's equation, whether its state is pure or mixed. $`\square`$

Checked with SymPy for a general polynomial of degree 6 (Part A2) and with Maple for an arbitrary function $`V`$ (§14).

In words:

1. **Every world moves by Newton's equations.** The left side is Liouville's.
2. **Every clock runs at the rate $`\mathcal L/\hbar`$,** the Lagrangian over $`\hbar`$. This is postulate P1.
3. **Worlds at the same position act on each other.** $`R_\kappa`$ contains $`\hat s`$, which connects different momenta, while $`q`$ enters it only as a parameter. So the exchange never links one position with another.

**Corollary OW5 (when worlds do not interact).** *If $`V`$ is quadratic with curvature $`\kappa`$, or linear with $`\kappa = 0`$, then $`R_\kappa = 0`$. Every world moves by Newton with its clock at $`\mathcal L/\hbar`$, and nothing else happens* (Lean: `remainder_quadratic`; Part C).

The simplest example is interference in free flight.

![The zero-gap state in free flight](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_gap.png)

**Figure 2.** *The zero-gap state of the supplement [`zero_gap_superposition.md`](../supplement/zero_gap_superposition.md). (a), (b) The number of worlds at $`t = 0`$ and $`t = 1`$. Each world has moved in a straight line, and the numbers show no sign of interference. (c) The density obtained from the worlds and their clocks coincides with the one from Schrödinger's equation. Counting alone gives the dashed line.*

The interference fringes do not appear in the numbers of worlds. They are encoded in the clocks.

**A cosine potential** shows the exchange in its simplest form. For $`V = V_0\cos kq`$, the operator $`V(q + \hat s)`$ joins a world at $`p`$ to those at $`p - \hbar k`$ and $`p + \hbar k`$, at the same $`q`$ (Part A3). The momentum step is a *full* quantum. In the QLE the same potential produces half steps $`\hbar k/2`$, because $`W`$ is evaluated midway between two worlds, only one of which has stepped (compare RP2).

**Reach.** For a general potential the exchange reaches as far in momentum as the Fourier components of $`R_\kappa`$ do, about $`\hbar`$ over the smallest distance on which $`V`$ changes. $`R_\kappa`$ matters only within the extent of the partner packet, so a kernel with a shorter reach can achieve the same result (§8).

---

## 5. Reading parity

**Proposition OW6 (opposite worlds).** *Let the partner packet be even. For $`Z = (X, P)`$ and any $`z = (q, p)`$ let $`z' = (2X - q,\ 2P - p)`$ be the opposite place. Then*

```math
\frac h2\,W(Z) = p_+ - p_- = \int\Phi^*(z)\;e^{2iP(q - X)/\hbar}\;\Phi(z')\,\frac{dq\,dp}{h} ,
```

```math
p_\pm = \int\Bigl|\tfrac12\bigl[\Phi(z) \pm e^{2iP(q - X)/\hbar}\,\Phi(z')\bigr]\Bigr|^2\,\frac{dq\,dp}{h} .
```

*Proof.* The half turn maps $`\psi(x)`$ to $`e^{2iP(x - X)/\hbar}\,\psi(2X - x)`$. Substitute this into OW3 and replace $`s`$ by $`-s`$. Since $`g`$ is even, the amplitude of the turned state is $`e^{2iP(q - X)/\hbar}\,\Phi(z')`$ (Lean, with the integral: `amplitude_halfTurn`). The first line is its overlap with $`\Phi`$. The second takes the sum and the difference of the two, and uses RP1. $`\square`$

- **Only exactly opposite worlds contribute,** and each pair behaves like two slits: $`p_+`$ and $`p_-`$ correspond to the bright and dark outputs. Two equal groups on either side of $`Z`$, with clocks an angle $`\varphi`$ apart, give the parity $`\cos\varphi`$ (Part B1, with 2 per cent of the worlds within one unit of the middle).
- **No world need be at $`Z`$.** In the empty gap of figure 2a, $`W`$ can reach its largest possible value although there are almost no worlds there and no background.
- **It explains RP9.** For a pure state the square of the expected value of parity is $`h\int W(z)\,W(z')\,dz`$ over opposite points. That identity gives the magnitude of the parity but not its sign. OW6 gives both, because it involves amplitudes rather than their squares.
- **The factor $`e^{2iP(q - X)/\hbar}`$** is needed to compare clocks located at different places. It is the *lever* of the ladder ([glossary](../GLOSSARY.md#lever)) in the present convention.

The formula also holds for a mixed state whose partner states are all even (Part B3).

**What a pair is, and is not.** This may need spelling out for readers used to worlds that have a sign. The supplement [`pairs_of_worlds.md`](../supplement/pairs_of_worlds.md) explains it step by step, with examples.

- **No pair is stored, prepared or followed.** Only the worlds exist, each with $`(q, p)`$ and a clock. Any two of them form a pair, associated with the point half way between them. $`N`$ worlds have $`N(N-1)/2`$ pairs, and each world is in $`N - 1`$ of them.
- **At the start** only individual worlds are drawn, one by one, from the density $`n = |\Phi|^2`$, and each clock is set to $`\arg\Phi`$. All pairs then have the right angles.
- **They evolve** because each world does. The two worlds of a pair do not act on each other. Worlds do act on each other when they are at the same *position* (§6), which is a different relation.
- **Pairs are counted only** when $`W(Z)`$ is wanted. On a lattice, two places exactly opposite about $`Z`$ count as $`\sqrt{n\,n'}\cos\varphi`$. For single worlds, each pair whose middle is within a packet's width of $`Z`$ counts with the weight $`1/\sqrt{n_j n_k}`$ (Proposition PW1). A pair plays the role of one signed world at its midpoint, with a sign given by $`\cos\varphi`$. In a quadratic potential it also moves like one (Proposition PW2).

---

## 6. The law of exchange

Take all the worlds at one position and group them by momentum, $`\Phi_i = \sqrt{n_i}\,e^{i\theta_i}`$. The operator $`R_\kappa(q, \hat s)`$ becomes a Hermitian matrix $`r_{ij} = |r_{ij}|\,e^{i\alpha_{ij}}`$, which depends on $`q`$ and on $`p_i - p_j`$.

**Proposition OW7 (number and clock).** *The exchange changes the numbers and the clocks by*

```math
\dot n_i = \sum_j J_{ij} ,\qquad J_{ij} = \frac2\hbar\,|r_{ij}|\,\sqrt{n_i n_j}\;\sin(\theta_j - \theta_i + \alpha_{ij}) = -J_{ji} ,
```

```math
\dot\theta_i = -\frac1\hbar\sum_j|r_{ij}|\,\sqrt{\frac{n_j}{n_i}}\;\cos(\theta_j - \theta_i + \alpha_{ij}) ,
```

*the second in addition to $`\mathcal L/\hbar`$. So the exchange conserves the number of worlds at each position.*

*Proof.* Lean: `weight_rate`, `flow_antisymm`, `total_weight`, `flow_sine`, `clock_cosine`. $`\square`$

![The worlds at one position](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_exchange.png)

**Figure 3.** *On the side of the barrier in the double well of §8, at $`t = 7`$. (a) Bars: numbers. Dials: clocks, relative to the largest group. Arrows: what each group is gaining or losing. (b) What makes them exchange.*

- **This is the same law as for two coupled pendulums,** or for the current between two superconductors (Josephson). The flow depends on the difference between the clock readings. When this angle, with $`\alpha_{ij}`$ added, is zero, no worlds are transferred and the two groups only advance each other's clocks.
- **It is not a collision rate.** The flow is proportional to $`\sqrt{n_i n_j}`$, not to $`n_i`$ or to $`n_i n_j`$. That is why the no-go results for rates fixed by one world's own place (RL3, step 29) and for products of occupancies (step 2) do not apply to it.
- **The clocks are affected too.** One might hope that each clock runs at $`\mathcal L/\hbar`$ for ever and that only the numbers change. The second equation rules this out: contact changes the clock rates even when there is no flow. Moreover, a world that changes its momentum by a jump arrives among worlds whose clocks differ from its own, and it has to adopt their reading. A world that is only pushed keeps the same company, and can keep its own clock (§16).

---

## 7. Two tips of a chord

Rios and Ozorio de Almeida (2002) asked how the values of a semiclassical $`W`$ are propagated. Their answer is that a value does not travel along the Newtonian path starting at the point $`Z`$. Instead one must move each of the two *tips* of the chord centred on $`Z`$ according to Newton, and evaluate the new value at the new midpoint. In the present picture this is natural: the tips are the worlds, and $`Z`$ is only the point where they are compared.

**Proposition OW8 (the clocks of a pair).** *While there is no exchange, the clocks of two worlds at $`q_+`$ and $`q_-`$ drift apart at the rate $`(\mathcal L_+ - \mathcal L_-)/\hbar`$, so that the angle between them grows by their chord action (Definition CA1) over $`\hbar`$. For $`H = \tfrac14(q^2 + p^2)^2`$, that action and the change in the area of the triangle formed by the two worlds and the origin add up to equation (21) of Rios and Ozorio de Almeida.*

*Proof.* The first statement is OW4 with $`R_\kappa`$ left out, applied to each world. For the second, $`\int\bigl[\tfrac12(p\,dq - q\,dp) - H\,dt\bigr] = \tfrac14r^4t`$ on the circle of radius $`r`$, and a triangle with sides $`r_+`$, $`r_-`$ from the origin has the area $`\tfrac12r_+r_-`$ times the sine of the angle between them (Lean: `rios_ozorio_21`; SymPy, Part A4; Maple). $`\square`$

Dittrich, Viviescas and Sandoval (2006) and Dittrich, Gómez and Pachón (2010) made this into a propagator for any state: every pair of Newton trajectories contributes at its midpoint, with a cosine. A comparison with step 32 is given in [§9 of the supplement](../supplement/pairs_of_worlds.md#9-what-was-known-before).

These prescriptions are semiclassical and omit the exchange described by OW7. How important the omission is depends on the problem. In the double well the exchange accounts for nearly all of the tunnelling (§8).

The link with the ladder is simple. By CA2 the chord action has a part linear in the chord, which is Liouville streaming, and the residual $`R(X, Y)`$, which is the whole quantum part of the QLE. The odd part of $`R_\kappa(q, s)`$ in $`s`$ is that same residual, up to a factor 2 (Lean: `odd_part`). The ladder evaluates the residual at the midpoint of a chord between two worlds. Here each end of the chord has its own remainder term. How the residual is shared among the clocks, Newton's forces and the two parts of $`R_\kappa`$ is the subject of step 34 ([`quantum_residual.md`](quantum_residual.md), QR4 and QR5).

---

## 8. Does it work?

The program moves worlds, advances clocks and transfers numbers of worlds, all according to OW4, on a lattice of positions and momenta. It never solves Schrödinger's equation. The exact values come from separate programs. $`\hbar = m = 1`$.

**What is computed.** Four programs are used in this note. Only the last moves individual worlds that depend on nothing but one another:

| program | what is stored | used in |
|---|---|---|
| `Clocks.run` | the amplitude $`\Phi`$ on the lattice, which stands for infinitely many worlds | first table below, §5, §10 |
| `counts_only` | a whole number of worlds and one clock at each place, rounded after every step | second table below |
| `follow` | $`\Phi`$ on the lattice, and 20 000 single worlds that follow it without acting back | §9 |
| `run` in `study_own_clocks.py` | a list of worlds with their own clocks, and nothing else | §16 |

One step of `Clocks.run` is: (1) half a step of force, clock $`-V`$ and exchange, which multiplies the Fourier transform of $`\Phi`$ in $`p`$ by $`e^{-\frac i2 dt\,[V(q) + V'(q)s + R_\kappa(q, s)]}`$, at each position by itself; (2) a step of drift, $`q \to q + p\,dt`$, with the clock $`\tfrac12p^2`$; (3) the other half of (1). None of these programs forms pairs during the evolution. Pairs are formed only when a parity is evaluated (`Clocks.parity`). The step for single worlds is written out in [§6 of the supplement](../supplement/pairs_of_worlds.md#6-the-algorithm).

![One world, and two tunnelling periods](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_double_well.png)

**Figure 4.** *The double well of step 31. (a) One world that crosses, moved by pushes (§9). (b) The chance of being on the right, from whole numbers of worlds only.*

**The rule itself.**

| test | the rule | without the exchange | exact |
|---|---|---|---|
| barrier of step 30, transmitted (Part D1) | 0.4996 | 0.3626 | 0.4997 |
| anharmonic well of step 30, purity at $`t = 48`$ (D2) | 1.0000 | — | 1 |
| the same, overlap with the exact state | 1.0000 | — | 1 |
| double well, two periods, rms error of the chance on the right (E) | 0.0001 | 0.33 | 0 |
| parities at six points, double well, $`t = 15`$: largest error (B2) | 0.0002 | — | 0 |
| the same for a mixture, four points, $`t = 5`$ (B3) | 0.0001 | — | 0 |

The stiffness $`\kappa`$ of the partner may be 1, 4 or 13.2. The error in the double well is 0.0001 each time.

**Only worlds.** Here each place holds a whole number of worlds and one clock, and nothing else is stored. After every step the numbers are rounded at random, without bias. The exchange is computed from them alone (`counts_only`).

| worlds | barrier, transmitted (exact 0.4997) | anharmonic well, purity at $`t = 24`$ and 48 | double well, rms error |
|---|---|---|---|
| $`10^5`$ | $`0.514 \pm 0.002`$ | — | 0.291 |
| $`10^6`$ | $`0.5001 \pm 0.0001`$ | 0.888, 0.806 | 0.031 |
| $`10^7`$ | 0.4993 | 0.986, 0.978 | 0.0028 |
| $`10^8`$ | — | 0.999, 0.998 | 0.0009 |

![Error against the number of worlds](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_counts.png)

**Figure 5.** *The double well by number of worlds, for three lattices. The curves level off where the error of the time step takes over.*

- **The error is a bias, which decreases roughly as $`1/N`$.** Four seeds give the same error to within one or two per cent, so it is a systematic loss of interference and not statistical scatter.
- **The bias comes from the rounding.** Smaller time steps and more places make it *worse*, because there is more to round. With twice the places and twice the steps, three times as many worlds are needed for the same error. This is a cost of keeping whole numbers. Step 31 met a similar problem, where discarding the remainder did the damage. Carrying a remainder along has not been tried here (OW-SP4).
- **Compared with step 31.** On the same double well step 31 reaches 0.0077 with one bit for each of 8.6 million places. The rule here reaches 0.0028 with ten million worlds, but each of 41 000 places also stores an angle as a real number. So the comparison is not between equal resources.

**How far must the exchange reach?** Take the best kernel that is truncated at a given distance in momentum (Part E). On a momentum grid of 0.4 the rms error is 0.15 at a reach of 0.8, 0.006 at 1.2 and 0.0007 at 1.6. On a grid of 0.2 it is 0.16 at 0.4, 0.011 at 0.6 and 0.0010 at 0.8. The spread of the partner packet in momentum is 1. So exchange between neighbouring momenta suffices, and on a finer grid the required reach is shorter, as for a differential operator. A short reach has a cost, discussed in §9.

---

## 9. What one world does

OW7 says how the numbers of worlds change, not which world goes where. As in step 31 (LW10) there is a choice. Since the addendum (§16), version (a) has been preferred, with (b) as the alternative.

**Proposition OW9 (pushes or jumps).** *Let worlds move by Newton and, in addition, at each position, either*

*(a)* **pushes:** *flow continuously in momentum so that the worlds at one position keep their order; or*

*(b)* **jumps:** *jump from $`p_i`$ to $`p_j`$ at the rate $`\max(J_{ji}, 0)/n_i`$.*

*In both cases worlds distributed according to $`n`$ remain distributed according to $`n`$.*

*Proof.* In (a) the flow is the order-preserving (one-dimensional) rearrangement of the old column into the new. It exists because their totals are equal (OW7). In (b) the gain of $`i`$ from $`j`$, minus its loss to $`j`$, is $`\max(J_{ij}, 0) - \max(-J_{ij}, 0) = J_{ij}`$ (Lean: `jumps_both_ways`). $`\square`$

The rates in (b) are those that J. S. Bell gave for lattice field theory in 1986, called "minimal" by Dürr, Goldstein, Tumulka and Zanghì. The pushes in (a) are the first premise of step 30. On a line, and with a Gaussian packet, (a) is also the motion that García de Polavieja (1996) gave to a single particle guided by a wave on phase space ([`husimi_literature.md`](../supplement/husimi_literature.md), §4). Both were followed for 20 000 worlds over one tunnelling period of the double well. The histograms of position and momentum agree with $`n`$ about as closely as can be expected for a sample of that size (Part F2).

- **Jumps are infrequent:** there are 2.5 to 3.7 per world per unit time, for $`\kappa`$ from 0.64 to 30 (Part F1). The net change alone would need only 0.3 to 0.6. The number does not depend on the momentum grid when the exchange has its natural reach.
- **A short reach and infrequent jumps are incompatible.** The short-reach kernels of §8 have large coefficients of alternating sign that nearly cancel. With kernels of this kind accurate to 0.01 or better, a world jumps between about a hundred and more than a million times per unit time (Part E). Pushes are unaffected, since they depend only on the net change.
- **Between exchanges a world follows a Newtonian path.** For a quadratic $`V`$ its whole path is Newtonian.

**Tunnelling without a tunnel.** Exchange does not change the position of a world. So a world can get past the barrier only by moving over it, and at the top, $`q = 0`$, its energy $`p^2/2m + V(q)`$ cannot be less than the height of the barrier. In figure 4a the pushes from the other worlds at its position raise the energy of one world from 1.63 to 3.17; it passes over the top of the barrier (height 3), and its energy is then lowered to 1.52. On average, worlds cross with an energy of 5.1 (Part F2). The mean energy of the particle is conserved, but the energy of an individual world is not.

Grossmann (2024) found a corresponding result in numerical calculations. In a double well treated with Gaussian packets on classical paths, paths that start in one well and stay in it cannot describe tunnelling, whereas paths with energy above the barrier can. The present picture shows why: there is no other way for amplitude to reach the other side.

---

## 10. More than one particle

**Proposition OW10 (N particles).** *For $`N`$ particles in $`d`$ dimensions let $`q`$, $`p`$ and $`s`$ have $`dN`$ components. With a partner for each component, OW4, OW6 and OW7 hold as written, with $`(h/2)^{dN}`$ in place of $`h/2`$ and $`R_\kappa(q, s) = V(q + s) - V(q) - s\cdot\nabla V(q) - \tfrac12\kappa s^2`$. Exchange takes place between worlds at the same* configuration.

*Proof.* The operators of different components commute, so the proofs apply component by component. In OW6 the half turn is about a point of the whole phase space. $`\square`$

### 10.1 World, world-particle, particle

*§§10.1 to 10.4 were added on 30 December 2026.* With one particle, a world contains one world-particle, and the terms are easily confused. With two particles the difference matters. The terms are those of Definition WC0 of step 25, without the sign.

| word | what it is, for two particles on a line | what it has |
|---|---|---|
| **world** | one place $`z = (q_1, p_1, q_2, p_2)`$ in the phase space of the whole configuration | one clock $`\theta`$ |
| **world-particle** | particle $`i`$ in that world | a position $`q_i`$ and a momentum $`p_i`$, and no clock |
| **particle** | what recurs in every world | a mass, and the forces it exerts and experiences; what is observed of it is a summary over all worlds |

*Every world contains every particle.* With two particles there are two world-particles in each world, always. They share the clock of their world, and each has its own momentum (Bill Page, 30 December 2026).

**How a world moves.** Its world-particles move by Newton, with the forces they exert on each other *in that world*. Its clock runs at $`\mathcal L/\hbar`$, where $`\mathcal L`$ is the Lagrangian of the whole world. Worlds in the same configuration, that is, with *all* their world-particles at the same positions, push each other when their momenta differ. The angle between their clocks determines the direction and size of the push, and the potential determines its overall strength (OW7). For a force between two particles a push changes $`p_1`$ and $`p_2`$ by opposite amounts (WB1 of [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md)). So the quantum effects act between worlds, and affect the world-particles only through the world that contains them.

### 10.2 Two worlds, one parity

A parity is a property of a pair of worlds, not of a world-particle or of a pair of world-particles.

![Two particles, two worlds, one parity](https://raw.githubusercontent.com/billpage/wpmw/output/figures/two_particles_one_pair_of_worlds.png)

**Figure 6.** *Two particles, so two phase planes. World A is the pair of blue dots, its two world-particles, and has one clock. World B is the pair of orange dots. The centre $`Z = (Z_1, Z_2)`$ is half way between the worlds: $`Z_1`$ is half way between their world-particles 1, and $`Z_2`$ half way between their world-particles 2. The open circles are a place, and no world need be there.*

Two worlds $`j`$ and $`k`$ are *opposite about $`Z`$* when their world-particles 1 are opposite about $`Z_1`$ **and** their world-particles 2 are opposite about $`Z_2`$. The pair then contributes the cosine of a single angle,

```math
\varphi_{jk} = \theta_k - \theta_j - \frac1\hbar\sum_{i=1}^{2}P_i\,\bigl(q_i^{(k)} - q_i^{(j)}\bigr) ,
\qquad P_i = \tfrac12\bigl(p_i^{(j)} + p_i^{(k)}\bigr) ,
```

where $`q_i^{(j)}`$ and $`p_i^{(j)}`$ are the position and momentum of world-particle $`i`$ in world $`j`$. This is the angle of the tutorial [`pairs_of_worlds.md`](../supplement/pairs_of_worlds.md), §2, with a sum. **The clocks enter once for each world, and the momenta once for each world-particle.** The parity at $`Z`$ is the sum of the contributions of all such pairs, and each pair supplies one term.

*A point of wording.* One should not speak of the parity of "the world at the centre". In step 31 a world at $`Z`$ held the answer. Here there may be no world at $`Z`$, and the answer is held by pairs.

### 10.3 Questions about one particle

One may also ask about particle 1 alone. The half turn then acts on particle 1 only (RP17 in the [addendum on several particles](../supplement/signs_as_parities.md#9-addendum-several-particles) to the summary of Royer's papers). Which pairs of worlds then contribute?

**Proposition OW14 (questions about some of the particles).** *Let $`A`$ be a set of particles, and let the partner packet be even in the coordinates of each particle. For a world at $`z`$ let $`z^A`$ be the place where the world-particles in $`A`$ are opposite about $`(X_i, P_i)`$ and the others are where they were. Then the parity of the particles in $`A`$ is*

```math
E_A = \int\Phi^*(z)\;\exp\Bigl(\frac{2i}\hbar\sum_{i\in A}P_i\,(q_i - X_i)\Bigr)\;\Phi(z^A)\,\frac{dq\,dp}{h^{N}} .
```

*Proof.* The proof of OW6, for the components in $`A`$ only. For single worlds the corresponding step is that the half turn takes the packet of a world at $`z`$ to a packet at $`z^A`$, times a phase (Lean: `packet_halfTurnOn`, for any number of coordinates). $`\square`$

| question | which pairs of worlds contribute |
|---|---|
| parity of both particles about $`(Z_1, Z_2)`$ | world-particles 1 opposite about $`Z_1`$, and world-particles 2 opposite about $`Z_2`$ |
| parity of particle 1 alone about $`Z_1`$ | world-particles 1 opposite about $`Z_1`$, and world-particles 2 at the *same* place |

(With finitely many worlds and packets of the size of a cell, "opposite" and "the same" hold to within about a cell.)

**Even a question about one particle is answered by pairs of whole worlds.** In this sense a particle, as observed, is a derived concept.

*Test* (`src/demo_several_particles.py`, Part B). The two particles of `worlds_benchmarks.md`, §3, after they have met, with 3000 worlds. In about half the worlds the world-particles have passed each other, and in the rest they have bounced.

| parity | from the wave function of the worlds | from pairs of worlds |
|---|---|---|
| both, about $`a = (0.267, 0.277)`$ and $`b = (-0.264, -0.279)`$ | +0.6832 | +0.6832 |
| particle 1 alone, about $`a`$ | +0.0059 | +0.0059 |
| particle 2 alone, about $`b`$ | +0.0010 | +0.0010 |
| particle 1 alone, about $`(2, 0)`$ | +0.1864 | +0.1863 |

About $`a`$ and $`b`$ the joint parity is large, while that of each particle alone is almost zero. The picture explains why. Take a world in which the particles passed and a world in which they bounced. Their world-particles 1 are on opposite sides, and so are their world-particles 2. Such a pair contributes to the question about both particles. It cannot contribute to the question about particle 1 alone, because its two world-particles 2 are far apart.

### 10.4 Entanglement and identical particles, in these words

**Entanglement.** The state is a product when the number of worlds at $`(z_1, z_2)`$ is a product, $`n = n_1(z_1)\,n_2(z_2)`$, *and* the reading of the clock is a sum, $`\theta = \theta_1(z_1) + \theta_2(z_2)`$. Otherwise the particles are entangled. So entanglement is a property of all the worlds taken together: it concerns which positions, momenta and clock readings occur together in one world. No single world exhibits it.

**Identical particles.** Let two worlds differ only in that their two world-particles have exchanged places, $`(z_1, z_2)`$ and $`(z_2, z_1)`$. For a symmetric or antisymmetric wave function, and the same packet for both particles, $`\Phi(z_2, z_1) = \pm\Phi(z_1, z_2)`$. Both places then have the same number of worlds, and their clocks agree (bosons) or are half a turn apart (fermions). This is a relation between worlds, as step 25 anticipated (WC-SP7). The rule preserves it when the potential does not distinguish the particles.

### 10.5 The rule entangles two particles

*Test* (Part H of `src/demo_opposite_worlds.py`). Two particles on a line, in a harmonic trap, collide while repelling each other through a Gaussian potential of height 1.5. They start in a product state.

| at $`t = 6`$ | purity of one particle | overlap with the exact state | four joint parities |
|---|---|---|---|
| the rule | 0.5382 | 1.0000 | +0.0036, +0.2100, +0.2843, −0.1182 |
| exact | 0.5382 | 1 | +0.0036, +0.2099, +0.2843, −0.1181 |
| without the exchange | 0.8488 | 0.6914 | +0.0076, +0.0197, +0.0005, −0.0599 |

The rule entangles the particles as quantum mechanics requires, and most of the entanglement is due to the exchange. The cost is the usual one: the amplitude has $`2dN`$ arguments, which amounts here to 9.4 million places even on a coarse lattice. This test keeps $`\Phi`$ on a lattice. Single worlds with their own clocks have since been run for two, three and four particles, with a Bell test: [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md), §§3 and 4.

---

## 11. Relation to the other representations

| | this note | step 31 | step 30 | the compensated ladder (steps 14 to 26) |
|---|---|---|---|---|
| a world has | a place and a clock | a place and an answer (and a leaning) | a place and a direction in time | a place, a sign, a clock and banks |
| the sign of $`W(Z)`$ | a relation of opposite worlds | the majority among the worlds at $`Z`$ | the net direction of lines at $`Z`$ | the excess at $`Z`$ |
| in the gap of the zero-gap state | almost no worlds | full, as everywhere | worlds of both signs | worlds of both signs |
| the interaction | exchange at one position, by the angle between clocks | changes of answers in a column, by votes | pushes in a column | a parent emits or absorbs a pair |
| its rate goes as | $`\sqrt{n_i n_j}`$ | the net count | the net count | the parent's weight |
| background | none | $`2/h`$ everywhere | none | the sea |
| what is linear | $`\Phi`$ | $`W`$ | $`W`$ | $`W`$ |

The other three represent $`W`$ itself, and must therefore account for its negative values, through signs, answers or directions of time. This note represents something from which $`W`$ is obtained as a product. That is the essential difference. It also gives rise to an objection, taken up next.

In the language of step 25, the *generator* of the ladder depends on the misalignment of clocks across a chord. Here the same misalignment gives $`W`$ itself (OW6), and the generator acts on each world's clock and number without reference to any chord (OW4).

---

## 12. What this does not explain

- **It is the wave function in another form.** $`\Phi`$ contains $`\psi`$, no more and no less, and the rule is linear in $`\Phi`$. What is offered is an interpretation: Newton's motion, P1's clock, and an exchange between worlds at one position. It does not derive quantum mechanics from anything simpler. A derivation would require an independent reason for the law of OW7.
- **Where does the exchange come from?** Its strength is determined by the potential at distances $`s`$ from the world, within the extent of the partner packet. IL-SP6 asked for it to arise from a relation between worlds, and that has not been achieved.
- **What is the partner?** Predictions do not depend on it, but paths do. Something that can be chosen at will is a convention. The number of worlds at a place is then a convention too, and only relations such as OW6 are physical facts. Step 33 ([§2](husimi_worlds.md#2-the-husimi-ensemble)) sets out the alternative, in which worlds are real.
- **Whose clock is it?** In all the runs of §8 the worlds at one place share a clock, and a newly arrived world adopts its reading. §16 gives each world its own clock. With jumps, an extra rule for newcomers remains necessary.
- **The density of worlds is not the probability density of the particle's position.** Counting worlds on the right gives 0.900 at a time when the probability of finding the particle there is 0.914, and 0.094 when it is 0.061 (Part E). The difference is due to a blur of the width of one packet (OW15), and it does not matter for an amplified result (OW18).
- **Bell's inequality** is not explained. Worlds are whole configurations, so what happens to one particle depends instantaneously on the position of the other. That the worlds do violate the inequality, by very nearly the right amount, is shown in [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md), §3.4.
- **Measurement.** In Royer's experiment one question is asked of one system and one answer is obtained. OW6 gives the probabilities of the answers, as the bright and dark outputs of pairs. It does not say what happens in a single run (OW-SP6).

---

## 13. Open items

- **OW-SP1.** *Who owns the clock?* **Answered in §16.** With pushes, each world can own one: no law that brings clocks into step is needed, and the exchange does not provide one. With jumps, a newly arrived world has to adopt the clock reading of its company, or synchronise with it at a rate about forty times its jump rate.
- **OW-SP2.** *What is the partner?* Is some choice of $`\kappa`$, or of another even packet, singled out, for example by giving the fewest jumps or the weakest push? Between $`\kappa = 1`$ and 8 the number of jumps hardly changes. The packet also determines which worlds belong to the company of a given world (§16.5).
- **OW-SP3.** *The law of exchange.* Can $`\sqrt{n_i n_j}\,\sin(\theta_j - \theta_i + \alpha_{ij})`$ be explained in terms of encounters between worlds? Is there an action principle for worlds whose extremals are OW4 and OW7 (IL-SP5)?
- **OW-SP4.** *Rounding.* Does a remainder, carried along as in step 31, remove the bias of §8, and how few worlds are then enough? With pushes and own clocks nothing is rounded, and $`10^4`$ to $`10^5`$ worlds do about what $`10^6`$ do in §8 (§16.4). For numbers kept at places the question stands.
- **OW-SP5.** *More particles with whole numbers of worlds.* How does the number of worlds needed grow? With own clocks: how many share a cell of configurations (§16.6)? **Answered in part** in [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md): for independent worlds and any weights the number about doubles, at the least, with every degree of freedom (WB2), and single worlds were run for up to four particles. Open for states that go on spreading.
- **OW-SP6.** *Measurement.* Royer's experiment (supplement §2.5) with opposite worlds: a kick, a harmonic well, half a period. In the well the worlds need not interact (OW5), and after half a period each is at the place opposite to where it was.
- **OW-SP7.** *Pushes in more dimensions.* Keeping the order in momentum defines the push on a line. In more dimensions the flow is not unique. Is there a natural one? The ownership of clocks does not depend on it (OW12), the paths do. For forces between pairs of particles there is one that pushes the two by opposite amounts (WB1 in [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md)). It is not the only one.
- **OW-SP8.** *The oldest question.* Why is probability given by $`|\Phi|^2`$? With non-negative numbers of worlds it is no longer an excess of one kind over another (step 31, §10), but amplitudes, with their clock phases, still have to be added before squaring. For the reading of a pointer, counting worlds is enough (OW18).
- **OW-SP9.** *How long do separate clocks remain accurate?* With worlds that share nothing, errors accumulate slowly (§16.4). Do they vanish in the limit of many worlds and small time steps, and in what order should the limits be taken? Is there a law that has no effect on the exact state but would keep the worlds' clocks in step?

---

## 14. Verification

**Lean** (4.36.0, Mathlib v4.36.0), file `lean/Wpmw/OppositeWorlds.lean`, commit `8ad8357`, 28 December 2026, status ok (build log `20261228-133638-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20261228-133656-opposite-worlds-axioms`).

| result | theorem | what it says |
|---|---|---|
| OW1 | `odd_rate` | in any ring, if $`S`$ commutes with $`E`$ and anticommutes with $`O`$, then $`[E + O, S] = 2OS`$ |
| OW2 | `flow_kills_cube`, `third_derivative_cube` | a derivation gives 0 on $`u^3`$ where $`u = 0`$; three give 6. That sums of Wigner functions are dense is not formalised |
| OW3 | `functions_commutators`, `system_partner_commute` | the two canonical pairs, and that they commute: on any commutative algebra with two derivations, and in any ring |
| OW4 | `kinetic_split` | the kinetic energies leave only the drift and a number. The potential part is the definition of $`R_\kappa`$ |
| OW5 | `remainder_quadratic` | $`R_\kappa = 0`$ for a quadratic of curvature $`\kappa`$ |
| OW6 | `amplitude_halfTurn` | the amplitude of the turned state, for any functions $`g`$ (even) and $`\psi`$, with the integral |
| OW7 | `weight_rate`, `flow_antisymm`, `total_weight`, `flow_sine`, `clock_cosine` | for finitely many groups |
| OW8 | `rios_ozorio_21`, `odd_part` | equation (21); the odd part of $`R_\kappa`$ |
| OW9 | `jumps_both_ways` | the net of the two rates |
| OW14 | `packet_halfTurnOn` | in `lean/Wpmw/SeveralParticles.lean`, commit `65d9998`, 30 December 2026, status ok (build log `20261230-143821-build-wpmw/build.out`, axioms `20261230-143829-several-particles-axioms`): the packet of a world, with some coordinates turned |

Not formalised: that $`\Phi`$ obeys OW4 as a differential equation. For that there are SymPy (Part A2) and **Maple** 2022.2, `src/opposite_worlds_check.mpl`, 28 December 2026, `CHECKS 2`, `FAILURES []` (run `20261228-135623-opposite_worlds_check`). The Maple check holds for an arbitrary function $`V`$.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_opposite_worlds.py --jobs 6`, at commit `48fda45`, on Bill Page's server (i7-6800K, with a GTX 980 Ti for Part H), job `20261228-134216-opposite-worlds-demo`, 12.5 minutes. Part E was run again at commit `2ce986d`, which adds the number of jumps to its last rows (job `20261228-135623-opposite-worlds-part-E`). Seeds are fixed. Part A is exact. Everything else is numerical. Times are left out and long lines are broken. The figures were made in the workspace by the same code; later commits change only the place of a label in figure 5.

```text
=== Part A: exact checks (SymPy) ===
  A1 [q^, p^] = I*hbar ; partner [s^, r^] = I*hbar ; system with partner: [0, 0, 0, 0]
  A2 H(system) - K(partner) against Newton, clock and exchange, V of degree 6: 0
  A3 V = V0 cos kq joins a world at p to those at p - hbar k and p + hbar k, same q: 0
  A4 Rios and Ozorio (21) against two clocks and a triangle, H = (q^2 + p^2)^2/4: 0
  A5 quantum term of the QLE against (2i/hbar) R(Y), degree 6: 0
  A6 on (P - P0)^3, at P = P0: any first-order operator gives 0, the QLE gives
      -3*hbar**2*(20*X**3*c6 + 10*X**2*c5 + 4*X*c4 + c3)/2

=== Part B: Royer's parity from opposite worlds ===
  B1 two equal groups of worlds at -d and +d (d = 3), nothing between; clocks apart by phi:
       phi 0.0000: parity half way +1.00000, cos phi +1.00000; worlds within 1 of the middle 0.0221
       phi 1.0472: parity half way +0.50009, cos phi +0.50000; worlds within 1 of the middle 0.0221
       phi 1.5708: parity half way +0.00012, cos phi +0.00000; worlds within 1 of the middle 0.0220
       phi 3.1416: parity half way -1.00000, cos phi -1.00000; worlds within 1 of the middle 0.0220
  B2 double well at t = 15, parity by the rule and opposite worlds | by Schroedinger and Royer:
       (+0.00, 0.0): +0.0012 | +0.0012
       (+0.00, 0.4): +0.7285 | +0.7286
       (+0.00, 0.8): +0.5433 | +0.5433
       (-1.35, 0.0): +0.4407 | +0.4405
       (+1.35, 0.4): +0.5288 | +0.5288
       (+0.60, 0.4): +0.7846 | +0.7846
  B3 a mixture 0.7/0.3 (two even partner states), t = 5; purity by the rule 0.5985, exact 0.5985
       (+0.00, 0.0): +0.0868 | +0.0868
       (+0.00, 0.4): +0.3970 | +0.3970
       (+0.00, 0.8): +0.2954 | +0.2955
       (-1.35, 0.0): +0.5873 | +0.5873
  B4 parity along Newton's path, double well at t = 5: rate measured | (2i/hbar)<R Pi>
       (-1.2, +0.4): +0.11601 | +0.11601
       (+0.3, +1.0): -2.80877 | -2.80883
       (+1.0, -0.5): +0.18077 | +0.18080
       (-0.4, +2.0): -0.18345 | -0.18345

=== Part C: no exchange ===
  C1 zero-gap state in free flight, kappa = 0: largest |R| 0.0e+00
       t = 0.5: largest error of the density 3.1e-06 (density at the centre 0.0261); parity at
           (0, 0) -0.0000 | -0.0000
       t = 1.0: largest error of the density 1.1e-05 (density at the centre 0.1102); parity at
           (0, 0) -0.0000 | -0.0000
       t = 2.0: largest error of the density 4.2e-05 (density at the centre 0.0904); parity at
           (0, 0) -0.0000 | -0.0000
  C2 harmonic well, omega = 0.8, kappa = omega^2: largest |R| 2.5e-14
       parities at t = 10: +0.2816|+0.2816 +0.5212|+0.5212 +0.5117|+0.5117 -0.0895|-0.0895
           -0.1414|-0.1415 +0.8019|+0.8019

=== Part D: step 30's barrier and anharmonic well ===
  D1 barrier, t = 14: transmitted 0.4996 (worlds counted 0.5040); without the exchange 0.3626;
      exact 0.4997
       only worlds, 1e+04: 0.5265 +- 0.0042 (4 runs)
       only worlds, 1e+05: 0.5137 +- 0.0024 (4 runs)
       only worlds, 1e+06: 0.5001 +- 0.0001 (4 runs)
       only worlds, 1e+07: 0.4993 +- 0.0000 (4 runs)
  D2 anharmonic well: purity and overlap with the exact state at t = 6, 12, 24, 48
       the rule:                purity 1.0000 1.0000 1.0000 1.0000; overlap 1.0000 1.0000 1.0000
           1.0000
       only worlds, 1e+06:     purity 0.9631 0.9329 0.8879 0.8064; overlap 0.9793 0.9573 0.9238
           0.8575
       only worlds, 1e+07:     purity 0.9952 0.9915 0.9859 0.9782; overlap 0.9974 0.9952 0.9918
           0.9871
       only worlds, 1e+08:     purity 0.9994 0.9991 0.9985 0.9978; overlap 0.9997 0.9995 0.9992
           0.9988

=== Part E: the double well over two tunnelling periods ===
  exact P(x > 0) at t = 15, 30, ... 120: 0.4721 0.9138 0.4923 0.0605 0.5092 0.9497 0.5035 0.0650
  kappa 4                              rms error 0.0001; purity at the end 0.9998; at 30 and 60:
      P 0.9138 0.0607, worlds with q > 0 0.8998 0.0935
  kappa 4, half the step               rms error 0.0001; purity at the end 0.9999; at 30 and 60:
      P 0.9138 0.0607, worlds with q > 0 0.8998 0.0935
  kappa 4, no exchange                 rms error 0.3308; purity at the end 0.0225; at 30 and 60:
      P 0.3871 0.4135, worlds with q > 0 0.2510 0.2802
  kappa 1                              rms error 0.0001; purity at the end 0.9995; at 30 and 60:
      P 0.9138 0.0608, worlds with q > 0 0.8836 0.1198
  kappa 13.2                           rms error 0.0001; purity at the end 0.9999; at 30 and 60:
      P 0.9138 0.0605, worlds with q > 0 0.9065 0.0800
  exchange within 0.4 in p, dp 0.4     rms error 0.2996; purity at the end 0.4287; at 30 and 60:
      P 0.7813 0.3400, worlds with q > 0 0.7712 0.3529;
      jumps per world and unit time at the end 5.5
  exchange within 0.8 in p, dp 0.4     rms error 0.1487; purity at the end 0.7737; at 30 and 60:
      P 0.8473 0.2236, worlds with q > 0 0.8364 0.2406;
      jumps per world and unit time at the end 19.7
  exchange within 1.2 in p, dp 0.4     rms error 0.0063; purity at the end 0.9831; at 30 and 60:
      P 0.9098 0.0731, worlds with q > 0 0.8967 0.1040;
      jumps per world and unit time at the end 127
  exchange within 1.6 in p, dp 0.4     rms error 0.0007; purity at the end 0.9989; at 30 and 60:
      P 0.9136 0.0615, worlds with q > 0 0.8997 0.0941;
      jumps per world and unit time at the end 611
  exchange within 2.0 in p, dp 0.4     rms error 0.0002; purity at the end 0.9997; at 30 and 60:
      P 0.9138 0.0607, worlds with q > 0 0.8998 0.0935;
      jumps per world and unit time at the end 2.27e+03
  exchange within 0.4 in p, dp 0.2     rms error 0.1611; purity at the end 0.7350; at 30 and 60:
      P 0.8382 0.2391, worlds with q > 0 0.8255 0.2535;
      jumps per world and unit time at the end 192
  exchange within 0.6 in p, dp 0.2     rms error 0.0109; purity at the end 0.9688; at 30 and 60:
      P 0.9074 0.0795, worlds with q > 0 0.8947 0.1093;
      jumps per world and unit time at the end 4.73e+03
  exchange within 0.8 in p, dp 0.2     rms error 0.0010; purity at the end 0.9988; at 30 and 60:
      P 0.9136 0.0619, worlds with q > 0 0.8996 0.0944;
      jumps per world and unit time at the end 9.72e+04
  exchange within 1.0 in p, dp 0.2     rms error 0.0002; purity at the end 0.9996; at 30 and 60:
      P 0.9137 0.0608, worlds with q > 0 0.8997 0.0936;
      jumps per world and unit time at the end 1.62e+06

=== Part F: single worlds in the double well ===
  F1 jumps per world per unit time (every flow between two groups by jumps one way), mean over t
      = 5 ... 60
       kappa  dp   cut | jumps  net exchange  rms reach in p | rms error of P
        4.00  0.4  5   |  2.52   0.27        2.53           | 0.0010
        4.00  0.2  5   |  2.56   0.27        2.46           | 0.0009
        4.00  0.1  5   |  2.57   0.27        2.42           | 0.0010
        4.00  0.4  6   |  3.36   0.26        2.14           | 0.0001
        0.64  0.4  5   |  3.18   0.39        1.53           | 0.0022
        1.00  0.4  5   |  2.75   0.32        1.71           | 0.0011
        2.00  0.4  5   |  2.51   0.26        2.12           | 0.0009
        8.00  0.4  5   |  2.72   0.35        2.96           | 0.0019
       13.20  0.4  5   |  2.94   0.44        3.29           | 0.0007
       30.00  0.4  5   |  3.69   0.64        3.99           | 0.0070
  F2 push, 20000 worlds, dt 0.02: jumps 0.00, cross_min 3.00, cross_mean 5.08, force median 0.35,
      95% 2.13
       t     right: worlds  |Phi|^2   true x | q histogram off by (sampling) | p histogram off by
           (sampling)
         10       0.3046   0.3034   0.2984 | 0.0136 (0.0160)               | 0.0080 (0.0113)
         20       0.7018   0.6965   0.7136 | 0.0156 (0.0150)               | 0.0122 (0.0121)
         30       0.8976   0.9002   0.9139 | 0.0164 (0.0146)               | 0.0145 (0.0113)
         40       0.6877   0.6907   0.6945 | 0.0139 (0.0154)               | 0.0142 (0.0116)
         50       0.2622   0.2634   0.2648 | 0.0160 (0.0163)               | 0.0132 (0.0111)
         60       0.0932   0.0931   0.0608 | 0.0128 (0.0134)               | 0.0142 (0.0116)
  F2 push, 20000 worlds, dt 0.01: jumps 0.00, cross_min 3.00, cross_mean 5.08, force median 0.35,
      95% 2.13
       t     right: worlds  |Phi|^2   true x | q histogram off by (sampling) | p histogram off by
           (sampling)
         15       0.4850   0.4780   0.4720 | 0.0129 (0.0160)               | 0.0099 (0.0117)
         30       0.8990   0.9000   0.9138 | 0.0114 (0.0146)               | 0.0141 (0.0112)
  F2 jump, 20000 worlds, dt 0.02: jumps 2.51, cross_min 3.00, cross_mean 5.40
       t     right: worlds  |Phi|^2   true x | q histogram off by (sampling) | p histogram off by
           (sampling)
         10       0.3147   0.3036   0.2987 | 0.0202 (0.0161)               | 0.0105 (0.0114)
         20       0.6936   0.6965   0.7136 | 0.0151 (0.0151)               | 0.0106 (0.0123)
         30       0.8962   0.8983   0.9130 | 0.0163 (0.0148)               | 0.0125 (0.0115)
         40       0.6845   0.6898   0.6933 | 0.0169 (0.0156)               | 0.0138 (0.0118)
         50       0.2641   0.2639   0.2643 | 0.0157 (0.0164)               | 0.0073 (0.0115)
         60       0.1018   0.0958   0.0618 | 0.0171 (0.0137)               | 0.0106 (0.0119)
  F2 jump, 20000 worlds, dt 0.01: jumps 2.55, cross_min 3.00, cross_mean 5.21
       t     right: worlds  |Phi|^2   true x | q histogram off by (sampling) | p histogram off by
           (sampling)
         15       0.4785   0.4781   0.4721 | 0.0155 (0.0161)               | 0.0118 (0.0118)
         30       0.8955   0.8983   0.9129 | 0.0107 (0.0148)               | 0.0074 (0.0114)

=== Part G: whole numbers of worlds only, double well, two periods ===
     dq      dt     worlds | rms error of P(x > 0) | purity at t = 15 and 120
     0.0250  0.0625  no rounding | 0.0011 +- 0.0000      | 1.000  1.000   (40960 sites in use)
     0.0250  0.0625  1e+05 | 0.2909 +- 0.0007      | 0.305  0.017   (33613 sites in use)
     0.0250  0.0625  3e+05 | 0.1300 +- 0.0003      | 0.699  0.164   (36978 sites in use)
     0.0250  0.0625  1e+06 | 0.0313 +- 0.0001      | 0.896  0.652   (37455 sites in use)
     0.0250  0.0625  3e+06 | 0.0104 +- 0.0001      | 0.963  0.868   (37681 sites in use)
     0.0250  0.0625  1e+07 | 0.0028 +- 0.0000      | 0.989  0.957   (38128 sites in use)
     0.0250  0.0625  1e+08 | 0.0009 +- 0.0000      | 0.999  0.996   (38458 sites in use)
     0.0125  0.0312  no rounding | 0.0003 +- 0.0000      | 1.000  1.000   (81920 sites in use)
     0.0125  0.0312  1e+05 | 0.3076 +- 0.0003      | 0.025  0.016   (55564 sites in use)
     0.0125  0.0312  3e+05 | 0.2885 +- 0.0005      | 0.321  0.016   (71585 sites in use)
     0.0125  0.0312  1e+06 | 0.1126 +- 0.0001      | 0.730  0.223   (76390 sites in use)
     0.0125  0.0312  3e+06 | 0.0306 +- 0.0001      | 0.897  0.659   (77023 sites in use)
     0.0125  0.0312  1e+07 | 0.0092 +- 0.0001      | 0.967  0.882   (77543 sites in use)
     0.0125  0.0312  1e+08 | 0.0007 +- 0.0000      | 0.997  0.987   (78228 sites in use)
     0.0250  0.1250  no rounding | 0.0043 +- 0.0000      | 1.000  1.000   (40960 sites in use)
     0.0250  0.1250  1e+05 | 0.2591 +- 0.0003      | 0.467  0.017   (33732 sites in use)
     0.0250  0.1250  3e+05 | 0.0828 +- 0.0002      | 0.783  0.340   (35529 sites in use)
     0.0250  0.1250  1e+06 | 0.0210 +- 0.0001      | 0.927  0.749   (36083 sites in use)
     0.0250  0.1250  3e+06 | 0.0075 +- 0.0000      | 0.974  0.907   (36746 sites in use)
     0.0250  0.1250  1e+07 | 0.0039 +- 0.0001      | 0.992  0.971   (37135 sites in use)
     0.0250  0.1250  1e+08 | 0.0042 +- 0.0000      | 0.999  0.997   (37646 sites in use)

=== Part H: two particles on a line, trap omega = 1, repulsion 1.5 exp(-(x1 - x2)^2/2w^2), w =
    0.6 ===
  exact, t = 6.0: purity of one particle 0.5382 (1 at the start); joint parities +0.0036 +0.2099
      +0.2843 -0.1181
  the rule    : partner still in its packet 1.0000; overlap with the exact state 1.0000; purity
      of one particle 0.5382; joint parities +0.0036
      +0.2100 +0.2843 -0.1182   [16 s, GPU, 9437184 sites]
  no exchange : partner still in its packet 0.7492; overlap with the exact state 0.6914; purity
      of one particle 0.8488; joint parities +0.0076
      +0.0197 +0.0005 -0.0599   [16 s, GPU, 9437184 sites]

=== Part I: figures ===
  the world drawn: lowest energy before 1.63, at the top of the barrier 3.17 (barrier 3), lowest
      after 1.52
```

**For §10.3**, `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_several_particles.py --parts BF`, commit `65d9998`, in the workspace, a minute (it needs gcc). Figure 6 is its Part F.

```text
=== Part B: 3000 worlds, two particles that have met (t = pi) ===
       parity                                          of the worlds' wave function | pairs
       both, about a = (0.267, 0.277) and b = (-0.264, -0.279)  +0.6832 | +0.6832
       particle 1 alone, about a                                +0.0059 | +0.0059
       particle 2 alone, about b                                +0.0010 | +0.0010
       particle 1 alone, about (0, 0)                           +0.0166 | +0.0166
       particle 1 alone, about (2, 0)                           +0.1864 | +0.1863
       chances of the joint answers about a and b, ++ +- -+ --: 0.423 0.080 0.078 0.419
```

---

## 15. Sources

Full entries are in [`../../references/bibliography.md`](../../references/bibliography.md). Statements about the papers are this note's interpretation.

- **Royer, A.** *Phys. Rev. A* **15**, 449 (1977). https://doi.org/10.1103/PhysRevA.15.449
- **Rios, P. P. de M.; Ozorio de Almeida, A. M.** "On the propagation of semiclassical Wigner functions." *J. Phys. A* **35**, 2609 (2002). https://arxiv.org/abs/math-ph/0111012. Read in full. §7.
- **Dittrich, T.; Viviescas, C.; Sandoval, L.** "Semiclassical propagator of the Wigner function." *Phys. Rev. Lett.* **96**, 070403 (2006). https://arxiv.org/abs/quant-ph/0508057. Read in full. §7.
- **Dittrich, T.; Gómez, E. A.; Pachón, L. A.** "Semiclassical propagation of Wigner functions." *J. Chem. Phys.* **132**, issue 21 (2010). https://arxiv.org/abs/0911.3871. Read in full. §7. Both papers were found after this note was written, and added on 29 December 2026.
- **Grossmann, F.** "Coupled coherent states method for tunneling dynamics: an interpretative study" (2024). https://arxiv.org/abs/2402.13847. Read in full. §9. The method is that of Shalashilin and Child, *J. Chem. Phys.* **113**, 10028 (2000): Gaussian packets on Newton's paths, with coupled amplitudes. It is the nearest relative of OW4 among numerical methods. In that method the packets are few and overlap, so the coupling is not confined to one position.
- **Torres-Vega, G.; Frederick, J. H.** *J. Chem. Phys.* **93**, 8862 (1990); **98**, 3103 (1993). Wave functions on phase space. Not read. The operators of §3 are attributed to them by **de Gosson, M. A.** (2005), https://arxiv.org/abs/math-ph/0505073, who treats the packet $`g`$ in general and shows that $`|\Phi|^2`$ has blurred densities as its marginals (extracts read).
- **Spence, C. D.** "Classical and semi-classical limits in phase space" (2023). https://arxiv.org/abs/2305.18644. Extracts read. Newton's transport with the action as phase, as a first approximation. There, second-order terms remain even for a harmonic oscillator. The backward partner of §4 is what removes them here.
- **Van Hove, L.** (1951), as presented by **Gay-Balmaz, F.; Tronci, C.** (2021), https://arxiv.org/abs/2104.13185. Extracts read. Newton's motion with a phase that runs at $`\mathcal L/\hbar`$, as a unitary motion of functions on phase space, is classical mechanics in the form of Koopman and van Hove. So OW4 can be read as *classical mechanics with clocks, plus one exchange*.
- **Bell, J. S.** "Beables for quantum field theory," *Phys. Rep.* **137**, 49 (1986), through **Dürr, D.; Goldstein, S.; Tumulka, R.; Zanghì, N.** (2004), https://arxiv.org/abs/quant-ph/0407116 (extracts read). The rates of OW9(b).
- In this repository: step 4 ([`phase_resonance_microdynamics.md`](phase_resonance_microdynamics.md), P1), step 25 ([`world_clocks.md`](world_clocks.md), WC0 and WC1), step 30 ([`interacting_lines.md`](interacting_lines.md)), step 31 ([`leaning_worlds.md`](leaning_worlds.md)), and the supplements [`signs_as_parities.md`](../supplement/signs_as_parities.md), [`chord_action.md`](../supplement/chord_action.md) and
  [`zero_gap_superposition.md`](../supplement/zero_gap_superposition.md).

A brief search found these individual elements, but not the decomposition of OW4, with its exchange confined to one position. That does not show that it is new.

---

## 16. Addendum: worlds that own their clocks

28 December 2026. This answers OW-SP1. In §3 worlds at one place share a reading, and in the runs of §8 the reading is stored with the place. Can each world have a clock of its own instead?

**In short.** With *pushes*, yes. Worlds that are at one place have always been together, so no world arrives with a foreign clock. With *jumps*, a world lands among worlds it has never been with, and has to take over their reading or fall into step with them quickly.

**The preferred version** of the model in this note is therefore pushes with own clocks. Jumps remain as the alternative. This is Bill Page's choice (28 December 2026). It is a choice within this direction, which is still a proposal (§0).

### 16.1 Each world alone

**Definition OW11 (own clocks, and company).** *Each of $`N`$ worlds has a position $`q_k`$, a momentum $`p_k`$ and a clock $`\theta_k`$ of its own, and nothing is stored anywhere else. Their* company *is the wave function that they make together,*

```math
\hat\psi(x) = \frac1N\sum_k \frac{e^{i\theta_k}}{\sqrt{n_k}}\;g^*(x - q_k)\,e^{ip_k(x - q_k)/\hbar} ,
```

*with its amplitude $`\hat\Phi`$ on phase space (OW3), and $`n_k = |\hat\Phi(q_k, p_k)|^2`$.*

Each world contributes one partner packet, with a phase given by its clock. A packet covers about one cell of area $`h`$, so the company of a world consists of its whole *neighbourhood*, not only the worlds at exactly its place. The weight $`1/\sqrt{n_k}`$ compensates for the density: where worlds are dense, each counts for less. If worlds are drawn with the density $`n/h`$ and their clocks read $`\arg\Phi`$, the mean of $`\hat\psi`$ is $`\psi`$, because $`\psi(x) = \int\Phi(q, p)\,g^*(x - q)\,e^{ip(x - q)/\hbar}\,dq\,dp/h`$.

$`\hat\psi`$ is reconstructed from the worlds at every step. It is never carried over from one step to the next, so the only memory is in the worlds.

### 16.2 Why pushes allow own clocks

**Proposition OW12 (pushes bring no strangers).** *Let the worlds move by Newton and by pushes, with any velocity field on phase space that is smooth where $`n > 0`$ and carries $`n`$ along (OW9(a) on a line).*

*(a) Two worlds that are at the same place at one time are at the same place at all times.*

*(b) Let $`F`$ be the push on a world, in addition to $`-V'`$. If its clock runs at the rate*

```math
\dot\theta = \frac{\mathcal L}\hbar - \frac1\hbar\,\mathrm{Re}\frac{R_\kappa(q, \hat s)\Phi}{\Phi} - \frac F\hbar\,\mathrm{Re}\frac{\hat s\,\Phi}{\Phi}
```

*and reads $`\arg\Phi`$ at the start, then it reads $`\arg\Phi`$ at the place of the world ever after.*

*Proof.* (a) Paths of a smooth velocity field do not cross. (b) The rate is the derivative of $`\arg\Phi`$ along the path. By OW4 the derivative along Newton's path is $`\mathrm{Im}\bigl(\tfrac i\hbar[\mathcal L - R_\kappa]\Phi/\Phi\bigr)`$, the first two terms. The push adds $`F\,\partial_p\arg\Phi`$, and $`\mathrm{Re}(\hat s\,\Phi/\Phi) = -\hbar\,\partial_p\arg\Phi`$ because $`\hat s = i\hbar\,\partial_p`$. $`\square`$

- **The shared reading assumed in OW3 need not be postulated.** If clocks at one place agree at the start, they agree for ever. No rule is needed to synchronise them.
- **What affects a clock.** The first term is P1's. The second is the cosine law of OW7. The third is new, and it has a simple meaning: $`\mathrm{Re}(\hat s\,\Phi/\Phi)`$ is the mean distance of the particle from the world, $`x - q`$. When a world is pushed and its particle is, on average, at a different position from the world, its clock advances at a rate given by force times distance.
- **It does not depend on which pushes.** (a) and (b) hold for every such flow, in any number of dimensions. OW-SP7 asks which flow is the natural one. The answer affects the paths, not the fact that each world can own its clock.
- **Zeros of $`n`$ are excluded.** There a clock reading has no meaning and the velocity may be infinite.

![Pushes keep company, jumps bring strangers](https://raw.githubusercontent.com/billpage/wpmw/output/figures/own_clocks_readings.png)

**Figure 7.** *(a) With pushes, neighbours stay neighbours and their clocks turn together. (b) A jump keeps the position and changes the company. (c) The double well of §8 with 20 000 worlds, each with its own clock.*

### 16.3 Clock errors are neither corrected nor amplified

Two pendulum clocks on the same wall tend to synchronise each other. Does the exchange synchronise the clocks of worlds?

**Proposition OW13 (no synchronisation).** *(a) Under OW12(b), with the company given, an error $`\delta`$ of one clock stays as it is. (b) If instead a clock is turned by the cosine law of OW7 with its* own *reading in it, then a small error changes at the rate $`\dot\delta = -\tfrac12(\dot n/n)\,\delta`$, where $`\dot n`$ is what its group gains, so that $`\sqrt n\,\delta`$ is constant.*

*Proof.* (a) The rate does not contain the reading of the clock. (b) Lean: `own_clock_error` (the rate, to first order in $`\delta`$) and `error_times_root`. $`\square`$

So the law of exchange neither restores nor destroys synchrony. In (b) an error shrinks when a group grows and grows when the group shrinks; this is simply averaging with newcomers or losing members, not a damping force. Any mechanism that synchronised the clocks would be an addition to quantum mechanics. With pushes none is needed.

**What an error costs.** Clocks were given random errors with standard deviation $`\sigma`$ at the start, with $`10^5`$ worlds and pushes:

| $`\sigma`$ (radian) | 0 | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 |
|---|---|---|---|---|---|---|
| overlap with the exact state, $`t = 5`$ | 0.999 | 0.999 | 0.999 | 0.996 | 0.986 | 0.719 |
| the same, $`t = 30`$ | 0.993 | 0.994 | 0.990 | 0.978 | 0.861 | 0.424 |
| clocks in step with their company, $`t = 5`$ | 1.000 | 0.883 | 0.609 | 0.329 | 0.141 | 0.049 |
| the same, $`t = 30`$ | 0.998 | 0.881 | 0.609 | 0.332 | 0.147 | 0.049 |

"In step" is $`|\langle e^{i(\theta_k - \arg\hat\Phi)}\rangle|`$. It stays near $`e^{-\sigma^2/2}`$ (0.88, 0.61, 0.32, 0.14, 0.04), which shows that the errors do not change. They also do little harm, since they average out over the company. With $`10^5`$ worlds, an error of one radian in every clock costs less than 0.01 in overlap at $`t = 30`$.

One would expect worlds with errors $`\sigma`$ to do as well as $`Ne^{-\sigma^2}`$ worlds with right clocks, because random phase errors reduce the sum of $`N`$ packets by the factor $`e^{-\sigma^2/2}`$ while leaving its statistical scatter about the same. The comparison, with three seeds each:

| $`N`$ | $`\sigma`$ | with errors, $`t = 5`$ | 15 | 30 | $`Ne^{-\sigma^2}`$ | that many, right clocks, $`t = 5`$ | 15 | 30 |
|---|---|---|---|---|---|---|---|---|
| 20000 | 1.0 | $`0.996 \pm 0.001`$ | $`0.978 \pm 0.001`$ | $`0.949 \pm 0.004`$ | 7358 | $`0.995 \pm 0.000`$ | $`0.981 \pm 0.001`$ | $`0.964 \pm 0.001`$ |
| 20000 | 1.5 | $`0.986 \pm 0.002`$ | $`0.942 \pm 0.003`$ | $`0.879 \pm 0.006`$ | 2108 | $`0.988 \pm 0.003`$ | $`0.954 \pm 0.006`$ | $`0.924 \pm 0.007`$ |
| 20000 | 2.0 | $`0.886 \pm 0.007`$ | $`0.756 \pm 0.037`$ | $`0.589 \pm 0.051`$ | 366 | $`0.952 \pm 0.009`$ | $`0.896 \pm 0.030`$ | $`0.818 \pm 0.017`$ |
| 20000 | 2.5 | $`0.555 \pm 0.089`$ | $`0.112 \pm 0.038`$ | $`0.039 \pm 0.020`$ | 39 | $`0.793 \pm 0.067`$ | $`0.367 \pm 0.087`$ | $`0.118 \pm 0.057`$ |
| 100000 | 1.0 | $`0.999 \pm 0.000`$ | $`0.995 \pm 0.001`$ | $`0.990 \pm 0.000`$ | 36788 | $`0.999 \pm 0.000`$ | $`0.995 \pm 0.001`$ | $`0.992 \pm 0.000`$ |
| 100000 | 1.5 | $`0.997 \pm 0.000`$ | $`0.984 \pm 0.002`$ | $`0.972 \pm 0.004`$ | 10540 | $`0.998 \pm 0.001`$ | $`0.991 \pm 0.002`$ | $`0.982 \pm 0.002`$ |
| 100000 | 2.0 | $`0.980 \pm 0.003`$ | $`0.916 \pm 0.011`$ | $`0.867 \pm 0.022`$ | 1832 | $`0.987 \pm 0.003`$ | $`0.956 \pm 0.011`$ | $`0.914 \pm 0.003`$ |
| 100000 | 2.5 | $`0.769 \pm 0.034`$ | $`0.698 \pm 0.026`$ | $`0.458 \pm 0.028`$ | 193 | $`0.931 \pm 0.021`$ | $`0.853 \pm 0.027`$ | $`0.673 \pm 0.080`$ |

For errors up to 1.5 radians this estimate is right at $`t = 5`$. At later times, and for larger errors, it is too optimistic: worlds with errors do worse than predicted. A likely explanation, not tested, is that a few worlds with correct clocks remain in step with the company that they make up, whereas worlds with large errors are never in step with theirs.

![Errors, and company](https://raw.githubusercontent.com/billpage/wpmw/output/figures/own_clocks_company.png)

**Figure 8.** *(a) Overlap at $`t = 15`$ when clocks start with errors, and for the smaller number of worlds with right clocks (mean of three seeds). (b) The ring of §16.5.*

### 16.4 Does it work?

The double well of §8 over two tunnelling periods, with pushes and own clocks. The start is drawn from the exact state, and after that the exact solution is only used for comparison.

| worlds | step | overlap at $`t = 30`$ | 60 | 120 | rms error of the chance on the right |
|---|---|---|---|---|---|
| $`10^3`$ | 0.02 | 0.910 | 0.910 | 0.708 | 0.117 |
| | 0.01 | 0.901 | 0.862 | 0.786 | 0.077 |
| | 0.005 | 0.872 | 0.801 | 0.770 | 0.102 |
| $`10^4`$ | 0.02 | 0.971 | 0.896 | 0.709 | 0.107 |
| | 0.01 | 0.964 | 0.923 | 0.867 | 0.026 |
| | 0.005 | 0.975 | 0.941 | 0.900 | 0.015 |
| $`10^5`$ | 0.02 | 0.993 | 0.961 | 0.798 | 0.098 |
| | 0.01 | 0.993 | 0.979 | 0.909 | 0.045 |
| | 0.005 | 0.993 | 0.987 | 0.955 | 0.027 |
| | 0.0025 | 0.993 | 0.985 | — | 0.008 |
| $`10^6`$ | 0.01 | 0.997 | 0.986 | — | 0.024 |

*One seed for each row. The two rows without a value at $`t = 120`$ stop at $`t = 60`$, so their rms errors cover one period and cannot be compared with the others.*

- **Relatively few worlds are enough.** With a time step of 0.01 or less, ten thousand worlds that share nothing achieve an rms error (0.015 to 0.03) as small as that of a million worlds sharing a reading at each of 41 000 places (0.031, §8). There are two reasons. Nothing is rounded here, since a world can move by any amount. And a company occupying a cell of area $`h`$ contains far more worlds than one place of the lattice does.
- **Accuracy requires both more worlds and smaller time steps.** Up to $`t = 30`$ the number of worlds is decisive: the loss of overlap is about 0.1, 0.03, 0.007 and 0.003 for $`10^3`$ to $`10^6`$ worlds, and hardly depends on the step. Later the step matters too. For $`10^5`$ worlds the loss at $`t = 120`$ is 0.202, 0.091 and 0.045, halving with the step. The improvement with smaller steps does not continue indefinitely: at $`t = 60`$ it is 0.039, 0.021, 0.013 and 0.015, so in these single runs nothing more is gained below a step of 0.005, and what remains is presumably due to the number of worlds.
- **The rms error is the less reliable measure.** It does not vary monotonically in the table, because it tracks a single quantity, which can be correct by chance. Five seeds with $`10^4`$ worlds and a step of 0.01 give 0.012 to 0.034 up to $`t = 60`$, while their overlap at $`t = 60`$ is 0.923 to 0.951.
- **Individual paths are not reproducible, but the statistics are.** The same program with the same seed was run on two computers with different numbers of threads. The overlaps agree to about 0.001 up to $`t = 30`$ for these runs, and then drift apart: 0.947 and 0.923 at $`t = 60`$ for the first seed. This is as large as the difference between two seeds. The likely reason is that sums are accumulated, and hence rounded, in a different order, and that the paths of individual worlds are sensitive to this.
- **Errors accumulate.** The overlap decreases with time. Since nothing restores synchrony (OW13), an error once made persists. The table suggests that the error vanishes in the limit of many worlds and small time steps, but this is not proved (OW-SP9).

### 16.5 The alternative: jumps

With jumps a world arrives in a company that it has not belonged to before. How far out of step with that company is it? In the exact amplitude of the double well, the mean of $`e^{i(\text{own clock} - \text{reading at the new place})}`$ over all jumps is

| | $`t = 5`$ | 10 | 20 | 30 |
|---|---|---|---|---|
| it keeps its reading | $`0.75 + 0.08i`$ | $`0.79 + 0.08i`$ | $`0.75 + 0.07i`$ | $`0.82 + 0.10i`$ |
| it also adds the phase of the exchange, $`\alpha_{ij} - \pi/2`$ | $`0.65 - 0.04i`$ | $`0.62 - 0.06i`$ | $`0.66 - 0.02i`$ | $`0.63 - 0.07i`$ |

So a newly arrived world is partly in step. This corrects §6, which originally said that it would be out by a quarter turn. (The flow is largest at a quarter turn between $`\theta_j + \alpha_{ij}`$ and $`\theta_i`$, not between the clocks themselves.) But a world jumps about 2.5 times per unit time, and the errors accumulate from jump to jump. With 20 000 worlds and a step of 0.01:

| what the newcomer does | overlap at $`t = 5`$ | 15 | 30 |
|---|---|---|---|
| *pushes, own clock, for comparison* | 0.998 | 0.991 | 0.989 |
| takes over the reading of the company | 0.993 | 0.974 | 0.949 |
| keeps its reading, and all clocks fall into step at once | 0.983 | 0.959 | 0.888 |
| the same at the rate $`\gamma = 100`$ | 0.990 | 0.946 | 0.883 |
| $`\gamma = 30`$ | 0.978 | 0.894 | 0.778 |
| $`\gamma = 10`$ | 0.959 | 0.810 | 0.738 |
| $`\gamma = 3`$ | 0.938 | 0.758 | 0.654 |
| $`\gamma = 1`$ | 0.928 | 0.703 | 0.489 |
| keeps its reading, $`\gamma = 0`$ | 0.931 | 0.242 | 0.017 |

Here "falling into step" means that the error $`\delta`$ relative to the company obeys $`\dot\delta = -\gamma\sin\delta`$. To do as well as immediate adoption of the reading, the rate $`\gamma`$ has to be about forty times the jump rate. So jumps are possible, at the price of an extra rule: either a world gives up its clock reading whenever it jumps, or something outside OW4 and OW7 synchronises the clocks.

**In step with which worlds?** Take a particle on a circle with $`V = 2\cos x`$, whose worlds move round the circle with integer momenta and jump by one quantum. Each keeps its reading when it jumps, and then falls into step at once, either with the worlds at exactly the same place $`(q, p)`$ or with the company of OW11.

| overlap with the exact amplitude | $`t = 0.8`$ | 1.6 | 3.1 | 6.3 |
|---|---|---|---|---|
| in step with the same place | 0.791 | 0.771 | 0.308 | 0.054 |
| in step with the company | 1.000 | 0.999 | 0.998 | 0.992 |

Agreement at each place separately is not enough. The clocks have to be consistent over the extent of a whole packet, because only such amplitudes $`\Phi`$ correspond to a wave function (OW3). This bears on OW-SP2: the partner packet, which appeared to be a convention, also determines which worlds belong to a company.

### 16.6 What this does not settle

- **A wave function is still involved.** $`\hat\psi`$ is reconstructed from the worlds, but each world depends on it to determine how to move and how to advance its clock. The first point of §12 still applies.
- **Only one particle was treated.** For $`N`$ particles a company occupies a cell in the phase space of *configurations*, and worlds sharing a cell become rare. How many are needed is OW-SP5, which now matters more. (Since done for up to four particles, see [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md).)
- **Only one potential** has been tried in this section with worlds alone, the double well, and with only one partner, $`\kappa = 4`$. The same supplement adds the benchmarks of Dittrich, Gómez and Pachón (2010).

### 16.7 Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/OppositeWorlds.lean`, commit `5babcbe`, 28 December 2026, status ok (build log `20261228-155423-build-wpmw/build.out`). `own_clock_error` and `error_times_root` depend on `propext`, `Classical.choice` and `Quot.sound` only (`20261228-155435-own-clocks-axioms`). The first says: the cosine term of OW7, as a function of the clock's own reading, has the derivative $`-\tfrac12 J/n`$. The second says: if $`\dot\delta = -\tfrac12(\dot n/n)\delta`$ then $`\sqrt n\,\delta`$ has the derivative 0. OW12 is proved in the text and not in Lean.

**Numbers.** Everything else is numerical, from `src/study_own_clocks.py`, with $`\hbar = m = 1`$. Seeds are fixed. Commands are `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_own_clocks.py --sets <letters>`.

| set | what | where and when |
|---|---|---|
| C | §16.4, convergence | Bill Page's server, job `20261228-144835-own-clocks`, commit `8a4424b`, 12 threads |
| S, N, J | §16.4, seeds; §16.3, errors; §16.5, jumps | the same job |
| A, R | §16.5, arrivals and the ring | the same server, job `20261228-160444-own-clocks-ARE`, commit `bee6ae0` |
| E | §16.3, errors against numbers | the same job as A and R |
| F | figures 7 and 8 | workspace, commit `5babcbe`, 2 threads |

A first version of this section used runs of S, N, J, A, R and E in the workspace. A and R came out the same. The others differ within the scatter of seeds, except where the state is lost anyway ($`\sigma \ge 2`$, and jumps with $`\gamma = 0`$), and no conclusion changed.

Times are left out and lines are broken. "rms P(x>0)" is the rms error of the chance of being on the right.

```text
=== C: pushes, own clocks, two tunnelling periods (the last two rows: one period) ===
    overlap and in step at t = 5, 15, 30, 60, 90, 120
  1000 worlds, step 0.02      overlap 0.979 0.957 0.910 0.910 0.775 0.708 | rms P(x>0) 0.1168
      in step 0.994 0.982 0.972 0.954 0.923 0.903
  10000 worlds, step 0.02     overlap 0.997 0.985 0.971 0.896 0.842 0.709 | rms P(x>0) 0.1069
      in step 0.999 0.997 0.993 0.987 0.980 0.972
  100000 worlds, step 0.02    overlap 0.999 0.997 0.993 0.961 0.888 0.798 | rms P(x>0) 0.0982
      in step 1.000 0.999 0.997 0.993 0.989 0.985
  1000 worlds, step 0.01      overlap 0.976 0.937 0.901 0.862 0.857 0.786 | rms P(x>0) 0.0769
      in step 0.993 0.983 0.965 0.935 0.904 0.882
  10000 worlds, step 0.01     overlap 0.997 0.988 0.964 0.923 0.903 0.867 | rms P(x>0) 0.0262
      in step 0.999 0.997 0.993 0.986 0.979 0.973
  100000 worlds, step 0.01    overlap 0.999 0.997 0.993 0.979 0.952 0.909 | rms P(x>0) 0.0451
      in step 1.000 0.999 0.998 0.995 0.991 0.988
  1000 worlds, step 0.005     overlap 0.980 0.942 0.872 0.801 0.797 0.770 | rms P(x>0) 0.1019
      in step 0.993 0.981 0.966 0.932 0.900 0.874
  10000 worlds, step 0.005    overlap 0.997 0.984 0.975 0.941 0.932 0.900 | rms P(x>0) 0.0148
      in step 0.999 0.997 0.993 0.987 0.981 0.975
  100000 worlds, step 0.005   overlap 0.999 0.998 0.993 0.987 0.971 0.955 | rms P(x>0) 0.0273
      in step 1.000 0.999 0.998 0.995 0.992 0.989
  1000000 worlds, step 0.01   overlap 1.000 0.999 0.997 0.986 | rms P(x>0) 0.0237
      in step 1.000 1.000 0.998 0.995
  100000 worlds, step 0.0025  overlap 0.999 0.998 0.993 0.985 | rms P(x>0) 0.0083
      in step 1.000 0.999 0.998 0.995

=== S: seeds, 10000 worlds, step 0.01 ===
  seed 1                      overlap 0.997 0.988 0.964 0.923 | rms P(x>0) 0.0190
      in step 0.999 0.997 0.993 0.986
  seed 2                      overlap 0.997 0.985 0.959 0.936 | rms P(x>0) 0.0335
      in step 0.999 0.997 0.994 0.987
  seed 3                      overlap 0.998 0.988 0.979 0.951 | rms P(x>0) 0.0120
      in step 0.999 0.996 0.993 0.986
  seed 4                      overlap 0.996 0.975 0.955 0.923 | rms P(x>0) 0.0180
      in step 0.999 0.997 0.993 0.986
  seed 5                      overlap 0.996 0.989 0.976 0.942 | rms P(x>0) 0.0118
      in step 0.999 0.996 0.994 0.988

=== N: clocks that start with random errors, 100000 worlds, step 0.01 ===
  rms error 0.0 radian        overlap 0.999 0.997 0.993 | rms P(x>0) 0.0105
      in step 1.000 0.999 0.998
  rms error 0.5 radian        overlap 0.999 0.997 0.994 | rms P(x>0) 0.0068
      in step 0.883 0.882 0.881
  rms error 1.0 radian        overlap 0.999 0.994 0.990 | rms P(x>0) 0.0126
      in step 0.609 0.609 0.609
  rms error 1.5 radian        overlap 0.996 0.988 0.978 | rms P(x>0) 0.0055
      in step 0.329 0.331 0.332
  rms error 2.0 radian        overlap 0.986 0.913 0.861 | rms P(x>0) 0.0142
      in step 0.141 0.144 0.147
  rms error 2.5 radian        overlap 0.719 0.746 0.424 | rms P(x>0) 0.1416
      in step 0.049 0.051 0.049

=== J: jumps, 20000 worlds, step 0.01 ===
  own, into step at rate 0    overlap 0.998 0.991 0.989 | rms P(x>0) 0.0075
      in step 0.999 0.998 0.995
  adopt, into step at rate 0  overlap 0.993 0.974 0.949 | rms P(x>0) 0.0253
      in step 1.000 1.000 0.999 | jumps 2.57
  keep, into step at rate 0   overlap 0.931 0.242 0.017 | rms P(x>0) 0.3374
      in step 0.381 0.058 0.017 | jumps 3.15
  kick, into step at rate 0   overlap 0.281 0.000 0.025 | rms P(x>0) 0.2342
      in step 0.036 0.029 0.012 | jumps 3.45
  keep, into step at rate inf overlap 0.983 0.959 0.888 | rms P(x>0) 0.0182
      in step 1.000 1.000 1.000 | jumps 2.55
  kick, into step at rate inf overlap 0.988 0.942 0.860 | rms P(x>0) 0.0350
      in step 1.000 1.000 1.000 | jumps 2.56
  keep, into step at rate 1   overlap 0.928 0.703 0.489 | rms P(x>0) 0.2416
      in step 0.850 0.894 0.897 | jumps 2.34
  keep, into step at rate 3   overlap 0.938 0.758 0.654 | rms P(x>0) 0.1383
      in step 0.936 0.965 0.967 | jumps 2.34
  keep, into step at rate 10  overlap 0.959 0.810 0.738 | rms P(x>0) 0.0672
      in step 0.978 0.983 0.987 | jumps 2.38
  keep, into step at rate 30  overlap 0.978 0.894 0.778 | rms P(x>0) 0.0421
      in step 0.991 0.992 0.994 | jumps 2.45
  keep, into step at rate 100 overlap 0.990 0.946 0.883 | rms P(x>0) 0.0325
      in step 0.998 0.998 0.999 | jumps 2.50

=== A: those who jump, in the exact amplitude of the double well ===
  t =    5: mean of exp(i error) on arrival, own reading kept +0.754 +0.084 i;
      with the phase of the exchange +0.654 -0.040 i
  t =   10: mean of exp(i error) on arrival, own reading kept +0.794 +0.080 i;
      with the phase of the exchange +0.624 -0.063 i
  t =   20: mean of exp(i error) on arrival, own reading kept +0.754 +0.073 i;
      with the phase of the exchange +0.659 -0.022 i
  t =   30: mean of exp(i error) on arrival, own reading kept +0.815 +0.101 i;
      with the phase of the exchange +0.632 -0.074 i

=== R: a ring, V = 2 cos x, jumps of one quantum; overlap with the exact amplitude at
    t = 0.8, 1.6, 3.1, 6.3 ===
  adopt, then into step at once with the place : 1.000 1.000 1.000 1.000
  keep , then into step at once with the place : 0.791 0.771 0.308 0.054
  kick , then into step at once with the place : 0.886 0.713 0.560 0.372
  adopt, then into step at once with the packet: 1.000 1.000 1.000 1.000
  keep , then into step at once with the packet: 1.000 0.999 0.998 0.992
  kick , then into step at once with the packet: 0.999 0.997 0.987 0.926

=== E: clocks with errors, against exp(-sigma^2) times as many worlds with right clocks,
    step 0.01, 3 seeds each; overlap at t = 5, 15, 30 ===
  20000 worlds, error 1.0: 0.996 +- 0.001 0.978 +- 0.001 0.949 +- 0.004
      7358 worlds, no error: 0.995 +- 0.000 0.981 +- 0.001 0.964 +- 0.001
  20000 worlds, error 1.5: 0.986 +- 0.002 0.942 +- 0.003 0.879 +- 0.006
      2108 worlds, no error: 0.988 +- 0.003 0.954 +- 0.006 0.924 +- 0.007
  20000 worlds, error 2.0: 0.886 +- 0.007 0.756 +- 0.037 0.589 +- 0.051
      366 worlds, no error: 0.952 +- 0.009 0.896 +- 0.030 0.818 +- 0.017
  20000 worlds, error 2.5: 0.555 +- 0.089 0.112 +- 0.038 0.039 +- 0.020
      39 worlds, no error: 0.793 +- 0.067 0.367 +- 0.087 0.118 +- 0.057
  100000 worlds, error 1.0: 0.999 +- 0.000 0.995 +- 0.001 0.990 +- 0.000
      36788 worlds, no error: 0.999 +- 0.000 0.995 +- 0.001 0.992 +- 0.000
  100000 worlds, error 1.5: 0.997 +- 0.000 0.984 +- 0.002 0.972 +- 0.004
      10540 worlds, no error: 0.998 +- 0.001 0.991 +- 0.002 0.982 +- 0.002
  100000 worlds, error 2.0: 0.980 +- 0.003 0.916 +- 0.011 0.867 +- 0.022
      1832 worlds, no error: 0.987 +- 0.003 0.956 +- 0.011 0.914 +- 0.003
  100000 worlds, error 2.5: 0.769 +- 0.034 0.698 +- 0.026 0.458 +- 0.028
      193 worlds, no error: 0.931 +- 0.021 0.853 +- 0.027 0.673 +- 0.080
```

---

## 17. Addendum: the density of worlds is Husimi's function

Added on 30 December 2026 at Bill Page's request, and checked the same day against Royer's own text (1985, 1989). §3 states in one line that $`n`$ is Husimi's function when $`g`$ is a Gaussian. The statement deserves more attention, because it tells us what the trajectories of this note are trajectories *of*, and because it leads back to Royer.

**In short.** $`W`$ and the density of worlds can both be obtained from one experiment of Royer's. The density of worlds is $`W`$ smoothed over one cell $`h`$. Its position marginal is a blurred version of the probability density $`\rho`$. For a pure state it already determines the clocks. And counting worlds does give the correct probabilities once a result has been amplified.

**Symbols.** $`g`$ is real and Gaussian unless stated, with $`\sigma^2 = \langle s^2\rangle = \hbar/2\sqrt{m\kappa}`$. $`G(u, v)`$ is its Wigner function, with variance $`\sigma^2`$ in $`u`$ and $`\hbar^2/4\sigma^2`$ in $`v`$. $`\rho = \lvert\psi\rvert^2 = \int W\,dP`$, and $`j`$ is Schrödinger's current. $`Q = n/h`$ is Husimi's function with $`\int Q\,dq\,dp = 1`$.

### 17.1 Smoothed over a cell

**Proposition OW15 (the density of worlds).** *Let $`\Phi`$ be made from a wave function $`\psi`$ with one packet $`g`$ (OW3). Then at every time, and for any potential:*

*(a)* $`n(q, p) = h\int W(X, P)\,G(q - X,\,p - P)\,dX\,dP`$.

*(b) The position $`q`$ of a world and the position $`x = q + s`$ of the particle have the joint density $`\lvert g(x - q)\rvert^2\,\rho(x)`$. Its marginal in $`x`$ is $`\rho`$, and its marginal in $`q`$ is the density of worlds,*

```math
\int n\,\frac{dp}h = \int\lvert g(x - q)\rvert^2\,\rho(x)\,dx .
```

*(c) If $`g`$ keeps its shape, the current of worlds is $`j`$ with the same blur, $`\int\tfrac pm\,n\,\tfrac{dp}h = \int\lvert g(x - q)\rvert^2\,j(x)\,dx`$.*

*Proof.* (a) $`n = \lvert\Phi\rvert^2`$ is the squared overlap of $`\psi`$ with the packet at $`(q, p)`$, and the squared overlap of two states is $`h`$ times the integral of the product of their Wigner functions. (b) $`\hat x`$ and $`\hat q = \hat x - \hat s`$ commute, and the amplitude in $`(q, s)`$ is $`g(s)\,\psi(q + s)`$ (OW3). Parseval's theorem turns the sum over $`p`$ into one over $`s`$. (c) In the same way $`\int p\,n\,dp/h = \hbar\int\mathrm{Im}\,(f^*\partial_s f)\,ds`$ with $`f = g(s)\,\psi(q + s)`$, and a real $`g`$ drops out of the imaginary part. By OW4 all this stays true as $`\psi`$ evolves. $`\square`$

Part (a) is Royer's equation (8) of 1985 and (59) of 1989, for a packet of any shape. Royer calls the blurred function *fuzzy* and $`W`$ *sharp*, and credits the general packet to Klauder (1963).

![One joint density, two marginals](https://raw.githubusercontent.com/billpage/wpmw/output/figures/opposite_worlds_husimi.png)

**Figure 9.** *Two packets that meet in free flight ($`\kappa = 0`$, $`t = 1`$; the packet has spread to the variance 1.25). (a) Gray: the joint density of OW15(b). Added up over $`q`$ it gives $`\rho`$, added up over $`x`$ the density of worlds. (b) 200 000 worlds on straight lines. Counting them (bars) gives the blurred $`\rho`$, without the interference stripes. Adding their amplitudes, including the clock phases (circles), gives $`\rho`$ itself.*

- **The mean velocity of the worlds at $`q`$** is a local average of Bohm's velocity $`j/\rho`$, weighted by $`\lvert g\rvert^2\rho`$.
- **Spread.** The variance of $`q`$ is that of $`x`$ plus $`\sigma^2`$. Stripes $`\cos Kx`$ in $`\rho`$ are weakened by $`e^{-K^2\sigma^2/2}`$ in the count.
- **With $`\kappa = 0`$** the packet spreads and is no longer real. (a) and (b) hold with the packet of that moment, a stretched and tilted cell of the same area. (c) then has an extra term from the spreading.
- **Mixed states.** If the worlds form separate populations, one for each wave function in the mixture and all with the same $`g`$, the numbers add and (a) to (c) hold for the total. If instead a single $`\Phi`$ that is not a product is used, as in Part B3, (a) to (c) do not hold: $`n`$ then has cross terms and is not Husimi's function of the system.
- **No choice of $`g`$ avoids the blur.** A density that is bilinear in the state and has both correct marginals must be negative for some states (Wigner 1971). $`W`$ keeps the correct marginals; $`n`$ keeps non-negativity.

### 17.2 Royer's well

Royer's experiment (§2.5 of the [supplement](../supplement/signs_as_parities.md#25-the-experiment-1985)) gives the particle an impulse $`-P`$, switches on a well with its minimum at $`X`$, and measures which energy level of the well the particle is in. Let $`q_k(Z)`$ be the probability of level $`k`$.

**Proposition OW16 (the density of worlds and $`W`$ from one experiment).** *Let the well be harmonic with the stiffness $`\kappa`$ of the partner. Then*

```math
n(Z) = q_0(Z) ,\qquad \tfrac h2\,W(Z) = \sum_k(-1)^k\,q_k(Z) ,\qquad \tfrac h2\,W(Z) \ge 2\,n(Z) - 1 .
```

*Proof.* $`g`$ is the ground state of that well, so $`q_0`$ is the squared overlap of OW15(a). The second relation is Royer's formula. For the third, level 0 is even, so $`p_+ \ge q_0`$, and $`\tfrac h2W = 2p_+ - 1`$. $`\square`$

- **The number of worlds at a place is the probability that the particle is found in the lowest level of a well placed there.** This is the quantum counterpart of Royer's classical recipe for "how often is the particle at $`(X, P)`$?". He identifies the result for a harmonic well as Husimi's distribution, and goes on to the parity because it gives the sharp function. Presenting both results side by side is due to him (1985, last page). What step 32 adds is a role for both: worlds are *distributed* according to Husimi's function, and *pairs* of worlds give $`W`$ (OW6).
- **From a probability to a population.** Royer remarks that a classical density describes a *population*, whereas the blurred function is only a transition probability (1989, p. 26). In step 32 the blurred function *is* the density of a population, namely of worlds. Royer's classical physicist believes that there are sharp positions and momenta behind the blur, removes the blur, and obtains negative numbers. Here the worlds have sharp places, and it is their density itself that is the blurred function, so nothing has to be removed and nothing is negative.
- **Where the density of worlds is high, $`W`$ is positive.** $`W`$ can be negative only where $`n < \tfrac12`$. So negative values occur only in regions of relatively low density, as in the gap of figure 2.

### 17.3 The density determines the clocks

**Proposition OW17 (clocks from numbers).** *For a pure state and a real Gaussian $`g`$, wherever $`n > 0`$,*

```math
\frac{\partial\theta}{\partial p} = -\frac{\sigma^2}\hbar\,\frac{\partial\ln n}{\partial q} ,\qquad
\frac{\partial\theta}{\partial q} = \frac p\hbar + \frac\hbar{4\sigma^2}\,\frac{\partial\ln n}{\partial p} .
```

*Proof.* We have $`\Phi(q, p) = \int g(x - q)\,\psi(x)\,e^{-ip(x - q)/\hbar}\,dx`$. Differentiating under the integral, $`\partial_q`$ brings down $`(x - q)/2\sigma^2 + ip/\hbar`$ and $`\partial_p`$ brings down $`-i(x - q)/\hbar`$. Hence $`\bigl(\partial_q - \tfrac{ip}\hbar - \tfrac{i\hbar}{2\sigma^2}\partial_p\bigr)\Phi = 0`$. Divide by $`\Phi`$, and take the real and the imaginary part of $`\ln\Phi = \tfrac12\ln n + i\theta`$. $`\square`$

These are the Cauchy–Riemann equations: $`\Phi`$ is a Gaussian times an analytic function (Bargmann). García de Polavieja (1996) uses them as his (7) and (8). In signal processing they are known as the phase–magnitude relations of a spectrogram with a Gaussian window.

- **The clocks are not independent of the density of worlds.** For a pure state the density determines every clock, up to a constant common to all.
- **That does not make clocks superfluous.** For two pulses at $`\pm d`$ the stripes of $`W`$ between them are suppressed by the factor $`e^{-d^2/2\sigma^2}`$ in $`n`$. With $`d = 3`$ and $`\sigma = \tfrac12`$ that is about $`10^{-8}`$. No finite list of world positions would reveal so small an effect, whereas the clocks show it. Moreover, the rule is linear in $`\Phi`$ but not in $`n`$.
- **What the numbers contain.** Royer notes that for a Gaussian packet the blurred function determines the state, pure or mixed (1989, (60)), by a deconvolution that he calls delicate. So with a single packet $`g`$ the clocks contain no *measurable* information that the numbers lack, but they contain it in a usable form. For a mixture made of several populations OW17 applies to each of them, and not to the total.

### 17.4 When counting is right

§12 says that the density of worlds is not the probability density of the particle. That remains true of the particle itself, but not of a recorded measurement result.

**Proposition OW18 (counting pointers).** *Let a second particle, the pointer, be displaced by $`Gx`$, that is, by a gain $`G`$ times the position $`x`$ of the first. Let its own spread before the displacement be $`\varsigma`$, and let $`\sigma'`$ be the width of its partner packet. Then the positions of its world-particles, divided by $`G`$, have the density $`\rho`$ blurred with the variance $`(\varsigma^2 + \sigma'^2)/G^2`$.*

*Proof.* The pointer's position is $`Y = Gx + y`$ with $`y`$ independent of $`x`$. OW15(b), for the coordinate of the pointer, adds an independent term of variance $`\sigma'^2`$. Divide by $`G`$. $`\square`$

So the *fraction of worlds* in which the pointer shows a given result tends to Born's probability as the gain grows. A blur of one cell is negligible on the scale of a dial. The argument is known: Drummond and Reid (2020) use it for amplifiers and Friederich (2021) for the pointer of an apparatus, where the density is that of one real configuration and not of many worlds ([`husimi_literature.md`](../supplement/husimi_literature.md), §6). This is only one step towards OW-SP8 and OW-SP6: it takes the motion of the pointer as given, and says nothing about what one observer finds in one run.

### 17.5 What was known

| | what is there | what is not |
|---|---|---|
| Husimi 1940; Klauder 1963 | the blurred density, for a Gaussian and for any packet | parity |
| Bopp 1956 | the function as a probability density in phase space, and its equation | parity; single paths |
| Royer 1985, 1989 | OW15(a), and the two equations of OW16: the lowest level gives Husimi's function, all levels with alternating signs give $`W`$ | trajectories, worlds, the bound |
| Banaszek & Wódkiewicz 1996 | builds on Royer; one weighted sum of counts for a whole family of functions, with $`W`$ at one value of a parameter; at another only the zero count is left, which is $`Q`$ (that last step is ours) | the same |
| García de Polavieja 1996 | OW17; Husimi's function as the density of one particle guided by a wave on phase space, with the motion of OW9(a) | many worlds, clocks of their own, parity |
| Koczor et al. 2023 | such functions as means of other displaced operators in place of the half turn | the same |
| López, Martens & Donoso 2006 | interacting trajectories for Husimi's function, because it is positive | clocks; pairs that give $`W`$ |
| Drummond & Reid 2020; Friederich 2021 | Husimi's function as the probability of what is real, with random paths that also depend on the future; the argument of OW18 | clocks; Newton's motion with an exchange |
| DeWitt & Feintzeig 2025 | the same without the future: many particles guided by the slope of the logarithm of their own smoothed density, with noise | clocks; parity |
| Auger, Chassande-Mottin & Flandrin 2012 | OW17, for signals | physics |

So OW15 to OW18 are either known or follow from known results in a line. A fuller review is in [`husimi_literature.md`](../supplement/husimi_literature.md). In a brief search we did not find the combination used here: worlds distributed by Husimi's function, each with a clock, whose opposite pairs give Royer's parity. That does not show that it is new. Of the papers in the table, Royer's were read in full. Husimi's and Klauder's are cited through Royer. The others were seen as abstracts, extracts or summaries only.

### 17.6 Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/DensityOfWorlds.lean`, commit `d74fc99`, 30 December 2026, status ok (build log `20261230-193629-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20261230-193643-density-of-worlds-axioms`).

| result | theorem | what it says |
|---|---|---|
| OW15(c) | `current_real_packet` | for real $`g`$, the imaginary part of $`f^*\partial_s f`$ with $`f = g\,\psi`$ is $`g^2`$ times that of $`\psi^*\partial\psi`$, at each $`s`$ |
| OW16 | `parity_ge` | for finitely many levels with chances $`q_k \ge 0`$: $`\sum(-1)^kq_k \ge 2q_0 - \sum q_k`$ |
| OW17 | `window_q`, `window_p`, `window_analytic` | the derivatives of the window $`e^{-(x - q)^2/4\sigma^2 - ip(x - q)/\hbar}`$, and the linear equation they obey |
| OW17 | `clock_from_number` | the real and the imaginary part of that equation for $`\ln\Phi`$ are the two relations |

Not formalised: the integrals over $`x`$ and $`s`$, the product rule for Wigner functions in OW15(a), Royer's sum over infinitely many levels, and OW18. For those there are the proofs in the text and the numbers below.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_density_of_worlds.py`, commit `d74fc99`, 30 December 2026, in the workspace, a few minutes. Part A is exact, for one state with complex coefficients and any $`\sigma`$. Everything else is numerical, with $`\hbar = m = 1`$ and fixed seeds. Long lines are broken.

- *Part B* tests OW15 and OW17 on the exact amplitude. The mixture in its last line is written as one $`\Phi`$ that is not a product, and there OW15 fails, as it says it does.
- *Part D* uses the minimal program of [`pairs_of_worlds.md`](../supplement/pairs_of_worlds.md). Differences between densities are $`\int\lvert a - b\rvert\,dx`$. Six of the 20 000 worlds reached the edge of its lookup grid and were dropped.
- *Part E* draws random numbers from the densities of OW18. It does not simulate a measurement.

```text
=== Part A: the clock from the numbers (SymPy) ===
  (d_q - i p/hbar - (i hbar/2 sigma^2) d_p) ln Phi = 0
=== Part B: the exact amplitude, double well, kappa = 4: largest errors ===
  t =  0.0: n - h W*G 5e-15 | density - blurred rho 6e-16 (- rho 0.23)
      | current - blurred j 7e-17 | clock from n 7e-13
  t =  2.0: n - h W*G 1e-06 | density - blurred rho 4e-10 (- rho 0.17)
      | current - blurred j 5e-10 | clock from n 2e-05
  t =  6.0: n - h W*G 1e-06 | density - blurred rho 2e-10 (- rho 0.12)
      | current - blurred j 7e-10 | clock from n 2e-05
  t = 10.0: n - h W*G 9e-07 | density - blurred rho 2e-10 (- rho 0.15)
      | current - blurred j 6e-10 | clock from n 2e-05
  a mixture 0.7/0.3 as one amplitude, two partner states: n differs from Husimi's
      function by up to 0.48
=== Part C: Royer's well of stiffness kappa = 4, double well at t = 10 ===
  (+0.00, +0.0): n 0.1194, lowest level 0.1194
      | signs of 100 levels +0.0111, (h/2) W +0.0111 | 2n - 1 = -0.7611
  (+0.00, +0.4): n 0.1623, lowest level 0.1623
      | signs of 100 levels +0.7956, (h/2) W +0.7956 | 2n - 1 = -0.6753
  (+0.00, -0.4): n 0.0631, lowest level 0.0631
      | signs of 100 levels -0.6581, (h/2) W -0.6581 | 2n - 1 = -0.8739
  (-1.35, +0.0): n 0.7076, lowest level 0.7076
      | signs of 100 levels +0.6754, (h/2) W +0.6754 | 2n - 1 = +0.4151
  (+1.35, +0.4): n 0.2370, lowest level 0.2370
      | signs of 100 levels +0.2683, (h/2) W +0.2683 | 2n - 1 = -0.5259
  t = 1, 2, ... 21, all places: smallest (h/2) W - (2n - 1) +0.0043; largest n where
      W < 0: 0.404
=== Part D: 20000 worlds with their own clocks, double well; bins of 0.25 ===
  t =  2.0: count - blurred rho 0.021 (sampling 0.025), count - rho 0.250, with
      clocks - rho 0.022 | var q - var x +0.227 (0.250)
  t =  6.0: count - blurred rho 0.025 (sampling 0.027), count - rho 0.208, with
      clocks - rho 0.027 | var q - var x +0.252 (0.250)
  t = 10.0: count - blurred rho 0.035 (sampling 0.028), count - rho 0.284, with
      clocks - rho 0.063 | var q - var x +0.266 (0.250)
  worlds dropped at the edge of the lookup grid: 6
=== Part E: stripes cos(6x) in rho, by counting worlds ===
  strength in rho 0.999; in the count of worlds by their own place 0.010 (law 0.011)
  by the place of a pointer moved by   1 x: 0.003 (law 0.000)
  by the place of a pointer moved by   3 x: 0.370 (law 0.368)
  by the place of a pointer moved by  10 x: 0.914 (law 0.914)
  by the place of a pointer moved by  30 x: 0.989 (law 0.990)
  by the place of a pointer moved by 100 x: 0.998 (law 0.999)
=== Part F: two packets that meet in free flight, kappa = 0 ===
  largest error (peak 0.71): count - blurred rho 0.0063, with clocks - rho 0.0042;
      stripes: rho 1.0000, with clocks 0.9999, count 0.0048 (sampling about 0.004)
```
