# Husimi worlds: free motion and oscillators

> A draft that continues step 32 and takes the ensemble of worlds as its subject.
> The density of worlds is Husimi's function, or a function of the same class, and
> the clock of a world is a primitive variable. **Definition HW1** states the
> postulates: a world is a point in the phase space of all particles and carries
> one clock; all worlds are real and have the same weight; they move according to
> Newton's equations and an inter-world force acting between worlds in the same
> configuration; and the probability of a recorded result is its relative
> frequency in the ensemble. This draft treats only motions without a quantum
> residual. **Proposition HW2** (Lean): density and clocks must be consistent with
> each other, a condition that defines a Husimi ensemble and is preserved by every
> potential. **Proposition HW3** (Lean in part) gives the inter-world force and
> the rate of the clock for a potential that is at most quadratic. **Proposition
> HW4**: for a pure state the force has the form of a pressure force in a gas, and
> in free flight the effective pressure is negative, `P = -(1/2) hbar Omega n`, so
> that worlds are driven towards higher density. **Proposition HW5** (Lean): in
> the ground state of an oscillator of frequency `omega`, worlds orbit with the
> frequency `sqrt(omega Omega)`, where `Omega` is the frequency of the partner.
> **Proposition HW6**: after a long flight the relative frequencies of worlds in a
> Husimi ensemble are Born's probabilities for the momentum, including
> interference; for non-interacting worlds they never are. **Proposition HW7**
> (Lean in part): although the distribution converges, the result of a single
> world does not; it oscillates within its fringe, according to Newton's law in
> the logarithm of the time. **Proposition HW8**: two entangled particles with no
> force between them have nonlocal trajectories, while their marginals obey
> no-signalling. The whole description is equivalent to Schrödinger's equation and
> does not derive it. In a run with 20 000 worlds the relative rms error against
> `|psi|^2` is 0.029 for a Husimi ensemble (sampling noise 0.032) and 0.615
> without interaction. Open: what fixes the stiffness of the partner (HW-SP1) and
> a Bell test by relative frequencies (HW-SP4). The residual (HW-SP3) is taken up
> in step 34.

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/husimi_worlds.pdf)

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [The postulates](#1-the-postulates)
2. [The Husimi ensemble](#2-the-husimi-ensemble)
3. [The inter-world force and the clock](#3-the-inter-world-force-and-the-clock)
4. [A gas with negative pressure](#4-a-gas-with-negative-pressure)
5. [Oscillators](#5-oscillators)
6. [Time of flight and Born's probabilities](#6-time-of-flight-and-borns-probabilities)
7. [Does the result of a single world converge?](#7-does-the-result-of-a-single-world-converge)
8. [Two particles without a force](#8-two-particles-without-a-force)
9. [What free motion says about the stiffness](#9-what-free-motion-says-about-the-stiffness)
10. [Relative frequencies, and records](#10-relative-frequencies-and-records)
11. [Open items](#11-open-items)
12. [Verification](#12-verification)
13. [Sources](#13-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** This note continues step 32 ([`opposite_worlds.md`](opposite_worlds.md)). It starts from the result of §17 there: the density of worlds is Husimi's function. Step 32 was mainly concerned with parity. The subject here is the ensemble of worlds itself.

**Asks.** Bill Page, 31 December 2026: can the model be regarded as a theory of *Husimi worlds with many particles* (working name HWMP), in which Wigner's function and parity belong to the quantum residual? And can the Born rule and entanglement be explained in that setting?

**Standing.** A draft by Claude. It covers the postulates and those motions that have no quantum residual: free flight, oscillators, and particles with no force between them. The residual, entanglement produced by forces, and Bell's inequality are left for later parts.

**Decided** by Bill Page, 31 December 2026:

- The clock of a world is a primitive variable. It is not computed from the density of worlds, although for a pure state it could be (OW17).
- "Husimi worlds" names a general class, for any partner packet that keeps its shape. Where a statement holds only for Husimi's function in the strict sense, that is, for a Gaussian packet, the note says so.
- What determines the value of $`\kappa`$ remains an open question. The hope is to fix it later, by analysis or by a physical assumption (HW-SP1).

**Inherits.** The rule OW4, own clocks and pushes (OW11, OW12), the words world, world-particle and particle (step 32, §10.1), and OW15, OW17, OW18. From the supplement [`husimi_literature.md`](../supplement/husimi_literature.md): HL1 to HL3 and the history.

**Settles.** Definition HW1, Propositions HW2 to HW8.

**Corrects nothing.** It answers OW-SP2 in part (§9).

**Leaves open.** HW-SP1 to HW-SP5 (§11).

**Companions.** `src/demo_husimi_worlds.py`, `lean/Wpmw/HusimiWorlds.lean`.

**Words.** In this note an *ensemble* is the whole population of worlds. It differs from Gibbs's ensemble, whose members are imagined copies that do not act on each other. Here every member is a world, all are real, and they interact. The *inter-world force* is what steps 30 and 32 call the push. *Trajectory* means the path of one world in the phase space of all its world-particles.

**Symbols.** As in step 32: $`(q, p)`$ is the phase-space point of a world, $`n`$ the density of worlds per cell $`h`$, normalised to one world in all, $`\theta`$ the phase that the clock shows, $`\Phi = \sqrt n\,e^{i\theta}`$, $`g`$ the partner packet, a real Gaussian with $`\sigma^2 = \langle s^2\rangle`$, $`\kappa`$ the stiffness of the partner. New here:

| symbol | meaning |
|---|---|
| $`\Omega = \sqrt{\kappa/m}`$ | frequency of the partner, so $`\sigma^2 = \hbar/2m\Omega`$ |
| $`\varsigma = \hbar/2\sigma`$ | standard deviation of the momentum in the partner packet |
| $`c = V'' - \kappa`$ | curvature beyond the partner's; a matrix for several coordinates |
| $`\tilde\psi`$ | wave function in momentum, $`\int\lvert\tilde\psi\rvert^2dp = 1`$ |

**The same things elsewhere.**

| | here | Bohm | Wigner's function | step 31 |
|---|---|---|---|---|
| what is real | worlds with a phase-space point $`(q, p)`$ and a clock | one configuration and a wave | (a signed density) | worlds that lean, everywhere |
| density at a time | Husimi's function | $`\lvert\psi\rvert^2`$ | $`W`$, as an excess | full phase space |
| free particle | Newton and an inter-world force | guided by the wave | Newton | Newton |
| ground state | worlds orbit at $`\sqrt{\omega\Omega}`$ (HW5) | at rest | orbits at $`\omega`$ | orbits at $`\omega`$ |
| parity | pairs of worlds (OW6) | — | value of $`W`$ | held by one world |

---

## 1. The postulates

**Definition HW1 (Husimi worlds).** *For $`N`$ particles in $`d`$ dimensions:*

*(a)* **Worlds.** *A world has a position and a momentum for each of its $`N`$ world-particles, together $`(q, p)`$ with $`2dN`$ components, and one clock $`\theta`$ of its own. All worlds are real, and all have the same weight.*

*(b)* **The ensemble.** *There are very many worlds. $`n(q, p)`$ is their density per cell $`h^{dN}`$. Density and clocks make the amplitude $`\Phi = \sqrt n\,e^{i\theta}`$. At the start it is a* Husimi ensemble: *there is one wave function $`\psi`$ with $`\Phi(q, p) = \int g(s)\,\psi(q + s)\,e^{-ip\cdot s/\hbar}\,ds`$, for one partner packet $`g`$ that keeps its shape.*

*(c)* **Motion.** *World-particles move by Newton's equations in the potential $`V`$, which contains the forces between the particles of one world. Clocks run at the rate $`\mathcal L/\hbar`$. In addition, worlds in the same configuration interact through $`R_\kappa`$ (OW4). This gives an inter-world force and a contribution to the rate of the clock (OW12). For finitely many worlds "the same configuration" means a neighbourhood (§2).*

*(d)* **Probabilities.** *The probability of a recorded result is its relative frequency in the ensemble, that is, the fraction of worlds in which it is recorded. The expected value of parity, and with it $`W`$, is obtained from pairs of opposite worlds and their clocks (OW6).*

These are the assumptions of step 32, gathered in one place, with the clock taken as a primitive variable. By OW4 they are equivalent to Schrödinger's equation; they do not provide a derivation of it.

**Why is the clock a primitive variable?** For a pure state and a Gaussian packet the density determines the clocks, up to one common phase (OW17). A closed theory of the density $`n`$ alone is therefore possible in principle. There are three reasons for keeping the clocks.

- **The law of motion is linear in $`\Phi`$.** Written in $`n`$ alone it is not linear, except where the quantum residual vanishes (HL2).
- **The clocks retain information that a finite sample of $`n`$ cannot show.** Between two separate pulses the interference fringes of $`W`$ are present in $`n`$ with the weight $`e^{-d^2/2\sigma^2}`$, which can be $`10^{-8}`$ (step 32, §17.3). In any ensemble of realistic size the fringes in the density are lost in the sampling noise, but the clocks still carry them.
- **Parity requires a phase for each world,** so that the two worlds of a pair can be compared.

The price is that density and clocks must satisfy a consistency condition, which a theory of $`n`$ alone would not need. The condition is that the ensemble be a Husimi ensemble. The next section shows that it has to be imposed only once.

---

## 2. The Husimi ensemble

**The condition for any packet.** In the coordinate $`s`$ the partner is a harmonic oscillator with the energy $`H_P = \hat\pi^2/2m + \tfrac12\kappa s^2`$, where $`\hat\pi`$ is the momentum conjugate to $`s`$. A packet that keeps its shape is an eigenfunction $`g`$ of $`H_P`$, with the eigenvalue $`E_g`$. For one coordinate the eigenvalues are not degenerate. Hence $`\Phi`$ is built from a single $`\psi`$ and this $`g`$ if and only if $`H_P\Phi = E_g\Phi`$.

**The condition for a Gaussian.** A Gaussian is the ground state, and for it there is a first-order condition. With

```math
D = \partial_q - \frac{ip}\hbar - \frac{i\hbar}{2\sigma^2}\,\partial_p
```

the condition is $`D\Phi = 0`$. The reason is that $`D`$ acts on the partner alone, and in the coordinate $`s`$ the equation becomes $`(\partial_s + s/2\sigma^2)\,g = 0`$, whose only solution is the Gaussian. This is the *analyticity condition* of Bargmann (1961): it says that

```math
\Phi(q, p) = e^{-q^2/4\sigma^2 + ipq/\hbar}\,f(\zeta) ,\qquad \zeta = \frac q{2\sigma^2} - \frac{ip}\hbar ,
```

with $`f`$ analytic in the whole plane. OW17 is the same condition, written for $`n`$ and $`\theta`$.

**Proposition HW2 (a Husimi ensemble stays one).** *For every potential:*

*(a) If $`H_P\Phi = E_g\Phi`$ holds at one time, it holds at all times.*

*(b) With $`\partial_t\Phi = \mathsf L\Phi`$ for the rule OW4, $`\partial_t(D\Phi) = \mathsf L\,(D\Phi) - i\Omega\,(D\Phi)`$. So $`D\Phi = 0`$ is preserved, and for any ensemble $`\int\lvert D\Phi\rvert^2dq\,dp`$ is constant.*

*Proof.* The generator is $`-\tfrac i\hbar(H_S - H_P)`$, with the energy $`H_S`$ of the system, whatever its potential. $`H_S`$ commutes with every operator of the partner. (a) So the generator commutes with $`H_P`$ (Lean: `packet_kept`). (b) $`D`$ is, up to a factor, the annihilation operator of the partner, so $`[H_P, D] = -\hbar\Omega\,D`$ (Lean: `partner_lowering`, `husimi_kept`; SymPy for a potential of degree 5). $`\mathsf L`$ is antihermitian, so it keeps the integral. $`\square`$

- **It is an initial condition, comparable to the preparation of a state.** It does not have to be enforced later.
- **It is neutrally stable.** A deviation from it, measured by $`\int\lvert D\Phi\rvert^2`$, neither grows nor decays. Errors in individual clocks behave in the same way (OW13).
- **Other ensembles also have a meaning.** In that case $`\Phi`$ describes the system together with a partner that is not in the chosen state and may be entangled with the system. The system still obeys quantum mechanics, in general as a mixture, but the density of worlds is not Husimi's function (OW15).

**Is the choice of $`\kappa`$ a choice of representation?** For the state, yes. $`\kappa`$ sets the width of the Gaussian that turns $`W`$ into Husimi's function $`Q`$. The smoothing can be undone, so $`Q`$ and $`W`$ carry the same information, and in the limit of very many worlds no prediction depends on $`\kappa`$. For the worlds, no. The density of worlds and their trajectories depend on $`\kappa`$. If worlds are only a representation, $`\kappa`$ is a convention and nothing needs to fix it. If worlds are real, as HW1(a) postulates, different values of $`\kappa`$ describe different things that exist, with the same predictions, and what fixes $`\kappa`$ is an open question (HW-SP1).

From here on the packet is Gaussian unless stated otherwise.

### Partner, configuration and company

- The **partner** is the second, fictitious system of step 32, with the coordinate $`s`$. It is held in a harmonic well of stiffness $`\kappa`$, and the partner packet $`g`$ is the ground state of that well, of variance $`\sigma^2 = \hbar/2\sqrt{m\kappa}`$.
- The **configuration** of a world is the set of positions $`q`$ of its world-particles. In the law of motion (§3), what acts on a world is $`\Phi`$ at its configuration, across neighbouring momenta. This law describes the limit of very many worlds.
- The **company** of a world (Definition OW11) is how a finite population supplies $`\Phi`$. No two worlds are at exactly the same configuration, so each world contributes one partner packet, turned by its clock:

```math
\hat\psi(x) = \frac1N\sum_k\frac{e^{i\theta_k}}{\sqrt{n_k}}\;g^*(x - q_k)\,e^{ip_k(x - q_k)/\hbar} ,\qquad n_k = \lvert\hat\Phi(q_k, p_k)\rvert^2 ,
```

where $`N`$ is here the number of worlds and $`\hat\Phi`$ is made from $`\hat\psi`$ and $`g`$. For one particle on a line, the size of the contribution of world $`k`$ to $`\hat\Phi(q, p)`$ is proportional to

```math
\exp\Bigl[-\frac{(q - q_k)^2}{8\sigma^2} - \frac{\sigma^2(p - p_k)^2}{2\hbar^2}\Bigr] .
```

So every world contributes, but appreciably only those within about $`\sigma`$ in position and $`\hbar/\sigma`$ in momentum. "Worlds in the same configuration" (HW1(c)) means, for a finite population, worlds in this neighbourhood.

**Where $`\kappa`$ enters.** Through the packet it does three things: it sets the blur that turns $`W`$ into $`Q`$; it sets how much of the motion is Newton's and how much is due to other worlds (through $`R_\kappa`$); and it sets the *shape* of a world's neighbourhood. A larger $`\kappa`$ makes the neighbourhood narrower in position and longer in momentum. Its area stays about one cell $`h`$.

**Does a finite population single out a value of $`\kappa`$?** In the limit of many worlds no prediction depends on $`\kappa`$, but the accuracy of a finite population can.

- *At the start*, with every clock right and the exact weights, the mean of $`\hat\psi`$ is $`\psi`$ for every packet (step 32, after Definition OW11). Unlike the estimate of a density with a kernel, there is then no systematic error to trade against sampling noise, so the error should fall roughly as $`1/N`$ and the best $`\kappa`$ should depend on the state rather than on $`N`$. This is an argument, not a proof: worlds in the tails of the density carry large weights $`1/\sqrt{n_k}`$, which the program limits. In the runs (part A of §12) the packet matched to a Gaussian state is best or nearly so, and the others do worse by at most about a factor of 2.
- *After a run*, the picture is less clear. In the double well at $`t = 5`$ (numerical, part B):

| $`1 - \text{overlap}`$ | $`\kappa = 0.25`$ | $`\kappa = 1`$ | $`\kappa = 4`$ | $`\kappa = 16`$ |
|---|---|---|---|---|
| 1000 worlds | 0.0123 | 0.0178 | 0.0152 | 0.0336 |
| 4000 worlds | 0.0065 | 0.0074 | 0.0050 | 0.0113 |
| 16000 worlds | 0.0058 | 0.0030 | 0.0014 | 0.0024 |

The smallest error is at $`\kappa = 0.25`$ for 1000 worlds and at $`\kappa = 4`$ for 4000 and 16000. For 1000 worlds the difference is within the scatter of three seeds, so this does not show that the best value moves with $`N`$. It could: an error that does not fall as $`N`$ grows, and that depends on $`\kappa`$, would move it. The run at $`\kappa = 0.25`$ seems to have such a floor, whose cause (the model, the time step or the grids) has not been identified.

An optimal $`\kappa`$ for a given population is therefore a possibility, not an established result (HW-SP1). It would be a statement about how well a finite population does, which could matter for ontology only if the number of worlds is finite in nature.

---

## 3. The inter-world force and the clock

Suppose first that $`V`$ is at most quadratic. Then $`R_\kappa = \tfrac12\sum c_{ij}s_is_j`$ with the matrix $`c = V'' - \kappa`$.

**Proposition HW3 (the law without a quantum residual).** *A world at $`(q, p)`$ moves by*

```math
\dot q_i = \frac{p_i}{m_i} ,\qquad
\dot p_i = -\frac{\partial V}{\partial q_i} + \hbar\sum_jc_{ij}\,\frac{\partial\theta}{\partial p_j} ,
```

```math
\dot\theta = \frac{\mathcal L}\hbar + \frac\hbar2\sum_{ij}c_{ij}\Bigl[\frac{\partial\theta}{\partial p_i}\frac{\partial\theta}{\partial p_j}
 + \frac1{\sqrt n}\frac{\partial^2\sqrt n}{\partial p_i\,\partial p_j}\Bigr] ,
```

*With this motion the density remains $`\lvert\Phi\rvert^2`$ and every clock continues to show $`\arg\Phi`$. This holds for any packet.*

*Proof.* The second term of $`\dot p_i`$ is the inter-world force. It is the result HL1 extended to several coordinates: the term $`-\tfrac i{2\hbar}\sum c_{ij}\hat s_i\hat s_j\Phi`$ changes $`n`$ by minus the divergence in $`p`$ of the current $`n`$ times the force. The rate of the clock follows from OW12(b). The real part of $`R_\kappa\Phi/\Phi`$ gives $`\tfrac\hbar2c\,(\sqrt n''/\sqrt n - \theta'^2)`$, and the inter-world force times the momentum gradient of the phase gives $`\hbar c\,\theta'^2`$ (Lean: `clock_along_path`; SymPy for two coordinates). $`\square`$

The derivatives compare worlds in one configuration at neighbouring momenta. The interaction is therefore local in phase space: all that affects a world is the gradient of the phase and the curvature of the density in its neighbourhood. For a general potential these come from the terms of $`R_\kappa`$ of second order in $`s`$. The remaining terms of $`R_\kappa`$ contribute further effects, which this note leaves out. They are the subject of step 34 ([`quantum_residual.md`](quantum_residual.md)). (*Corrected on 1 January 2027:* an earlier version called their odd part the quantum residual. The residual belongs to pairs of worlds, and all parts of the rule contribute to it: step 34, QR4 and QR5.)

**Clock, action and Hamilton's principal function.** By postulate, in the absence of an inter-world force a clock advances by the action of its trajectory divided by $`\hbar`$. This does not make $`\hbar\theta`$ Hamilton's principal function $`S`$, which is a field on configuration space with $`\partial S/\partial q = p`$. The difference between the two is measured by the 1-form

```math
\beta = \hbar\,d\theta - p\cdot dq ,
```

which vanishes where $`\hbar\theta`$ is such a function. Because $`d\beta = \sum dq_i\wedge dp_i`$ is not zero, $`\beta`$ cannot vanish on an open region of phase space. It can vanish only on a surface $`p = \partial S/\partial q`$, which has one momentum at each position, whereas worlds fill phase space. Newton's motion, with clocks at the rate $`\mathcal L/\hbar`$, carries $`\beta`$ along unchanged, for any potential and any number of coordinates. For along the flow $`d\theta`$ changes at the rate $`d\mathcal L/\hbar`$, and by Cartan's formula $`p\cdot dq`$ changes at the rate $`d(p\cdot\dot q) - dH = d\mathcal L`$ (SymPy for one coordinate and any $`V`$, Part A). For a pure state and a Gaussian packet OW17 gives $`\beta = \frac{\hbar^2}{4\sigma^2}\frac{\partial\ln n}{\partial p}\,dq - \sigma^2\frac{\partial\ln n}{\partial q}\,dp`$. When there is an inter-world force, the clock advances by more than the action (HW3). The [glossary](../GLOSSARY.md#hamiltons-functions) distinguishes these terms.

**None of this is quantum in Wigner's sense.** For a quadratic potential $`W`$ evolves by Newton's equations alone. The role of the inter-world force in this section is to keep the shape of the partner packet (`husimi_literature.md`, §3).

For a single particle this is the force that García de Polavieja (1996) obtained for a particle guided by a wave.

---

## 4. A gas with negative pressure

For a pure state and a Gaussian packet the gradient of the phase is determined by the density, and this gives a second interpretation of the force.

**Proposition HW4 (effective pressure).** *For a Husimi ensemble of a pure state, with a Gaussian packet, one particle on a line and $`V`$ at most quadratic,*

```math
\dot p = -V'(q) - \frac1n\,\frac{\partial P}{\partial q} ,\qquad P = (V'' - \kappa)\,\sigma^2\,n ,
```

*with the derivative taken at fixed momentum. In free flight $`P = -\tfrac12\hbar\Omega\,n`$, and the mean kinetic energy of the worlds is constant and exceeds that of the particle by $`\tfrac14\hbar\Omega`$.*

*Proof.* Put OW17, $`\partial_p\theta = -(\sigma^2/\hbar)\,\partial_q\ln n`$, into HW3. With $`V'' = 0`$, $`-\kappa\sigma^2 = -\tfrac12\hbar\Omega`$ (Lean: `pressure_free`). By OW15 the momenta of the worlds have the variance of the particle's plus $`\varsigma^2 = \tfrac12m\hbar\Omega`$. $`\square`$

This is the equation of state of an ideal gas at constant temperature, $`P = n\,k_BT`$, with the energy $`(V'' - \kappa)\sigma^2`$ in place of $`k_BT`$. An ordinary gas has positive pressure, which drives molecules towards regions of lower density. **In free flight the effective pressure is negative and drives worlds towards *higher* density.** The pressure per world equals minus the zero-point energy of the partner.

A negative pressure is what is needed to maintain a Husimi ensemble. Under Newton's motion alone the packet $`g`$ would spread. The negative pressure counteracts the spreading, so that the packet keeps its width.

The analogy with a gas has limits: the gradient is taken separately at each momentum, and the motion is deterministic. Nor do we call this a negative *temperature*, a term which in statistical mechanics refers to an inverted population. DeWitt and Feintzeig (2025) find a similar attraction for an amplifier, in a model with stochastic trajectories.

---

## 5. Oscillators

If $`\kappa = V''`$, worlds move according to Newton's equations and do not interact (OW5). For any other value of $`\kappa`$ they do interact.

**Proposition HW5 (worlds in a ground state).** *In the ground state of an oscillator with the frequency $`\omega`$, and with a Gaussian packet, every world moves on an ellipse with the frequency $`\sqrt{\omega\Omega}`$. In a coherent state the mean of the ensemble oscillates with the frequency $`\omega`$, and the worlds orbit about the mean with the frequency $`\sqrt{\omega\Omega}`$.*

*Proof.* $`n`$ is a Gaussian with the variance $`\hbar/2m\omega + \sigma^2`$ in $`q`$. The inter-world force of HW4 is then linear in $`q`$, and the force $`-m\omega^2q`$ becomes $`-m\omega\Omega\,q`$ (Lean: `ground_state_turns`). For a coherent state $`n`$ is the same Gaussian about the moving mean. $`\square`$

Frequencies measured by following a world through one period, for $`\kappa`$ = 0.25, 1, 4 and 16 with $`\omega = 1`$: 0.7071, 1.0000, 1.4142 and 2.0000 (Part E).

- **Worlds in a ground state are not at rest,** as García de Polavieja observed. In Bohm's theory the particle is at rest.
- **The orbital frequency depends on the partner.** It cannot be observed, because the distribution is stationary.

---

## 6. Time of flight and Born's probabilities

Step 32 found that for a free particle with $`\kappa = 0`$ the density of worlds shows no interference; the fringes appear only in the clocks (figure 2 there). With $`\kappa > 0`$ the situation is different.

**Proposition HW6 (time of flight).** *Let a particle fly freely for the time $`t`$, and consider $`mq/t`$, the momentum inferred from the time of flight of a world.*

*(a) In a Husimi ensemble with a fixed $`\sigma`$, $`mq/t`$ has the distribution of the observable $`\hat p + m\hat x/t`$, convolved with the density of the packet, which has the variance $`(m\sigma/t)^2`$ in this variable. For long times the relative frequencies are Born's probabilities $`\lvert\tilde\psi(p)\rvert^2`$.*

*(b) Let the worlds not interact ($`\kappa = 0`$), and start from a Husimi ensemble with the width $`\sigma`$. Then $`mq/t`$ tends to the constant momentum of each world. Its distribution is $`\lvert\tilde\psi\rvert^2`$ convolved with the momentum density of the packet, whose variance $`\varsigma^2 = \hbar^2/4\sigma^2`$ (for a Gaussian) does not decrease with time.*

*Proof.* (a) By OW15(b) the positions $`q`$ have the density $`\lvert\psi(x, t)\rvert^2`$ convolved with that of the packet, and $`m\hat x(t)/t = \hat p + m\hat x/t`$. (b) $`q = q_0 + p_0t/m`$, and the distribution of $`p_0`$ is that of the particle's momentum, convolved with that of the packet (OW15(a)). $`\square`$

![Free flight of two pulses](https://raw.githubusercontent.com/billpage/wpmw/output/figures/husimi_worlds_free_flight.png)

**Figure 1.** *Two pulses at $`\pm2`$ in free flight ($`\hbar = m = 1`$). (a) Distribution of $`q/t`$ for a Husimi ensemble of 20 000 worlds at $`t = 5`$, against $`\lvert\psi\rvert^2`$. (b) The same for non-interacting worlds. (c) Forty trajectories of (a) up to $`t = 500`$; dashed: zeros of $`\lvert\tilde\psi\rvert^2`$.*

The relative rms error of the distribution of worlds against $`\lvert\psi\rvert^2`$ (Part C):

| $`t`$ | 0 | 1 | 5 | 20 | 100 | 500 |
|---|---|---|---|---|---|---|
| Husimi ensemble, $`\kappa = 4`$ | 0.269 | 0.154 | 0.056 | 0.036 | 0.031 | 0.029 |
| sampling noise | 0.036 | 0.044 | 0.033 | 0.033 | 0.032 | 0.032 |
| non-interacting, $`\kappa = 0`$ | 0.269 | 0.299 | 0.593 | 0.614 | 0.615 | 0.615 |

- **Interference appears in the relative frequencies of worlds.** Obtaining it requires no addition of phases and no apparatus other than a long flight. The inter-world force has moved the worlds towards the maxima of $`\lvert\tilde\psi\rvert^2`$.
- **This is the mechanism of OW18, without a pointer.** The flight magnifies the momentum by the factor $`t/m`$, while the width of the packet stays the same.
- **The clocks stay consistent.** Each world integrated its own clock by HW3. At $`t = 500`$ the median error of the phase is $`10^{-8}`$ radian. In these runs the force is computed from the exact amplitude.
- **A self-consistent simulation gives the same result.** In it nothing is stored except 20 000 worlds with their clocks, and the amplitude is reconstructed from them at each step (OW11). The overlap with the exact state is 0.998 at $`t = 3`$. The error against the smoothed density is 0.037, with a sampling noise of 0.025 (Part B).

---

## 7. Does the result of a single world converge?

The *distribution* of $`mq/t`$ converges. In Bohm's theory the value for each individual particle also converges, to a fixed momentum. Figure 1c shows that the value for a single world does not.

**Proposition HW7 (the far field).** *Let $`y = mq/t`$ and $`u = p - y`$. When $`m\sigma/t`$ is small against the scale on which $`\tilde\psi`$ varies, a world of a Husimi ensemble with a Gaussian packet obeys*

```math
\frac{dy}{d\ln t} = u ,\qquad \frac{du}{d\ln t} = \varsigma^2\,\frac{d}{dy}\ln\lvert\tilde\psi(y)\rvert^2 .
```

*This is Newton's motion, in the logarithm of the time, of a point of mass 1 in the potential $`-\varsigma^2\ln\lvert\tilde\psi(y)\rvert^2`$. The density $`\lvert\tilde\psi(y)\rvert^2e^{-u^2/2\varsigma^2}`$ is stationary.*

*Proof.* For large $`t`$, $`\psi(x, t)`$ is $`\sqrt{m/t}\;\tilde\psi(mx/t)\,e^{imx^2/2\hbar t}`$ up to a constant phase. Over the width of the packet $`\tilde\psi`$ is constant, so $`n`$ is proportional to $`\lvert\tilde\psi(y)\rvert^2e^{-u^2/2\varsigma^2}`$. HW4 gives the inter-world force $`\tfrac1t\bigl[u + \varsigma^2(\ln\lvert\tilde\psi\rvert^2)'(y)\bigr]`$, and the rest is calculus (Lean: `far_field_place`, `far_field_velocity`). The stationary density is the Maxwell-Boltzmann distribution for this potential, with $`\varsigma^2`$ in the place of $`k_BT`$. $`\square`$

- **A zero of $`\tilde\psi`$ acts as a barrier.** The potential is infinite there, so each world oscillates within one interference fringe. From $`t = 20`$ to 100, 0.24 per cent of the worlds change to another fringe, and from 100 to 500, 0.01 per cent (Part D). At earlier times the minima of the density have not yet become zeros.
- **Within a fringe the oscillation does not decay.** From $`t = 100`$ to 500, $`q/t`$ still changes by 0.219 (rms). The motion is periodic in $`\ln t`$, so that in the time $`t`$ each period is longer than the one before by a constant *factor*.
- **The law holds for single trajectories.** Newton's motion in $`\ln t`$ from $`t = 20`$ to 500, against the full motion: the median difference in $`q/t`$ is 0.002.

**A criterion for convergence.** Let the result be $`y = q/G(t)`$, where $`G`$ is a gain. Because the packet has a width in momentum, the momentum of a world differs from the momentum suggested by its position, by an amount of fixed size, about $`\varsigma`$. So $`\lvert\dot y\rvert`$ is about $`\varsigma/mG`$, and $`y`$ converges when $`\int dt/G`$ is finite.

| | gain | $`\int dt/G`$ | result of one world |
|---|---|---|---|
| free flight | $`t`$ | infinite | oscillates in $`\ln t`$ |
| amplifier, $`V'' < 0`$ | $`e^{\gamma t}`$ | finite | converges |

In an inverted well with $`V'' = -1`$ ($`\gamma = 1`$) the rms change of $`q\,e^{-t}`$ is 0.133, 0.018 and 0.002 in the intervals 2 to 4, 4 to 6 and 6 to 8. Each value is smaller than the previous one by a factor of about $`e^2`$ (Part D). The criterion is an estimate and not a proof (HW-SP2).

Thus **free flight gives the correct probabilities, but no lasting record in a single world.** An amplifier with exponential gain gives both, for as long as it runs forward.

---

## 8. Two particles without a force

Consider two particles that interacted in the past and are now entangled, although no force acts between them.

**Proposition HW8 (nonlocal trajectories, no signalling).** *Let $`V = V_1(q_1) + V_2(q_2)`$.*

*(a) For a Husimi ensemble, the marginal density of worlds in the phase space of world-particle 1, $`n_1(z_1)`$ with $`z_1 = (q_1, p_1)`$, evolves independently of $`V_2`$.*

*(b) Let the packet be Gaussian and the state pure, and let $`V_1`$ be at most quadratic with $`V_1'' \neq \kappa`$. The inter-world force on world-particle 1 is independent of $`z_2`$ in every world if and only if the state is a product.*

*Proof.* (a) $`n_1(z_1) = \int n\,dz_2/h`$ is the expectation value of an operator on particle 1 alone, and no operation on particle 2 changes such a value. (b) The force is $`\hbar c_1\,\partial\theta/\partial p_1`$. By §2, $`\Phi`$ is a fixed Gaussian factor times a function $`f(\zeta_1, \zeta_2)`$ that is analytic in both variables. If $`\partial\theta/\partial p_1`$ does not depend on $`z_2`$, neither does the real part of $`\partial\ln f/\partial\zeta_1`$. An analytic function of $`\zeta_2`$ whose real part is constant is constant. So $`\partial\ln f/\partial\zeta_1`$ depends on $`\zeta_1`$ only, and $`f`$ is a product. The converse is clear. $`\square`$

*Test* (Part F). Two particles in the state $`\varphi_L(x_1)\varphi_R(x_2) + \varphi_R(x_1)\varphi_L(x_2)`$, with pulses at $`\pm1`$ and $`\kappa = 4`$.

- The inter-world force on world-particle 1 at $`q_1 = 0.5`$, $`p_1 = 0.3`$ is +0.93, −0.06 or −2.54, when world-particle 2 is at rest at −1.5, 0 or 1.5.
- 20 000 worlds are followed to $`t = 1.5`$, once with particle 2 free and once with particle 2 in a harmonic well. The final position of world-particle 1 differs between the two by 0.30 (rms).
- The marginal distribution of world-particle 1 agrees with the same exact density in both cases. The relative rms errors are 0.038 and 0.040, with a sampling noise of 0.040.

**Thus the trajectories are nonlocal while the marginals obey no-signalling,** and this occurs already in free flight, without a quantum residual. García de Polavieja noted the nonlocality of his trajectories. In the present model the reason is simple: the force on a world comes from worlds in the same *configuration*, and which worlds these are depends on both particles.

If $`\kappa = V_1''`$, there is no inter-world force on particle 1 and nothing nonlocal in its trajectory. For free particles the entanglement then resides entirely in the density and the clocks. Hence in free flight the nonlocality of the trajectories depends on the choice of the partner. Whether this is still so when results are recorded on both sides is Bell's question, which this draft does not treat.

---

## 9. What free motion says about the stiffness

The open item OW-SP2 asks what determines $`\kappa`$. No quantum mechanical prediction depends on it. The table shows which properties of the worlds do depend on it in free motion.

| | $`\kappa = 0`$ | $`\kappa > 0`$ |
|---|---|---|
| free worlds | uniform motion, no interaction | driven towards higher density |
| partner packet | spreads without limit | keeps its width $`\sigma`$ |
| relative frequencies after a long flight | differ from Born's by a fixed convolution | converge to Born's |
| result of one world | constant momentum | oscillates in $`\ln t`$ |
| free entangled particles | independent trajectories | nonlocal trajectories |

If the relative frequencies of worlds after a time of flight are to equal the probabilities without any further apparatus, then $`\kappa`$ must be positive. This argues for $`\kappa > 0`$ but not for any particular value. The difficulty is that $`\sigma`$ is a length, and in non-relativistic mechanics a free particle has no intrinsic length. The length $`\sigma`$ could be

- a new constant of nature,
- a property of the environment, for example of whatever records the result, or
- a convention, in which case individual trajectories are conventional too. This amounts to regarding worlds as only a representation (§2).

The question remains open. The hope is to fix $`\kappa`$ later, by analysis or by a physical assumption (HW-SP1).

---

## 10. Relative frequencies, and records

By HW1(d) the probability of a result is its relative frequency in the ensemble. According to OW18 and HW6, this agrees with Born's rule when the result has been magnified to a scale much larger than $`\sigma`$.

**An amplifier can be run backwards,** which restores the initial state. Is this an objection to interpreting probability in this way? It would be if a measurement had to eliminate all results except one. In this model no result is eliminated: all results occur, each in its own fraction of the worlds. If the gain is undone, those fractions simply cease to correspond to recorded results.

Two properties must be distinguished.

1. **The relative frequencies are Born's.** Amplification alone achieves this.
2. **The record is permanent.** This requires decoherence: the result is copied into many degrees of freedom of the environment, and the copies cannot be recombined in practice. Worlds with different results then no longer share a configuration, and do not interact.

The first is shown here and in step 32. The second is the usual argument from decoherence expressed in terms of worlds, and it has not been worked out in detail (HW-SP5). Moreover, that a relative frequency of worlds should play the role of a probability remains an assumption, HW1(d), as it does in every many-worlds theory (OW-SP8).

---

## 11. Open items

- **HW-SP1.** *What fixes $`\kappa`$?* Is it a constant, a property of the environment, or a convention (§9)? Do all particles have the same $`\kappa`$, or the same $`\sigma`$? Can it be derived, or does it need a physical assumption? Does the accuracy of a finite population single out a value (§2)? Open by decision of 31 December 2026.
- **HW-SP2.** *When does the result of a single world converge?* Prove the criterion of §7. What does the oscillation in $`\ln t`$ mean for two detectors, one behind the other?
- **HW-SP3.** *The quantum residual.* The motion with $`V''' \neq 0`$ in the terms of this note: what the odd part does to a Husimi ensemble, and to the parity of pairs. Answered in step 34 ([`quantum_residual.md`](quantum_residual.md), QR2 to QR5).
- **HW-SP4.** *A Bell test by relative frequencies.* Two particles, two amplifiers, settings chosen late. By HW8(a) the marginal on each side is independent of the setting on the other.
- **HW-SP5.** *Records.* Construct a model of a permanent record, in which worlds with different results cease to interact.

Answered: the name. "Husimi worlds" stands for the general class (Bill Page, 31 December 2026; §0). HW2(a), HW3, HW6(a) and HW8(a) hold for any packet that keeps its shape. HW2(b), HW4, HW5, HW7 and HW8(b) are for a Gaussian.

---

## 12. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/HusimiWorlds.lean`, commit `0b441f9`, 31 December 2026, target `Wpmw.HusimiWorlds`, status ok (build log `20261231-130113-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20261231-130120-husimi-worlds-axioms`). CI does not build Lean.

| result | theorem | what it says |
|---|---|---|
| HW2 | `partner_lowering` | in any algebra with $`[s, \pi] = i\hbar`$, $`D' = i\pi + m\Omega s`$ (which is $`-\hbar D`$ with $`\pi = p - \hat P`$) obeys $`[H_P, D'] = -\hbar\Omega D'`$ |
| HW2 | `packet_kept` | if $`H_S`$ and $`H_P`$ commute, the generator $`-\tfrac i\hbar(H_S - H_P)`$ commutes with $`H_P - E`$ |
| HW2 | `husimi_kept` | if $`H_S`$ commutes with $`D`$, the generator $`-\tfrac i\hbar(H_S - H_P)`$ has the commutator $`-i\Omega D`$ with $`D`$ |
| HW3 | `clock_along_path` | the two contributions to the clock add up to the bracket of HW3 (one coordinate) |
| HW4 | `pressure_free` | $`-\kappa\sigma^2 = -\hbar\Omega/2`$ |
| HW5 | `ground_state_turns` | the square of the frequency is $`\omega\Omega`$ |
| HW7 | `far_field_place`, `far_field_velocity` | with the force of the far field, $`y' = u/t`$ and $`u' = f/t`$ |

HW6 and HW8 are proved in the text. The far-field form of $`n`$ in HW7 is an approximation, tested in Part D.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_husimi_worlds.py`, commit `794ce47`, 31 December 2026, about seven minutes. The line on §3 in Part A was added at commit `416863f`, and Part A was run again there. Part A is exact. The rest is numerical, with $`\hbar = m = 1`$ and fixed seeds.

```text
=== Part A: exact identities (SymPy) ===
  HW2  L D - D L + i Omega D, for V of degree 5 = 0
  HW3  two coordinates: d_t n + div(n force) = 0
  HW3  two coordinates: clock along the path - L/hbar - (hbar/2) c (theta' theta' +
      r''/r) = 0
  sec. 3  hbar dtheta - p dq along Newton's flow, any V, changes by (0, 0)
  HW4  effective pressure per density, (V'' - kappa) sigma^2 for V = 0, plus hbar
      Omega/2 = 0
  HW5  ground state: omega^2 - (c/m) sigma^2/(<x^2> + sigma^2) - omega Omega = 0
  HW7  T dy/dT - u = 0 | T du/dT - s^2 (ln A)'(y) = 0
=== Part B: self-consistent simulation of free flight, kappa = 4; 20000 worlds,
    nothing else stored ===
  t = 1: overlap with the exact state 0.9992; relative rms error against the smoothed
      |psi|^2 0.035 (sampling noise 0.031)
  t = 2: overlap with the exact state 0.9987; relative rms error against the smoothed
      |psi|^2 0.034 (sampling noise 0.026)
  t = 3: overlap with the exact state 0.9980; relative rms error against the smoothed
      |psi|^2 0.037 (sampling noise 0.025)
=== Part C: free flight of two pulses at -2 and 2; 20000 worlds; relative rms error of
    the distribution of worlds ===
  t =     0: kappa = 4: against |psi|^2 0.269, against the smoothed 0.043 (sampling
      noise 0.036); clock error 0e+00 (median) | kappa = 0: against |psi|^2 0.269
  t =     1: kappa = 4: against |psi|^2 0.154, against the smoothed 0.045 (sampling
      noise 0.044); clock error 2e-12 (median) | kappa = 0: against |psi|^2 0.299
  t =     5: kappa = 4: against |psi|^2 0.056, against the smoothed 0.037 (sampling
      noise 0.033); clock error 1e-10 (median) | kappa = 0: against |psi|^2 0.593
  t =    20: kappa = 4: against |psi|^2 0.036, against the smoothed 0.036 (sampling
      noise 0.033); clock error 4e-10 (median) | kappa = 0: against |psi|^2 0.614
  t =   100: kappa = 4: against |psi|^2 0.031, against the smoothed 0.031 (sampling
      noise 0.032); clock error 2e-09 (median) | kappa = 0: against |psi|^2 0.615
  t =   500: kappa = 4: against |psi|^2 0.029, against the smoothed 0.029 (sampling
      noise 0.032); clock error 8e-09 (median) | kappa = 0: against |psi|^2 0.615
=== Part D: does the result of one world converge? ===
  free, kappa = 4: from t = 5 to 20: rms change of q/t 0.573; worlds in another fringe
      0.0457
  free, kappa = 4: from t = 20 to 100: rms change of q/t 0.239; worlds in another
      fringe 0.0024
  free, kappa = 4: from t = 100 to 500: rms change of q/t 0.219; worlds in another
      fringe 0.0001
  far field at t = 500: variance of u = p - q/t 1.000 (HW7: 1), correlation of u and
      q/t -0.002
  Newton in ln t from t = 20 to 500 against the full motion: median difference of q/t
      0.002, within 0.1 for 0.97 of the worlds
  inverted well, V'' = -1: rms change of q e^{-t}: t = 2 to 4: 0.133, t = 4 to 6:
      0.018, t = 6 to 8: 0.002
=== Part E: worlds of the ground state of an oscillator, omega = 1 ===
  kappa =  0.25: frequency 0.7071, sqrt(omega Omega) = 0.7071
  kappa =  1.00: frequency 1.0000, sqrt(omega Omega) = 1.0000
  kappa =  4.00: frequency 1.4142, sqrt(omega Omega) = 1.4142
  kappa = 16.00: frequency 2.0000, sqrt(omega Omega) = 2.0000
=== Part F: two entangled particles, no force between them, kappa = 4 ===
  inter-world force on world-particle 1 at q1 = 0.5, p1 = 0.3, t = 0, when
      world-particle 2 is at rest at -1.5, 0, 1.5: +0.931 -0.059 -2.538
  20000 worlds at t = 1.5: rms change of q1 when particle 2 is in a well instead of
      free 0.304
  relative rms error of the marginal of world-particle 1: free 0.038, in a well 0.040
      (sampling noise 0.040)
```

**Stiffness and population size** (§2). `PYTHONPATH=src python3 -u src/study_company_stiffness.py`, commit `3163f34`, 1 January 2027, workspace, about half an hour. Numerical, three seeds each, mean and standard error of 1 − overlap with the exact state. Part A was run with the same code for that part before the commit. Each line of part A is one population size.

```text
A  psi = exp(-0.5 x^2), matched by kappa = 1;   kappa = 0.25, 1, 4, 16
    1000   0.0078  0.0055  0.0078  0.0082
    4000   0.0016  0.0014  0.0019  0.0025
    16000  0.0006  0.0004  0.0005  0.0006
A  psi = exp(-x^2), matched by kappa = 4
    1000   0.0091  0.0086  0.0049  0.0062
    4000   0.0022  0.0024  0.0013  0.0018
    16000  0.0006  0.0006  0.0005  0.0004
A  psi = exp(-2 x^2), matched by kappa = 16
    1000   0.0125  0.0071  0.0062  0.0080
    4000   0.0028  0.0024  0.0023  0.0017
    16000  0.0007  0.0007  0.0004  0.0004
B  double well, t = 5, standard errors
    1000   0.0019  0.0046  0.0036  0.0075
    4000   0.0016  0.0020  0.0005  0.0025
    16000  0.0004  0.0010  0.0001  0.0004
```

---

## 13. Sources

- K. Husimi (1940), A. Royer (1985, 1989): see [`opposite_worlds.md`](opposite_worlds.md), §§15 and 17.5.
- V. Bargmann, *Commun. Pure Appl. Math.* **14**, 187 (1961). [doi](https://doi.org/10.1002/cpa.3160140303). Wave functions as analytic functions on phase space. Not read for this note.
- G. García de Polavieja, *Phys. Lett. A* **220**, 303 (1996). [doi](https://doi.org/10.1016/0375-9601(96)00523-3). The inter-world force for one particle, OW17, motion in stationary states, nonlocal trajectories. Read in full.
- W. S. DeWitt and B. H. Feintzeig (2025). [2507.13593](https://arxiv.org/abs/2507.13593). Many particles guided by their own density in the space of Husimi's function; an attraction for an amplifier. Extracts read.
- P. D. Drummond and M. D. Reid, *Phys. Rev. Research* **2**, 033266 (2020). [1909.01798](https://arxiv.org/abs/1909.01798). Gain as the source of Born's rule. Extracts read.
- M. J. W. Hall, D.-A. Deckert and H. M. Wiseman, *Phys. Rev. X* **4**, 041013 (2014). [1402.6144](https://arxiv.org/abs/1402.6144). Many interacting worlds in configuration space.

The wider literature is in [`husimi_literature.md`](../supplement/husimi_literature.md). We did not see HW5, HW6(b) or HW7 in what we read there, and made no separate search for them.
