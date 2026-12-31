# Husimi worlds: free motion and oscillators

> A draft that continues step 32, with the crowd of worlds as its subject. The
> density of worlds is Husimi's function, and the clock of a world is basic.
> **Definition HW1** collects the postulates: a world is a place in the phase
> space of all particles, with one clock; every world counts as one; worlds move
> by Newton and by pushes between worlds in the same configuration; the chance of
> a recorded result is the fraction of worlds that record it. This draft treats
> the motions without a quantum residual. **Proposition HW2** (Lean): numbers and
> clocks fit together if the crowd is "in focus", and every potential keeps it so.
> **Proposition HW3** (Lean in part): the push and the rate of the clock for a
> potential that is at most quadratic. **Proposition HW4**: for a pure state the
> push is that of a gas, and in free flight its temperature is negative, `-hbar
> Omega/2`, so worlds are drawn into the crowd. **Proposition HW5** (Lean): in the
> ground state of an oscillator `omega` worlds turn at the frequency `sqrt(omega
> Omega)`, with `Omega` that of the partner. **Proposition HW6**: after a long
> free flight a plain count of worlds gives Born's probabilities for the momentum,
> fringes included, if the crowd is kept in focus; if worlds do not act on each
> other it never does. **Proposition HW7** (Lean in part): the count settles, but
> a single world does not: it moves for ever inside its fringe, by Newton's law in
> the logarithm of the time. **Proposition HW8**: for two entangled particles
> without a force between them, what is done to one changes the paths of the other
> and not the count. All are equivalent to Schrödinger's equation and do not
> derive it. Measured with 20 000 worlds: count against `|psi|^2` 0.029 in focus
> (sampling 0.032) and 0.615 without interaction. Open: what fixes the stiffness
> of the partner (HW-SP1), the residual (HW-SP3), and Bell's inequality by
> counting (HW-SP4).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/husimi_worlds.pdf)

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [The postulates](#1-the-postulates)
2. [A crowd in focus](#2-a-crowd-in-focus)
3. [The push and the clock](#3-the-push-and-the-clock)
4. [A gas that pulls together](#4-a-gas-that-pulls-together)
5. [Oscillators](#5-oscillators)
6. [Free flight: the count becomes right](#6-free-flight-the-count-becomes-right)
7. [Does one world settle?](#7-does-one-world-settle)
8. [Two particles without a force](#8-two-particles-without-a-force)
9. [What free motion says about the stiffness](#9-what-free-motion-says-about-the-stiffness)
10. [Counting, and records](#10-counting-and-records)
11. [Open items](#11-open-items)
12. [Verification](#12-verification)
13. [Sources](#13-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** This note continues step 32 ([`opposite_worlds.md`](opposite_worlds.md)), and starts where its §17 ends: the density of worlds is Husimi's function. Step 32 looked at worlds from the side of parity. Here the crowd itself is the subject.

**Asks.** Bill Page, 31 December 2026: can one take the view that the model is about *Husimi worlds with many particles* (working name HWMP), with Wigner's function and parity attached to the quantum residual, and explain the Born rule and entanglement in that setting?

**Standing.** A draft by Claude. It covers the postulates and the motions without a quantum residual: free flight, oscillators, and particles without a force between them. The residual, entanglement by forces, and Bell's inequality are for later parts.

**Decided** by Bill Page, 31 December 2026: the clock of a world is basic. It is not computed from the crowd, although for a pure state it could be (OW17).

**Inherits.** The rule OW4, own clocks and pushes (OW11, OW12), the words world, world-particle and particle (step 32, §10.1), and OW15, OW17, OW18. From the supplement [`husimi_literature.md`](../supplement/husimi_literature.md): HL1 to HL3 and the history.

**Settles.** Definition HW1, Propositions HW2 to HW8.

**Corrects nothing.** It answers OW-SP2 in part (§9).

**Leaves open.** HW-SP1 to HW-SP6 (§11).

**Companions.** `src/demo_husimi_worlds.py`, `lean/Wpmw/HusimiWorlds.lean`.

**Symbols.** As in step 32: $`(q, p)`$ is the place of a world, $`n`$ the number of worlds per cell $`h`$, $`\theta`$ the clock, $`\Phi = \sqrt n\,e^{i\theta}`$, $`g`$ the partner packet, a real Gaussian with $`\sigma^2 = \langle s^2\rangle`$, $`\kappa`$ the stiffness of the partner. New here:

| symbol | meaning |
|---|---|
| $`\Omega = \sqrt{\kappa/m}`$ | frequency of the partner, so $`\sigma^2 = \hbar/2m\Omega`$ |
| $`\varsigma = \hbar/2\sigma`$ | spread in momentum of the partner packet |
| $`c = V'' - \kappa`$ | curvature beyond the partner's; a matrix for several coordinates |
| $`\tilde\psi`$ | wave function in momentum, $`\int\lvert\tilde\psi\rvert^2dp = 1`$ |

**The same things elsewhere.**

| | here | Bohm | Wigner's function | step 31 |
|---|---|---|---|---|
| what is real | worlds with a place $`(q, p)`$ and a clock | one configuration and a wave | (a signed density) | worlds that lean, everywhere |
| count at a time | Husimi's function | $`\lvert\psi\rvert^2`$ | $`W`$, as an excess | full phase space |
| free particle | Newton and a push that keeps focus | guided by the wave | Newton | Newton |
| ground state | worlds turn (HW5) | at rest | turns at $`\omega`$ | turns at $`\omega`$ |
| parity | pairs of worlds (OW6) | — | value of $`W`$ | held by one world |

---

## 1. The postulates

**Definition HW1 (Husimi worlds).** *For $`N`$ particles in $`d`$ dimensions:*

*(a)* **Worlds.** *A world has a position and a momentum for each of its $`N`$ world-particles, together $`(q, p)`$ with $`2dN`$ components, and one clock $`\theta`$ of its own. All worlds are real, and each counts as one.*

*(b)* **The crowd.** *There are very many. $`n(q, p)`$ is their number per cell $`h^{dN}`$, as a fraction of all. Number and clock make the amplitude $`\Phi = \sqrt n\,e^{i\theta}`$. At the start the crowd is* in focus: *there is one wave function $`\psi`$ with $`\Phi(q, p) = \int g(s)\,\psi(q + s)\,e^{-ip\cdot s/\hbar}\,ds`$, for a Gaussian $`g`$.*

*(c)* **Motion.** *World-particles move by Newton's equations in the potential $`V`$, which contains the forces between the particles of one world. Clocks run at the rate $`\mathcal L/\hbar`$. In addition, worlds in the same configuration act on each other through $`R_\kappa`$ (OW4), which pushes them in momentum and turns their clocks (OW12).*

*(d)* **Reading.** *The chance of a recorded result is the fraction of worlds in which it is recorded. A parity is read from pairs of opposite worlds and their clocks (OW6), and $`W`$ with it.*

These are the assumptions of step 32, collected, with the clock taken as basic. By OW4 they are equivalent to Schrödinger's equation. They do not derive it.

**What does it mean that the clock is basic?** For a pure state in focus the numbers fix the clocks up to one common setting (OW17). So one could drop the clocks and write a law for numbers alone. Three things speak for keeping them.

- **The law is linear in $`\Phi`$.** In $`n`$ alone it is not linear, except where the residual vanishes (HL2).
- **The clocks hold what a count cannot show.** Between two separate pulses the stripes of $`W`$ are present in $`n`$ with the weight $`e^{-d^2/2\sigma^2}`$, which can be $`10^{-8}`$ (step 32, §17.3). No finite crowd shows that. Its clocks do.
- **A world has something of its own to compare** when it is paired with another.

The price is a condition that a theory of numbers would not need: numbers and clocks have to fit together. That is what "in focus" says. The next section shows that it needs to be asked only once.

---

## 2. A crowd in focus

Write the condition of OW17 as one equation. With

```math
D = \partial_q - \frac{ip}\hbar - \frac{i\hbar}{2\sigma^2}\,\partial_p ,
```

a crowd is in focus exactly when $`D\Phi = 0`$. For $`D`$ acts on the partner alone, and in its coordinate $`s`$ the equation is $`(\partial_s + s/2\sigma^2)\,g = 0`$, whose only solution is the Gaussian.

**Proposition HW2 (focus is kept).** *For every potential,*

```math
\partial_t(D\Phi) = \mathsf L\,(D\Phi) - i\Omega\,(D\Phi) ,
```

*where $`\partial_t\Phi = \mathsf L\Phi`$ is the rule OW4. So a crowd in focus stays in focus, and for any crowd $`\int\lvert D\Phi\rvert^2dq\,dp`$ is constant.*

*Proof.* The generator is $`-\tfrac i\hbar(H_S - H_P)`$, with the energy of the system and that of the partner. $`D`$ commutes with $`H_S`$, whatever the potential. Up to a factor it is the operator that lowers the partner's oscillator, so $`[H_P, D] = -\hbar\Omega\,D`$ (Lean: `partner_lowering`, `focus_kept`; SymPy for a potential of degree 5). $`\mathsf L`$ is antihermitian, so it keeps the integral. $`\square`$

- **Focus is an initial condition, like a preparation.** It does not have to be enforced along the way.
- **It is neutral.** A crowd out of focus stays out of focus by the same amount. Nothing repairs it. The same was found for errors of single clocks (OW13).
- **A crowd out of focus is not meaningless.** Its $`\Phi`$ describes the system together with a partner that is not in its lowest state, possibly entangled with the system. The system then obeys quantum mechanics as before, in general as a mixture, but the count is not Husimi's function (OW15).

---

## 3. The push and the clock

Suppose first that $`V`$ is at most quadratic. Then $`R_\kappa = \tfrac12\sum c_{ij}s_is_j`$ with the matrix $`c = V'' - \kappa`$.

**Proposition HW3 (the law without a residual).** *A world at $`(q, p)`$ moves by*

```math
\dot q_i = \frac{p_i}{m_i} ,\qquad
\dot p_i = -\frac{\partial V}{\partial q_i} + \hbar\sum_jc_{ij}\,\frac{\partial\theta}{\partial p_j} ,
```

```math
\dot\theta = \frac{\mathcal L}\hbar + \frac\hbar2\sum_{ij}c_{ij}\Bigl[\frac{\partial\theta}{\partial p_i}\frac{\partial\theta}{\partial p_j}
 + \frac1{\sqrt n}\frac{\partial^2\sqrt n}{\partial p_i\,\partial p_j}\Bigr] ,
```

*and then the number stays $`\lvert\Phi\rvert^2`$ and every clock keeps reading $`\arg\Phi`$.*

*Proof.* The first line is HL1 for several coordinates: $`-\tfrac i{2\hbar}\sum c_{ij}\hat s_i\hat s_j\Phi`$ changes $`n`$ by minus the divergence in $`p`$ of $`n`$ times the push. For the second, take OW12(b). The real part of $`R_\kappa\Phi/\Phi`$ gives $`\tfrac\hbar2c\,(\sqrt n''/\sqrt n - \theta'^2)`$, and the push times the slope of the clock gives $`\hbar c\,\theta'^2`$ (Lean: `clock_along_path`; SymPy for two coordinates). $`\square`$

The derivatives are taken between worlds in one configuration, at neighbouring momenta. So a world has to know how the clocks and the numbers change around it, and nothing else. For a general potential these are the terms of second order in $`s`$. The rest of $`R_\kappa`$ adds more, and its odd part is the quantum residual, which this draft leaves out.

**None of this is quantum in Wigner's sense.** For a quadratic potential $`W`$ moves by Newton alone. The pushes of this section keep the packet in shape (`husimi_literature.md`, §3).

For one particle the push is that of García de Polavieja (1996), for a particle guided by a wave.

---

## 4. A gas that pulls together

For a pure state in focus the slope of the clock follows from the crowd, and the push can be read in another way.

**Proposition HW4 (a gas).** *For a crowd in focus that belongs to a pure state, with one particle on a line and $`V`$ at most quadratic,*

```math
\dot p = -V'(q) - \frac{\partial}{\partial q}\bigl(k_BT\,\ln n\bigr) ,\qquad k_BT = (V'' - \kappa)\,\sigma^2 ,
```

*with the derivative taken at fixed momentum. In free flight $`k_BT = -\tfrac12\hbar\Omega`$, and the mean kinetic energy of the worlds is constant and larger than that of the particle by $`\tfrac14\hbar\Omega`$.*

*Proof.* Put OW17, $`\partial_p\theta = -(\sigma^2/\hbar)\,\partial_q\ln n`$, into HW3. With $`V'' = 0`$, $`-\kappa\sigma^2 = -\tfrac12\hbar\Omega`$ (Lean: `temperature_free`). By OW15 the momenta of the worlds have the variance of the particle's plus $`\varsigma^2 = \tfrac12m\hbar\Omega`$. $`\square`$

The force on a molecule of an ideal gas at one temperature, averaged over collisions, is $`-\partial_q(k_BT\ln n)`$. It pushes molecules out of the crowd. Here the sign is reversed: **in free flight worlds are pushed *into* the crowd**, as in a gas with the negative temperature $`-\hbar\Omega/2k_B`$, minus the zero-point energy of the partner.

This is what focus needs. Left to Newton, the packet $`g`$ would spread. The push pulls the crowd together just enough to keep it at its size.

It is an analogy with limits. Worlds of each momentum form a gas of their own, and nothing here is random. DeWitt and Feintzeig (2025) find a similar attraction for an amplifier, in a model with random paths.

---

## 5. Oscillators

With $`\kappa = V''`$ worlds move by Newton and do not act on each other (OW5). With another $`\kappa`$ they do.

**Proposition HW5 (worlds in a ground state).** *In the ground state of an oscillator with the frequency $`\omega`$, every world runs round an ellipse with the frequency $`\sqrt{\omega\Omega}`$. In a coherent state the centre of the crowd moves with $`\omega`$, and the worlds turn about it with $`\sqrt{\omega\Omega}`$.*

*Proof.* $`n`$ is a Gaussian with the variance $`\hbar/2m\omega + \sigma^2`$ in $`q`$. The push of HW4 is then linear in $`q`$, and the force $`-m\omega^2q`$ becomes $`-m\omega\Omega\,q`$ (Lean: `ground_state_turns`). For a coherent state $`n`$ is the same Gaussian about the moving centre. $`\square`$

Measured by following a world once round, for $`\kappa`$ = 0.25, 1, 4 and 16 with $`\omega = 1`$: 0.7071, 1.0000, 1.4142 and 2.0000 (Part E).

- **Worlds in a ground state are not at rest,** as García de Polavieja saw. In Bohm's theory the particle stands still.
- **How fast they turn depends on the partner.** No experiment shows it. The count is the same at all times.

---

## 6. Free flight: the count becomes right

Step 32 found that worlds of a free particle, with $`\kappa = 0`$, show no interference in their numbers. The fringes are in the clocks (its figure 2). With $`\kappa > 0`$ this changes.

**Proposition HW6 (free flight as an amplifier).** *Let a particle fly freely for the time $`t`$, and consider $`mq/t`$, the momentum that a world's flight would suggest.*

*(a) If the crowd is kept in focus with a fixed $`\sigma`$, the values $`mq/t`$ have the density of the observable $`\hat p + m\hat x/t`$, blurred with the variance $`(m\sigma/t)^2`$. For long times the count gives Born's $`\lvert\tilde\psi(p)\rvert^2`$.*

*(b) If the worlds do not act on each other ($`\kappa = 0`$, from a crowd in focus with the width $`\sigma`$), $`mq/t`$ tends to the momentum that each world has always had. The count gives $`\lvert\tilde\psi\rvert^2`$ blurred with the variance $`\varsigma^2 = \hbar^2/4\sigma^2`$, for ever.*

*Proof.* (a) By OW15(b) the places $`q`$ have the density $`\lvert\psi(x, t)\rvert^2`$ blurred with $`\sigma^2`$, and $`m\hat x(t)/t = \hat p + m\hat x/t`$. (b) $`q = q_0 + p_0t/m`$, and the density of $`p_0`$ is that of the particle's momentum with the blur of the packet (OW15(a)). $`\square`$

![Free flight of two pulses](https://raw.githubusercontent.com/billpage/wpmw/output/figures/husimi_worlds_free_flight.png)

**Figure 1.** *Two pulses at $`\pm2`$ fly freely ($`\hbar = m = 1`$). (a) 20 000 worlds in focus, counted at $`t = 5`$, against $`\lvert\psi\rvert^2`$. (b) The same for worlds that do not act on each other. (c) Forty worlds of (a) up to $`t = 500`$.*

The difference between count and $`\lvert\psi\rvert^2`$, as a share of the density (Part C):

| $`t`$ | 0 | 1 | 5 | 20 | 100 | 500 |
|---|---|---|---|---|---|---|
| in focus, $`\kappa = 4`$ | 0.269 | 0.154 | 0.056 | 0.036 | 0.031 | 0.029 |
| expected from sampling | 0.036 | 0.044 | 0.033 | 0.033 | 0.032 | 0.032 |
| $`\kappa = 0`$ | 0.269 | 0.299 | 0.593 | 0.614 | 0.615 | 0.615 |

- **Interference shows in a plain count of worlds.** No clock is added up, and no apparatus is needed beyond a long flight. The pushes have moved the worlds towards the bright lines.
- **This is OW18 without a pointer.** Flight magnifies the momentum by $`t/m`$, and the blur stays as it was.
- **Clocks stay right.** Each world turned its own clock by HW3. After $`t = 500`$ the median error is $`10^{-8}`$ radian. In these runs the crowd around a world is taken from the exact amplitude.
- **Worlds alone do it too.** With 20 000 worlds that share nothing, and the crowd rebuilt from them at each step (OW11), the overlap with the exact state is 0.998 at $`t = 3`$. The count differs from the blurred density by 0.037, with 0.025 expected from sampling (Part B).

---

## 7. Does one world settle?

The *count* of $`mq/t`$ settles. In Bohm's theory each particle settles too: its $`mx/t`$ tends to a fixed momentum. Figure 1c shows that worlds do not.

**Proposition HW7 (the far field).** *Let $`y = mq/t`$ and $`u = p - y`$. When $`m\sigma/t`$ is small against the scale on which $`\tilde\psi`$ changes, a world of a crowd in focus obeys*

```math
\frac{dy}{d\ln t} = u ,\qquad \frac{du}{d\ln t} = \varsigma^2\,\frac{d}{dy}\ln\lvert\tilde\psi(y)\rvert^2 .
```

*This is Newton's motion, in the logarithm of the time, of a body of mass 1 in the potential $`-\varsigma^2\ln\lvert\tilde\psi(y)\rvert^2`$. The density $`\lvert\tilde\psi(y)\rvert^2e^{-u^2/2\varsigma^2}`$ is stationary.*

*Proof.* For large $`t`$, $`\psi(x, t)`$ is $`\sqrt{m/t}\;\tilde\psi(mx/t)\,e^{imx^2/2\hbar t}`$ up to a constant phase. Over the width of the packet $`\tilde\psi`$ is constant, so $`n`$ is proportional to $`\lvert\tilde\psi(y)\rvert^2e^{-u^2/2\varsigma^2}`$. HW4 gives the push $`\tfrac1t\bigl[u + \varsigma^2(\ln\lvert\tilde\psi\rvert^2)'(y)\bigr]`$, and the rest is calculus (Lean: `far_field_place`, `far_field_velocity`). The last statement is Maxwell and Boltzmann's: the "temperature" $`\varsigma^2`$ is the factor in front of the logarithm. $`\square`$

- **A dark line is a wall.** Where $`\tilde\psi = 0`$ the potential is infinite. Worlds move to and fro inside one bright fringe. From $`t = 20`$ to 100, 0.24 per cent of the worlds change to another fringe, and from 100 to 500, 0.01 per cent (Part D). Before that the lines are not quite dark.
- **Within a fringe a world never comes to rest.** From $`t = 100`$ to 500, $`q/t`$ still changes by 0.219 (rms). Each oscillation takes a fixed *factor* in time, not a fixed time. So it slows down without end, and does not stop.
- **The law holds world by world.** Newton's motion in $`\ln t`$ from $`t = 20`$ to 500, against the full motion: the median difference in $`q/t`$ is 0.002.

**What decides whether a result settles?** Let the result be $`y = q/G(t)`$ with a gain $`G`$. The blur in momentum leaves a mismatch between $`q`$ and $`p`$ of fixed size, about $`\varsigma`$, so $`y`$ changes at a rate of about $`\varsigma/mG`$. The changes add up to something finite when $`\int dt/G`$ is finite.

| | gain | $`\int dt/G`$ | one world |
|---|---|---|---|
| free flight | $`t`$ | infinite | wanders, ever more slowly |
| amplifier, $`V'' < 0`$ | $`e^{t}`$ | finite | settles |

In an inverted well with $`V'' = -1`$ the rms change of $`q\,e^{-t}`$ is 0.133, 0.018 and 0.002 in the intervals 2 to 4, 4 to 6 and 6 to 8. It falls by $`e^2`$ from each to the next (Part D). This argument is an estimate and not a proof (HW-SP2).

So **free flight gives the right statistics, but it does not make a record.** An amplifier with growing gain gives both, as long as it runs forward.

---

## 8. Two particles without a force

Take two particles that were together once and are entangled, and let no force act between them.

**Proposition HW8 (what the other particle does).** *Let $`V = V_1(q_1) + V_2(q_2)`$.*

*(a) For a crowd in focus, the number of worlds with world-particle 1 at $`z_1`$, whatever world-particle 2 does, changes in time independently of $`V_2`$.*

*(b) Let the crowd be in focus and the state pure, and let $`V_1'' \neq \kappa`$, with $`V_1`$ at most quadratic. The push on world-particle 1 is independent of $`z_2`$ in every world if and only if the state is a product.*

*Proof.* (a) $`\int n\,dz_2`$ is the mean of an operator on particle 1 alone, and nothing done to particle 2 changes such a mean. (b) The push is $`\hbar c_1\,\partial\theta/\partial p_1`$. In focus, $`\Phi`$ is a fixed Gaussian times a function $`f(\zeta_1, \zeta_2)`$ that is analytic in both, with $`\zeta_i`$ a complex combination of $`q_i`$ and $`p_i`$. If $`\partial\theta/\partial p_1`$ does not depend on $`z_2`$, neither does the real part of $`\partial\ln f/\partial\zeta_1`$, up to a constant factor. An analytic function of $`\zeta_2`$ whose real part is constant is constant. So $`\partial\ln f/\partial\zeta_1`$ depends on $`\zeta_1`$ only, and $`f`$ is a product. The converse is clear. $`\square`$

*Test* (Part F). Two particles in the state $`\varphi_L(x_1)\varphi_R(x_2) + \varphi_R(x_1)\varphi_L(x_2)`$, with pulses at $`\pm1`$ and $`\kappa = 4`$.

- The push on world-particle 1 at $`q_1 = 0.5`$, $`p_1 = 0.3`$ is +0.93, −0.06 or −2.54, when world-particle 2 is at rest at −1.5, 0 or 1.5.
- 20 000 worlds are followed to $`t = 1.5`$, once with particle 2 free and once with particle 2 in a well. The place of world-particle 1 differs between the two by 0.30 (rms).
- The count of world-particle 1 agrees with the same exact density in both cases, to 0.038 and 0.040, with 0.040 expected from sampling.

**So the paths are nonlocal and the counts are not**, already in free flight and with no quantum residual. García de Polavieja noted the nonlocality of his paths. The reason in HWMP is plain: a world is pushed by worlds in the same *configuration*, and who is there depends on both particles.

With $`\kappa = V_1''`$ there is no push on particle 1 and nothing nonlocal in its path. Then the entanglement of free particles is entirely in the numbers and the clocks. For the paths, nonlocality in free flight is therefore a matter of the partner and not of nature. Whether that remains so when results are recorded on both sides is the question of Bell, which this draft does not treat.

---

## 9. What free motion says about the stiffness

OW-SP2 asks what fixes $`\kappa`$. Predictions do not depend on it. Free motion shows what does.

| | $`\kappa = 0`$ | $`\kappa > 0`$ |
|---|---|---|
| free worlds | straight lines, no push | pushed into the crowd |
| packet | spreads for ever | keeps its size $`\sigma`$ |
| count after a long flight | wrong by a fixed blur | right |
| one world | keeps its momentum | wanders in $`\ln t`$ |
| free entangled particles | paths independent | paths depend on each other |

If counting worlds is to give the probabilities after a flight, with nothing else in the way, then $`\kappa`$ has to be positive. This is an argument for $`\kappa > 0`$, and none for a value. A free particle has no length of its own, and $`\sigma`$ is one. It would be

- a new constant of nature,
- a property of the surroundings, for example of whatever ends up recording the result, or
- a convention, in which case single paths are conventions too.

This choice belongs to the owner of the project (HW-SP1).

---

## 10. Counting, and records

By HW1(d) the chance of a result is the fraction of worlds that record it. OW18 and HW6 say when the count is right: when the result has been magnified far beyond $`\sigma`$.

**An amplifier can be run backwards.** Then the first state returns, and nothing seems to have happened. Is that an objection to counting? It would be one if a measurement had to remove all results but one. Here none is removed. All results occur, each in its share of the worlds, and if the gain is undone the shares are no longer a result of anything.

Two things have to be kept apart.

1. **The count is right.** Gain alone does this.
2. **The record lasts.** That needs a result copied into many degrees of freedom that nobody can bring together again. Worlds with different results then never meet in one configuration, and no longer push each other.

The first is shown here and in step 32. The second is the usual argument from decoherence, put in terms of worlds. It is not worked out (HW-SP5). And that a fraction of worlds should count as a chance remains an assumption, HW1(d), as in every theory of many worlds (OW-SP8).

---

## 11. Open items

- **HW-SP1.** *What fixes $`\kappa`$?* A constant, the surroundings, or nothing (§9)? One value for all particles, or one $`\sigma`$?
- **HW-SP2.** *When does a result settle?* Prove the criterion of §7. What does the wandering in $`\ln t`$ mean for two detectors, one behind the other?
- **HW-SP3.** *The residual.* The motion with $`V''' \neq 0`$ in the terms of this note: what the odd part does to a crowd in focus, and to the parity of pairs.
- **HW-SP4.** *Bell by counting.* Two particles, two amplifiers, settings chosen late, and only counts of worlds. By HW8(a) neither side sees the choice of the other.
- **HW-SP5.** *Records.* A model of a lasting record, in which worlds with different results stop meeting.
- **HW-SP6.** *The name.* Husimi's function requires a Gaussian packet. HW2 (as written), HW4, HW5, HW7 and HW8(b) use it. HW3 and the main statements of HW6 hold for any even packet that keeps its shape. One name or two?

---

## 12. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/HusimiWorlds.lean`, commit `fcf8376`, 31 December 2026, target `Wpmw.HusimiWorlds`, status ok (build log `20261231-112322-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20261231-112333-husimi-worlds-axioms`). CI does not build Lean.

| result | theorem | what it says |
|---|---|---|
| HW2 | `partner_lowering` | in any algebra with $`[s, \pi] = i\hbar`$, $`D' = i\pi + m\Omega s`$ (which is $`-\hbar D`$ with $`\pi = p - \hat P`$) obeys $`[H_P, D'] = -\hbar\Omega D'`$ |
| HW2 | `focus_kept` | if $`H_S`$ commutes with $`D`$, the generator $`-\tfrac i\hbar(H_S - H_P)`$ has the commutator $`-i\Omega D`$ with $`D`$ |
| HW3 | `clock_along_path` | the two contributions to the clock add up to the bracket of HW3 (one coordinate) |
| HW4 | `temperature_free` | $`-\kappa\sigma^2 = -\hbar\Omega/2`$ |
| HW5 | `ground_state_turns` | the square of the frequency is $`\omega\Omega`$ |
| HW7 | `far_field_place`, `far_field_velocity` | with the push of the far field, $`y' = u/t`$ and $`u' = f/t`$ |

HW6 and HW8 are proved in the text. The far-field form of $`n`$ in HW7 is an approximation, tested in Part D.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_husimi_worlds.py`, commit `ef469aa`, 31 December 2026, about seven minutes. Part A is exact. The rest is numerical, with $`\hbar = m = 1`$ and fixed seeds.

```text
=== Part A: exact identities (SymPy) ===
  HW2  L D - D L + i Omega D, for V of degree 5 = 0
  HW3  two coordinates: d_t n + div(n push) = 0
  HW3  two coordinates: clock along the path - L/hbar - (hbar/2) c (theta' theta' +
      r''/r) = 0
  HW4  temperature (V'' - kappa) sigma^2 for V = 0, plus hbar Omega/2 = 0
  HW5  ground state: omega^2 - (c/m) sigma^2/(<x^2> + sigma^2) - omega Omega = 0
  HW7  T dy/dT - u = 0 | T du/dT - s^2 (ln A)'(y) = 0
=== Part B: worlds alone, free flight, kappa = 4; 20000 worlds, nothing else stored
    ===
  t = 1: overlap with the exact state 0.9992; count - blurred |psi|^2 0.035 (sampling
      0.031)
  t = 2: overlap with the exact state 0.9987; count - blurred |psi|^2 0.034 (sampling
      0.026)
  t = 3: overlap with the exact state 0.9980; count - blurred |psi|^2 0.037 (sampling
      0.025)
=== Part C: free flight of two pulses at -2 and 2; 20000 worlds; rms of count -
    density, share of the density ===
  t =     0: kappa = 4: from |psi|^2 0.269, from the blurred 0.043 (sampling 0.036);
      clocks off by 0e+00 (median) | kappa = 0: from |psi|^2 0.269
  t =     1: kappa = 4: from |psi|^2 0.154, from the blurred 0.045 (sampling 0.044);
      clocks off by 2e-12 (median) | kappa = 0: from |psi|^2 0.299
  t =     5: kappa = 4: from |psi|^2 0.056, from the blurred 0.037 (sampling 0.033);
      clocks off by 1e-10 (median) | kappa = 0: from |psi|^2 0.593
  t =    20: kappa = 4: from |psi|^2 0.036, from the blurred 0.036 (sampling 0.033);
      clocks off by 4e-10 (median) | kappa = 0: from |psi|^2 0.614
  t =   100: kappa = 4: from |psi|^2 0.031, from the blurred 0.031 (sampling 0.032);
      clocks off by 2e-09 (median) | kappa = 0: from |psi|^2 0.615
  t =   500: kappa = 4: from |psi|^2 0.029, from the blurred 0.029 (sampling 0.032);
      clocks off by 8e-09 (median) | kappa = 0: from |psi|^2 0.615
=== Part D: does a result settle? ===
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
  push on particle 1 at q1 = 0.5, p1 = 0.3, t = 0, when particle 2 is at rest at -1.5,
      0, 1.5: +0.931 -0.059 -2.538
  20000 worlds at t = 1.5: rms change of q1 when particle 2 is in a well instead of
      free 0.304
  count of particle 1 - exact density of worlds: free 0.038, in a well 0.040 (sampling
      0.040)
```

---

## 13. Sources

- K. Husimi (1940), A. Royer (1985, 1989): see [`opposite_worlds.md`](opposite_worlds.md), §§15 and 17.5.
- G. García de Polavieja, *Phys. Lett. A* **220**, 303 (1996). [doi](https://doi.org/10.1016/0375-9601(96)00523-3). The push for one particle, OW17, motion in stationary states, nonlocal paths. Read in full.
- W. S. DeWitt and B. H. Feintzeig (2025). [2507.13593](https://arxiv.org/abs/2507.13593). Many particles guided by their own density in the space of Husimi's function; an attraction for an amplifier. Extracts read.
- P. D. Drummond and M. D. Reid, *Phys. Rev. Research* **2**, 033266 (2020). [1909.01798](https://arxiv.org/abs/1909.01798). Gain as the source of Born's rule. Extracts read.
- M. J. W. Hall, D.-A. Deckert and H. M. Wiseman, *Phys. Rev. X* **4**, 041013 (2014). [1402.6144](https://arxiv.org/abs/1402.6144). Many interacting worlds in configuration space.

The wider literature is in [`husimi_literature.md`](../supplement/husimi_literature.md). We did not see HW5, HW6(b) or HW7 in what we read there, and made no separate search for them.
