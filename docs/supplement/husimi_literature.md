# Husimi's function as a density of worlds: the literature, read from Royer's side

**In step 32 the density of worlds is Husimi's function. Since 1956 other authors have treated this
function as the density of something real, and in 1996 García de Polavieja gave a single particle,
guided by a wave, exactly the paths that worlds follow in step 32. This note reviews that work: the
equation obeyed by the function, the paths, the Born rule and entanglement. Much of what we need is
already known. What we add is an ensemble of real worlds that together make up the wave, Royer's parity
read from pairs of worlds, and one link between two earlier results: Drummond and Reid need conditions in
the future to handle a diffusion that is negative in one direction, and this diffusion is the same thing
as García de Polavieja's push, which acts in the present. The note also corrects a tempting picture: not
every departure from Newton's laws in the motion of worlds is a quantum effect.**

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/husimi_literature.pdf)

0. [How to read this](#0-how-to-read-this)
1. [One experiment, two distributions: Q and W](#1-one-experiment-two-distributions-q-and-w)
2. [Taking the function literally](#2-taking-the-function-literally)
3. [Its equation, and two kinds of correction](#3-its-equation-and-two-kinds-of-correction)
4. [Paths](#4-paths)
5. [Is the future needed?](#5-is-the-future-needed)
6. [The Born rule](#6-the-born-rule)
7. [Entanglement and Bell](#7-entanglement-and-bell)
8. [What this means for a new step on Husimi worlds](#8-what-this-means-for-a-new-step-on-husimi-worlds)
9. [Verification](#9-verification)
10. [Sources, and how they were read](#10-sources-and-how-they-were-read)

## 0. How to read this

Written on 31 December 2026 at Bill Page's request, to prepare a possible new step of the ladder with the working name *Husimi Worlds with Many Particles* (HWMP). It continues §17 of step 32, [`opposite_worlds.md`](../analysis/opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function).

**What was read.** Royer's papers and García de Polavieja (1996) were read in full. Most of the other works were read only as abstracts, or as extracts of their openly available versions chosen to answer a particular question; §10 says which. Statements about other authors are therefore this note's interpretation, and "we did not find" means no more than that.

**Symbols.** $`n(q, p) = \lvert\Phi\rvert^2`$ is the density of worlds, counted per cell of area $`h`$, and $`\theta = \arg\Phi`$ is the reading of their clocks. The partner packet $`g`$ is a real Gaussian with variance $`\sigma^2 = \hbar/2\sqrt{m\kappa}`$ in position. $`Q = n/h`$ is Husimi's function. $`c(q) = V''(q) - \kappa`$.

**Labels** HL1 to HL3. **Corrects** the credit for OW18 in step 32 (§6 here).

---

## 1. One experiment, two distributions: Q and W

Royer (1985) imagines giving a particle an impulse $`-P`$, then switching on a harmonic well centred at $`X`$ and measuring which energy level of the well the particle is in. Both Husimi's function $`Q`$ and Wigner's function $`W`$ follow from the results. If $`q_k`$ is the probability of finding level $`k`$ (step 32, OW16), then at the point $`(X, P)`$

```math
Q = \frac1h\,q_0 , \qquad W = \frac2h\,(q_0 - q_1 + q_2 - \cdots) .
```

$`Q`$ uses only the lowest level, and $`W`$ uses all of them. The Husimi literature, as far as we read it, works with $`Q`$ and does not mention the formula for $`W`$. Royer uses both, and so does this project: in step 32 worlds are distributed according to $`Q`$, while pairs of worlds, through their clocks, give $`W`$.

---

## 2. Taking the function literally

| | what is real | how many of them | what moves it |
|---|---|---|---|
| Bopp 1956 | points in phase space, as in statistical mechanics; waves are only the law of motion of the statistics | an ensemble | an equation for the density; no single paths |
| García de Polavieja 1996 | a wave on phase space, and a particle with a place and a momentum | one, as in Bohm | $`\dot q = p/m`$, and Newton's force with a push from the phase of the wave |
| Drummond & Reid 2020 | a configuration of fields | one: many are possible, only one exists | random, with conditions in the past and in the future |
| Friederich 2021, 2024; Friederich & Tyagi 2026 | a point in phase space at every time | one | left open; the work of Drummond is the candidate |
| step 32 | worlds, each a place in phase space with a clock | all of them | Newton and an exchange at one position |

- **Bopp came first.** He builds the density from displaced Gaussian packets, calls it the probability density in phase space, and derives the equation it obeys. He asks whether quantum mechanics is a special kind of classical statistical mechanics, and his answer is close to yes. What makes it special is that not every density can occur, only those that respect the uncertainty relation. In our terms, only those densities are admissible.
- **One or many.** For Drummond, Reid and Friederich the density expresses our ignorance about a single configuration. In step 32 it is the density of a real ensemble. This is not Gibbs's ensemble of imagined copies, which do not act on each other: here every member is a world, and the worlds interact. The difference matters below.
- **Which width for the packet?** Nearly every author meets the free parameter $`\kappa`$, which sets the width of the Gaussian (our open item OW-SP2). Friederich and Tyagi require that uncoupled oscillators move classically, which fixes $`\kappa`$ for each oscillator. This is our Corollary OW5: with $`\kappa = V''`$ worlds do not interact. If the curvature $`V''`$ varies from place to place, no single value of $`\kappa`$ achieves this. García de Polavieja, following Torres-Vega and Frederick, holds that the equation on phase space itself selects the width. But the parameter remains in his law of motion (his (12c)), and Appleby (1999) counts these as a one-parameter family of theories. We agree with Appleby.

---

## 3. Its equation, and two kinds of correction

For a free particle or a harmonic oscillator Wigner's function obeys Liouville's equation, but Husimi's function does not. The equation it does obey is due to O'Connell and Wigner (1981). Takahashi (1989) says plainly that for these linear systems the extra terms come from the *smoothing* and are not a quantum effect.

In step 32 this can be seen in the motion of the worlds. Everything beyond Newton's motion is in the exchange term $`R_\kappa(q, \hat s)`$, with $`\hat s = i\hbar\,\partial_p`$, which splits into a part even in $`s`$ and a part odd in $`s`$.

- **The odd part** starts with $`\tfrac16V'''s^3`$. As a function it is Wigner's residual up to a factor 2 (step 32, §7), but the rule evaluates it at the displacement $`s`$ of the partner and not at the half chord between two worlds. It is absent when $`V''' = 0`$.
- **The even part** starts with $`\tfrac12c\,s^2`$. For a quadratic potential it is the whole exchange, it leaves the parity carried along Newton's path unchanged, and **its job is to keep the partner packet in shape.**

**Proposition HL1 (curvature is a push; García de Polavieja 1996).** *For any amplitude $`\Phi`$, the part $`\tfrac12c\,\hat s^2`$ of the exchange changes the density of worlds in the same way as a flow in momentum with the velocity $`\hbar c\,\partial_p\theta`$:*

```math
\partial_t n\big|_{s^2} = -\,\partial_p\bigl(n\;\hbar c\,\partial_p\theta\bigr) .
```

*Proof.* $`-\tfrac i\hbar\,\tfrac c2\,\hat s^2\Phi = \tfrac{i\hbar c}2\,\partial_p^2\Phi`$. So $`\partial_t n = 2\,\mathrm{Re}(\Phi^*\,\tfrac{i\hbar c}2\,\partial_p^2\Phi) = -\hbar c\,\partial_p\,\mathrm{Im}(\Phi^*\partial_p\Phi)`$, and $`\mathrm{Im}(\Phi^*\partial_p\Phi) = n\,\partial_p\theta`$. $`\square`$

For a Gaussian packet this result is already in García de Polavieja's paper. His $`\lambda`$ is our $`\sqrt{m\kappa}`$ and his $`S`$ is our $`\hbar\theta`$. The $`r = 2`$ term of the force in his (12b) is $`V''\,\partial_pS`$, and his (12c) is $`-\kappa\,\partial_pS`$. Together they make the push $`\hbar c\,\partial_p\theta`$. The proposition adds only that the result holds for every packet.

In form, this part of the exchange is the kinetic term of a Schrödinger equation in which momentum plays the role of position and $`1/c`$ the role of the mass.

**How large are the parts?** The table splits the rate of change of $`n`$ into its parts, for one state with two pulses in each of four potentials (Part B, $`\kappa = 4`$). Each entry is the rms size of a part relative to the rms size of the total. A row need not add up to 1, because the parts partly cancel.

| | Newton | exchange, $`s^2`$ | higher even | odd |
|---|---|---|---|---|
| free particle | 1.09 | **0.59** | 0 | 0 |
| oscillator, $`V'' = 1`$ | 1.05 | **0.38** | 0 | 0 |
| oscillator, $`V'' = 4 = \kappa`$ | 1.00 | 0 | 0 | 0 |
| double well | 1.33 | **0.62** | 0.09 | 0.43 |

So it would be wrong to say that worlds obey classical mechanics apart from a quantum residual connected with Wigner's function and parity. There are three contributions: **Newton's laws move the worlds, and the even and the odd part of the exchange together keep their density equal to Husimi's function.** In the double well the even part is a larger correction than the odd part.

**Corrected on 1 January 2027.** An earlier version of this section said that the odd part alone changes the parity and is the quantum part of the motion. That was wrong. The parity belongs to pairs of worlds. All parts of the rule contribute to its change, mainly the clocks, and for a cubic potential the direct share of the odd part is zero. See step 34 ([`quantum_residual.md`](../analysis/quantum_residual.md), Propositions QR4 and QR5).

---

## 4. Paths

**The paths of step 32 were found in 1996.** García de Polavieja writes the amplitude $`\langle q, p\,|\,\psi\rangle = R\,e^{iS/\hbar}`$, splits its Schrödinger equation as Bohm did, and postulates (his (13) and (14))

```math
\dot q = \frac pm , \qquad \dot p = -V'(q) + Z(q, p, t) .
```

The force $`Z`$ accounts for the whole effect of the exchange on the density of worlds: all orders of $`R_\kappa`$, summed over momentum at each position. By HL3 below, for motion on a line this is the same as Newton's motion with the pushes of OW9(a).

| | García de Polavieja 1996 | step 32 |
|---|---|---|
| what moves | one particle | every world |
| what guides it | a wave, real in itself | the worlds at the same position; the wave is rebuilt from them (OW11) |
| the phase | belongs to the wave | a clock of each world |
| packet | Gaussian; he needs its relations (7), (8), which are OW17, to get $`\dot q = p/m`$ | any even packet (OW4) |
| Wigner's function | only a remark on Wigner paths | from pairs of worlds |
| many particles | yes, and nonlocal | yes, and nonlocal (OW10) |
| measurement | left open, with two possibilities | pointers (OW18) |

His motivation was the classical limit. In Bohm's theory a particle in a stationary state with a real wave function stands still. Here it moves, and for an oscillator with the matching packet it moves according to Newton. He also studied a parabolic barrier, and our push reproduces his figure 2 (Part E).

An equation for a density does not determine the paths, because any circulating (divergence-free) current can be added to the flow without changing the density. For Husimi's function this freedom is known as Skodje's gauge (Skodje, Rohrs and VanBuskirk 1989). García de Polavieja knew of it and called his choice the simplest. Zhdanov and Bondar (2020) show how strongly the choice affects the paths, and obtain Bohm's paths as one case. Veronez and de Aguiar (2013, 2016) study one such flow in detail. They find that each zero of $`Q`$ is a saddle point of the flow with a vortex beside it, and they decline to call the flow lines paths of particles.

**Proposition HL3 (the flow of step 32).** *For one particle on a line and any potential:*

*(a) Newton and the pushes of OW9(a) are the only flow in which every world has $`\dot q = p/m`$ and nothing flows in or out at infinite momentum.*

*(b) The flow got by smoothing Wigner's differs from it by a swirl, $`\kappa\sigma^2\,(\partial_p n,\,-\partial_q n)`$, in the directions $`(q, p)`$.*

*Proof.* (a) With the flow in $`q`$ given, the equation of continuity fixes $`\partial_p J_p`$ at each $`q`$, and the condition at infinity fixes the constant (Lean: `flow_unique`). (b) Smoothing $`\tfrac pm W`$ gives $`\tfrac pm n + \tfrac1m\sigma_p^2\,\partial_p n`$ with $`\sigma_p^2 = \hbar^2/4\sigma^2 = m\kappa\sigma^2`$. The difference of two flows of the same density has no divergence, so its other component is $`-\kappa\sigma^2\,\partial_q n`$. $`\square`$

- **So on a line, requiring velocity to equal momentum over mass removes the gauge freedom.** García de Polavieja's "simplest" choice is then the only one that satisfies this requirement. In more dimensions some freedom remains in the push (OW-SP7, WB1).
- **The smoothed flow is physically odd.** It is the alternative that García de Polavieja gives in (47), (48). For a coherent state of an oscillator, its worlds circle the centre of the state at half the Newtonian frequency (his (51), (52); Zhdanov and Bondar remark the same). In the flow of step 32 with $`\kappa = V''`$ they circle at the Newtonian frequency.

**An objection.** Oliva, Kakofengitis and Steuernagel (2018) prove that anharmonic systems have no trajectories in phase space. Their proof relies on the velocity $`J/W`$, which diverges where $`W`$ changes sign, so it does not apply to a density that is never negative. For Husimi's function they call trajectories implausible but give no proof. Our velocities are finite wherever $`n > 0`$. For a pure state and a Gaussian packet the zeros of $`n`$ are isolated points, like the zeros of $`\psi`$ in Bohm's theory in two dimensions. García de Polavieja had already noted that his paths escape the criticism levelled at paths built on Wigner's function.

**Numerical trajectory methods.** Trahan and Wyatt (2003) and López, Martens and Donoso (2006) propagated ensembles of interacting trajectories; the latter used Husimi's function because it is non-negative. The force on each trajectory is computed from derivatives of the density, which is fitted to the ensemble. In what we read there are no clocks (phases).

---

## 5. Is the future needed?

For a Gaussian packet and a pure state, the density of worlds determines the clocks (OW17). Substituting this into HL1 gives

**Proposition HL2 (the same push as a diffusion).** *For a pure state and a real Gaussian packet,*

```math
-\,\partial_p\bigl(n\;\hbar c\,\partial_p\theta\bigr) = c\,\sigma^2\,\frac{\partial^2 n}{\partial q\,\partial p} .
```

*It also holds for the total density of several populations that share the same packet.*

*Proof.* OW17, which is García de Polavieja's (8), says $`\hbar\,n\,\partial_p\theta = -\sigma^2\,\partial_q n`$. The right side is linear in $`n`$, so the contributions of several populations add. $`\square`$

The right side looks like a diffusion term, but a mixed derivative is a diffusion with a positive coefficient in one direction and a negative coefficient in another. Measured in units of $`\sigma`$ in position and $`\hbar/2\sigma`$ in momentum, it spreads the density along one diagonal of phase space and *sharpens* it along the other. Drummond (2021) proves that for a wide class of quantum fields the equation for $`Q`$ has a diffusion of this *traceless* kind.

**How others interpret it.** Sharpening is diffusion run backwards in time. Drummond and Reid therefore evolve one combination of coordinates forwards from an initial condition and the other backwards from a final condition, and they regard this retrocausality as a feature of nature. Friederich and Tyagi (2026) examine the proposal and point to a gap: it has not been proved that every $`Q`$ can be written as a mixture of such paths.

**A forward-time version with interacting particles.** DeWitt and Feintzeig (2025) replace the final condition by a guidance term, the gradient of the logarithm of the position density. They then obtain that term from $`N`$ particles that interact through their own smoothed density, and remark that this resembles the many interacting worlds of Hall, Deckert and Wiseman. Of the work we found, this comes closest to worlds distributed according to Husimi's function. As we read the extracts of the paper, it differs in these ways: the paths remain random; the derivation assumes a diffusion without the mixed term, and the worked example is an amplifier; and there is no phase or clock and no link to parity. For the free particle their equation (10) contains only Newton's term. By HL2 a term $`-\kappa\sigma^2\,\partial_q\partial_p n`$ is missing there. Physically, that term is needed because a free wave packet spreads while the partner packet $`g`$ keeps its width. Part B shows that it is not small.

**The same term as a push.** HL1 and HL2 show that this apparent diffusion is an ordinary flow. It is the flow that García de Polavieja uses, although he does not speak of diffusion. In step 32 each world is pushed according to how the clock readings around it vary with momentum. Nothing is random, and no condition is imposed in the future.

![Worlds in an amplifier](https://raw.githubusercontent.com/billpage/wpmw/output/figures/husimi_amplifier.png)

**Figure 1.** *An amplifier. In the inverted well $`V = -\tfrac12x^2`$ the quantity $`x + p`$ grows as $`e^t`$. The state is a superposition of $`x + p = -2`$ and $`+2`$ with weights 0.3 and 0.7. (a) Sixty worlds followed forward by Newton and the push of HL1, colored by where they end. (b) Counts of 20 000 worlds. At the start they show nothing of the two values. At $`t = 4`$ they lie on $`\rho`$.*

**A test (Part C).** Drummond and Reid use amplification to model measurement, so we test that case. Of 20 000 worlds, a fraction 0.699 end on the right; the exact probability is 0.700 and the sampling error 0.003. The histogram of final positions differs from $`\rho`$ by 0.018, where sampling alone would give 0.020. With Newton's laws alone the final positions come out wrong (a difference of 1.2 by the same measure). For 4 % of the worlds the result differs from the one that the sign of their own $`x + p`$ at the start would predict.

> **The information that the final condition supplies in their model is supplied by the phase in García de Polavieja's and by the clocks in ours.** The price is that no world evolves on its own: the push on it depends on the ensemble, that is, on the whole amplitude.

**Limitations.** HL2 covers only the quadratic part of the exchange, so it is the whole story only for quadratic potentials. For other potentials the rest of $`R_\kappa`$ also pushes, according to OW7 to OW9. Drummond treats quantum fields, not particles in a potential, so we compare the form of the equations and not the theories themselves. In Part C the variation of the clocks is computed from the exact amplitude, not from the worlds. As far as our extracts show, the papers of Drummond, Reid and Friederich that we read do not discuss García de Polavieja's motion. DeWitt and Feintzeig cite him, saying that their theory generalizes his, but give no detailed comparison.

---

## 6. The Born rule

The position marginal of $`Q`$ is a blurred version of $`\lvert\psi\rvert^2`$, not $`\lvert\psi\rvert^2`$ itself. Anyone who takes $`Q`$ as real has to explain why the blur is not observed.

- **García de Polavieja (1996)** leaves two possibilities. Either measured results follow the blurred density, which would differ slightly from quantum mechanics, or the measurement changes the system so that the results follow $`\lvert\psi\rvert^2`$. He names a detailed analysis as an open problem.
- **Friederich (2021)** models the apparatus as a large oscillator and obtains the correct probabilities for the regions in which the pointer can be found. He calls the remaining mismatch for the particle itself worrying.
- **Drummond and Reid (2020), Reid and Drummond (2022)** use amplification. The measured quantity grows with the gain while the blur stays the same size, so relative to the result the blur becomes negligible.
- **Friederich (2025)** defines observables so that averages over $`Q`$ are exact, and notes that the discrepancies are of the order of $`\hbar`$.

Proposition OW18 of step 32 says that counting worlds according to where their pointer is gives Born's probabilities as the gain grows. This is the amplification argument applied to worlds. **It is not new, and step 32 now says so.** What differs is the meaning of the numbers. For these authors they are probabilities for the one real configuration. For worlds they are relative frequencies in an ensemble in which every result occurs. This raises the old question that faces every many-worlds theory: why should a relative frequency count as a probability (OW-SP8)? A real density of worlds helps, because there is something to count.

---

## 7. Entanglement and Bell

**Entanglement does not require the quantum residual.** Take two oscillators coupled by $`0.6\,x_1x_2`$, starting in a product state. Wigner's function obeys Liouville's equation throughout, and the odd part of the exchange is zero. Yet the purity of one particle falls from 1 to 0.89, 0.88 and 0.88 at $`t = 1, 2, 3`$ (Part D). The two world-particles in each world become correlated through ordinary forces, and the density of worlds in the joint phase space is no longer a product.

**It can be detected from the density alone.** Gärttner, Haas and Noll (2023) derive criteria for entanglement based on $`Q`$, and find states that these detect although criteria based on marginal distributions do not. For HWMP this means that entanglement is a visible property of the density of worlds and is not hidden in the clocks.

**Bell.** At any one time $`Q(q_1, p_1, q_2, p_2)`$ is a non-negative joint density of all four variables. If each observer's result were determined by these values together with that observer's own setting, no Bell inequality could be violated. So a violation must arise from what happens *after* the settings are chosen.

- Drummond and Reid (2020) find the violation in their model by including the meters.
- Reid and Drummond (2023) trace it to the interference terms of $`Q`$, which have no observable effect when only one setting is changed but do when both are changed.
- Friederich and Tyagi (2026) conclude that local causality fails.

In step 32 it is clear where locality fails. The exchange acts between worlds at the same *configuration*, so the push on one world-particle depends on the position of the other. A Bell test with worlds is reported in [`worlds_benchmarks.md`](worlds_benchmarks.md), §3: it gives 2.6, where the exact value is 2.67 and the local bound is 2. That test obtains parities from *pairs* of worlds. We have not yet done a test by *counting* worlds after two amplifiers.

---

## 8. What this means for a new step on Husimi worlds

**Already known, to be cited and not claimed:** the density as something real (Bopp); its equation and the terms due to smoothing (O'Connell and Wigner, Takahashi); the non-uniqueness of paths (Skodje); the paths of step 32 on a line, the push HL1, their extension to many particles and their nonlocality (García de Polavieja); the traceless diffusion (Drummond); many particles in the phase space of Husimi's function, guided forward in time by their own density (DeWitt and Feintzeig); the Born rule by amplification (Drummond and Reid, Friederich); clocks determined by the density of worlds (OW17: García de Polavieja, and signal processing); tests of entanglement (Gärttner and others).

**Not found in this search:** many real worlds distributed according to Husimi's function that together make up the whole wave, phase included; a separate clock carried by each world; Royer's parity read from pairs of worlds; the division of the exchange into a part that keeps the packet in shape and a part that changes parity; and the identification of the traceless diffusion with the push (HL2).

**In one sentence:** HWMP is to García de Polavieja's theory what many interacting worlds (Hall, Deckert and Wiseman 2014) are to Bohm's, with clocks and with Royer's parity added.

**A sketch of the step.**

1. *Postulates.* A world is a configuration of $`N`$ particles with their momenta, together with one clock. The worlds are distributed as $`\lvert\Phi\rvert^2`$.
2. *Motion.* Newton's laws, the even part and the odd part, each with its physical meaning. Free flight and oscillators come first.
3. *Observable results.* Counting worlds, for amplified results; pairing worlds, for parity and hence $`W`$.
4. *Entanglement* as a property of the ensemble in configuration space, first without a residual and then with one.
5. *Bell by counting*, with two amplifiers and settings chosen late.

**Decisions that are the owner's.**

- *Is the clock a primitive variable, or a function of the density?* By OW17 the density $`n`$ alone determines the clocks of a pure state, so a closed theory for $`n`$ without clocks is possible in principle. Such a theory would be nonlinear, and it would need the gradient of $`\ln n`$ in regions where there are almost no worlds. With clocks the evolution law is linear.
- *What fixes $`\kappa`$?* HL1 sharpens this question: $`\kappa`$ determines how much of the motion is due to Newton's laws and how much to the push that keeps the partner packet in shape.
- *One name or two?* The density is Husimi's function only for a Gaussian packet. With another packet everything in step 32 still holds, but the name no longer applies.

**Update, 1 January 2027.** Bill Page decided two of these questions on 31 December 2026, and left one open. The list above is kept as it was written.

- *The clock* of a world is a primitive variable. It is not computed from the density of worlds, although for a pure state it could be (OW17).
- *The name* "Husimi worlds" is used for the general class, with any partner packet that keeps its shape. Where a statement needs Husimi's function in the strict sense, that is, a Gaussian packet, this is to be said.
- *What fixes $`\kappa`$* remains open. The hope is to fix it later, by analysis or by a physical assumption.

The step sketched here has since been drafted as step 33, [*Husimi worlds*](../analysis/husimi_worlds.md).

---

## 9. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/HusimiFlow.lean`, commit `6e3f95a`, 31 December 2026, target `Wpmw.HusimiFlow`, status ok (build log `20261231-101810-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20261231-101855-husimi-flow-axioms`).

| result | theorem | what it says |
|---|---|---|
| HL1 | `push_from_curvature` | for $`\Phi = u + iv`$ at one position, $`2\,\mathrm{Re}(\Phi^*\,\tfrac{i\hbar c}2\,\Phi'')`$ is minus the derivative of $`\hbar c\,(uv' - vu')`$ |
| HL1 | `slope_of_clock` | $`uv' - vu' = r^2\theta'`$ for $`u = r\cos\theta`$, $`v = r\sin\theta`$ |
| HL2 | `push_is_diffusion` | with the clock of OW17 the flow is $`-c\,\sigma^2\,\partial_q n`$ |
| HL3(a) | `flow_unique` | two flows with the same slope in $`p`$ that agree at one $`p`$ are equal. The condition at infinity is replaced by agreement at a point |

HL3(b) is checked in SymPy (no divergence) and proved in the text. Part E checks García de Polavieja's (7), (8) and (12c) against OW17 and HL1, and follows his barrier trajectory: $`\ln q`$ goes from $`-2.30`$ to 2.02 at $`t = 5`$, where his figure shows about 2.05 as read by eye, and Newton gives 2.70 in both.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_husimi_literature.py`, commit `8b2f4a2`, 31 December 2026, one minute. Part A is exact. The rest is numerical, with $`\hbar = m = 1`$ and fixed seeds.

```text
=== Part A: exact identities (SymPy) ===
  HL1  d_t n + d_p(hbar c n d_p theta) = 0
  HL2  -d_p(hbar c n d_p theta) - c sigma^2 d_q d_p n, with OW17 = 0
  HL2  the same from Liouville's equation for W, smoothed (Fourier side) = 0
  HL3  smoothed Wigner flow minus that of step 32: d_q(kappa sigma^2 d_p n) +
      d_p(-kappa sigma^2 d_q n) = 0
=== Part B: rate of change of the number of worlds at t = 0.4, kappa = 4; rms over
      phase space, share of the whole ===
  free                 Newton 1.091
      | exchange: s^2 0.591, higher even 0.000, odd 0.000 | sum - whole 3e-14
      | s^2 part - diffusion 1e-14
  oscillator, V'' = 1  Newton 1.046
      | exchange: s^2 0.382, higher even 0.000, odd 0.000 | sum - whole 3e-14
      | s^2 part - diffusion 8e-15
  oscillator, V'' = 4  Newton 1.000
      | exchange: s^2 0.000, higher even 0.000, odd 0.000 | sum - whole 2e-14
      | s^2 part - diffusion 0e+00
  double well          Newton 1.325
      | exchange: s^2 0.623, higher even 0.093, odd 0.433 | sum - whole 2e-14
      | s^2 part - diffusion 1e-14
=== Part C: an amplifier, V = -x^2/2; x + p = -2 or +2 with weights 0.3 and 0.7;
      worlds move forward only ===
  Newton and push: 20000 worlds; found on the right at the start 0.568, at t = 4
      0.699 (exact 0.700, sampling 0.003);
      count - rho at t = 4: 0.018 (sampling 0.020); sign of x + p at the start
      differs from the result for 0.041
  Newton alone   : 20000 worlds; found on the right at the start 0.568, at t = 4
      0.681 (exact 0.700, sampling 0.003);
      count - rho at t = 4: 1.215 (sampling 0.020); sign of x + p at the start
      differs from the result for 0.000
=== Part D: two oscillators V = (x1^2 + x2^2)/2 + 0.6 x1 x2, product ground state at
      the start ===
  purity of one particle  t = 0: 1.0000, t = 1: 0.8944, t = 2: 0.8849, t = 3: 0.8829 
      (W moves by Newton throughout)
=== Part E: Garcia de Polavieja 1996 ===
  (7) - OW17: 0 | (8) - OW17: 0 | r = 2 term of (12b) + (12c) - HL1: 0
  parabolic barrier, start (0.1, 0.1): ln q at t = 0 ... 5, Newton -2.30 -1.30 -0.30
      +0.70 +1.70 +2.70
                                                    with the push -2.30 -1.53 -0.77
      +0.10 +1.04 +2.02
  the same from (0.01, 0.01): at t = 0 -4.61, at t = 5 -0.28; growth rate at the end
      0.978
=== Part F: figure ===
```

---

## 10. Sources, and how they were read

**In full.**

- Royer (1985, 1989), listed in [`signs_as_parities.md`](signs_as_parities.md).
- G. García de Polavieja, "A causal quantum theory in phase space," *Phys. Lett. A* **220**, 303 (1996). [doi](https://doi.org/10.1016/0375-9601(96)00523-3). The start of the trajectory in his figure 2 is given as 0.01, but the axis begins at $`\ln 0.1`$. Near the origin the motion is linear, so this only shifts the curves.

**Through extracts of the open version.**

- F. Bopp, *Ann. Inst. H. Poincaré* **15**, 81 (1956). [numdam](https://www.numdam.org/item/AIHP_1956__15_2_81_0/)
- K. Takahashi, *Prog. Theor. Phys. Suppl.* **98**, 109 (1989).
- D. M. Appleby, "Generic Bohmian trajectories of an isolated particle" (1999). [quant-ph/9905003](https://arxiv.org/abs/quant-ph/9905003).
- M. Veronez and M. A. M. de Aguiar, *J. Phys. A* **49**, 065301 (2016). [1507.07867](https://arxiv.org/abs/1507.07867). Of their paper of 2013 (*J. Phys. A* **46**, 485304, [1306.1502](https://arxiv.org/abs/1306.1502)) the abstract.
- M. Oliva, D. Kakofengitis and O. Steuernagel, *Physica A* **502**, 201 (2018). [1611.03303](https://arxiv.org/abs/1611.03303)
- P. D. Drummond and M. D. Reid, *Phys. Rev. Research* **2**, 033266 (2020). [1909.01798](https://arxiv.org/abs/1909.01798)
- D. V. Zhdanov and D. I. Bondar, "Quantum and semiclassical dynamics as fluid theories where gauge matters" (2020). [2007.14691](https://arxiv.org/abs/2007.14691)
- P. D. Drummond, *Phys. Rev. Research* **3**, 013240 (2021). [1910.00001](https://arxiv.org/abs/1910.00001)
- S. Friederich, "Introducing the Q-based interpretation of quantum theory" (2021, published 2024). [2106.13502](https://arxiv.org/abs/2106.13502)
- M. D. Reid and P. D. Drummond, "Forward-backward stochastic simulations" (2022). [2205.06070](https://arxiv.org/abs/2205.06070)
- M. D. Reid and P. D. Drummond, "Hidden causal loops, macroscopic realism and Einstein-Podolsky-Rosen-Bell correlations" (2023). [2303.02373](https://arxiv.org/abs/2303.02373). Authors and full title to be confirmed.
- W. S. DeWitt and B. H. Feintzeig, "Forward-time equivalent of a 'retrocausal' diffusion hidden variable model for quantum mechanics" (2025). [2507.13593](https://arxiv.org/abs/2507.13593)
- S. Friederich, "Sharp values for all dynamical variables via Anti-Wick quantization" (2025). [2512.07616](https://arxiv.org/abs/2512.07616)
- S. Friederich and M. Tyagi, "Can quantum field theory be recovered from time-symmetric stochastic mechanics?", Parts I and II (2026). [2603.20399](https://arxiv.org/abs/2603.20399), [2603.28983](https://arxiv.org/abs/2603.28983)

**Abstract only, or cited through others.**

- R. F. O'Connell and E. P. Wigner, *Phys. Lett. A* **85**, 121 (1981). Cited through [1011.3508](https://arxiv.org/abs/1011.3508), which credits them with the equation.
- R. T. Skodje, H. W. Rohrs and J. VanBuskirk, *Phys. Rev. A* **40**, 2894 (1989). Through Zhdanov and Bondar.
- G. García de Polavieja, *Found. Phys.* **26** (1996), on the classical limit. Abstract. He also cites a paper with M. S. Child on the instability of these flux lines, then submitted, which we have not seen.
- C. J. Trahan and R. E. Wyatt, *J. Chem. Phys.* **119**, 7017 (2003).
- H. López, C. C. Martens and A. Donoso, *J. Chem. Phys.* **125**, 154111 (2006).
- M. Gärttner, T. Haas and J. Noll, *Phys. Rev. A* **108**, 042410 (2023). [2211.17165](https://arxiv.org/abs/2211.17165)
