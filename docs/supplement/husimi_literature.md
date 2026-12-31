# Husimi's function as a density of worlds: the literature, read from Royer's side

**In step 32 the density of worlds is Husimi's function. Others have taken this function for the
density of something real since 1956, and in 1996 García de Polavieja gave it the very paths that worlds
have in step 32, for one particle guided by a wave. This note reviews that work: the equation of the
function, the paths, the Born rule, entanglement. Much of what we need is known. What we add is an ensemble
of real worlds that makes the wave, Royer's parity read from pairs of them, and one link: the
half-negative diffusion for which Drummond and Reid need conditions in the future is the push that García de
Polavieja found, and that acts in the present. The note also corrects a tempting picture: not
everything beyond Newton in the motion of worlds is quantum.**

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/husimi_literature.pdf)

0. [How to read this](#0-how-to-read-this)
1. [One experiment, two readings](#1-one-experiment-two-readings)
2. [Taking the function literally](#2-taking-the-function-literally)
3. [Its equation, and two kinds of correction](#3-its-equation-and-two-kinds-of-correction)
4. [Paths](#4-paths)
5. [Is the future needed?](#5-is-the-future-needed)
6. [The Born rule](#6-the-born-rule)
7. [Entanglement and Bell](#7-entanglement-and-bell)
8. [What this means for a step on Husimi worlds](#8-what-this-means-for-a-step-on-husimi-worlds)
9. [Verification](#9-verification)
10. [Sources, and how they were read](#10-sources-and-how-they-were-read)

## 0. How to read this

Written on 31 December 2026 at Bill Page's request, to prepare a possible new step of the ladder with the working name *Husimi Worlds with Many Particles* (HWMP). It continues §17 of step 32, [`opposite_worlds.md`](../analysis/opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function).

**What was read.** Royer's papers and García de Polavieja (1996) in full. Most of the others were read through extracts of their open versions, made with a question in mind, or as abstracts. §10 says which. So statements about other authors are this note's reading, and "we did not find" means only that.

**Symbols.** $`n(q, p) = \lvert\Phi\rvert^2`$ is the number of worlds per cell $`h`$, $`\theta = \arg\Phi`$ their clock, $`g`$ the partner packet, a real Gaussian with $`\sigma^2 = \hbar/2\sqrt{m\kappa}`$ in position. $`Q = n/h`$ is Husimi's function. $`c(q) = V''(q) - \kappa`$.

**Labels** HL1 to HL3. **Corrects** the credit for OW18 in step 32 (§6 here).

---

## 1. One experiment, two readings

Royer (1985) kicks a particle by $`-P`$, switches on a harmonic well centred at $`X`$, and asks for its level. With $`q_k`$ the chance of level $`k`$ (OW16),

```math
Q = \frac1h\,q_0 , \qquad W = \frac2h\,(q_0 - q_1 + q_2 - \cdots) .
```

The Husimi literature works with the first reading and does not mention the second in what we read. From Royer's side the two belong together: in step 32 worlds are distributed by the first, and pairs of worlds, through their clocks, give the second.

---

## 2. Taking the function literally

| | what is real | how many | what moves it |
|---|---|---|---|
| Bopp 1956 | points in phase space, as in statistical mechanics; waves are only the law of motion of the statistics | an ensemble | an equation for the density; no single paths |
| García de Polavieja 1996 | a wave on phase space, and a particle with a place and a momentum | one, as in Bohm | $`\dot q = p/m`$, and Newton's force with a push from the phase of the wave |
| Drummond & Reid 2020 | a configuration of fields | one: many are possible, only one exists | random, with conditions in the past and in the future |
| Friederich 2021, 2024; Friederich & Tyagi 2026 | a point in phase space at every time | one | left open; the work of Drummond is the candidate |
| step 32 | worlds, each a place in phase space with a clock | all of them | Newton and an exchange at one position |

- **Bopp came first.** He builds the density from displaced Gaussian packets, calls it the probability density in phase space, and derives its equation. He asks whether quantum mechanics is a special classical statistical mechanics. His answer is close to yes. What is special is that not every density can occur, only those that respect the uncertainty relation. That is our admissibility.
- **One or many.** For Drummond, Reid and Friederich the density states what we do not know about one configuration. In step 32 it is the density of a real ensemble. This is not Gibbs's ensemble of imagined copies, which do not act on each other: here every member is a world, and worlds interact. This matters below.
- **Which width?** Nearly every author meets the free parameter $`\kappa`$ (our OW-SP2). Friederich and Tyagi ask that free motion be classical, which fixes it for each free oscillator. That is our Corollary OW5: with $`\kappa = V''`$ worlds do not interact. For a potential whose curvature changes from place to place no value does it. García de Polavieja, following Torres-Vega and Frederick, holds that the equation on phase space selects the width. But it stays in his law of motion (his (12c)), and Appleby (1999) counts a family of theories with one parameter. We agree with Appleby.

---

## 3. Its equation, and two kinds of correction

Husimi's function does not obey Liouville's equation, even for a free particle or a harmonic oscillator, where Wigner's does. The equation is due to O'Connell and Wigner (1981). Takahashi (1989) says plainly that the extra terms for these linear systems come from the *smoothing* and are not a quantum effect.

Step 32 lets one see this in the motion of worlds. The exchange is $`R_\kappa(q, \hat s)`$ with $`\hat s = i\hbar\,\partial_p`$, and it splits into the parts even and odd in $`s`$.

- **The odd part** starts with $`\tfrac16V'''s^3`$. It is Wigner's residual up to a factor 2 (step 32, §7), and it alone changes the parity carried along Newton's path (OW1). **It is the quantum part of the motion.**
- **The even part** starts with $`\tfrac12c\,s^2`$. It changes no parity along Newton's path. **It keeps the packet in shape.**

**Proposition HL1 (curvature is a push; García de Polavieja 1996).** *For any amplitude $`\Phi`$, the part $`\tfrac12c\,\hat s^2`$ of the exchange changes the numbers as a flow in momentum with the velocity $`\hbar c\,\partial_p\theta`$:*

```math
\partial_t n\big|_{s^2} = -\,\partial_p\bigl(n\;\hbar c\,\partial_p\theta\bigr) .
```

*Proof.* $`-\tfrac i\hbar\,\tfrac c2\,\hat s^2\Phi = \tfrac{i\hbar c}2\,\partial_p^2\Phi`$. So $`\partial_t n = 2\,\mathrm{Re}(\Phi^*\,\tfrac{i\hbar c}2\,\partial_p^2\Phi) = -\hbar c\,\partial_p\,\mathrm{Im}(\Phi^*\partial_p\Phi)`$, and $`\mathrm{Im}(\Phi^*\partial_p\Phi) = n\,\partial_p\theta`$. $`\square`$

With a Gaussian packet this is in García de Polavieja's paper. His $`\lambda`$ is our $`\sqrt{m\kappa}`$ and his $`S`$ our $`\hbar\theta`$. The part of his force with $`r = 2`$ in (12b) is $`V''\,\partial_pS`$, and (12c) is $`-\kappa\,\partial_pS`$. Together they are the push $`\hbar c\,\partial_p\theta`$. What the proposition adds is that it holds for every packet.

It is the kinetic term of a Schrödinger equation in which momentum plays the part of position and $`1/c`$ that of the mass.

**How large are the parts?** The rate of change of $`n`$, for one state with two pulses in four potentials (Part B, $`\kappa = 4`$). Entries are rms sizes as a share of the whole. They do not add up to 1, because the parts partly cancel.

| | Newton | exchange, $`s^2`$ | higher even | odd |
|---|---|---|---|---|
| free particle | 1.09 | **0.59** | 0 | 0 |
| oscillator, $`V'' = 1`$ | 1.05 | **0.38** | 0 | 0 |
| oscillator, $`V'' = 4 = \kappa`$ | 1.00 | 0 | 0 | 0 |
| double well | 1.33 | **0.62** | 0.09 | 0.43 |

So it would be wrong to say that worlds move by classical mechanics but for a quantum residual tied to Wigner and parity. **Newton moves the worlds, the even part keeps the density of the ensemble Husimi's function, and the odd part changes the parity.** In the double well the second is the larger correction.

---

## 4. Paths

**The paths of step 32 were found in 1996.** García de Polavieja writes the amplitude $`\langle q, p\,|\,\psi\rangle = R\,e^{iS/\hbar}`$, splits its Schrödinger equation as Bohm did, and postulates (his (13) and (14))

```math
\dot q = \frac pm , \qquad \dot p = -V'(q) + Z(q, p, t) .
```

$`Z`$ is all that the exchange does to the numbers: every order of $`R_\kappa`$, summed in momentum at one position. By HL3 below, on a line this is the same motion as Newton with the pushes of OW9(a).

| | García de Polavieja 1996 | step 32 |
|---|---|---|
| what moves | one particle | every world |
| what guides it | a wave, real in itself | the worlds at the same position; the wave is rebuilt from them (OW11) |
| the phase | belongs to the wave | a clock of each world |
| packet | Gaussian; he needs its relations (7), (8), which are OW17, to get $`\dot q = p/m`$ | any even packet (OW4) |
| Wigner's function | only a remark on Wigner paths | from pairs of worlds |
| many particles | yes, and nonlocal | yes, and nonlocal (OW10) |
| measurement | left open, with two possibilities | pointers (OW18) |

His reason was the classical limit. In Bohm's theory the particle stands still in a stationary state. Here it moves, and for an oscillator with the matching packet it moves by Newton. He also studied the parabolic barrier. Our push gives his figure 2 (Part E).

An equation for a density does not fix paths. Any swirl can be added to a flow without changing the density. For Husimi's function this freedom is known as Skodje's gauge (Skodje, Rohrs and VanBuskirk 1989). García de Polavieja knew it, and called his choice the simplest. Zhdanov and Bondar (2020) show how strongly it changes the paths, and get Bohm's as one choice. Veronez and de Aguiar (2013, 2016) compute one flow in detail. They find that the zeros of $`Q`$ are saddles of it, each with a vortex beside it, and decline to speak of the paths of particles.

**Proposition HL3 (the flow of step 32).** *For one particle on a line and any potential:*

*(a) Newton and the pushes of OW9(a) are the only flow in which every world has $`\dot q = p/m`$ and nothing flows in or out at infinite momentum.*

*(b) The flow got by smoothing Wigner's differs from it by a swirl, $`\kappa\sigma^2\,(\partial_p n,\,-\partial_q n)`$, in the directions $`(q, p)`$.*

*Proof.* (a) With the flow in $`q`$ given, the equation of continuity fixes $`\partial_p J_p`$ at each $`q`$, and the condition at infinity fixes the constant (Lean: `flow_unique`). (b) Smoothing $`\tfrac pm W`$ gives $`\tfrac pm n + \tfrac1m\sigma_p^2\,\partial_p n`$ with $`\sigma_p^2 = \hbar^2/4\sigma^2 = m\kappa\sigma^2`$. The difference of two flows of the same density has no divergence, so its other component is $`-\kappa\sigma^2\,\partial_q n`$. $`\square`$

- **So asking that velocity be momentum over mass removes the gauge**, on a line. This turns García de Polavieja's simplest choice into the only one of its kind. In more dimensions the push keeps some freedom (OW-SP7, WB1).
- **The smoothed flow is hard to picture.** It is García de Polavieja's alternative (47), (48). For a coherent state of an oscillator the worlds then turn about its centre at half of Newton's rate (his (51), (52); Zhdanov and Bondar remark the same). The flow of step 32 with $`\kappa = V''`$ turns at Newton's.

**An objection.** Oliva, Kakofengitis and Steuernagel (2018) prove that anharmonic systems have no paths in phase space. The proof uses the velocity $`J/W`$, which is infinite where $`W`$ changes sign. It does not reach a density that is never negative. For Husimi's function they call paths implausible and give no proof. Ours are finite wherever $`n > 0`$. For a pure state and a Gaussian packet the zeros of $`n`$ are isolated points, as those of $`\psi`$ are for Bohm in two dimensions. García de Polavieja had already said that his paths escape the criticism of Wigner's.

**Computed paths.** Trahan and Wyatt (2003) and López, Martens and Donoso (2006) moved ensembles of interacting trajectories, the latter with Husimi's function because it is positive. The force on each comes from derivatives of the density, fitted to the ensemble. There are no clocks in what we read.

---

## 5. Is the future needed?

For a Gaussian packet and a pure state the clocks follow from the numbers (OW17). Put into HL1 this gives

**Proposition HL2 (the same push as a diffusion).** *For a pure state and a real Gaussian packet,*

```math
-\,\partial_p\bigl(n\;\hbar c\,\partial_p\theta\bigr) = c\,\sigma^2\,\frac{\partial^2 n}{\partial q\,\partial p} .
```

*It also holds for the total of several populations with the same packet.*

*Proof.* OW17, which is García de Polavieja's (8), says $`\hbar\,n\,\partial_p\theta = -\sigma^2\,\partial_q n`$. The right side is linear in $`n`$, so it adds. $`\square`$

The right side looks like a diffusion. But a mixed derivative is half a diffusion and half its opposite. In units of $`\sigma`$ and $`\hbar/2\sigma`$, along the two diagonals of phase space, it spreads the density in one direction and *sharpens* it in the other. Drummond (2021) proves that the equation of $`Q`$ has such a *traceless* diffusion for a wide class of quantum fields.

**What others make of it.** Sharpening is diffusion run backwards. So Drummond and Reid let one combination of the coordinates run from the past and the other from the future, and take the reversed causation as a feature of nature. Friederich and Tyagi (2026) examine this and name a gap: it is not proved that every $`Q`$ can be written as a mixture of such paths.

**A forward-time version with interacting particles.** DeWitt and Feintzeig (2025) replace the condition in the future by a guidance term, the slope of the logarithm of the density of position. They then obtain that term from $`N`$ particles that interact through their own smoothed density, and remark that this resembles the many interacting worlds of Hall, Deckert and Wiseman. Of what we found, this is the nearest to worlds distributed by Husimi's function. The differences, as we read the paper in extracts: the paths keep random noise; the derivation is for a diffusion without the mixed term, and the worked example is an amplifier; there is no phase or clock, and no link to parity. For the free particle they give Newton's term alone (their (10)). By HL2 a term $`-\kappa\sigma^2\,\partial_q\partial_p n`$ is missing there. Physically, a free packet spreads while the packet $`g`$ keeps its width. In Part B it is not small.

**The same term as a push.** By HL1 and HL2 it is an ordinary flow, the one García de Polavieja uses, though he does not speak of diffusion. In step 32 each world is pushed by the slope of the clocks around it. Nothing is random, and nothing is fixed in the future.

![Worlds in an amplifier](https://raw.githubusercontent.com/billpage/wpmw/output/figures/husimi_amplifier.png)

**Figure 1.** *An amplifier. In the inverted well $`V = -\tfrac12x^2`$ the quantity $`x + p`$ grows as $`e^t`$. The state is a superposition of $`x + p = -2`$ and $`+2`$ with weights 0.3 and 0.7. (a) Sixty worlds followed forward by Newton and the push of HL1, colored by where they end. (b) Counts of 20 000 worlds. At the start they show nothing of the two values. At $`t = 4`$ they lie on $`\rho`$.*

**A test (Part C).** Amplification is the case that Drummond and Reid use for measurement. Of 20 000 worlds, 0.699 end on the right, where the exact chance is 0.700 and the sampling error 0.003. The counts differ from $`\rho`$ by 0.018, with 0.020 expected from sampling. Newton alone gets the places wrong (1.2 in the same measure). For 4 % of the worlds the result is not the one that the sign of their own $`x + p`$ at the start would give.

> **What the future supplies in their model, the phase supplies in García de Polavieja's and the clocks in ours.** The price is that a world is not alone. Its push depends on the ensemble, that is, on the whole amplitude.

**Limits.** HL2 covers the quadratic part of the exchange, so it is complete only for quadratic potentials. Beyond that the rest of $`R_\kappa`$ pushes too, and OW7 to OW9 give the rule. The fields treated by Drummond are not particles in a potential, and we compare the form of the equations, not the theories. In Part C the slope of the clocks is computed from the exact amplitude and not from the worlds. The papers of Drummond, Reid and Friederich that we read do not discuss this motion, as far as our extracts show. DeWitt and Feintzeig cite García de Polavieja as a theory that theirs generalizes, without a comparison in detail.

---

## 6. The Born rule

The marginal of $`Q`$ is not $`\lvert\psi\rvert^2`$. Each author has to say why this is not seen.

- **García de Polavieja (1996)** leaves two possibilities. Either results follow the blurred density, which would differ slightly from quantum mechanics, or the measurement changes the system so that $`\lvert\psi\rvert^2`$ comes out. A detailed analysis he names as open.
- **Friederich (2021)** models an apparatus as a large oscillator and gets the right weights for regions of the pointer. He calls the mismatch for the particle itself worrying.
- **Drummond and Reid (2020), Reid and Drummond (2022)** use amplification. The value grows with the gain, and the blur stays as it was. So the blur vanishes from the result.
- **Friederich (2025)** defines observables so that averages over $`Q`$ are exact, and notes that the discrepancies are of the order of $`\hbar`$.

Proposition OW18 of step 32, that counting worlds by a pointer gives Born's probabilities as the gain grows, is the second argument in our setting. **It is not new, and step 32 now says so.** What differs is the meaning of the weights. For these authors they are the probabilities of the one real configuration. For worlds they are relative frequencies in an ensemble in which all results occur. That inherits the old question of every many-worlds theory, why a relative frequency should count as a probability (OW-SP8). A real density of worlds helps, because there is something to count.

---

## 7. Entanglement and Bell

**Entanglement does not come from the residual.** Two oscillators coupled by $`0.6\,x_1x_2`$ start in a product state. Wigner's function moves by Newton throughout, and the odd part of the exchange is zero. The purity of one particle falls from 1 to 0.89, 0.88 and 0.88 at $`t = 1, 2, 3`$ (Part D). Worlds become correlated by ordinary forces between the two world-particles of each world, and the ensemble in the phase space of configurations stops being a product.

**It can be seen in the density alone.** Gärttner, Haas and Noll (2023) derive tests of entanglement from $`Q`$, and find states for which their tests succeed where tests on marginals fail. For HWMP this means that entanglement is a visible property of the density of worlds. It is not hidden in the clocks.

**Bell.** At one time $`Q(q_1, p_1, q_2, p_2)`$ is a positive joint density of all four quantities. If results were read from these values, each side by its own rule, no Bell inequality could be violated. So a violation has to come from what happens *after* the settings are chosen.

- Drummond and Reid (2020) find the violation in their model by including the meters.
- Reid and Drummond (2023) trace it to the interference terms of $`Q`$. These do not show while only one setting is changed. They do when both are.
- Friederich and Tyagi (2026) conclude that local causality fails.

In step 32 the place where it fails is plain. The exchange acts between worlds at one *configuration*, so the push on one world-particle depends on the place of the other. A Bell test with worlds is in [`worlds_benchmarks.md`](worlds_benchmarks.md), §3: 2.6 where the exact value is 2.67 and the limit 2. It reads parities from *pairs* of worlds. A test by *counting* worlds after two amplifiers has not been done here.

---

## 8. What this means for a step on Husimi worlds

**Known, to be cited and not claimed:** the density as something real (Bopp); its equation and the smoothing terms (O'Connell and Wigner, Takahashi); the freedom of paths (Skodje); the paths of step 32 on a line, the push HL1, their extension to many particles and their nonlocality (García de Polavieja); the traceless diffusion (Drummond); many particles in the phase space of Husimi's function, guided forward in time by their own density (DeWitt and Feintzeig); the Born rule by amplification (Drummond and Reid, Friederich); clocks from numbers (OW17: García de Polavieja, and signal processing); tests of entanglement (Gärttner and others).

**Not found in this search:** many real worlds distributed by Husimi's function that make the whole wave, phase included; a clock owned by each; Royer's parity read from pairs of them; the split of the push into a part that keeps the packet in shape and a part that changes parity; and the identity of the traceless diffusion with the push (HL2).

**In one sentence:** HWMP is to García de Polavieja's theory what many interacting worlds (Hall, Deckert and Wiseman 2014) are to Bohm's, with clocks and with Royer's parity added.

**A sketch of the step.**

1. *Postulates.* A world is a configuration of $`N`$ particles with their momenta, and one clock. The worlds are distributed as $`\lvert\Phi\rvert^2`$.
2. *Motion.* Newton, the even part and the odd part, each with its meaning. Free flight and oscillators first.
3. *Reading.* Counts for amplified results. Pairs for parity, and so for $`W`$.
4. *Entanglement* as a property of the ensemble in configuration space, first without a residual and then with one.
5. *Bell by counting*, with two amplifiers and settings chosen late.

**Decisions that are the owner's.**

- *Is the clock a primitive variable, or a function of the density?* By OW17 the density $`n`$ alone fixes the clocks of a pure state. A closed theory for $`n`$, without clocks, is possible in principle. It would be nonlinear, and in it the slope of a logarithm has to be found where there are almost no worlds. With clocks the rule is linear.
- *What fixes $`\kappa`$?* HL1 gives the question a sharper form. $`\kappa`$ decides how much of the motion is Newton's and how much is the push that keeps the partner packet in shape.
- *One name or two?* The density is Husimi's only for a Gaussian packet. For another packet all of step 32 holds and the name does not.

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
