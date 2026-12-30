# Worlds with clocks put to the test: benchmarks, two particles, and more

**The rule of step 32 is run with single worlds, each with its own clock, on problems that others
have used as tests, and on two particles that meet and become entangled. With 10 000 worlds the
return probabilities agree with the exact ones to better than one part in a hundred, chaos and
tunnelling included, and the two particles violate Bell's inequality by the right
amount. In each world the two world-particles either pass or bounce, and the world has
one clock. The last part says how the number of worlds grows with the number of particles. It about
doubles with every degree of freedom, at the least, so the model is a picture for a few particles and
not a way to compute many.**

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/worlds_benchmarks.pdf)

0. [How to read this](#0-how-to-read-this)
1. [Two degrees of freedom: how well did it work?](#1-two-degrees-of-freedom-how-well-did-it-work)
2. [All five benchmarks](#2-all-five-benchmarks)
3. [Two particles that meet](#3-two-particles-that-meet)
4. [More particles: how many worlds?](#4-more-particles-how-many-worlds)
5. [What this says about the model](#5-what-this-says-about-the-model)
6. [Verification](#6-verification)

## 0. How to read this

A companion to step 32, [`opposite_worlds.md`](../analysis/opposite_worlds.md), written on 30 December 2026 at Bill Page's request. The aim of this work is a picture of what the worlds do, accurate and with a clear ontology. Speed matters only so far as it lets us run the picture. So the question here is not whether the model is a good numerical method. It is whether the picture stays right when the problem is hard, and where it stops being practical.

**The rule**, from §16 of step 32, in three lines. Each world has a place $`(q, p)`$ in phase space and a clock $`\theta`$ of its own.

1. It moves by Newton, and its clock runs at the rate $`\mathcal L/\hbar`$.
2. The worlds together make a wave, their *company*, rebuilt from them at every step: $`\hat\psi(x) = \frac1N \sum_k e^{i\theta_k}\, n_k^{-1/2}\, g(x - q_k)\, e^{ip_k(x - q_k)/\hbar}`$.
3. Worlds at the same position push each other's momentum, and turn each other's clock, as the company says.

$`g`$ is a bell-shaped packet of about one cell $`h`$, and $`n_k`$ is the density of worlds at the place of world $`k`$. The tutorial [`pairs_of_worlds.md`](pairs_of_worlds.md), §6, prints a program. The exact solution is used for the start and for the comparison, and nowhere between.

**Measures.** The *overlap* of the company with the exact state is 1 when they are the same and 0 when they have nothing in common. The *return probability* $`|C(t)|^2`$ is the overlap of the state with its own start; it is what the papers plot. Units have $`\hbar = 1`$ unless said otherwise.

**Inherits** OW10 to OW12 and PW1. **Adds** two propositions: WB1, how two particles push each other, and WB2, the least number of worlds. **Answers in part** OW-SP5 and OW-SP7. **Corrects** one sentence in §9 of the tutorial. The numbers are numerical results, and the standing of the model is that of step 32: a proposal.

---

## 1. Two degrees of freedom: how well did it work?

**The test.** Dittrich, Gómez and Pachón (2010) use two Morse oscillators with coupled positions,

```math
V(q_1, q_2) = U(q_1) + U(q_2) + c\,q_1 q_2, \qquad U(q) = D\,(1 - e^{-aq})^2 ,
```

with $`\hbar = 0.125`$. Phase space has four dimensions, and Newton's motion is partly chaotic. A small Gaussian starts in a chaotic region. They ask how much of it is back at its start at a later time.

A world is now a place $`(q_1, p_1, q_2, p_2)`$ with *one* clock.

![Benchmarks](https://raw.githubusercontent.com/billpage/wpmw/output/figures/worlds_benchmarks.png)

**Figure 1.** *Two of the benchmarks. (a) and (b): tunnelling in a double well. (c): two degrees of freedom. The blue curves are the first of three runs. The red dashed curves were read off figures 16 and 18 of the 2010 paper by a program.*

**It worked well.** In (c) the revival has its exact peak of 0.643 at $`t = 3.9`$. The 10 000 worlds of the first run give 0.642 at the same time, the semiclassical method 0.629, and Newton alone 0.596, a little early.

| two degrees of freedom, up to $`t = 5`$ | rms error of $`\lvert C\rvert^2`$ | overlap at the end |
|---|---|---|
| Newton alone | 0.044 | |
| semiclassical, read from the figure | 0.036 | |
| 1000 worlds (3 runs) | 0.012 | 0.921 to 0.935 |
| 10 000 worlds (3 runs) | 0.004 | 0.983 to 0.988 |
| 50 000 worlds (1 run) | 0.002 | 0.996 |

Two remarks.

- **The error falls as the number of worlds grows.** That of $`|C|^2`$ falls about as $`1/\sqrt N`$, as for independent samples. That of the overlap falls about as $`1/N`$ up to 10 000 worlds and somewhat more slowly after. §4.3 says why.
- **Two degrees of freedom cost little more than one.** With 10 000 worlds this case does about as well as the double well with one. It is a compact state followed for a short time, though. §4 says what happens in general.

An ordinary solution on a grid takes a fraction of a second here, and the worlds take about a minute. The gain is not in time. It is that one can ask what each world did.

---

## 2. All five benchmarks

The other cases have one particle on a line: a Morse oscillator (their figure 6), a double well above and below the top of its barrier (7 and 16), and a superposition of two Gaussians in a Morse potential (15).

**Error of the return probability** (rms over the run; for worlds, the mean over the runs):

| case | Newton alone | semiclassical (from their figures) | 1000 worlds | 10 000 worlds | 50 000 worlds |
|---|---|---|---|---|---|
| Morse oscillator | 0.020 | 0.024 | 0.009 | 0.003 | 0.002 |
| double well, above the barrier | 0.0005 | 0.030 | 0.009 | 0.003 | 0.001 |
| double well, below the barrier | 0.035 | 0.035 | 0.027 | 0.007 | 0.002 |
| superposition | – | – | 0.011 | 0.004 | 0.002 |
| **two degrees of freedom, chaotic** | 0.044 | 0.036 | 0.012 | 0.004 | 0.002 |

**Overlap with the exact state at the end of the run:**

| case | 1000 worlds | 10 000 worlds | 50 000 worlds | 10 000 without the exchange |
|---|---|---|---|---|
| Morse oscillator | 0.981 to 0.992 | 0.998 to 0.999 | 0.9995 | 0.949 |
| double well, above the barrier | 0.923 to 0.946 | 0.991 to 0.993 | 0.998 | 0.842 |
| double well, below the barrier | 0.903 to 0.934 | 0.988 to 0.991 | 0.998 | 0.270 |
| superposition | 0.963 to 0.984 | 0.996 to 0.997 | 0.999 | 0.998 |
| **two degrees of freedom, chaotic** | 0.921 to 0.935 | 0.983 to 0.988 | 0.996 | 0.711 |

*Newton alone* moves the Wigner function of the start by Newton's law, which is what classical mechanics would do. *Without the exchange* is our model with the third part of the rule left out: Newton and clocks, and no pushes.

**How to read these.**

- **Tunnelling is the hard case.** Below the barrier Newton alone gives a chance of 0.038 of being in the other well at $`t = 20`$. The exact value is 0.126, and 10 000 worlds give 0.129 (Figure 1b). The worlds that arrive there are pushed over the top by their company. No world goes through the barrier.
- **Above the barrier Newton alone is already right**, better than 10 000 worlds. The return probability there depends on little else, and worlds bring noise.
- **The comparison with the semiclassical method is not a contest.** Its curves were read from printed figures. Its authors state its limits themselves, and it uses Newton's trajectories only, which is what makes it an approximation. Our rule is exact in the limit of many worlds, with small steps, if OW-SP9 has the answer we expect. What the table shows is that a finite number of worlds is enough to see this.
- **The superposition is an easy case.** Clocks that run by themselves do as well there as the full rule. The paper shows pictures of $`W`$ at $`t = 0.3`$ and no curve; we ran it to $`t = 12`$.

**Reading error.** The exact curves in their figures, read by the same program, differ from ours by 0.003 (double well, below), 0.007 (above), 0.008 (Morse) and 0.006 (two degrees of freedom).

---

## 3. Two particles that meet

### 3.1 The set-up

Two particles in the same harmonic trap start on opposite sides, at $`\mp2.5`$ and at rest, each in a Gaussian of its own. They fall towards the middle and repel there:

```math
V = \tfrac12 q_1^2 + \tfrac12 q_2^2 + w_0\, e^{-(q_1 - q_2)^2/2b^2}, \qquad w_0 = 7,\quad b = \tfrac12 .
```

The height $`w_0`$ was chosen so that they pass each other as often as they bounce: the exact chance of having passed is 0.497. At $`t = \pi`$ the collision is over and they are on opposite sides again. If they passed, particle 1 is on the right. If they bounced, it is on the left. Quantum mechanics says *both*:

```math
\lvert\psi\rangle \approx \tfrac{1}{\sqrt2}\big( \lvert\text{passed}\rangle + e^{i\varphi}\lvert\text{bounced}\rangle \big) .
```

Neither particle has a state of its own any more. This is entanglement.

### 3.2 How two particles push each other

In more than one dimension the push is not unique (OW-SP7). For forces between pairs of particles there is a simple choice.

**Proposition WB1 (pushes one term at a time).** *Let the exchange term be a sum, $`R(q, s) = \sum_m R_m(q, a_m\cdot s)`$, where each term depends on one combination $`a_m\cdot s`$ of the components of $`s`$. Then a contact of length $`dt`$ can be done one term at a time, exactly and in any order. The contact of term $`m`$ moves worlds only along lines $`p \to p + \lambda a_m`$, and on each line there is one push that keeps the worlds in order. For a force between particles $`i`$ and $`j`$ this is*

```math
p_i \to p_i + \lambda, \qquad p_j \to p_j - \lambda ,
```

*so in every single world the exchange keeps the total momentum of the two.*

*Proof.* During a contact $`q`$ is fixed, and the amplitude as a function of $`s`$ is multiplied by $`e^{-iR\,dt/\hbar}`$ (OW7, OW10). This is the product of the factors $`e^{-iR_m dt/\hbar}`$, which commute. A factor that depends on $`a\cdot s`$ only is, after the Fourier transform to $`p`$, a convolution along $`a`$, and a unitary one on each line. So the number of worlds on each line is unchanged, and on a line the flow that keeps the order is unique. For $`W(q_i - q_j)`$ the combination is $`s_i - s_j`$, and $`a`$ has the entries $`+1`$ at $`i`$ and $`-1`$ at $`j`$. $`\square`$

The end state does not depend on the order in which the terms are taken, and the paths of the worlds do. So this is *a* natural flow and not the only one. Newton's third law, for the push, is what speaks for it.

### 3.3 What happens

![Two particles that meet](https://raw.githubusercontent.com/billpage/wpmw/output/figures/worlds_two_particles.png)

**Figure 2.** *(a) The distance between the two world-particles in 70 of 10 000 worlds. (b) How entangled the particles are. The purity of one particle is 1 if it has a state of its own, and 1/2 for two equal alternatives. (c) A Bell test, §3.4.*

**In each world the two world-particles do one thing or the other** (a). There is no world in which they do both. Worlds that start further apart are faster when they meet, and mostly pass, as they would for Newton.

| $`t = \pi`$, after the first meeting | overlap | chance of having passed | purity of one particle |
|---|---|---|---|
| exact | 1 | 0.497 | 0.479 |
| 1000 worlds (3 runs) | 0.929 to 0.941 | 0.514 to 0.545 | 0.451 to 0.460 |
| 10 000 worlds (3 runs) | 0.987 to 0.990 | 0.485 to 0.503 | 0.474 to 0.483 |
| 50 000 worlds (1 run) | 0.997 | 0.499 | 0.480 |
| 10 000, without the exchange | 0.673 | 0.483 | 0.456 |

| $`t = 2\pi`$, after the second | overlap | chance of having passed | purity of one particle |
|---|---|---|---|
| exact | 1 | 0.588 | 0.390 |
| 10 000 worlds (3 runs) | 0.973 to 0.978 | 0.575 to 0.592 | 0.376 to 0.391 |
| 50 000 worlds (1 run) | 0.992 | 0.579 | 0.382 |
| 10 000, without the exchange | 0.021 | 0.001 | 0.800 |

**What the exchange does** can be read from the last lines. After *one* meeting Newton alone already gives about the right chance of passing and about the right purity. That the particles are correlated is not the quantum part. What Newton gets wrong is the relation between the clocks of the worlds that passed and those that bounced. This shows in the overlap at once. It shows in everything at the second meeting, where the two groups come together again.

### 3.4 Where the entanglement is, and a Bell test

**Where is it?** Not in a force between distant particles, and not in any one world. In a single world each world-particle has a definite place. The entanglement is in two facts about all the worlds together:

- **a world holds two world-particles**, so "particle 1 is on the right" and "particle 2 is on the left" come together;
- **the clock of a world, and the number of worlds, depend on the two places together.** If the number were a product, and the reading of the clock a sum of a part for each place, the state would be a product and there would be no entanglement ([step 32 §10.4](../analysis/opposite_worlds.md#104-entanglement-and-identical-particles-in-these-words)). (An earlier version of this line said that clocks owned by the particles would exclude entanglement. That was wrong: the reading of one clock can always be written as a sum. What counts is which readings and places occur together in one world.)

**Is it the real thing?** Correlations alone could be classical. Bell's inequality tells the difference. Banaszek and Wódkiewicz (1998) found the test that suits this project. Ask each particle for its *parity* about a point $`(X, P)`$. The answer is $`+1`$ or $`-1`$ (Royer), and the mean of the product of two such answers is the Wigner function of the pair, times $`\pi^2`$. Choose two points $`a, a'`$ for particle 1 and two points $`b, b'`$ for particle 2, and form

```math
S = E(a, b) + E(a', b) + E(a, b') - E(a', b') .
```

If each particle carried its answers with it, whatever the other is asked, then $`|S| \le 2`$. Quantum mechanics allows up to $`2\sqrt2 = 2.83`$.

We chose the four points so that the *exact* state gives the largest $`S`$, and then asked the worlds at the same points:

| $`t = \pi`$ | $`E(a,b)`$ | $`E(a,b')`$ | $`E(a',b)`$ | $`E(a',b')`$ | $`S`$ |
|---|---|---|---|---|---|
| exact | 0.713 | 0.638 | 0.644 | −0.672 | **2.67** |
| 1000 worlds (3 runs) | | | | | 2.41, 2.49, 2.54 |
| 10 000 worlds (first of 3 runs) | 0.683 | 0.642 | 0.646 | −0.651 | **2.62**, 2.64, 2.63 |
| 50 000 worlds | 0.699 | 0.643 | 0.648 | −0.663 | **2.65** |
| 10 000, without the exchange | −0.218 | 0.830 | 0.818 | 0.286 | 1.14 |

**So the worlds violate Bell's inequality**, by the amount quantum mechanics predicts. The parities were found in two ways, from the company and as a sum over all pairs of worlds with no wave function in between (PW1, here for two particles). The four numbers agree to all digits printed. (The last line uses the same four points, which were not chosen for it. It says that the state is wrong, and not that Newton's worlds could never pass 2.)

**How can it, if every world is definite?** The inequality assumes that each particle has its answers ready, and that one particle's answer does not depend on what is asked of the other. Neither holds here. A parity is not a property of a world: it is read from *pairs* of worlds on opposite sides of a point, and both particles' points enter into which worlds are opposite. The pushes are not local either. A world is pushed by worlds with the same *pair* of positions, however far apart the two particles are. The model is not local, and it does not hide it. This is what Bell's theorem demands of any such picture (§12 of step 32).

What the model does not contain is a measurement with a single answer (OW-SP6). $`E`$ is a mean.

---

## 4. More particles: how many worlds?

### 4.1 Memory is not the problem

A wave function on a grid with 32 points a side needs $`32^d`$ numbers for $`d`$ degrees of freedom. $`N`$ worlds need $`N(2d + 2)`$. And no grid is needed at all: the packets are Gaussians, so what a world has to know of its company, along the one direction in which it is pushed, is a sum of $`N`$ Gaussians in one variable. The second engine in `src/worlds.c` does this for any number of particles. The time grows as $`N^2`$, times the number of pairs of particles. With two particles it agrees with the first engine (Part `check`).

So the question is how large $`N`$ must be.

### 4.2 The least number of worlds

**Proposition WB2 (the price in worlds).** *Let $`N`$ worlds be drawn independently from their density $`n`$, with $`\int n\,dz/h^d = 1`$, let every clock be right, and let each world add its packet with any weight $`w(q, p) > 0`$. Then to leading order in $`1/N`$ the overlap of the company with the exact state obeys*

```math
1 - \text{overlap}\ \ge\ \frac{K}{N}, \qquad K = \Big(\int \frac{n^2}{1 - n}\,\frac{dz}{h^d}\Big)^{-1}\ \ge\ \frac{1}{\zeta(d) - 1}, \qquad \zeta(d) = \sum_{k \ge 1} k^{-d} .
```

$`K`$ is, roughly, the number of cells that the state fills, and compact Gaussians fill the fewest. For more than a few degrees of freedom $`1/(\zeta(d) - 1)`$ is close to $`2^d`$. (For $`d = 1`$ it is zero and says nothing.)

*Proof.* Let $`\lvert z\rangle`$ be the normalised packet at $`z = (q, p)`$. A world adds $`w\,e^{i\theta}\lvert z\rangle`$. With the right clock its part along the exact state is $`w\sqrt n`$, and the rest, across it, has the length $`w\sqrt{1 - n}`$. Along the exact state $`N`$ worlds add up to $`N c`$, where $`c`$ is the mean of $`w\sqrt n`$. Across it, independent worlds add up to a vector whose mean square length is at least $`N e`$, where $`e`$ is the mean of $`w^2(1 - n)`$. So $`1 - \text{overlap} \ge e/(N c^2)`$. The inequality of Cauchy and Schwarz gives $`c^2 \le e \int \frac{n^2}{1-n}\frac{dz}{h^d}`$ (`weights_cauchy`). That is the first part. For the second write $`\frac{n^2}{1-n} = \sum_{k\ge2} n^k`$. Each $`\int n^k\,dz/h^d`$ is at most $`k^{-d}`$, its value for a compact Gaussian. This is Theorem 3 of Lieb (1978) with $`s = 2k`$: no state has a more concentrated density than a coherent one. He states it for one degree of freedom, and for more we use the known extension. $`\square`$

**Our weights cost more.** The rule has $`w = 1/\sqrt n`$, which counts every occupied cell alike, the nearly empty ones too. Taken literally, $`e`$ is then infinite, because rare worlds far out get enormous weights. The programs replace $`n`$ by a thousandth of its largest value where it is smaller. For a compact Gaussian this gives

| degrees of freedom $`d`$ | 2 | 3 | 4 | 6 | 8 | 10 | 15 | 20 |
|---|---|---|---|---|---|---|---|---|
| $`N \times (1 - \text{overlap})`$, our weights | 31 | 88 | 195 | 658 | 1900 | 6100 | $`2\times10^5`$ | $`1.1\times10^7`$ |
| the least possible | 1.6 | 5 | 12 | 58 | 245 | 1000 | $`3\times10^4`$ | $`10^6`$ |

For an overlap of 0.99 multiply by 100. Drawing 8000 worlds at random for a Gaussian confirms both rows for 2 to 6 degrees of freedom, the second with the weights that reach the bound (Part `least`). Those weights depend on the state, so they are of no use to a world.

### 4.3 Two, three and four particles

$`d`$ particles in a trap, each repelled by all the others ($`w_0 = 2`$, $`b = 1`$), start spread over a ring in phase space and are followed to $`t = \pi`$ without a grid. The exact states for the comparison have up to $`32^4 = 10^6`$ grid points.

![The cost of more particles](https://raw.githubusercontent.com/billpage/wpmw/output/figures/worlds_cost.png)

**Figure 3.** *(a) The error against the number of worlds. (b) Worlds needed for the simplest state there is. States that spread, or are entangled, need more.*

The error at the start is what §4.2 predicts for each number of particles. At the end:

| $`t = \pi`$, $`1 - \text{overlap}`$ | 1000 worlds | 3000 | 10 000 | 10 000 without the exchange | time for 10 000 |
|---|---|---|---|---|---|
| 2 particles | 0.024 | 0.009 | 0.003 | 0.011 | 4 min |
| 3 particles | 0.078 | 0.041 | 0.019 | 0.034 | 13 min |
| 4 particles | 0.227 | 0.131 | 0.060 | 0.124 | 26 min |

(1000 and 3000 worlds: means of three runs. Times are on 12 threads.) The purity of one of four particles comes out as 0.66 with 10 000 worlds. The exact value is 0.65, and without the exchange it is 0.70.

**The error does not fall as fast as $`1/N`$** with three and four particles. (It is one run per entry at 10 000 worlds.) The time step is not the reason: half the step gives 0.0405 instead of 0.0409 for three particles and 3000 worlds. The reason is the floor in the weights:

| three particles, $`1 - \text{overlap}`$ at $`t = \pi`$ | 1000 worlds | 3000 | 10 000 |
|---|---|---|---|
| floor 0.1 of the largest $`n`$ | 0.068 | 0.063 | 0.062 |
| 0.01 | 0.055 | 0.033 | 0.028 |
| 0.001 (used everywhere else) | 0.075 | 0.041 | 0.019 |
| 0.0001 | 0.075 | 0.047 | 0.022 |

A floor makes the company too faint where worlds are rare. This is a fixed error that more worlds do not remove (first line). A lower floor makes it smaller and the noise larger. So the limit is *many worlds and then a low floor*, and near it the error falls more slowly than $`1/N`$. In more dimensions a larger part of the state is in the thin outskirts, and this matters more. With four particles it is the same: with a floor of 0.1 the error stays near 0.17 to 0.20.

**Simple questions need fewer worlds.** The mean square distance of particles 1 and 2 came out within 3% in all runs with the exchange, even with 1000 worlds and four particles, where the overlap is only 0.77. (Newton alone also does well here, within 4%, so this is no test of the exchange.)

### 4.4 So can we run large models?

**A few degrees of freedom, yes. Many, no.** Two degrees of freedom work very well and four work with errors of a few per cent. That covers two particles in a plane, or four on a line. Six (two particles in space) would be a stretch: 10 000 worlds have an error of 0.06 at the very start, before anything has happened, and more later. At ten degrees of freedom the simplest state needs about 600 000 worlds for an overlap of 0.99, and at twenty it needs a thousand million.

**This is not a fault of the program.** WB2 holds for every choice of weights. The number of worlds about doubles with every degree of freedom, at the least, because a world is a whole configuration and worlds have to share a cell of configurations to be each other's company. It is worse for states that fill many cells: if each of $`d`$ particles fills $`M`$ cells, the number is about $`M^d`$.

**What escapes the bound?** Only what breaks one of its assumptions. Two ideas, neither of them tried:

- **Ask for less.** The bound is on the overlap of the whole state. Where one particle is, or how far apart two are, may need far fewer worlds. §4.3 has an example.
- **Do not draw the worlds independently.** Worlds that are spaced evenly fill cells with less noise. In many dimensions this helps less.

A third idea, worlds that hold only some of the particles, was listed here in an earlier version. It is dropped. In this ontology every world contains every particle ([step 32 §10.1](../analysis/opposite_worlds.md#101-world-world-particle-particle)).

---

## 5. What this says about the model

- **The picture holds up** in chaos, tunnelling, superposition and entanglement. Nothing was adjusted from one case to the next except the stiffness of the packet, on which predictions do not depend (OW4).
- **Being quantum shows between worlds, not in them.** In the collision each world has an ordinary story. Newton gets most of the stories right. What is quantum is that the clocks of those who passed and those who bounced still fit together, and that worlds push each other when they meet again.
- **Entanglement needs nothing new.** One clock for a whole configuration is enough. This was step 25's postulate (WC1) before the clocks had this use.
- **The price is non-locality and number.** Worlds push each other when *all* their world-particles are at the same positions. That is why Bell's inequality can be violated, and it is also why worlds become scarce when there are many particles. The two are the same fact.

**Open.**

- OW-SP5 is answered for compact states by WB2 and §4.3. Open is how the number grows for states that go on spreading, and whether the floor can be replaced by something better.
- OW-SP7: WB1 gives a natural flow for forces between pairs. It is not the only one.
- OW-SP9, whether own clocks last, is not settled. All runs here are short. §4.3 adds that the floor has to go to zero as well.

**Sources.**

- **Dittrich, T.; Gómez, E. A.; Pachón, L. A.** "Semiclassical propagation of Wigner functions." *J. Chem. Phys.* **132**, issue 21 (2010). https://arxiv.org/abs/0911.3871. Figures and equations are numbered as in arXiv version 2.
- **Banaszek, K.; Wódkiewicz, K.** "Nonlocality of the Einstein-Podolsky-Rosen state in the Wigner representation." *Phys. Rev. A* **58**, 4345 (1998). https://arxiv.org/abs/quant-ph/9806069. Used for its idea, as its abstract states it.
- **Lieb, E. H.** "Proof of an entropy conjecture of Wehrl." *Commun. Math. Phys.* **62**, 35 (1978). https://doi.org/10.1007/BF01940328. Used for its Theorem 3; the proof was not checked.
- **Royer, A.** *Phys. Rev. A* **15**, 449 (1977). https://doi.org/10.1103/PhysRevA.15.449.

---

## 6. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/WorldsBenchmarks.lean`, commit `0f978e3`, 30 December 2026, target `Wpmw.WorldsBenchmarks`, status ok (build log `20261230-102607-build-wpmw/build.out`). `weights_cauchy` depends on `propext`, `Classical.choice` and `Quot.sound` only (`20261230-102617-worlds-benchmarks-axioms`). It says $`c^2 \le e\sum n^2/(1 - n)`$ for finitely many places and any weights. Not in Lean: WB1, the step to leading order in WB2, and Lieb's theorem. CI does not build Lean.

**Numbers.** Everything else is numerical. Program `src/study_worlds_benchmarks.py`, engine `src/worlds.c` (C, compiled by the program with gcc; `-ffast-math`). Bill Page's server, 12 threads, job `20261230-100224-worlds-benchmarks`, commit `dd2038c`. Seeds are fixed. Command: `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_worlds_benchmarks.py --part check,collision,cost,benchmarks`. The figures are drawn by `--part figures` of commit `c67f300` from the same results. Exact references are split-operator solutions; for the collision a grid twice as fine changes the chance of passing and the purity by at most 0.0001. Part `least` ran in Claude's workspace, commit `0f978e3`; its first row is a Monte Carlo integral. The table of floors in §4.3 is from Part `controls`, job `20261230-114124-worlds-controls`, commit `c67f300`, with one run (seed 1) per entry.

Selected lines, without times and with long lines broken. The tables above hold the rest. (The job also printed the expected numbers of worlds from an earlier and slightly wrong form of WB2. Part `least` replaces that line.)

```text
=== check: two engines, two particles ===
  overlap with the exact state: on the grid 0.9633, without 0.9634; with each other 0.999989
=== two particles that meet ===
  exact, grid 96 against 192: passed 0.4970/0.4970 purity 0.4786/0.4786;
                              passed 0.5877/0.5878 purity 0.3902/0.3902;
  Bell test at t = pi, places (X, P): particle 1 (0.267, 0.277) (0.311, -0.024)
                                      particle 2 (-0.264, -0.279) (-0.307, 0.024)
  exact: four parities [ 0.7125  0.6382  0.6436 -0.672 ], S = +2.6664
  N= 10000 seed 1: t=pi: overlap 0.9901 passed 0.5034 (0.4970) purity 0.4745 (0.4786);
                   t=2pi: overlap 0.9782 passed 0.5849 (0.5877) purity 0.3861 (0.3902)
    t = pi: parities [ 0.6827  0.6423  0.6458 -0.6514], S = +2.6222;
            the same by pairs of worlds [ 0.6827  0.6423  0.6458 -0.6514]
  N= 50000 seed 1: t=pi: overlap 0.9966 passed 0.4987 (0.4970) purity 0.4799 (0.4786);
                   t=2pi: overlap 0.9918 passed 0.5785 (0.5877) purity 0.3822 (0.3902)
    t = pi: parities [ 0.6985  0.6433  0.6476 -0.6628], S = +2.6522
  N= 10000 seed 1 NO EXCHANGE: t=pi: overlap 0.6725 passed 0.4831 purity 0.4562;
                               t=2pi: overlap 0.0210 passed 0.0010 purity 0.8002
    t = pi: parities [-0.2178  0.8296  0.818   0.2863], S = +1.1435
=== the least number of worlds (WB2): N (1 - overlap) for a coherent state ===
  d=2, 8000 worlds, 24 runs: ours 31 +- 0.99; best 1.51 +- 0.2; expected: ours 31, least 1.55
  d=3, 8000 worlds, 24 runs: ours 86.3 +- 1.4; best 4.37 +- 0.25; expected: ours 87.9, least 4.95
  d=4, 8000 worlds, 24 runs: ours 190 +- 1.2; best 11.6 +- 0.46; expected: ours 195, least 12.1
  d=6, 8000 worlds, 24 runs: ours 608 +- 3.2; best 59.6 +- 1.3; expected: ours 658, least 57.7
=== d particles, no grid: trap, and a repulsion between every two ===
  d=4 N= 10000 seed 1: 1 - overlap at 0, pi/2, pi: 0.0217 0.0332 0.0602;
      purity 0.6644 (0.6459); mean (q1-q2)^2 of the worlds 11.173 (11.063)
  d=4 N= 10000 seed 1 NO EXCHANGE: 1 - overlap at 0, pi/2, pi: 0.0217 0.0472 0.1235;
      purity 0.7043 (0.6459); mean (q1-q2)^2 of the worlds 10.634 (11.063)
```
