# The quantum residual in a Husimi ensemble

> A draft that continues step 33 and takes up the quantum residual, the motion
> with `V''' != 0`. **Proposition QR1** compares the two laws: the quantum
> Liouville equation for `W` contains only odd orders, because it compares the
> potential on both sides of a point, while the rule for the amplitude of worlds
> contains all orders, because a world sees one side only. **Proposition QR2**
> (Lean) is the main result: if worlds drift with `p/m`, their clocks have the
> kinetic rate, the law is linear and acts at one position, and a Husimi ensemble
> stays one, then the rest of the law is fixed. The force must be Newton's, the
> exchange must be that of step 32 with all its orders, and the wave function
> obeys Schrödinger's equation. The quantum residual is therefore not an addition
> to the model but a consequence of the condition that defines its ensemble.
> **Proposition QR3** (Lean in part): each order of the exchange repairs the
> damage that the order before does to that condition, and the odd part can be
> left out only if `V''' = 0`. **Proposition QR8**: by a condition that Van
> Herstraeten and Chabaud found for the Husimi function of a pure state, the
> density of worlds alone decides whether clocks can exist. **Proposition QR4**
> (Lean): in a pair of worlds the half chord of the quantum Liouville equation is
> half the separation of the worlds plus the displacement of the partner, so that
> the residual is shared among the clocks, Newton's forces, the even part and the
> odd part. **Proposition QR5** (Lean in part): for a cubic potential the direct
> share of the odd part is zero, and for a stiff partner the whole residual is
> carried by the clocks. This corrects step 33 and the supplement on the Husimi
> literature, which identified the odd part with the quantum residual.
> **Proposition QR6**: to leading order a world feels the force at a displaced
> place. **Proposition QR7** and a simulation: two nuclei bound by a Morse
> potential with the parameters of the hydrogen molecule. After 33 fs, 50 000
> worlds that store nothing but their places and clocks have an overlap of 0.996
> with the exact state, and 0.64 (10 000 worlds) without the exchange. Open: what
> the best stiffness is (QR-SP1), which assumptions of QR2 can be weakened
> (QR-SP2), and a bond that breaks (QR-SP3).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

[PDF](https://github.com/billpage/wpmw/releases/latest/download/quantum_residual.pdf)

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [Two laws, two kinds of orders](#1-two-laws-two-kinds-of-orders)
2. [The exchange is forced](#2-the-exchange-is-forced)
3. [Each order repairs the one before](#3-each-order-repairs-the-one-before)
4. [The residual belongs to pairs](#4-the-residual-belongs-to-pairs)
5. [Who carries it](#5-who-carries-it)
6. [The force on one world](#6-the-force-on-one-world)
7. [The role of the stiffness](#7-the-role-of-the-stiffness)
8. [Two nuclei and a bond](#8-two-nuclei-and-a-bond)
9. [What is known, and what may be new](#9-what-is-known-and-what-may-be-new)
10. [Open items](#10-open-items)
11. [Verification](#11-verification)
12. [Sources](#12-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** This note continues step 33 ([`husimi_worlds.md`](husimi_worlds.md)), which treated only motions without a quantum residual: free flight, oscillators, and particles with no force between them. Here the third derivative of the potential is not zero.

**Asks.** Bill Page, 1 January 2027: what does the odd part of the exchange do to a Husimi ensemble and to the parity of pairs (HW-SP3)? How are the higher orders of the rule, which are not all odd, related to those of the quantum Liouville equation (QLE), which are? How does a pair of particles bound by an anharmonic potential evolve, such as a Morse potential for the hydrogen molecule?

**Standing.** A draft by Claude. Mathematically it remains a reformulation of quantum mechanics. §9 says what was known before.

**Inherits.** The rule OW4, the parity of pairs OW6, and own clocks and pushes (OW11, OW12) from step 32. The postulates HW1 and the Husimi ensemble HW2 from step 33. OW1 for the rate of parity.

**Settles.** Propositions QR1 to QR8. It answers HW-SP3.

**Corrects.** Step 33 (§3) and the supplement [`husimi_literature.md`](../supplement/husimi_literature.md) (§3) identified the odd part of the exchange with the quantum residual. It is the same *function*, but evaluated at a different argument (§4), and its direct share in the residual is small or zero (§5). Both texts have been changed.

**Leaves open.** QR-SP1 to QR-SP5 (§10).

**Companions.** `src/demo_quantum_residual.py`, `src/worlds.c`, `lean/Wpmw/QuantumResidual.lean`.

**Notation.** One particle on a line unless stated otherwise. $`q, p`$ are the position and momentum of a world, $`\theta`$ its clock, $`n`$ the density of worlds and $`\Phi = \sqrt n\,e^{i\theta}`$. The coordinate of the partner is $`s`$, which acts on $`\Phi(q, p)`$ as $`\hat s = i\hbar\,\partial_p`$. The partner packet $`g(s)`$ is a Gaussian with $`\langle s^2\rangle = \sigma^2 = \hbar/2\sqrt{m\kappa}`$ unless stated otherwise, and $`\kappa`$ is its stiffness. $`Z = (X, P)`$ is a point of phase space at which $`W`$ is evaluated. The exchange is $`R_\kappa(q, s) = V(q+s) - V(q) - V'(q)\,s - \tfrac12\kappa s^2`$. Its *even part* and *odd part* are even and odd in $`s`$.

---

## 1. Two laws, two kinds of orders

**Proposition QR1 (orders).** *For a potential with a Taylor series,*

```math
\Bigl(\partial_t + \frac Pm\,\partial_X\Bigr)W = -\frac i\hbar\,\bigl[V(X + \hat y) - V(X - \hat y)\bigr]W ,\qquad \hat y = \frac{i\hbar}2\,\partial_P ,
```

```math
\Bigl(\partial_t + \frac pm\,\partial_q\Bigr)\Phi = -\frac i\hbar\,\Bigl[V(q + \hat s) - \tfrac12\kappa\hat s^2 - \frac{p^2}{2m}\Bigr]\Phi ,\qquad \hat s = i\hbar\,\partial_p .
```

*The first contains only odd orders in the derivative with respect to momentum. The second contains all orders. In the odd order $`r`$ the coefficient of the second is $`2^{r-1}`$ times that of the first.*

*Proof.* The first line is the QLE, and the second is OW4 with its terms collected. In the difference $`V(X + y) - V(X - y)`$ the even powers of $`y`$ cancel. Order $`r`$ contributes $`2V^{(r)}y^r/r!`$ to the first and $`V^{(r)}s^r/r!`$ to the second, and $`\hat s = 2\hat y`$ as an operator. SymPy to order 5 (Part A). $`\square`$

| order | QLE, for $`W`$ | rule, for $`\Phi`$ | in the rule this is |
|---|---|---|---|
| 0 | – | $`-\tfrac i\hbar V\,\Phi`$ | the potential part of the clock |
| 1 | $`V'\,\partial W`$ | $`V'\,\partial\Phi`$ | Newton's force |
| 2 | – | $`\tfrac{i\hbar}2(V'' - \kappa)\,\partial^2\Phi`$ | even part |
| 3 | $`-\tfrac{\hbar^2}{24}V'''\,\partial^3W`$ | $`-\tfrac{\hbar^2}6V'''\,\partial^3\Phi`$ | odd part |
| 4 | – | $`-\tfrac{i\hbar^3}{24}V''''\,\partial^4\Phi`$ | even part |
| 5 | $`\tfrac{\hbar^4}{1920}V^{(5)}\,\partial^5W`$ | $`\tfrac{\hbar^4}{120}V^{(5)}\,\partial^5\Phi`$ | odd part |

Here $`\partial`$ is the derivative with respect to momentum.

![Two laws, and where the residual is carried](https://raw.githubusercontent.com/billpage/wpmw/output/figures/quantum_residual_orders.png)

**Figure 1.** *(a) The QLE compares the potential at two points on opposite sides of $`X`$. (b) A world at $`q`$ sees the potential on one side only. (c) Direct shares of the four parts of the rule in the residual (§5, Part C).*

The reason for the difference is what the two laws are about. $`W`$ is built from *pairs* of worlds, and a pair samples the potential on both sides of its centre. $`\Phi`$ belongs to single worlds, and a world samples the potential at the one place $`q + s`$. The even orders are the ones with a factor $`i`$. They mix the real and the imaginary part of $`\Phi`$, whereas the odd orders act on each separately.

---

## 2. The exchange is forced

Step 32 obtained the rule from Schrödinger's equation. One can also go the other way: assume the simplest features of the motion of worlds, ask that a Husimi ensemble remains one, and see what law is possible.

**The coordinates $`(q, s)`$.** Write $`\Phi(q, p) = \int f(q, s)\,e^{-ips/\hbar}\,ds`$. The amplitude of a Husimi ensemble is a product in the sense that (OW3)

```math
f(q, s) = \psi(q + s)\,g(s) .
```

**Assumptions.** (i) The law for $`\Phi`$ is linear. (ii) Without a potential, worlds drift with $`\dot q = p/m`$ and their clocks run at $`p^2/2m\hbar`$. (iii) The potential part acts between worlds at one position, and depends on their momenta only through the difference. In the coordinates $`(q, s)`$ this means multiplication by some function $`F(q, s)`$. The law is then

```math
i\hbar\,\partial_tf = -\frac{\hbar^2}m\,\partial_q\partial_sf + \frac{\hbar^2}{2m}\,\partial_s^2f + F(q, s)\,f .
```

Nothing is assumed about $`F`$: neither Newton's force nor an exchange.

**Proposition QR2 (the law from the ensemble).** *Let $`g`$ be a packet without zeros. Suppose that one Husimi ensemble, made from one $`\psi`$ without zeros, is still a Husimi ensemble with the same $`g`$ after an infinitesimal time. Then there is a function $`U`$ with*

```math
F(q, s) = U(q + s) - \frac{\hbar^2}{2m}\,\frac{g''(s)}{g(s)} ,
```

*and every ensemble of this kind stays one, with $`i\hbar\,\partial_t\psi = -\tfrac{\hbar^2}{2m}\psi'' + U\psi`$.*

*Let $`g`$ be the Gaussian, and let $`V(q) = F(q, 0)`$ be the potential that the clock of a world reads at its own position. Then, up to a constant, $`U = V`$ and*

```math
F(q, s) = V(q) + V'(q)\,s + R_\kappa(q, s) .
```

*So the force on a world without exchange is $`-V'(q)`$, and the exchange is that of step 32.*

*Proof.* Put $`f = \psi(q + s)\,g(s)`$ into the free part. The mixed terms cancel:

```math
-\frac{\hbar^2}m\bigl(\psi''g + \psi'g'\bigr) + \frac{\hbar^2}{2m}\bigl(\psi''g + 2\psi'g' + \psi g''\bigr) = -\frac{\hbar^2}{2m}\psi''g + \frac{\hbar^2}{2m}\psi g''
```

(Lean: `kinetic_cancels`). The ensemble stays of the same kind if $`i\hbar\,\partial_tf = \chi(q + s)\,g(s)`$ for some $`\chi`$. Divide by $`\psi(q + s)\,g(s)`$. Then $`F + \tfrac{\hbar^2}{2m}g''/g`$ is a function of $`q + s`$ alone. Call it $`U`$ (Lean: `exchange_forced`). With this $`F`$ every other $`\psi`$ also keeps the form, and $`\chi = -\tfrac{\hbar^2}{2m}\psi'' + U\psi`$. For the Gaussian $`\tfrac{\hbar^2}{2m}g''/g = \tfrac12\kappa s^2 - \tfrac12\hbar\Omega`$ with $`\Omega = \sqrt{\kappa/m}`$, a constant apart from the well of the partner. At $`s = 0`$ this gives $`U = V`$ up to a constant. The term of first order in $`s`$ is $`V'(q)\,s`$, and $`V'(q)\,\hat s`$ is Newton's force (Lean: `exchange_is_remainder`). $`\square`$

What this says:

- **The quantum residual is not an addition to the model.** It is the only way to keep the ensemble a Husimi ensemble when the curvature of the potential varies. The odd part, the even part and Newton's force are one object, $`V(q + s)`$.
- **Newton's second law is derived.** It is enough that the clock reads the potential. The force then follows from the condition on the ensemble.
- **The well of the partner is derived as well.** It is fixed by the shape of the packet, $`\tfrac{\hbar^2}{2m}g''/g`$. A Gaussian needs a harmonic well.
- **One state is enough.** If a single ensemble without zeros survives, all do.
- **The QLE follows,** because $`W`$ is made from a $`\psi`$ that obeys Schrödinger's equation.

What it does not say: this is not a derivation of quantum mechanics from classical ideas. Linearity, a clock whose rate involves $`\hbar`$, and the form $`\psi(q + s)\,g(s)`$ are assumed, and they already contain the superposition principle. What is derived is the *law of motion*, given the kind of ensemble.

**For several particles** the same proof holds with $`q`$, $`p`$, $`s`$ having one component for each coordinate, and $`\sum_i\tfrac{\hbar^2}{2m_i}\,\partial_i^2g/g`$ in place of the last term.

---

## 3. Each order repairs the one before

A law truncated at some order of $`s`$ does not preserve a Husimi ensemble. By how much does it fail? For a Gaussian packet the ensemble obeys $`D\Phi = 0`$ with $`D = \partial_q - ip/\hbar - (i\hbar/2\sigma^2)\,\partial_p`$ (HW2).

**Proposition QR3 (the chain).** *(a) For every order $`r \ge 0`$, without the second term when $`r = 0`$,*

```math
\Bigl[D,\ \frac{V^{(r)}(q)\,\hat s^r}{r!}\Bigr] = \frac{V^{(r+1)}(q)\,\hat s^r}{r!} - \frac{V^{(r)}(q)\,\hat s^{r-1}}{(r-1)!} .
```

*(b) If the potential part is cut off after order $`r \ge 1`$, a Husimi ensemble leaves the condition at the rate*

```math
\partial_t(D\Phi) = -\frac i\hbar\,\frac{V^{(r+1)}(q)\,\hat s^r}{r!}\,\Phi .
```

*(c) Newton's force and the clock alone preserve a Husimi ensemble only if $`V`$ is quadratic with $`V'' = \kappa`$.*

*(d) The exchange without its odd part preserves a Husimi ensemble only if $`V''' = 0`$.*

*Proof.* (a) $`D`$ acts on a function of $`q`$ and $`\hat s`$ as $`\partial_q - \partial_s`$, because $`[-ip/\hbar, \hat s] = -1`$. SymPy to order 6 (Part A). (b) In the sum over orders the second term of each order cancels the first term of the order before. What is left is the first term of the last order. The term $`\tfrac12\kappa\hat s^2`$ cancels against the free part. (c) By QR2 one needs $`V(q) + V'(q)\,s = U(q + s) - \tfrac12\kappa s^2`$ up to a constant. Setting $`q = 0`$ and then $`s = 0`$ gives $`V(x) = V(0) + V'(0)\,x + \tfrac12\kappa x^2`$ (Lean: `no_exchange_quadratic`). (d) By QR2 the odd part of $`V(q + s)`$ in $`s`$ would have to be $`V'(q)\,s`$, that is, $`V(q + s) - V(q - s) = 2V'(q)\,s`$ for all $`q`$ and $`s`$. Only quadratic functions satisfy this (Lean: `no_odd_quadratic`). $`\square`$

The orders form a chain:

| order | role | damage it leaves, if it is the last |
|---|---|---|
| 1 | Newton's force | $`V''s`$, apart from $`\kappa s`$ |
| 2 | the even part repairs it | $`\tfrac12V'''s^2`$ |
| 3 | the odd part repairs that | $`\tfrac16V''''s^3`$ |
| 4 | the even part repairs that | $`\tfrac1{24}V^{(5)}s^4`$ |

**So the job of the odd part in a Husimi ensemble is upkeep,** as it is for the even part. The even part compensates for curvature that differs from $`\kappa`$. The odd part compensates for curvature that differs from place to place.

**A test (Part B).** A bond with the Morse potential and the parameters of H₂ is stretched by 2.5 units (0.58 bohr) and released (§8). The amplitude is followed on a lattice, with parts of the exchange left out. Each entry is the overlap with the exact state after one period of vibration.

| $`\kappa`$ | 1/4 | 1 | 4 | 16 |
|---|---|---|---|---|
| the full rule | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| without the odd part | 0.47 | 0.50 | 0.9695 | 1.0000 |
| without any exchange | 0.86 | 0.82 | 0.72 | 0.59 |

- The two entries 0.47 and 0.50 depend on the lattice, because the even part alone grows steeply at large $`s`$. On a lattice twice as fine they are 0.33 and 0.48. The other entries for $`\kappa \le 4`$ do not change in the digits given ($`\kappa = 16`$ was not repeated).
- For a soft partner, leaving out *only* the odd part is worse than leaving out the whole exchange. The even part alone then moves the ensemble away from Husimi form and nothing brings it back.
- For a stiff partner the odd part hardly matters. §7 explains why.
- The condition fixes the *size* of the odd part. At $`\kappa = 1`$, multiplying it by 0.9, 1 and 1.1 gives overlaps of 0.9916, 1.0000 and 0.9984.

### What the density alone can tell

*Added after Bill Page pointed out the paper of Van Herstraeten and Chabaud (2026).* They ask when a function on phase space is the Husimi function of a quantum state, and answer with an infinite sequence of conditions, each of which involves only the function and its derivatives at one point. The first says that the function is not negative. The second, in the units of this note and with $`\varsigma = \hbar/2\sigma`$, is

```math
M_2[n] = n^2\Bigl[1 + \sigma^2\,\partial_q^2\ln n + \varsigma^2\,\partial_p^2\ln n\Bigr] \ge 0 .
```

For a pure state all the expressions from the second on vanish (their Theorem 1).

**Proposition QR8 (when clocks can exist).** *Let $`n > 0`$ be a smooth function on a region of phase space without holes. There is a clock $`\theta`$ on this region for which $`\Phi = \sqrt n\,e^{i\theta}`$ obeys $`D\Phi = 0`$ if and only if $`M_2[n] = 0`$ there. The clock is then unique up to a constant.*

*Proof.* By OW17, $`D\Phi = 0`$ prescribes both derivatives of the clock: $`\hbar\,\partial_q\theta = p + \varsigma^2\,\partial_p\ln n`$ and $`\hbar\,\partial_p\theta = -\sigma^2\,\partial_q\ln n`$. On a region without holes a function with given derivatives exists if and only if the mixed second derivatives agree, $`1 + \varsigma^2\,\partial_p^2\ln n = -\sigma^2\,\partial_q^2\ln n`$. This is $`M_2[n] = 0`$ (SymPy, Part A). $`\square`$

- **Their condition for a pure state is our condition for a clock.** In their paper the second condition measures the curvature of $`\ln n`$. Here it says that going round a small loop brings the clock back to the same reading.
- **For a mixture $`M_2 > 0`$ somewhere.** Then no single clock field fits the density. A mixed state needs several populations of worlds, each with clocks of its own, or a larger system.
- **Across the zeros of $`n`$** the proposition says nothing. There the clock must also return to its reading modulo a full turn, which is guaranteed if $`n`$ comes from a wave function.
- **The paper contains no dynamics.** QR2 complements it: it says which law of motion keeps the conditions true.

**A test.** Is the density of worlds still the Husimi function of *some* state, pure or mixed, when parts of the exchange are left out? If $`M_2[n]`$ is negative anywhere, it is not. For the bond at $`\kappa = 1`$ (Part B), the share of worlds at places where $`M_2 < -0.01`$:

| after | 1/8 period | 1/4 period | 1/2 period |
|---|---|---|---|
| the full rule | 0 | 0 | 0 |
| without the odd part | 23 % | 44 % | 41 % |
| without any exchange | 76 % | 81 % | 80 % |

On a lattice twice as fine the second row is 17, 34 and 39 %, and the third row changes by less than 1 %. So within an eighth of a period the ensemble ceases to represent any quantum state at all.

---

## 4. The residual belongs to pairs

By OW1 the expected value of parity about a point $`Z`$ that moves by Newton changes only through the residual

```math
\Delta V(y) = V(X + y) - V(X - y) - 2V'(X)\,y .
```

By OW6 the same parity is a sum over pairs of worlds at $`q = X + Y`$ and $`q' = X - Y`$. Each world of the pair obeys the rule. What does each part of the rule contribute?

**Proposition QR4 (the half chord of a pair).** *For any even packet and any potential, the rate of the expected value of parity about a point moving by Newton is*

```math
\frac d{dt}\,\frac h2W(Z) = \frac i\hbar\int\!\!\int f^*(q, s)\;e^{2iPy/\hbar}\;\Delta V(y)\;f(q', -s)\;dq\,ds ,\qquad y = Y + s ,
```

*and the residual splits exactly into four contributions:*

```math
\Delta V(Y + s) = \underbrace{\Delta V(Y)}_{\text{clocks}}
 + \underbrace{\bigl[V'(q) + V'(q') - 2V'(X)\bigr]s}_{\text{Newton's forces}}
 + \underbrace{E(q, s) - E(q', s)}_{\text{even part}}
 + \underbrace{O(q, s) + O(q', s)}_{\text{odd part}} .
```

*$`E`$ and $`O`$ are the even and the odd part of $`R_\kappa`$. The stiffness $`\kappa`$ cancels.*

*Proof.* In the coordinates $`(q, s)`$ the half turn about $`Z`$ takes $`f(q, s)`$ to $`e^{2iP(q + s - X)/\hbar}f(2X - q, -s)`$, since $`g`$ is even. Apply the law of §2 to both factors. The free parts and the motion of $`Z`$ cancel as in OW1 and leave the difference $`F(q, s) - F(q', -s) - 2V'(X)\,y`$. In it the orders 0 and 1 of $`F`$ give the first two terms, and $`R_\kappa(q, s) - R_\kappa(q', -s)`$ gives the other two. The sum is $`V(X + Y + s) - V(X - Y - s) - 2V'(X)(Y + s)`$ (Lean: `pair_split`, for any function $`V`$). $`\square`$

**The half chord of the QLE is half the separation of the two worlds plus the displacement of the partner.** This is how the two laws of §1 fit together. $`\Delta V`$ is odd in $`y`$, as the QLE requires, but it is not odd in $`s`$. For a cubic potential $`V = v_3x^3`$,

```math
\Delta V = 2v_3\,(Y + s)^3 = 2v_3\bigl(Y^3 + 3Y^2s + 3Ys^2 + s^3\bigr) ,
```

and the four terms come from the clocks, Newton's forces, the even part and the odd part, in this order.

**Where the earlier identification went wrong.** The odd part $`O(q, s) = \tfrac12\bigl[V(q + s) - V(q - s)\bigr] - V'(q)\,s`$ is half of the function $`\Delta V`$, with $`q`$ in place of $`X`$ and $`s`$ in place of $`y`$. Step 32 (§7) says so correctly. But the rule evaluates this function at the displacement of the partner, whereas the residual needs it at the half chord. The two agree only when $`Y = 0`$, when both worlds are at the same position.

---

## 5. Who carries it

The direct share of each part is its contribution to the rate in QR4, with $`\Phi`$ that of a Husimi ensemble. At a fixed half chord $`y`$ the displacement $`s`$ is then distributed with the density $`g^2`$, and $`Y = y - s`$.

**Proposition QR5 (direct shares).** *(a) For a cubic potential, every even packet and every state, the direct share of the odd part is zero.*

*(b) For a Gaussian packet and a potential with a Taylor series, with $`\Delta V'' = V''(X + y) - V''(X - y)`$ and $`\Delta V''''`$ formed in the same way, the contributions at half chord $`y`$ are*

| part | contribution | order of the next term |
|---|---|---|
| clocks | $`\Delta V(y) + \tfrac12\sigma^2\,\Delta V''`$ | $`\sigma^4`$ |
| Newton's forces | $`-\sigma^2\,\Delta V''`$ | $`\sigma^4`$ |
| even part | $`+\tfrac12\sigma^2\,\Delta V''`$ | $`\sigma^4`$ |
| odd part | $`-\tfrac12\sigma^4\,\Delta V''''`$ | $`\sigma^6`$ |

*So for a stiff partner, $`\sigma \to 0`$, the whole residual is carried by the clocks.*

*Proof.* (a) The term is $`2v_3s^3`$, whose mean over an even density is zero (Lean: `odd_average_zero`). (b) Expand in $`s`$ and use $`\langle s^2\rangle = \sigma^2`$, $`\langle s^4\rangle = 3\sigma^4`$. The coefficients of $`\sigma^2`$ add up to zero, as they must. SymPy for a potential of degree 6 (Part A). $`\square`$

**For the bond** at 33 fs, as the rms over the phase plane relative to the whole residual (Part C, figure 1c):

| $`\kappa`$ | clocks | Newton | even part | odd part |
|---|---|---|---|---|
| 1/4 | 2.10 | 2.48 | 1.72 | 0.40 |
| 1 | 1.52 | 1.16 | 0.69 | 0.087 |
| 4 | 1.25 | 0.56 | 0.31 | 0.020 |
| 16 | 1.12 | 0.28 | 0.14 | 0.005 |
| 64 | 1.06 | 0.14 | 0.07 | 0.001 |

A row does not add up to 1, because the parts largely cancel. Their sum equals the whole at every point to 15 digits.

- **The quantum residual is mainly a matter of clocks.** Two worlds on opposite sides of $`Z`$ read different potentials, and their clocks drift apart by an amount that Newton's motion of $`Z`$ does not account for. This is the residual of the chord action (CA2), now as the leading term of an exact statement.
- **"Direct" is an important word.** The share is counted for an ensemble that is a Husimi ensemble at that moment. Without the odd part it would soon cease to be one (§3). The odd part thus maintains the conditions under which the others add up correctly.
- **The division depends on $`\kappa`$; the sum does not.** What counts as the work of the clocks for one partner is the work of the forces for another. If worlds are real, $`\kappa`$ says who does the work (step 33, §2).

---

## 6. The force on one world

How does the exchange act on an individual world? Define the local displacement of the partner,

```math
\bar s(q, p) = \frac{\mathrm{Re}\,(\Phi^*\hat s\,\Phi)}n = -\hbar\,\frac{\partial\theta}{\partial p} .
```

For a pure state and a Gaussian packet OW17 gives $`\bar s = \sigma^2\,\partial_q\ln n`$: it points towards higher density.

**Proposition QR6 (force at a displaced place).** *(a) Newton's force and the second order together are exactly $`-V'(q) - (V'' - \kappa)\,\bar s`$.*

*(b) The third order adds exactly*

```math
-\tfrac12V'''\Bigl[\bar s^2 + \frac{\hbar^2}3\Bigl(\frac{\partial_p\sqrt n}{\sqrt n}\Bigr)^2 - \frac{2\hbar^2}3\,\frac{\partial_p^2\sqrt n}{\sqrt n}\Bigr] .
```

*(c) When $`\sqrt n`$ and $`\bar s`$ vary slowly with $`p`$, all orders together are, to leading order,*

```math
\dot p = -V'(q + \bar s) + \kappa\,\bar s .
```

*Proof.* (a) is HW3. (b) The term $`-\tfrac{\hbar^2}6V'''\,\partial_p^3\Phi`$ changes $`n`$ at the rate $`-\tfrac{\hbar^2}6V'''\,\bigl[\partial_p^3n - 3\,\partial_p\lvert\partial_p\Phi\rvert^2\bigr]`$, which is minus the derivative of $`n`$ times the stated force (SymPy, Part A). On a line this force is unique (HL3). (c) If the derivatives of $`\sqrt n`$ and $`\bar s`$ are neglected, $`\hat s^r\Phi \approx \bar s^r\,\Phi`$, and the function $`R_\kappa(q, s)`$ acts like a Hamiltonian in which $`p`$ is the coordinate and $`s`$ its conjugate. The velocity of $`p`$ is then $`-\partial_sR_\kappa(q, \bar s) = -V'(q + \bar s) + V'(q) + \kappa\bar s`$, to which Newton's force is added. $`\square`$

**In words: a world feels the force not where it is but where its partner points, on the side of higher density, and in addition the pull of the partner's spring.** With $`\kappa = V''`$ constant the two corrections cancel.

**For the bond** (Part D), the force on a world at 33 fs, rms over the worlds:

| $`\kappa`$ | Newton | second order | higher even | odd | whole exchange | error of (c) |
|---|---|---|---|---|---|---|
| 1 | 1.90 | 1.07 | 0.14 | 0.53 | 0.76 | 0.18 |
| 4 | 1.66 | 1.07 | 0.03 | 0.19 | 1.07 | 0.10 |

Statement (c) accounts for most of the exchange: its correlation with the exact force is 0.975 and 0.995. It is an approximation and is not used in the simulations.

---

## 7. The role of the stiffness

**Explicitly $`\kappa`$ enters only the second order,** as $`\tfrac12(V'' - \kappa)\,s^2`$. **Implicitly it enters every order,** because it sets the width $`\sigma = (\hbar^2/4m\kappa)^{1/4}`$ of the packet, and with it the size of $`s`$. The term of order $`r`$ is of the size $`V^{(r)}\sigma^r/r!`$.

- **A stiff partner** makes all the higher orders small. The price is in the second order, where $`\tfrac12\kappa\sigma^2 = \tfrac14\hbar\sqrt{\kappa/m}`$ grows.
- **A soft partner** makes the packet wide, so that a world samples the potential over a long distance and every order matters.

**When is the second order large?** When the curvature differs from $`\kappa`$:

| potential | $`V'' - \kappa`$ | second order |
|---|---|---|
| harmonic, $`\kappa = V''`$ | 0 | absent |
| harmonic, another $`\kappa`$ | constant | the whole exchange |
| free particle, uniform force | $`-\kappa`$ | the whole exchange: the negative pressure of HW4 |
| top of a barrier | $`-(\lvert V''\rvert + \kappa)`$ | cannot vanish, since $`\kappa > 0`$ |
| steep wall | large and positive | large, and so are the higher orders |
| Morse, double well | changes with the position | vanishes at isolated positions only |

In the first three cases $`W`$ moves by Newton alone, however large the second order is. It is *not* quantum in the sense of the QLE. It contributes to the residual only through $`E(q, s) - E(q', s)`$ in QR4, when the curvature differs between the two worlds of a pair.

---

## 8. Two nuclei and a bond

**The model.** Two particles of equal mass $`m`$ on a line, bound by

```math
V_{\rm b}(r) = D_e\bigl(1 - e^{-a(r - r_e)}\bigr)^2 ,\qquad r = \text{distance of the two} .
```

The parameters are those of H₂: $`D_e = 0.1745`$ hartree, $`a = 1.0282`$ and $`r_e = 1.4011`$ in atomic units, and the reduced mass is 918.08 electron masses. The electrons enter only through this potential. The harmonic frequency corresponds to a period of 7.58 fs, and there are 17 bound states.

With $`u = (q_1 - q_2)/\sqrt2`$, measured from equilibrium, and $`v = (q_1 + q_2)/\sqrt2`$, the bond acts on $`u`$ alone. In the simulation $`v`$ is held by a harmonic trap with the curvature that the bond has at its minimum. This is an idealisation: a real molecule is free to move, and a proton does not sit in such a trap. It is chosen because of the following.

**Proposition QR7 (a bond between two particles).** *(a) For a force that depends only on $`q_1 - q_2`$, and the same $`\kappa`$ for both particles, the exchange due to the bond can be realised by pushes that change $`p_1`$ and $`p_2`$ by opposite amounts in every world.*

*(b) If the bond is harmonic and has the same curvature in $`u`$ as the trap has in $`v`$, a product state of the two particles stays a product.*

*Proof.* (a) $`R_\kappa`$ contains the bond only as a function of $`s_1 - s_2`$, and $`\tfrac12\kappa(s_1^2 + s_2^2)`$ is a sum of a function of $`s_1 - s_2`$ and one of $`s_1 + s_2`$. WB1 applies to each. (b) Then $`V`$ is $`\tfrac k2(u^2 + v^2) = \tfrac k2(q_1^2 + q_2^2)`$ up to linear terms, a sum of one function of $`q_1`$ and one of $`q_2`$. $`\square`$

In the trap used here the second part of the exchange, which depends on $`s_1 + s_2`$, vanishes for $`\kappa = 1`$. **By (b), whatever entanglement appears is due to the departure of the bond from a harmonic one.**

**The start.** Both particles are in Gaussian states of the width of the ground state, in a product state, with the bond stretched by 0.58 bohr. The units are those in which $`\hbar = m = 1`$ and the harmonic frequency is 1. The unit of length for $`u`$ corresponds to 0.233 bohr in $`r`$.

![A stretched bond](https://raw.githubusercontent.com/billpage/wpmw/output/figures/quantum_residual_bond.png)

**Figure 2.** *The bond, released at $`t = 0`$. (a) $`W`$ of the relative motion after 33 fs, as an expected value of parity. Blue is negative. (b) The density of worlds at the same time. (c) The distance between the nuclei in 30 of 3000 worlds, two of them highlighted, and the quantum mean (dashed).*

**What the worlds do.** Each world has one definite distance between its two world-particles, which vibrates with an amplitude of its own. The vibration of the quantum mean is damped because the worlds get out of step, not because any world loses its motion. At the start $`W`$ is positive everywhere. Newton's motion of $`W`$ would keep it positive, so all the negative parity in (a) is due to the residual.

**How well it works (Part E).** Individual worlds, each with its places, momenta and one clock, and nothing else stored. Exact values are from a grid solution of Schrödinger's equation.

| two nuclei, $`t = 33`$ fs, $`\kappa = 1`$ | overlap | purity of one nucleus | lowest expected value of parity |
|---|---|---|---|
| exact | 1 | 0.554 | −0.77 |
| 50 000 worlds | 0.996 | 0.571 | −0.74 |
| 10 000 worlds (3 runs) | 0.987 to 0.989 | 0.557 to 0.570 | −0.75 to −0.76 |
| 10 000, without the exchange | 0.637 | 0.623 | −0.62 |

| the bond alone, overlap | $`t = 33`$ fs | $`t = 66`$ fs |
|---|---|---|
| 50 000 worlds, $`\kappa = 1`$ | 0.9990 | 0.9975 |
| 10 000 worlds, $`\kappa = 1`$ (3 runs) | 0.996 to 0.998 | 0.991 to 0.996 |
| 50 000 worlds, $`\kappa = 4`$ | 0.9949 | 0.9862 |
| 10 000 worlds, $`\kappa = 4`$ (3 runs) | 0.975 to 0.993 | 0.964 to 0.981 |
| 10 000, $`\kappa = 1`$, without the exchange | 0.63 | 0.06 |

- **The exchange is indispensable, and more so as time goes on.** After 66 fs hardly anything of the state is left without it.
- **Negative parity appears even without the exchange,** as one expects if the clocks carry most of the residual. But it is not right, because without the exchange the ensemble is no longer a Husimi ensemble.
- **More worlds help.** Five times as many reduce 1 − overlap for the two nuclei by a factor of 4.3 at the first turning point and 2.9 after 33 fs. So late in the run the error falls more slowly than $`1/N`$, as in the benchmarks of step 32. Halving the time step changes nothing in the overlap (0.9885 both times).
- **The matching partner does better.** With the same number of worlds $`\kappa = 1`$, the curvature at the minimum of the bond, gives smaller errors than $`\kappa = 4`$ in every pair of runs at 33 fs and later. This bears on what fixes $`\kappa`$ (QR-SP1), but it concerns the accuracy of a finite population, not the predictions.

---

## 9. What is known, and what may be new

- **The equation for $`\Phi`$** is, up to the partner, the Schrödinger equation in phase space of Torres-Vega and Frederick (1990), with $`V(q + i\hbar\,\partial_p)`$. De Gosson relates it to ordinary quantum mechanics by the uniqueness theorem of Stone and von Neumann. That all orders occur in it is plain from its form.
- **The force of all orders** is in García de Polavieja (1996) for a particle guided by a wave, as a series. QR6(c) is a resummation of its leading part. We did not find it there.
- **Uniqueness.** Huber and Kleinmann (2026) ask a related question about $`W`$. Within a class of brackets that generalise Moyal's, they argue that certain quantum states remain physically acceptable in an anharmonic potential only if the evolution is the quantum one. Their criterion is that the distribution of momenta stays positive, they use no Husimi function and no clocks, and the conclusion is similar in spirit to QR2. Extracts read.
- **Conditions on Husimi's function** that involve one point at a time are due to Van Herstraeten and Chabaud (2026). The diagonal elements of the matrix from which they build them are the level probabilities $`q_k`$ of Royer's well (OW16), with $`q_0 = n`$ and $`\tfrac h2W = \sum_k(-1)^kq_k`$. Their hierarchy and the parity thus come from one matrix. QR8 reads their second condition in terms of clocks. The main text and part of the appendices were read.
- **QR2 in the present form,** with the form of the ensemble as the condition, and **QR4 and QR5,** the division of the residual among the parts of the rule, we did not find. The search was short, two queries and the literature already collected for the supplement. So this is a statement about what we have seen, not a claim of priority. The proof of QR2 is a few lines, which is a reason to expect that it has been noticed before.

---

## 10. Open items

- **QR-SP1.** *The best stiffness.* For a finite population the partner that matches the curvature where the state lives does better. Is there a best $`\kappa`$ for a given state, and is it the one that makes the exchange smallest? This sharpens HW-SP1 but does not answer it, because such a $`\kappa`$ would depend on the state.
- **QR-SP2.** *The assumptions of QR2.* Can the free part, assumption (ii), be derived from Galilean invariance? What if the packet may change with time? Is there a nonlinear law for the density $`n`$ alone that the condition fixes in the same way?
- **QR-SP3.** *A bond that breaks.* With more energy part of the state escapes. In each world the nuclei then either remain bound or separate, and the curvature goes to zero while $`\kappa`$ does not.
- **QR-SP4.** *A real molecule.* Three dimensions, rotation, a free centre of mass, and the exchange symmetry of two protons (step 32, §10.4).
- **QR-SP5.** *The hierarchy in motion.* For a mixed state the higher expressions $`M_3, M_4, \dots`$ of Van Herstraeten and Chabaud do not vanish. Do they have a meaning for several populations of worlds? Is there a closed law for $`n`$ alone that preserves $`M_2[n] = 0`$, and is it the one asked for in QR-SP2?

---

## 11. Verification

**Lean** (4.36.0, Mathlib v4.36.0), `lean/Wpmw/QuantumResidual.lean`, commit `32030f3`, 1 January 2027, target `Wpmw.QuantumResidual`, status ok (build log `20270101-193104-build-wpmw/build.out`). Axioms at most `propext`, `Classical.choice` and `Quot.sound` (`20270101-193112-quantum-residual-axioms`). CI does not build Lean.

| result | theorem | what it says |
|---|---|---|
| QR2 | `kinetic_cancels` | for twice differentiable $`\psi`$ and $`g`$, and any $`c`$, $`-2c\,\partial_q\partial_s + c\,\partial_s^2`$ takes $`\psi(q + s)\,g(s)`$ to $`c(-\psi''g + \psi g'')`$ |
| QR2 | `exchange_forced` | if for one $`\psi`$ without zeros this plus $`F\psi g`$ equals $`\chi(q + s)\,g(s)`$ for all $`q, s`$, then $`F = U(q + s) - c\,g''/g`$ and $`\chi = -c\psi'' + U\psi`$ for some $`U`$ |
| QR2 | `exchange_is_remainder` | if $`F = U(q + s) - \tfrac12\kappa s^2 + c`$ and $`F(q, 0) = V(q)`$, then $`F = V + V's + R_\kappa`$, and the derivative of $`F`$ in $`s`$ at 0 is $`V'(q)`$ |
| QR3(c) | `no_exchange_quadratic` | if $`V(q) + V_1(q)\,s = U(q + s) - \tfrac12\kappa s^2 + c`$ for all $`q, s`$, then $`V`$ is quadratic with curvature $`\kappa`$ |
| QR3(d) | `no_odd_quadratic` | if $`V(q + s) - V(q - s) = 2V_1(q)\,s`$ for all $`q, s`$, then $`V`$ is quadratic; no smoothness is assumed |
| QR4 | `pair_split` | the four contributions add up to $`\Delta V(Y + s)`$, for any functions $`V`$ and $`V_1`$ |
| QR5(a) | `odd_average_zero` | the integral of an odd function times an even one over the line is zero |

QR1, QR3(a), QR5(b), QR6(b) and the identity in QR8 are checked with SymPy for the degrees stated. The step from OW6 to the integral in QR4, and QR3(b), QR6(c) and QR7, are proved in the text.

**Numbers.** `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_quantum_residual.py --parts ABCD`, commit `074249d`, 1 January 2027, Claude's workspace, three minutes. Part A is exact. The rest is numerical, with $`\hbar = m = 1`$ for the coordinate $`u`$. Part C is a quadrature over the exact state, Parts B and D use a lattice. Long lines are broken.

```text
=== Part A: exact identities (SymPy) ===
  QR1  coefficient of V^(r) d^r, r = 0..5, in the QLE: [0, 1, 0, -hbar**2/24, 0,
        hbar**4/1920]
  QR1  the same in the rule for Phi:           [-I/hbar, 1, I*hbar/2, -hbar**2/6,
        -I*hbar**3/24, hbar**4/120]
  QR2  any packet g: rule applied to psi(q+s) g(s), minus (H psi)(q+s) g(s) = 0
  QR2  Gaussian packet: hbar^2 g''/(2 m g) = (-hbar*sqrt(kappa) +
        kappa*sqrt(m)*s**2)/(2*sqrt(m))
  QR3  [D, V^(r) s^r/r!] - V^(r+1) s^r/r! + V^(r) s^(r-1)/(r-1)!, r = 0..6: [0, 0, 0, 0,
        0, 0, 0]
  QR4  clocks + Newton + even + odd - Delta V(Y + s) = 0
  QR5  mean over g^2, clocks      : V = v3 x^3 gives 2*v3*y*(3*sigma**2 + y**2); remainder
        after the leading term is of order sigma^4
  QR5  mean over g^2, Newton      : V = v3 x^3 gives -12*sigma**2*v3*y; remainder after
        the leading term is of order sigma^4
  QR5  mean over g^2, second order: V = v3 x^3 gives 6*sigma**2*v3*y; remainder after the
        leading term is of order sigma^4
  QR5  mean over g^2, higher even : V = v3 x^3 gives 0; remainder after the leading term
        is of order sigma^4
  QR5  mean over g^2, odd         : V = v3 x^3 gives 0; remainder after the leading term
        is of order sigma^infinity (none)
  QR8  n^2 [d_p(hbar theta_q) - d_q(hbar theta_p)] - M_2[n] = 0
  QR6  cubic term: d_t n + d_p(n f3) = 0
=== Part B: Morse bond, H2; parts of the exchange removed or rescaled (lattice) ===
  omega = 0.02005 hartree = 4400 cm^-1, period 7.58 fs, unit of length 0.2331 bohr, D =
        8.705, a = 0.2397, 17 bound states
  overlap with the exact state / weight of the partner in its packet, after 1/2, 1 and 2
        periods
    kappa =  0.25  all          1.0000/1.0000  1.0000/1.0000  0.9999/1.0000
    kappa =  0.25  no odd       0.7255/0.5837  0.4714/0.3954  0.1975/0.1823
    kappa =  0.25  no exchange  0.7105/0.6902  0.8588/0.8500  0.5463/0.5814
    kappa =     1  all          1.0000/1.0000  1.0000/1.0000  0.9999/1.0000
    kappa =     1  no odd       0.8618/0.7828  0.5012/0.4823  0.2699/0.2466
    kappa =     1  no exchange  0.6658/0.6477  0.8227/0.7885  0.5481/0.5958
    kappa =     4  all          1.0000/1.0000  1.0000/1.0000  0.9999/1.0000
    kappa =     4  no odd       0.9940/0.9898  0.9695/0.9691  0.9470/0.9450
    kappa =     4  no exchange  0.5557/0.5025  0.7245/0.5787  0.4946/0.4841
    kappa =    16  all          1.0000/1.0000  1.0000/1.0000  0.9999/1.0000
    kappa =    16  no odd       1.0000/0.9999  1.0000/1.0000  0.9999/0.9999
    kappa =    16  no exchange  0.4313/0.3349  0.5902/0.3598  0.4077/0.3274
  odd part multiplied by a factor, kappa = 1, one period: 0: 0.5012/0.4823; 0.5:
        0.7507/0.7108; 0.9: 0.9916/0.9889; 1: 1.0000/1.0000; 1.1: 0.9984/0.9972; 1.5:
        0.9812/0.9672;
  is the density of worlds still a Husimi function? M_2[n] is 0 for a pure state and never
        negative for any state (QR8); kappa = 1
    all          0.125 periods: smallest M_2 -0.000, 0 % of the worlds where M_2 < -0.01;
        0.25 periods: smallest M_2 -0.000, 0 % of the worlds where M_2 < -0.01; 0.5
        periods: smallest M_2 -0.000, 0 % of the worlds where M_2 < -0.01
    no odd       0.125 periods: smallest M_2 -0.033, 23 % of the worlds where M_2 < -0.01;
        0.25 periods: smallest M_2 -0.250, 44 % of the worlds where M_2 < -0.01; 0.5
        periods: smallest M_2 -3.213, 41 % of the worlds where M_2 < -0.01
    no exchange  0.125 periods: smallest M_2 -0.271, 76 % of the worlds where M_2 < -0.01;
        0.25 periods: smallest M_2 -0.940, 81 % of the worlds where M_2 < -0.01; 0.5
        periods: smallest M_2 -2.811, 80 % of the worlds where M_2 < -0.01
=== Part C: direct shares in the rate of parity along Newton's path; rms over the phase
        plane, relative to the whole ===
  t =  5.00  kappa =  0.25: clocks 2.434  Newton 3.315  even 2.297  odd 0.529   (sum minus
        whole 2e-15)
  t =  5.00  kappa =     1: clocks 1.667  Newton 1.546  even 0.916  odd 0.116   (sum minus
        whole 1e-15)
  t =  5.00  kappa =     4: clocks 1.317  Newton 0.746  even 0.407  odd 0.027   (sum minus
        whole 1e-15)
  t =  5.00  kappa =    16: clocks 1.153  Newton 0.367  even 0.192  odd 0.007   (sum minus
        whole 7e-16)
  t =  5.00  kappa =    64: clocks 1.075  Newton 0.182  even 0.093  odd 0.002   (sum minus
        whole 8e-16)
  t = 27.36  kappa =  0.25: clocks 2.104  Newton 2.484  even 1.723  odd 0.398   (sum minus
        whole 2e-15)
  t = 27.36  kappa =     1: clocks 1.522  Newton 1.158  even 0.686  odd 0.087   (sum minus
        whole 1e-15)
  t = 27.36  kappa =     4: clocks 1.252  Newton 0.559  even 0.305  odd 0.020   (sum minus
        whole 8e-16)
  t = 27.36  kappa =    16: clocks 1.124  Newton 0.275  even 0.143  odd 0.005   (sum minus
        whole 8e-16)
  t = 27.36  kappa =    64: clocks 1.061  Newton 0.136  even 0.070  odd 0.001   (sum minus
        whole 7e-16)
=== Part D: force on a world, rms over the worlds ===
  kappa = 1, t =  1.57: Newton 1.006; second order 0.521; higher even 0.078; odd 0.294;
        whole exchange 0.365; force at the displaced place: error 0.085, correlation 0.976
  kappa = 1, t =  5.00: Newton 1.810; second order 1.045; higher even 0.148; odd 0.546;
        whole exchange 0.684; force at the displaced place: error 0.196, correlation 0.967
  kappa = 1, t = 27.36: Newton 1.895; second order 1.065; higher even 0.142; odd 0.533;
        whole exchange 0.758; force at the displaced place: error 0.177, correlation 0.975
  kappa = 4, t =  1.57: Newton 0.914; second order 0.665; higher even 0.017; odd 0.102;
        whole exchange 0.692; force at the displaced place: error 0.052, correlation 0.997
  kappa = 4, t =  5.00: Newton 1.540; second order 0.630; higher even 0.033; odd 0.192;
        whole exchange 0.630; force at the displaced place: error 0.100, correlation 0.987
  kappa = 4, t = 27.36: Newton 1.664; second order 1.065; higher even 0.033; odd 0.190;
        whole exchange 1.065; force at the displaced place: error 0.103, correlation 0.995
```

Part E, `--parts E`, the same commit, Bill Page's server, 12 threads, job `20270101-193115-quantum-residual-worlds`, 37 minutes, fixed seeds.

```text
commit 32030f37307daf25eea9253c892fa6c81a3f1683
=== Part E: worlds with clocks of their own, nothing else stored; exact values in brackets ===
  bond alone  N = 10000 kappa = 1 seed 1 dt = 0.02 [48 s]
      t = 3.14: overlap 0.9990, lowest parity -0.350 (-0.363)
      t = 6.28: overlap 0.9982, lowest parity -0.204 (-0.201)
      t = 12.56: overlap 0.9975, lowest parity -0.420 (-0.424)
      t = 27.36: overlap 0.9957, lowest parity -0.776 (-0.772)
      t = 54.7: overlap 0.9946, lowest parity -0.611 (-0.654)
  bond alone  N = 10000 kappa = 1 seed 2 dt = 0.02 [47 s]
      t = 3.14: overlap 0.9988, lowest parity -0.356 (-0.363)
      t = 6.28: overlap 0.9982, lowest parity -0.192 (-0.201)
      t = 12.56: overlap 0.9973, lowest parity -0.424 (-0.424)
      t = 27.36: overlap 0.9978, lowest parity -0.760 (-0.772)
      t = 54.7: overlap 0.9913, lowest parity -0.619 (-0.654)
  bond alone  N = 10000 kappa = 1 seed 3 dt = 0.02 [47 s]
      t = 3.14: overlap 0.9984, lowest parity -0.328 (-0.363)
      t = 6.28: overlap 0.9979, lowest parity -0.215 (-0.201)
      t = 12.56: overlap 0.9976, lowest parity -0.417 (-0.424)
      t = 27.36: overlap 0.9964, lowest parity -0.762 (-0.772)
      t = 54.7: overlap 0.9958, lowest parity -0.607 (-0.654)
  bond alone  N = 10000 kappa = 1 seed 1 dt = 0.02 NO EXCHANGE [0 s]
      t = 3.14: overlap 0.9027, lowest parity -0.380 (-0.363)
      t = 6.28: overlap 0.9710, lowest parity -0.134 (-0.201)
      t = 12.56: overlap 0.8702, lowest parity -0.347 (-0.424)
      t = 27.36: overlap 0.6310, lowest parity -0.635 (-0.772)
      t = 54.7: overlap 0.0636, lowest parity -0.911 (-0.654)
  bond alone  N = 50000 kappa = 1 seed 1 dt = 0.02 [209 s]
      t = 3.14: overlap 0.9996, lowest parity -0.354 (-0.363)
      t = 6.28: overlap 0.9995, lowest parity -0.187 (-0.201)
      t = 12.56: overlap 0.9995, lowest parity -0.418 (-0.424)
      t = 27.36: overlap 0.9990, lowest parity -0.765 (-0.772)
      t = 54.7: overlap 0.9975, lowest parity -0.651 (-0.654)
  bond alone  N = 10000 kappa = 4 seed 1 dt = 0.02 [33 s]
      t = 3.14: overlap 0.9978, lowest parity -0.345 (-0.363)
      t = 6.28: overlap 0.9945, lowest parity -0.216 (-0.201)
      t = 12.56: overlap 0.9943, lowest parity -0.447 (-0.424)
      t = 27.36: overlap 0.9931, lowest parity -0.771 (-0.772)
      t = 54.7: overlap 0.9810, lowest parity -0.621 (-0.654)
  bond alone  N = 10000 kappa = 4 seed 2 dt = 0.02 [33 s]
      t = 3.14: overlap 0.9985, lowest parity -0.364 (-0.363)
      t = 6.28: overlap 0.9969, lowest parity -0.224 (-0.201)
      t = 12.56: overlap 0.9922, lowest parity -0.460 (-0.424)
      t = 27.36: overlap 0.9748, lowest parity -0.758 (-0.772)
      t = 54.7: overlap 0.9671, lowest parity -0.632 (-0.654)
  bond alone  N = 10000 kappa = 4 seed 3 dt = 0.02 [33 s]
      t = 3.14: overlap 0.9975, lowest parity -0.333 (-0.363)
      t = 6.28: overlap 0.9959, lowest parity -0.139 (-0.201)
      t = 12.56: overlap 0.9905, lowest parity -0.464 (-0.424)
      t = 27.36: overlap 0.9848, lowest parity -0.765 (-0.772)
      t = 54.7: overlap 0.9640, lowest parity -0.650 (-0.654)
  bond alone  N = 10000 kappa = 4 seed 1 dt = 0.02 NO EXCHANGE [0 s]
      t = 3.14: overlap 0.8987, lowest parity -0.355 (-0.363)
      t = 6.28: overlap 0.9726, lowest parity -0.126 (-0.201)
      t = 12.56: overlap 0.8824, lowest parity -0.330 (-0.424)
      t = 27.36: overlap 0.6716, lowest parity -0.648 (-0.772)
      t = 54.7: overlap 0.0637, lowest parity -0.902 (-0.654)
  bond alone  N = 50000 kappa = 4 seed 1 dt = 0.02 [144 s]
      t = 3.14: overlap 0.9993, lowest parity -0.343 (-0.363)
      t = 6.28: overlap 0.9982, lowest parity -0.191 (-0.201)
      t = 12.56: overlap 0.9956, lowest parity -0.417 (-0.424)
      t = 27.36: overlap 0.9949, lowest parity -0.750 (-0.772)
      t = 54.7: overlap 0.9862, lowest parity -0.667 (-0.654)
  two nuclei  N = 10000 kappa = 1 seed 1 dt = 0.02 [142 s]
      t = 3.14: overlap 0.9958, lowest parity -0.369 (-0.363), purity 0.735 (0.735)
      t = 6.28: overlap 0.9962, lowest parity -0.167 (-0.201), purity 0.913 (0.909)
      t = 12.56: overlap 0.9939, lowest parity -0.394 (-0.424), purity 0.803 (0.785)
      t = 27.36: overlap 0.9885, lowest parity -0.759 (-0.772), purity 0.570 (0.554)
  two nuclei  N = 10000 kappa = 1 seed 2 dt = 0.02 [142 s]
      t = 3.14: overlap 0.9958, lowest parity -0.367 (-0.363), purity 0.741 (0.735)
      t = 6.28: overlap 0.9946, lowest parity -0.206 (-0.201), purity 0.913 (0.909)
      t = 12.56: overlap 0.9944, lowest parity -0.436 (-0.424), purity 0.783 (0.785)
      t = 27.36: overlap 0.9883, lowest parity -0.756 (-0.772), purity 0.557 (0.554)
  two nuclei  N = 10000 kappa = 1 seed 3 dt = 0.02 [142 s]
      t = 3.14: overlap 0.9956, lowest parity -0.359 (-0.363), purity 0.735 (0.735)
      t = 6.28: overlap 0.9951, lowest parity -0.186 (-0.201), purity 0.910 (0.909)
      t = 12.56: overlap 0.9928, lowest parity -0.429 (-0.424), purity 0.793 (0.785)
      t = 27.36: overlap 0.9866, lowest parity -0.751 (-0.772), purity 0.570 (0.554)
  two nuclei  N = 10000 kappa = 1 seed 1 dt = 0.02 NO EXCHANGE [1 s]
      t = 3.14: overlap 0.8952, lowest parity -0.393 (-0.363), purity 0.698 (0.735)
      t = 6.28: overlap 0.9722, lowest parity -0.154 (-0.201), purity 0.939 (0.909)
      t = 12.56: overlap 0.8739, lowest parity -0.333 (-0.424), purity 0.851 (0.785)
      t = 27.36: overlap 0.6371, lowest parity -0.623 (-0.772), purity 0.623 (0.554)
  two nuclei  N = 50000 kappa = 1 seed 1 dt = 0.02 [663 s]
      t = 3.14: overlap 0.9990, lowest parity -0.356 (-0.363), purity 0.739 (0.735)
      t = 6.28: overlap 0.9987, lowest parity -0.179 (-0.201), purity 0.915 (0.909)
      t = 12.56: overlap 0.9977, lowest parity -0.406 (-0.424), purity 0.796 (0.785)
      t = 27.36: overlap 0.9958, lowest parity -0.739 (-0.772), purity 0.571 (0.554)
  two nuclei  N = 10000 kappa = 4 seed 1 dt = 0.02 [87 s]
      t = 3.14: overlap 0.9925, lowest parity -0.330 (-0.363), purity 0.751 (0.735)
      t = 6.28: overlap 0.9880, lowest parity -0.142 (-0.201), purity 0.935 (0.909)
      t = 12.56: overlap 0.9750, lowest parity -0.435 (-0.424), purity 0.784 (0.785)
      t = 27.36: overlap 0.9691, lowest parity -0.779 (-0.772), purity 0.586 (0.554)
  two nuclei  N = 10000 kappa = 4 seed 2 dt = 0.02 [87 s]
      t = 3.14: overlap 0.9922, lowest parity -0.370 (-0.363), purity 0.743 (0.735)
      t = 6.28: overlap 0.9896, lowest parity -0.186 (-0.201), purity 0.923 (0.909)
      t = 12.56: overlap 0.9866, lowest parity -0.454 (-0.424), purity 0.775 (0.785)
      t = 27.36: overlap 0.9710, lowest parity -0.804 (-0.772), purity 0.555 (0.554)
  two nuclei  N = 10000 kappa = 4 seed 3 dt = 0.02 [87 s]
      t = 3.14: overlap 0.9927, lowest parity -0.331 (-0.363), purity 0.744 (0.735)
      t = 6.28: overlap 0.9888, lowest parity -0.122 (-0.201), purity 0.927 (0.909)
      t = 12.56: overlap 0.9805, lowest parity -0.414 (-0.424), purity 0.781 (0.785)
      t = 27.36: overlap 0.9546, lowest parity -0.714 (-0.772), purity 0.624 (0.554)
  two nuclei  N = 10000 kappa = 4 seed 1 dt = 0.02 NO EXCHANGE [0 s]
      t = 3.14: overlap 0.8898, lowest parity -0.373 (-0.363), purity 0.713 (0.735)
      t = 6.28: overlap 0.9735, lowest parity -0.155 (-0.201), purity 0.941 (0.909)
      t = 12.56: overlap 0.8788, lowest parity -0.309 (-0.424), purity 0.856 (0.785)
      t = 27.36: overlap 0.6745, lowest parity -0.627 (-0.772), purity 0.628 (0.554)
  two nuclei  N = 10000 kappa = 1 seed 1 dt = 0.01 [282 s]
      t = 3.14: overlap 0.9958, lowest parity -0.369 (-0.363), purity 0.735 (0.735)
      t = 6.28: overlap 0.9962, lowest parity -0.166 (-0.201), purity 0.914 (0.909)
      t = 12.56: overlap 0.9938, lowest parity -0.398 (-0.424), purity 0.803 (0.785)
      t = 27.36: overlap 0.9885, lowest parity -0.757 (-0.772), purity 0.575 (0.554)
```

---

## 12. Sources

- J. D. Huber and M. Kleinmann, "Certain Quantum States Already Require Quantum Time Evolution" (2026). [2610.32937](https://arxiv.org/abs/2610.32937). Extracts read.
- G. García de Polavieja, *Phys. Lett. A* **220**, 303 (1996). [doi](https://doi.org/10.1016/0375-9601(96)00523-3). Read in full.
- G. Torres-Vega and J. H. Frederick, *J. Chem. Phys.* **93**, 8862 (1990). [doi](https://doi.org/10.1063/1.459225). Not read; cited through M. de Gosson, [math-ph/0505073](https://arxiv.org/abs/math-ph/0505073), extracts read.
- Z. Van Herstraeten and U. Chabaud, "Differential hierarchy of the Husimi representation" (2026). [2609.29388](https://arxiv.org/abs/2609.29388). When a function is the Husimi function of a state.
- P. M. Morse, *Phys. Rev.* **34**, 57 (1929). [doi](https://doi.org/10.1103/PhysRev.34.57). The potential. Not read. The parameters for H₂ are the values commonly quoted for its ground electronic state; we did not trace them to a source.
- A. Royer (1977), T. Dittrich et al. (2010): see [`opposite_worlds.md`](opposite_worlds.md), §15, and [`worlds_benchmarks.md`](../supplement/worlds_benchmarks.md).
