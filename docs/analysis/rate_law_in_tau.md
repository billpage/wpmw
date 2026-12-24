# A rate law in τ: local turns need a sea

> Third note of the branch of step 27, and a tutorial step. Takes up LT-SP1:
> can the turns of a directed world follow a rate law in `tau` that is local, or
> must it be mean-field? Only the one-time `W` has to be reproduced. Model: the
> single-mode QLE term at a fixed position (the Raman–Nath limit),
> `dW_j/dt = gamma (W_{j+1} - W_{j-1})`, solved exactly by `J_{-j}(2 gamma t)`.
> **Proposition RL1**: the turns must carry the chord flux
> `Theta(X, xi) W(P')`, linear in `W` at the midpoint, with no factor for the
> density at the departure point. **Theorem RL3** (proved in Lean): no rule with
> one rate per world reproduces it, since the chord matrix is odd with zero
> diagonal and so is not a rate matrix with either sign; with step 2's lemma
> against pairwise mass action, the rate must be linear in a mediator.
> **Proposition RL2**: read in `tau`, a backward piece meets its turn with
> Kolmogorov's reversed hazard `h = b/n_-`, a ratio of densities that depends on
> the state, as Nelson's osmotic velocity does. **Proposition RL4**: that density
> can be solved for (mean-field), supplied by the future (a two-time problem) or
> pinned by a reservoir. **Definition RL0**: a sea of hairpins, worlds that run
> forward and back along the same trajectory, of depth `s`. **Proposition RL5**:
> against such a sea a mass-action rule has the local hazard `|Theta| c/s` and an
> error of order `1/s`; a catalyst-initiated rule is exact once `s` exceeds the
> deepest deficit, but its hazard needs the actual count. Numerical: the
> Kolmogorov hazard reproduces `W` to Monte Carlo noise; mass action against an
> unpinned sea has error slope `-1.03` in the depth; catalyst-initiated is exact
> above `d* = 0.29`. Open: a rule local in both readings, streaming, and what
> fixes the depth.

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

1. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
2. [The question, and the model](#1-the-question-and-the-model)
3. [The flux the turns must carry](#2-the-flux-the-turns-must-carry)
4. [One rate per world cannot carry it](#3-one-rate-per-world-cannot-carry-it)
5. [Read backward, a history needs a density](#4-read-backward-a-history-needs-a-density)
6. [Where the missing information can live](#5-where-the-missing-information-can-live)
7. [A sea of hairpins](#6-a-sea-of-hairpins)
8. [The demo](#7-the-demo)
9. [Conclusion](#8-conclusion)
10. [Open items](#9-open-items)
11. [Verification](#10-verification)
12. [Sources](#11-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** Third note of the branch started in step 27
([`flux_lines_and_identity.md`](flux_lines_and_identity.md)), after step 28
([`lines_that_turn_in_time.md`](lines_that_turn_in_time.md), prefix LT). Step
28 gave each world a direction in time, $`\sigma = dt/d\tau = \pm1`$, and
equations of motion between and at its turns, but no rate for the turns that
runs in $`\tau`$ (LT-SP1). This note asks whether such a rate law can be
local, or must be mean-field. Like step 28 it is written to be read as a
tutorial. The table of §5 relates its three answers to the other
representations.

**Asks.** LT-SP1, in Bill Page's form (9 December 2026): can the
microdynamics of a directed world's turns and trajectory be determined in
$`\tau`$ from local quantities and possible interactions of trajectories that
reproduce the ladder's statistics, or is this necessarily a mean-field kind of
dynamics?

**Inherits.**
- From step 2
  ([`four_rule_microdynamics_equivalence.md`](four_rule_microdynamics_equivalence.md) §6.2):
  the no-go lemma (pairwise mass action among tracked worlds is quadratic in
  the occupancies, the QLE term is linear), its loophole (one participant
  drawn from a species of pinned density), and the reading of David
  Cyganski's four-rule scheme as mediation relocated into the rate law.
- From step 3 ([`sea_dressed_microdynamics.md`](sea_dressed_microdynamics.md)):
  the sea as that pinned species, exact at pinned depth.
- From step 24 ([`sea_depletion.md`](sea_depletion.md)): Proposition V3, an
  emission rule that draws on a finite sea is exact if and only if the sea is
  at least as deep as the run needs.
- From step 28: Definition LT2 (directed world), Proposition LT3 (equations
  of motion; every turn moves one unit of $`W`$ from its incoming momentum to
  its outgoing one, LT3(b)), Proposition LT4 (net crossing).
- From step 27: FL5 (the chord form of the current).

**Settles.**
- Proposition RL1: the flux the turns must carry is linear in $`W`$ at the
  centre of the chord and does not depend on the density at the departure
  point.
- Theorem RL3 (proved in Lean): no rule with one rate per world, however its
  forward and backward pieces are treated, reproduces the single-mode term.
  It is the one-body complement of step 2's lemma.
- Proposition RL2: read in $`\tau`$, a backward piece of any history meets
  its turn with Kolmogorov's reversed hazard, a ratio of densities.
- Proposition RL4: the information a turn rate in $`\tau`$ lacks can come
  from a solved density (mean-field), from the future (a two-time problem), or
  from a reservoir of pinned density; Definition RL0 reads the reservoir as a
  sea of hairpins.
- Proposition RL5, with its measurement: against an unpinned sea of depth
  $`s`$, a mass-action rule is wrong by $`O(1/s)`$ and a catalyst-initiated
  rule is exact once $`s`$ exceeds the depth the run needs.

**Corrects** nothing earlier. It sharpens the reply given in the chat of 9
December, which presented the reservoir argument without noting that step 2
had already made it in laboratory time; what is new here is its reading in
$`\tau`$.

**Leaves open.** RL-SP1 to RL-SP3 (§9).

**Companions.** `src/demo_rate_law_in_tau.py` prints every number below and
draws figure 1; `lean/Wpmw/RateLaw.lean` proves Theorem RL3.

---

## 1. The question, and the model

**What has to be reproduced.** Only $`W`$ on each slice of fixed time is
observable. Which pieces are joined into which worlds is not: the slice counts
of LT4 depend only on the ends of each world. So a rate law in $`\tau`$ need
reproduce the one-time distributions $`W(t)`$, not the ladder's statistics of
whole histories. Nelson's and Bohm's dynamics are the familiar example of two
path laws with the same one-time distribution.

**The model.** The question is about the quantum term of the QLE, so the
demo isolates it. For $`V(x) = V_1\sin kx`$ and a particle held at a position
$`x`$ (the Raman–Nath limit, no streaming), the Wigner function evolves on the
momentum lattice $`p = j a`$, $`a = \hbar k/2`$:

```math
\frac{dW_j}{dt} = \gamma\,\bigl(W_{j+1} - W_{j-1}\bigr),\qquad
\gamma = \frac{V_1\cos kx}{\hbar} .
```

This is exact: $`\psi(x, t) = \psi_0(x)\,e^{-iV(x)t/\hbar}`$ and the
Jacobi–Anger expansion give
$`W(x, p, t) = \sum_n J_n(2\gamma t)\,W_0(x, p + n a)`$ (Part A3). From
$`W_j(0) = \delta_{j0}`$,

```math
W_j(t) = J_{-j}(2\gamma t),
```

which turns negative at once (Part A2). The demo takes $`\gamma = 0.5`$,
$`0 \le t \le 3`$ and sites $`-25 \le j \le 25`$; at $`t = 3`$ the minimum of
$`W`$ is $`-0.339`$.

---

## 2. The flux the turns must carry

**Proposition RL1 (the flux identity).** *The quantum term of the QLE is the
momentum divergence of transfers along chords: for each midpoint $`P'`$ and
half-chord $`\xi`$, a transfer from $`P' + \xi`$ to $`P' - \xi`$ of flux*

```math
\Phi_t(X;\,P'+\xi \to P'-\xi) = \Theta(X,\xi)\,W(t, X, P') ,
```

*a negative flux meaning the opposite direction. On the lattice,
$`\Phi(j'+1 \to j'-1) = \gamma W_{j'}`$.*

*Proof.* On the lattice, site $`j`$ gains the transfer of midpoint
$`j' = j + 1`$ and loses that of $`j' = j - 1`$, which gives
$`\gamma(W_{j+1} - W_{j-1})`$ (Part A1). In general this is the event rule of
the ladder: a parent at $`P'`$ deposits $`+1`$ at one end of the chord and
$`-1`$ at the other at rate $`\lvert\Theta(X,\xi)\rvert`$, and FL5 writes the
same term as a current. $`\square`$

By LT3(b), every turn of a directed world, whichever of its four readings,
moves one unit of $`W`$ from its incoming momentum to its outgoing one. So the
turns must carry exactly $`\Phi`$. The point of RL1 is in its right-hand
side: the flux is **linear in $`W`$ at the midpoint** and contains **no
factor for the density of worlds at the departure point** $`P' + \xi`$.

---

## 3. One rate per world cannot carry it

A rule with one rate per world lets each world turn on its own, at a rate
$`q`$ fixed by where it is and by $`V`$. The flux it carries out of a point is
$`q`$ times the density of worlds there, which vanishes where there are none;
$`\Phi`$ need not.

**Theorem RL3 (no one-body rule).** *On $`M \ge 2`$ momentum sites, let the
forward pieces (density $`u \ge 0`$) and the backward pieces (density
$`v \ge 0`$) each follow a one-body jump rule, with generators $`G_+`$ and
$`G_-`$: matrices whose off-diagonal entries, the rates, are nonnegative and
whose columns sum to zero. Suppose the change of $`W = u - v`$ depends on
$`W`$ alone, $`G_+u + G_-v = A(u - v)`$ for all $`u, v \ge 0`$, where $`A`$ is
the single-mode term, $`(A W)_j = \gamma(W_{j+1} - W_{j-1})`$ with
$`\gamma \ne 0`$. Then no such generators exist.*

*Proof* (Lean, `lean/Wpmw/RateLaw.lean`). Applying the identity to basis
vectors gives $`G_+ = A`$ and $`G_- = -A`$ (`closure`). But $`A`$ has zero
diagonal, and a generator with zero diagonal is zero, because its columns are
nonnegative off the diagonal and sum to zero (`generator_zero_diag`). Since
$`A \ne 0`$, neither $`A`$ nor $`-A`$ is a generator (`chord_not_generator`).
$`\square`$

The hypothesis "for all $`u, v \ge 0`$" says that adding W-null material
(equal densities of forward and backward pieces) must not change how $`W`$
evolves. In words: **an odd kernel with zero diagonal is not a rate matrix**,
with either sign. The flux form of the same statement, `one_body_flux`: no
fixed rate $`q`$ makes the flux $`n\,q`$ equal $`\gamma w`$ for every density
$`n \ge 0`$ and midpoint value $`w`$.

RL3 is the one-body half of a two-sided obstruction. Step 2 showed that
pairwise mass action among tracked worlds is quadratic and so too much; RL3
shows that one rate per world is too little. What lies between is a rate
**linear in the occupancy of a mediator** (the parent at the midpoint) that
moves a quantum regardless of the occupancy where it starts: the ladder's
single rule. Rule (0) of the demo, which lets every positon reflect itself
about an imagined parent at rate $`\gamma`$, is one instance: it never makes
$`W`$ negative, and its $`L^1`$ error at $`t = 3`$ is 2.95, as large as
$`W`$ itself.

Compare Kac's and Ord's walkers (Kac 1974; McKeon and Ord 1992), which
reverse direction in time at a constant local rate and reproduce the
telegraph and Dirac equations. There the coupling between the two directions
acts at the walker's own point, so a one-body rule suffices. The QLE's term
is set at the centre of a chord and acts at its ends.

---

## 4. Read backward, a history needs a density

The single rule is local in laboratory time: a parent at $`P'`$ fires at rate
$`\lvert\Theta\rvert`$ and puts a positon at one end of the chord and a
negaton at the other. In the reading of step 28 the negaton is a backward
piece, and in $`\tau`$ order it arrives at the event from the future. Its
turn is not caused by anything it carries.

**Proposition RL2 (the Kolmogorov hazard).** *Let a history be generated in
laboratory time, and let $`b(t, P)`$ be the density of events that end
backward pieces at $`(t, P)`$ (going back in $`t`$) and $`n_-(t, P)`$ the
density of backward pieces there. A backward piece followed in $`\tau`$
meets such an event in $`[t - dt, t]`$ with probability $`h\,dt`$,*

```math
h(t, P) = \frac{b(t, P)}{n_-(t, P)} .
```

*For the lattice single rule (positon parents put $`+1`$ at $`j - 1`$ and
$`-1`$ at $`j + 1`$ when $`\gamma > 0`$, negaton parents the reverse), the
densities obey
$`\dot n_+(j) = \gamma[n_+(j+1) + n_-(j-1)]`$ and
$`\dot n_-(j) = \gamma[n_+(j-1) + n_-(j+1)]`$, and*

```math
h(t, j) = \gamma\,\frac{n_+(t, j-1) + n_-(t, j+1)}{n_-(t, j)} .
```

*Proof.* Of the backward pieces present at $`(t, P)`$, a fraction
$`b\,dt/n_-`$ began in $`[t - dt, t]`$; this is Kolmogorov's reversal of a
Markov process (Kolmogorov 1937). On the lattice, $`b`$ is the rate at which
negatons are born at $`j`$, and $`n_+ - n_-`$ obeys the QLE term (Part A4,
A5). $`\square`$

The hazard depends on the state, not only on $`V`$ and the point. At
$`t = 0.5`$ and $`j = 1`$ it is 2.0007 from $`W_0 = \delta_0`$ and 2.1219
from $`W_0 = (\delta_0 + \delta_2)/2`$ (Part C). This is the structure of
Anderson's reverse-time diffusion, whose drift
$`b - D\nabla\ln p`$ needs the density, and of Nelson's osmotic velocity
$`(\hbar/2m)\nabla\ln\rho`$, the starting point of David Cyganski's memo *Bohm
to Nelson and four action Wigner*. It is also why a generative diffusion model
has to learn the score $`\nabla\ln p`$: running a stochastic process backward
needs its density.

---

## 5. Where the missing information can live

**Proposition RL4 (three places).** *A turn rate for directed worlds read in
$`\tau`$ needs the density of backward pieces where the turn happens. It can
come from:*

| | source | what the rule is | relation to other representations |
|---|---|---|---|
| (i) | a density solved beforehand | the Kolmogorov hazard RL2, from the forward fields | mean-field; Nelson, Anderson |
| (ii) | the future | the actual backward pieces, which the history after $`t`$ supplies | a two-time problem; Drummond and Reid, slides 12, 13 and 28 |
| (iii) | a reservoir of pinned density | a local two-body rule against a sea | a Lorentz gas; steps 2 and 3; reading (5) of the slides |

(i) is a rule that depends on the state, and (ii) is a rule over the whole
interval, not an evolution. Only (iii) gives a rate that a world can apply
from what is at its own point. This is an argument, not a theorem: it covers
rules built from one-body rates and two-body encounters, and does not exclude
more elaborate many-body rules.

*Added 23 December 2026.* Step 30 ([`interacting_lines.md`](interacting_lines.md))
finds such a rule, and with it a fourth place: the other worlds themselves,
counted at the same time and position. It needs no sea, and reproduces the model of
§1 with the exact number of folds. RL1, RL2, RL3 and RL5 stand.

---

## 6. A sea of hairpins

**Definition RL0 (hairpin, sea of depth $`s`$).** *A hairpin is a directed
world that runs forward and back along the same piece of trajectory: a
forward and a backward piece at the same points, which is an aligned sea pair
read in $`\sigma`$. It contributes nothing to $`W`$ and nothing as a catalyst,
since its two pieces would act with opposite signs. A sea of depth $`s`$ has
$`s`$ hairpins per cell.*

**Proposition RL5 (two kinetics against the sea).** *Let an unpaired world of
sign $`\varepsilon`$ at $`P'`$ and a hairpin at the same point react: the
hairpin is cut, and its two halves leave as an unpaired positon and an
unpaired negaton at the ends of the chord, the positon at
$`P' - \mathrm{sgn}(\varepsilon\Theta)\,\xi`$. Opposite unpaired worlds at the
same point recombine into a hairpin. Let $`H`$ be the number of hairpins at
the parent's point.*

*(a) Mass action: rate $`\lvert\Theta\rvert/s`$ per (unpaired world,
hairpin) pair. The flux is*

```math
\frac{\Theta}{s}\,H\,W(P') = \Theta\,W(P')\,\Bigl(1 + \frac{H - s}{s}\Bigr) :
```

*exact while the sea stays at depth $`s`$, otherwise wrong by $`(H - s)/s`$.
Read in $`\tau`$, a hairpin's backward half meets its cut with the hazard
$`\lvert\Theta\rvert\,c/s`$, $`c`$ the density of unpaired worlds at its
point, which it can read locally and which does not depend on anything
farther away.*

*(b) Catalyst-initiated: rate $`\lvert\Theta\rvert`$ per unpaired world, a
hairpin at its point taken if one is there. The flux is exactly
$`\Theta W(P')`$ as long as no point's sea runs dry: exact if and only if the
depth exceeds the deepest deficit the run produces (Proposition V3 of step 24,
in this model). Read in $`\tau`$, its hazard is
$`\lvert\Theta\rvert\,c/H`$, which needs the actual count $`H`$.*

*Proof.* The flux formulas are mass action and the chord rule (Part A6); the
hazards are RL2 with $`b = \lvert\Theta\rvert\,c\,H/s`$ and $`n_- = H`$ for
(a), and $`b = \lvert\Theta\rvert\,c`$ for (b). $`\square`$

So a pinned sea makes the rate in $`\tau`$ local: (a) with a known depth
$`s`$ is the Lorentz gas, light particles scattering off a bed of fixed
scatterers, and the price is an error of order $`1/s`$ wherever the sea is not
at its pinned depth. Step 3 already used this kinetics in laboratory time and
found it exact at pinned depth. Rule (b) is the ladder's emissive kinetics: it
needs depth only for supply, as step 24 found, but read backward it needs to
know $`H`$. The unpaired backward pieces that cuts produce are a fraction of
order $`\lvert W\rvert/s`$ of all backward pieces at a point, so a rule that
gives every backward piece the hazard $`\lvert\Theta\rvert c/s`$ is right to
the same order.

---

## 7. The demo

`src/demo_rate_law_in_tau.py` runs four rules on the model of §1.

- **Rule (0), one rate per world** (exact expectation): $`L^1`$ error 2.95 at
  $`t = 3`$, against an $`L^1`$ norm of 2.91 for the exact $`W`$; it never
  goes negative.
- **Rule (a), directed worlds in $`\tau`$ with the hazard of RL2** (Monte
  Carlo, mean-field). Loops are started at $`t = 3`$ from the negaton density,
  9.5428 per initial world, as A4 predicts; each runs backward until the
  hazard turns it, which happens before $`t = 0`$ for every loop because the
  cumulative hazard diverges there. The $`L^1`$ error at $`t = 3`$ falls from
  0.298 at $`10^4`$ loops to 0.017 at $`10^6`$. Six more runs of $`10^6`$
  loops have mean single-run error 0.0318 and an error of their mean of
  0.0122, a ratio of 2.61 against $`\sqrt6 = 2.45`$ for pure noise:
  consistent with no bias.
  The rule works, and it needs the solved fields $`n_\pm`$.
- **Rule (c), mass action against a sea of depth $`s = d N_0`$** (stochastic,
  $`N_0 = 100\,000`$, 16 seeds, $`\tau`$-leaping with step 0.001; the sea is
  not pinned: cuts deplete it and recombinations refill it). Error of the
  mean at $`t = 3`$: 0.95 at $`d = 1`$, 0.35 at $`d = 3`$, 0.108 at
  $`d = 10`$, 0.034 at $`d = 30`$, 0.012 at $`d = 100`$, against 0.0049 at
  infinite depth (step size). The slope of the error above that floor against
  $`d`$, for $`1 \le d \le 30`$, is $`-1.03`$; the largest departure of the
  sea from its depth, $`\max\lvert H/s - 1\rvert`$, falls in step (0.255,
  0.093, 0.029, 0.010, 0.003).
- **Rule (c′), catalyst-initiated against the same sea.** The deepest deficit
  any site reaches at large depth is $`d^* = 0.290`$. Below it events are
  blocked (72 per cent at $`d = 0.03`$, 34 per cent at $`d = 0.1`$) and the
  error is of order 1; from $`d = 0.3`$ up nothing is blocked and the error,
  0.003 to 0.010, is at the floor.

![A rate law in tau](https://raw.githubusercontent.com/billpage/wpmw/output/figures/rate_law_in_tau.png)

**Figure 1.** *(a) $`W_j`$ at $`t = 3`$: exact (bars), rule (0) (squares),
rule (a) with $`10^6`$ loops (circles), rule (c) at depths 1 and 30
(triangles). (b) The $`L^1`$ error at $`t = 3`$ against the depth $`d`$:
mass action (blue; filled, the error of the mean of 16 seeds; open, a single
seed) falls as $`1/d`$ (thin line); catalyst-initiated (green) drops to the
floor at $`d^*`$ (dotted). Horizontal lines: infinite depth (dashed), rule (0)
(dash-dot), rule (a) (dotted). (c) The hazard $`h(t, j)`$ of RL2 that a
backward world needs in rule (a): it diverges as $`t \to 0`$, where the
negatons that exist were all just born.*

---

## 8. Conclusion

A rate law in $`\tau`$ is not necessarily mean-field, but it cannot be
one-body (RL3), and read backward it needs a density (RL2). That density can
be solved for (mean-field), supplied by the future (a two-time problem), or
pinned by a reservoir. With a sea of hairpins of depth $`s`$, the rule is
local and two-body: in Stueckelberg's form of LT3,

```math
\frac{dt}{d\tau} = \sigma,\quad \frac{dq}{d\tau} = \sigma\,\frac{p}{m},\quad
\frac{dp}{d\tau} = -\sigma\,\nabla V ,
```

and a hairpin at $`(t, X, P')`$ is cut at rate $`\lvert\Theta(X,\xi)\rvert/s`$
per unpaired world at the same point, its halves leaving along the chord to
$`P' \pm \xi`$, while opposite unpaired worlds meeting at a point close into a
hairpin. In the language of step 28: the sea is a reservoir of worlds that
already run both ways in time, so a world never has to wait for a backward
partner to arrive from the future. The cost is an error of order $`1/s`$
where the sea departs from its depth, measured here with slope $`-1.03`$.
Whether such a sea exists, and what fixes its depth, is the owner's question
(RL-SP3).

---

## 9. Open items

- **RL-SP1.** A rule that is local in both readings: with catalysed
  absorption (the reverse of a cut) added to the cuts at matching mass-action
  rates, is every piece's hazard in $`\tau`$, not only that of a hairpin's
  half, local to order $`1/s`$, and how does the sea's departure from its
  depth then scale?
- **RL-SP2.** Streaming: the demo holds the particle at one position. With
  $`x`$ free (the harmonic-plus-single-mode model of step 28, then the
  Pöschl–Teller well), hairpins stream too and the sea is pinned only on
  average; does the $`1/s`$ law survive?
- **RL-SP3.** Ontology: is the sea of hairpins the ladder's sea of aligned
  pairs under (S′), and what fixes its depth $`s`$? Step 24 found that a
  catalyst-initiated rule needs a depth that grows with time in a bound
  anharmonic system; a mass-action rule needs depth for accuracy instead.

---

## 10. Verification

`WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_rate_law_in_tau.py`
(about a quarter of a minute; seed 20261210; `--parts A` for the exact checks
alone). Part A is exact (SymPy, with one value by mpmath); Part B is an exact
expectation; Parts C to E are numerical. Captured:

```text
========================================================================
Part A: exact statements (SymPy)
========================================================================
  A1 chord transfers: gain - loss at j = gamma*W[j + 1] - gamma*W[j - 1];
     minus the lattice term: 0
  A2 W_j = J_(-j)(2 gamma t):
     dW_j/dt - gamma (W_(j+1) - W_(j-1)) = 0
  A3 Jacobi-Anger at z = 1.7, u = 0.6: |difference| = 1.1e-16
     (so W(x,p,t) = sum_n J_n(2 Gamma t) W0(x, p + n a) for V1 sin kx)
  A4 births: d(n+ - n-)/dt - gamma (W_(j+1) - W_(j-1)) = 0
     total unsigned d(sum n)/dt = 2 gamma sum n, so the negatons at T number
     (e^(2 gamma T) - 1)/2 = 9.5428 per initial world
  A5 hazard of a negaton at j being met (going back in t) by its birth:
     h = gamma*(n_m[j + 1] + n_p[j - 1]) / n_m[j]
     (births of negatons at j over negatons at j)
  A6 mass-action flux (gamma/s) (s + delta) W = W*delta*gamma/s + W*gamma:
     exact when the sea at the site has depth s, bias delta/s otherwise

========================================================================
Part B: rule (0), one rate per world (exact expectation)
========================================================================
  each positon at j moves to j - 2 at rate gamma: mean W at t = 3
  L1 error against the exact W = 2.9504 (the exact W has L1 norm 2.9077,
    minimum -0.3391; rule (0) never goes negative)

========================================================================
Part C: rule (a), directed worlds in tau with the Kolmogorov hazard
========================================================================
  negatons at T per initial world: 9.5428
  cumulative hazard at t = 1e-9 (must diverge, so every negaton was born):
    min over occupied sites 22.2
  hazard at t = 0.5, j = 1: 2.0007 for W0 = delta_0; 2.1219 for W0 = (delta_0 + delta_2)/2
    (same V, same point, different rate: the hazard is a functional of the state)
  L =    10,000 loops: L1 error at t = 1, 2, 3: 0.0318, 0.2000, 0.2982;
    turn time: median 2.347, min 1.2e-03
  L =   100,000 loops: L1 error at t = 1, 2, 3: 0.0183, 0.0310, 0.1146;
    turn time: median 2.352, min 2.4e-05
  L = 1,000,000 loops: L1 error at t = 1, 2, 3: 0.0098, 0.0256, 0.0166;
    turn time: median 2.356, min 3.8e-06
  6 more runs of 10^6 loops at t = 3: mean single-run L1 0.0318, L1 of their mean 0.0122;
    ratio 2.61 (pure noise gives about 6^(1/2) = 2.45)

========================================================================
Part D: rule (c), a sea of hairpins with a mass-action two-body rule
========================================================================
  N0 = 100,000 initial worlds, 16 seeds, tau-leaping dt = 0.001;
    depth s = d N0 hairpins per site
  d = infinity (rate gamma W exactly): bias 0.0049, per-seed 0.0217  (step size and noise)
  d =   0.03: bias L1 3.4979, per-seed L1 3.4979, max |H/s - 1| 0.9587
  d =    0.1: bias L1 2.6680, per-seed L1 2.6680, max |H/s - 1| 0.8023
  d =    0.3: bias L1 2.0259, per-seed L1 2.0260, max |H/s - 1| 0.5584
  d =      1: bias L1 0.9517, per-seed L1 0.9517, max |H/s - 1| 0.2553
  d =      3: bias L1 0.3516, per-seed L1 0.3520, max |H/s - 1| 0.0925
  d =     10: bias L1 0.1078, per-seed L1 0.1081, max |H/s - 1| 0.0286
  d =     30: bias L1 0.0335, per-seed L1 0.0368, max |H/s - 1| 0.0097
  d =    100: bias L1 0.0121, per-seed L1 0.0238, max |H/s - 1| 0.0029
  slope of log(bias - floor) against log d for 1 <= d <= 30: -1.027

========================================================================
Part E: rule (c'), the same sea with catalyst-initiated events
========================================================================
  depth the run needs: deepest deficit of any site, any seed, at d = 1000:
    d* = 0.290
  d =   0.03: bias L1 3.2111, events blocked by an empty sea 7.16e-01
  d =    0.1: bias L1 2.1171, events blocked by an empty sea 3.43e-01
  d =    0.3: bias L1 0.0040, events blocked by an empty sea 0.00e+00
  d =      1: bias L1 0.0046, events blocked by an empty sea 0.00e+00
  d =      3: bias L1 0.0046, events blocked by an empty sea 0.00e+00
  d =     10: bias L1 0.0097, events blocked by an empty sea 0.00e+00
  d =     30: bias L1 0.0067, events blocked by an empty sea 0.00e+00
  d =    100: bias L1 0.0030, events blocked by an empty sea 0.00e+00

========================================================================
Part F: figure
========================================================================
  figure: rate_law_in_tau.png
```

**Lean.** `lean/Wpmw/RateLaw.lean` proves `generator_zero_diag`,
`chord_antisymm`, `chord_not_generator`, `closure`, `no_one_body_rule` and
`one_body_flux` (Theorem RL3). In words: a generator with zero diagonal is
zero; the matrix of `(A W)_j = γ (W_{j+1} − W_{j−1})` is antisymmetric with
zero diagonal and, for `γ ≠ 0`, is not a generator with either sign; if
`G₊ u + G₋ v = A (u − v)` for all nonnegative `u, v` then `G₊ = A` and
`G₋ = −A`; hence no pair of generators exists; and a flux `n q` with fixed `q`
cannot equal `γ w` for all `n ≥ 0` and `w`. `lean_build` of commit `5168754` (Lean 4.36.0,
Mathlib v4.36.0, 9 December 2026, log
`20261209-231011-build-wpmw/build.out`) returned `ok` with no `sorry`; run
`20261209-231019-wpmw-ratelaw-axioms` (`lean/Axioms.lean` lists the same
lines) gives, for each of the six theorems, `depends on axioms: [propext,
Classical.choice, Quot.sound]`. The Lean statement fixes the lattice as
`Fin M` without wrap-around and asks the identity for every nonnegative pair
`u, v`, which is the condition that W-null material leaves the evolution of
`W` unchanged. No CI job builds
Lean.

---

## 11. Sources

- A. Kolmogorov, "Zur Umkehrbarkeit der statistischen Naturgesetze", *Math.
  Ann.* **113**, 766–772 (1937).
- B. D. O. Anderson, "Reverse-time diffusion equation models", *Stoch. Proc.
  Appl.* **12**, 313–326 (1982).
- E. Nelson, "Derivation of the Schrödinger equation from Newtonian
  mechanics", *Phys. Rev.* **150**, 1079–1085 (1966).
- M. Kac, "A stochastic model related to the telegrapher's equation", *Rocky
  Mountain J. Math.* **4**, 497–509 (1974).
- D. G. C. McKeon, G. N. Ord, "Time reversal in stochastic processes and the
  Dirac equation", *Phys. Rev. Lett.* **69**, 3–4 (1992).
- P. D. Drummond, M. D. Reid, "Retrocausal model of reality for quantum
  fields", *Phys. Rev. Research* **2**, 033266 (2020).
- D. Cyganski, *Bohm to Nelson and four action Wigner* (August 2026) and
  *Wigner Collisions Diagram* (Sozi slides), project files; not in this
  repository.
- This ladder: steps 2, 3, 24, 27 and 28.
