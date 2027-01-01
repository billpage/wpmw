# Leaning worlds: worlds that answer yes or no, and change their answers

> First note of a new branch, which starts from Royer's interpretation of the
> Wigner function (supplement `signs_as_parities.md`): `W` at a point is `2/h`
> times the chance that the state is even about that point minus the chance that
> it is odd. A proposal, not adopted. It develops IL-SP7 and would replace both
> premises of step 30: a push acts in opposite senses on the two kinds of world,
> and no world turns in time. **Definition LW1**: worlds fill phase space
> evenly, and each answers yes (a positon) or no (a negaton); `W` is the excess
> of yes. Free interference needs only motion in straight lines with fixed
> answers (Remark LW2). **Definition LW3**: one world at each site of a lattice;
> each momentum row drifts by a whole number of sites, and a push changes
> answers, through a flow to which every row of a column contributes.
> **Proposition LW4** (Lean): the filling stays even by construction, and what
> is conserved is yes minus no together with the part of a change still owed,
> the remainder. The remainder can belong to the worlds if it both pushes and
> travels with them; it then counts as a fraction of an answer (**Proposition
> LW5**, Lean). **Definition LW6** gives each world a second bit, its leaning.
> **Proposition LW7** (Lean): if a leaning is worth half an answer, a world has
> four evenly spaced values and keeps its own count, and its answer changes only
> when it already leans the new way. Numerical results for one particle on a
> line: a Gaussian barrier transmits 0.4998(1) with remainders and 0.4984(9) on
> the ladder (exact 0.4997); the purity in step 28's well, which step 30 loses,
> is kept to `t = 48`; two tunnelling periods of a double well are followed with
> rms errors of 0.0077 and 0.0130, or 0.0064 when words of 64 worlds trade small
> answers of 1/8. On the ladder this works only if leaning worlds change first.
> The alternative, permanent answers and bent paths (**Propositions LW8, LW9**,
> Lean), also keeps the purity, but with the background at Royer's `2/h` it
> fails in the double well, because nothing restores an even filling
> (**Proposition LW11**, Lean); a background twice as deep suffices there.
> Relaxes, in this branch, the rule that a world's sign is permanent (WC6).
> Open: which leaning world changes, and what a leaning is (LW-SP1, LW-SP2),
> long times (LW-SP3), more particles (LW-SP5) and what a measurement does
> (LW-SP8).

*Ladder abstract — see the [full list](README.md#the-ladder).*

---

0. [What this note asks, settles and leaves open](#0-what-this-note-asks-settles-and-leaves-open)
1. [Worlds that answer](#1-worlds-that-answer)
2. [Interference without interaction](#2-interference-without-interaction)
3. [The rule: drift and push](#3-the-rule-drift-and-push)
4. [What is owed, and to whom](#4-what-is-owed-and-to-whom)
5. [Leaning](#5-leaning)
6. [Does it work?](#6-does-it-work)
7. [The alternative: permanent answers](#7-the-alternative-permanent-answers)
8. [Relation to the other representations](#8-relation-to-the-other-representations)
9. [What might leaning be?](#9-what-might-leaning-be)
10. [What this does not explain](#10-what-this-does-not-explain)
11. [Open items](#11-open-items)
12. [How the conclusions changed](#12-how-the-conclusions-changed)
13. [Verification](#13-verification)
14. [Sources](#14-sources)

## 0. What this note asks, settles and leaves open

**On the branch.** This note starts a new branch. The branch of steps 27 to 30 goes back to David Cyganski's slides and to
Stueckelberg's lines that turn in time. This one goes back to a different source, A. Royer's interpretation of $`W`$ as the expected value of parity (1977), which the supplement
[`signs_as_parities.md`](../supplement/signs_as_parities.md) summarises. Its seed is open item IL-SP7 of step 30
([`interacting_lines.md`](interacting_lines.md)). §8 relates the objects of this note to those of the other representations. Step 32
([`opposite_worlds.md`](opposite_worlds.md)) starts from the same source and goes in another direction: there parity is a relation between two opposite worlds, and no world holds an answer.

**Asks.** Bill Page, December 2026: can Royer's yes and no be the signs of worlds? What then becomes of the trajectory, and how is
interference represented? Can the state be stored as an array of bits? Does what a world still owes belong to the world?

**Standing.** A proposal by Claude, with the leaning suggested by questions of Bill Page. It is tested on three problems with one particle on a line. Its place as a step of the ladder does not make it part of the
WPMW ontology. That is Bill Page's decision.

**Inherits.** Royer's identity and its proof (RP1 of the supplement); the flux form and its current (FL5, step 27); the push as a count of worlds at one position
(IL1, step 30); the test problems of step 30 §7.

**Settles.** Definitions LW1, LW3 and LW6; Propositions LW4, LW5, LW7, LW8, LW9 and LW11. It answers IL-SP7 with a model that runs: yes, the sign can be a parity and the push a change of
signs.

**Replaces, in this branch only.** Both premises of step 30 (Definition IL0). A push acts in opposite senses on yes and no worlds, and no world turns in time.

**Relaxes, in this branch only.** The rule that no event changes a world's sign (Proposition WC6, step 25). Here worlds keep their paths and change their signs. §7 gives the alternative version,
in which worlds keep their signs and their paths bend.

**Corrects nothing** in the ladder. Corrections to an earlier form of this material are listed in §12, with the old labels.

**Leaves open.** LW-SP1 to LW-SP8 (§11).

**Companions.** `src/demo_parity_bits.py` (the rule on a lattice, §§3 to 6), `src/demo_signs_as_parities.py` (worlds at free positions, §§2, 6 and 7), and the studies `src/study_parity_worlds_bias.py` and
`src/study_double_well.py` (§§6 and 7); engines `src/wpmwlib/parity_bits.py`, `parity_bits_gpu.py` and `parity_worlds.py`; Lean file `lean/Wpmw/ParityWorlds.lean`.

---

## 1. Worlds that answer

One particle of mass $`m`$ on a line, in a potential $`V`$. $`X`$ and $`P`$ are position and momentum, $`h = 2\pi\hbar`$, and $`W(X, P)`$ is Wigner's function,
normalised so that $`\int W\,dX\,dP = 1`$.

Rotate the whole state by half a turn in phase space about a point $`(X, P)`$. Any state is the sum of a part that is unchanged by this (*even*) and a part that changes sign
(*odd*). Let $`p_+`$ and $`p_-`$ be the probabilities of finding the state even or odd. Royer (1977) showed that (supplement, RP1)

```math
W = \frac{2}{h}\,(p_+ - p_-) ,\qquad p_+ + p_- = 1 .
```

Royer's $`p_\pm`$ are probabilities. The model takes them to be *fractions of worlds*.

**Definition LW1 (worlds that answer).** *Phase space is filled evenly with worlds, at a density $`N_0\times 2/h`$, where $`N_0`$ is a large number. Each world has a position, a momentum and an
answer to the question "is the state unchanged by half a turn about me?" Of the worlds near $`(X, P)`$, the fraction $`p_+(X, P)`$ says yes and $`p_-(X, P)`$ says no. With $`n_\pm`$ the densities of the two kinds per unit $`N_0`$,*

```math
n_\pm = \frac{2}{h}\,p_\pm = \frac12\Bigl(\frac{2}{h} \pm W\Bigr) ,\qquad
n_+ - n_- = W ,\qquad n_+ + n_- = \frac{2}{h} .
```

*The probability of finding the particle in a region is the number of yes minus the number of no there, divided by $`N_0`$.*

A yes world has the sign $`+1`$ and is this branch's *positon*. A no world has $`-1`$ and is its *negaton*.

$`W`$ is then no longer a number of worlds that somehow becomes negative. It describes how the worlds *answer*. $`W = 0`$ does not mean "nothing here". It means that the answers are evenly divided.

An analogy is a card display in a stadium. Every seat is taken, and everyone holds up a blue or an orange card. From a distance one sees an image. Grey areas are not empty; they are half blue and half orange.

![The model](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_model.png)

**Figure 1.** *(a) Three regions with equal numbers of worlds. (b) An elementary step: a "yes" world and a "no" world, neighbours in momentum at one position, exchange signs. (c) Two versions of the model: reading A,
with changing answers (§§3 to 6), and reading B, with permanent answers (§7).*

**The question refers to the state, not to the world.** An answer is a relation between one world and all the others. It is not a private property like a charge. For a pure state the relation can be expressed in terms of worlds alone.
Pair every world with one at the opposite point about $`Z`$, and count the pairs that agree minus the pairs that disagree. Four times that number, divided by $`N_0`$, is $`(p_+ - p_-)^2`$ at $`Z`$ (RP9 of the supplement).
*How strongly the worlds at a place are of one mind is set by how well the worlds on either side of it agree.*

**Each world answers only its own question.** Parity operators about different points do not commute, so no single system has definite answers for all points. The model does not require that. It requires only that the worlds at each point divide in the
proportion $`p_+ : p_-`$.

---

## 2. Interference without interaction

When no force acts, the quantum Liouville equation (QLE) says only that $`W`$ is transported along straight lines, and therefore so are $`n_+`$ and $`n_-`$.

**Remark LW2 (free motion).** *Every world keeps its answer and moves at its own velocity $`P/m`$, and nothing else happens.*

In zero-gap terms this is Proposition ZG6, and Bill Page made the same point about superpositions on 10 November 2026. Parity adds an explanation of what the stripes *are*.

![David's zero-gap state, carried by worlds in straight lines](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_free.png)

**Figure 2.** *David Cyganski's zero-gap state ([`zero_gap_superposition.md`](../supplement/zero_gap_superposition.md)), sampled with 7.8 million worlds ($`N_0 = 10^5`$; time in units $`ma^2/\hbar`$). (a), (d) Fraction of worlds saying yes. (b), (e) The two
counts. (c), (f) Their difference, and the exact density of Proposition ZG2. Dotted in (f): the same run with the worlds of the gap dealt half and half.*

- **At $`t = 0`$ the gap contains as many worlds as any other region.** Their answers form stripes. At each position in the gap the "yes" and "no" stripes balance, so the probability of finding the particle there is zero.
- **Then the stripes separate.** They lie at different momenta, so they travel different distances. By $`t = 1.5`$ they are side by side in position, and *that* is the fringe pattern.
- **Without the stripes there are no fringes.** If the worlds in the gap answer at random, the two pulses spread and merely overlap, as for a statistical mixture.
- **The agreement is as good as sampling allows.** The distance from the exact density is $`0.175`$, and counting noise alone would give $`0.176`$ (Part B of `demo_signs_as_parities.py`).

So interference requires neither a wave travelling with the particle nor any interaction between worlds. It requires only a particular initial pattern of answers, and motion.

---

## 3. The rule: drift and push

A force changes the pattern of answers. The rule is simplest when every world occupies a site of a lattice and its answer is stored in one bit: 0 for yes, 1 for no.

**The lattice.** Row $`j`$, with $`j`$ negative or positive, has the momentum $`p_j = j\,h_p`$. Along a row the sites are $`h_x = h_p\,\Delta t/m`$ apart. The initial bits are assigned from $`W`$ according to the probabilities of LW1, as evenly as possible, like the dots
in a printed grey tone. $`W`$ is not used again after that. For counting, 64 neighbours in a row form a *word*, and the words at one position form a *column*. The boundaries of the words stay where they are, and the worlds move through them.

**Definition LW3 (one step).** *One step $`\Delta t`$ consists of a push and a drift.*

1. *Vote.* $`N_j`$ is the number of yes minus the number of no in the word of row $`j`$.
2. *Flow.* Through the face between rows $`f - 1`$ and $`f`$ passes the amount $`z_f = \sum_{j} g(f - j)\,N_{j}`$ of yes, counted in changes of answer. The sum is over all rows of the column. A positive flow is towards larger momentum.
3. *Gain.* The word of row $`j`$ gains $`z_j - z_{j+1}`$, which is added to its *remainder* $`r_j`$.
4. *Change.* When $`r_j`$ passes $`+\tfrac12`$, a no of the word becomes a yes and $`r_j`$ falls by 1. When it passes $`-\tfrac12`$, a yes becomes a no and $`r_j`$ rises by 1. If several changes are due, several are made.
5. *Drift.* The whole row $`j`$ moves by $`j`$ sites, which is exactly $`p_j\Delta t/m`$.

**Every world moves for ever at constant momentum; the entire effect of the force is in the changing answers.** No world is created or destroyed, none turns in time, and no world ever tunnels. Where a "yes" meets a barrier it cannot cross, the answer is passed on to worlds in rows with enough
momentum to cross.

The weights are fixed by the potential. With $`n`$ rows, half-chords $`Y_k = \pi\hbar k/(n h_p)`$, $`0 < \lvert k\rvert < n/2`$, and a small step,

```math
g(u) \approx -\frac{\Delta t}{4\hbar\,n}\sum_{k}\frac{V(X + Y_k) - V(X - Y_k)}{\sin(\pi k/n)}\,\cos\frac{(2u - 1)\pi k}{n} .
```

The program uses the expression that is exact for a step of any length (Part A1 of `demo_parity_bits.py`). This is the current of Proposition IL1, with the whole force in it, classical part included.

- **Newton.** If $`V`$ is at most quadratic the difference is $`2Y_kV'(X)`$, and the push only shifts the pattern of votes by $`-V'(X)\Delta t`$ (A2).
- **The quantum mechanical feature is the range of the interaction.** At a barrier, rows far from the face also contribute (figure 3b).

![A column of words, the weights, and a remainder](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_push.png)

**Figure 3.** *A Gaussian barrier (§6) at $`t = 7`$, position $`x = -0.52`$. (a) Rows near $`p = 1`$. (b) The weights $`g`$, each curve divided by its largest value. (c) The remainder of the marked word.*

**The remainder is like a debt.** In the column of figure 3 no word gains more than 0.12 of a change in that step (Part B). Leap years work in a similar way: about a quarter of a day is owed each year, and a whole day is inserted when enough has accumulated.

**Proposition LW4 (what a push keeps).** *(a) The number of worlds at a site is always one. (b) In each column $`\sum_j (N_j + 2r_j)`$ does not change. (c) The changes made in a word up to any time equal the gains it received, up to the change of its remainder,
which is at most one as long as no word is full.*

*Proof.* (a) No step moves a world to an occupied site. (b) A change alters $`N_j`$ by 2 and $`r_j`$ by $`-1`$, and the gains of a column add up to zero (Lean: `push_conserves`). (c) Lean: `flips_track`, `remainder_le_half`. $`\square`$

Yes minus no *alone* is not conserved exactly. The remainders are part of the state. The next question is what they belong to.

---

## 4. What is owed, and to whom

In LW3 the remainder is *silent*, because only the votes generate the flow, and it *stays* where it is while the worlds drift past. Bill Page suspected that it belongs to the worlds. Two features of the rule can be changed.

- **It acts:** the flow is generated by $`N_j + 2r_j`$, so that remainders affect other words as votes do.
- **It is carried:** at each drift every world takes $`1/64`$ of the remainder of its word along.

All four combinations conserve $`\sum(N + 2r)`$ exactly. In Part I each was run 16 times.

| the remainder | barrier, $`h_p, \Delta t`$ = 0.125, 0.02 | 0.0625, 0.02 | 0.0625, 0.01 | well: purity at $`t = 48`$, finest | double well: rms error, finest |
|---|---|---|---|---|---|
| is silent and stays (LW3) | $`0.5003 \pm 0.0004`$ | $`0.5006 \pm 0.0002`$ | $`0.4998 \pm 0.0001`$ | $`0.988 \pm 0.001`$ | $`0.0079 \pm 0.0002`$ |
| acts and stays | $`0.4975 \pm 0.0007`$ | $`0.4974 \pm 0.0002`$ | $`0.4971 \pm 0.0001`$ | $`0.991 \pm 0.001`$ | $`0.0083 \pm 0.0001`$ |
| is silent and is carried | $`0.4977 \pm 0.0004`$ | $`0.4986 \pm 0.0002`$ | $`0.4984 \pm 0.0001`$ | $`1.055 \pm 0.001`$ | $`0.0111 \pm 0.0001`$ |
| acts and is carried | $`0.4978 \pm 0.0004`$ | $`0.4990 \pm 0.0001`$ | $`0.4994 \pm 0.0001`$ | $`0.992 \pm 0.001`$ | $`0.0077 \pm 0.0001`$ |
| *a real number at each site* | 0.4992 | 0.4997 | 0.4997 | 1.016 | |

The exact values are 0.4997, 1 and 0. "Finest" is $`h_p = 0.0625`$ with $`\Delta t = 0.01`$ for the well and $`0.005`$ for the double well; §6 describes the problems.

**Change both features or neither.** The two intermediate rules have an error at the barrier that finer lattices do not remove, and the third row also shows a spurious gain in purity. The first and last rules approach the exact values, and these tests do not decide
between them. A plausible explanation, not proved, is that a remainder that acts but stays put acts from a position its worlds have left, while one that travels silently is missing from the force at the position its worlds have reached.

So what is owed *can* belong to the worlds, provided it both acts and travels with them. A line of algebra then shows what kind of quantity it is.

**Proposition LW5 (when the remainder acts, the changes do not).** *Let the flow be made by the totals $`a_j = N_j + 2r_j`$. Then a push changes $`a_j`$ to $`a_j + 2(z_j - z_{j+1})`$, whichever answers are changed.*

*Proof.* A change adds 2 to $`N_j`$ and takes 1 from $`r_j`$ (Lean: `flips_invisible`). $`\square`$

The remainder then counts in the same way as a vote, and in the same units. Nothing in the rule makes it a different kind of quantity, such as an energy or a pressure. It is a *fraction of an answer*. It is still shared, however: at every step the program averages it over the 64 worlds of a word.

---

## 5. Leaning

Can each world have its own fraction, at the price of one more bit? It can, and no extra storage is needed, because the shared remainder already takes a 64-bit number for each word of 64 worlds.

**Definition LW6 (a large and a small answer).** *Each world has a large answer $`s = \pm1`$ and a small one $`c = \pm1`$, its* leaning. *Its value is $`v = s + c/K`$, with $`K`$ a power of 2. Both bits drift with the world, and the sum of the values in a word
makes the flow, as votes do in LW3. The flow through each face is rounded at random to whole changes of a small answer. There is no other remainder.*

What should happen when leanings accumulate? Two kinds of rule were tried.

- **Trade in the word.** $`K`$ small changes are exchanged for one change of a large answer, like coins for a note. The trade is made *late*, when all 64 small answers are used up, or *when paid*, as soon as the small answers of the word are $`K`$ changes away from balance.
- **The ladder.** With $`K = 2`$ the four values are evenly spaced, and no trade is needed. A world steps up or down *for itself* (figure 4a):

| value $`v`$ | the world says | leaning |
|---|---|---|
| $`+\tfrac32`$ | yes | yes |
| $`+\tfrac12`$ | yes | no |
| $`-\tfrac12`$ | no | yes |
| $`-\tfrac32`$ | no | no |

**Proposition LW7 (the ladder).** *A step up changes the small answer, and it changes the large one if and only if the world says no and leans to yes. It adds exactly 1 to $`v`$. The step down is the mirror image.*

*Proof.* This is adding one in binary; there are three cases (Lean: `rung_stepUp`, `answer_changes`). $`\square`$

One choice remains: which worlds of a word take the steps that are due. It can be *any* world, or *leaning worlds first*, meaning, for steps up, those that say no but lean to yes.

![The ladder, and the double well by rule](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_two.png)

**Figure 4.** *(a) The ladder. (b) The double well of §6, 16 runs for each point.*

The finest lattice, with words 0.02 wide (Part J, 16 runs). The shared remainder of the first row acts and is carried.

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

Why choosing *any world* fails is only partly understood. In a separate check (one run each, to $`t = 20`$, in Claude's workspace) the noise in the empty part of phase space grew faster with any world, to 15.0 against 10.8 out of 96 per word, and more steps were lost
because a word was on its last rung, 557 against 32. In both cases the noise was still growing (LW-SP3).

**What it costs.** One run of the ladder scatters by 0.004 at the barrier, more than ten times as much as with the shared remainder, because the flow is rounded to half answers.

**Why not use more bits?** Suppose each world had its own remainder as an unrounded real number. Its value would change only through the gains, and the gains depend only on the values (LW5). The answers would then influence nothing, and each world would in effect carry a
value of $`W`$. That is the row "a real number at each site" of §4, which is just an ordinary calculation with a wave function. With only one additional coarse bit, the answers still do most of the work.

**Which world changes its answer?** The choice is no longer arbitrary: it is a world that already leans the new way. What remains arbitrary is the choice among several such worlds, which is still made pseudo-randomly, and the rounding of the flow (LW-SP1). The ladder is the version in
which a leaning belongs most completely to an individual world. The late trade is the more accurate version. Neither has been adopted.

---

## 6. Does it work?

**Three test problems,** $`\hbar = m = 1`$, all with one particle on a line. Schrödinger's equation is used only to assign the initial answers and to check the final result.

- *Barrier:* step 30's Gaussian, height 0.75 and width 0.5. The exact transmission is 0.4997, and Newton's law alone gives 0.251.
- *Anharmonic well:* $`V = \tfrac12\omega^2x^2 + V_1\sin kx`$ with $`\omega = 0.4`$, $`V_1 = 0.5`$, $`k = 1`$ (steps 28 and 30). *Purity* is $`2\pi\hbar\int W^2`$ divided by its exact value. A fall means lost interference.
- *Double well:* $`V = \tfrac12\omega^2x^2 + b\,e^{-x^2/2w^2}`$ with $`\omega = 0.8`$, $`b = 3`$, $`w = 0.6`$. A packet starts at the bottom of the left well and is followed for two tunnelling periods of 59.8. The exact chance of finding it on the right swings between 0.02 and 0.97. Under
  Newton's law it stays below 0.14.

### 6.1 On the lattice

![The well at t = 24 from the bits](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_well.png)

**Figure 5.** *The anharmonic well at $`t = 24`$, rule LW3. (a) Counted from the bits of one run (0.77 MB). (b) Exact. (c) The bits themselves.*

**Barrier** (Part C, 16 runs each, rule LW3 with one bit).

| | transmission | scatter of one run |
|---|---|---|
| $`h_p = 0.0625`$, $`\Delta t = 0.02`$ | $`0.5006 \pm 0.0002`$ | 0.0008 |
| the same, $`\Delta t = 0.01`$ | $`0.4998 \pm 0.0001`$ | 0.0004 |
| first bits dealt independently | $`0.508 \pm 0.008`$ | 0.031 |
| no remainders, flow rounded at random | $`0.495 \pm 0.002`$ | 0.009 |
| remainders thrown away | $`0.9233 \pm 0.0001`$ | 0.0003 |

- *If remainders are discarded, the barrier disappears.* In the last row no answer ever changes, and the packet moves freely.
- *A memory is not strictly necessary.* Whole changes drawn at random with the correct mean also reproduce the effect of the barrier, with ten times the scatter.
- *The low noise is due to a numerical technique.* It comes from the even initial assignment, not from the model.

**Anharmonic well** (Part D, 8 runs each, purity).

| words | $`h_p`$ | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ | $`t = 48`$ |
|---|---|---|---|---|---|
| 0.16 wide | 0.125 | $`0.993 \pm 0.008`$ | $`0.988 \pm 0.015`$ | $`0.974 \pm 0.015`$ | $`0.849 \pm 0.015`$ |
| 0.08 | 0.125 | $`1.014 \pm 0.005`$ | $`1.011 \pm 0.004`$ | $`0.995 \pm 0.006`$ | $`0.964 \pm 0.005`$ |
| 0.08 | 0.0625 | $`1.001 \pm 0.002`$ | $`0.995 \pm 0.002`$ | $`0.984 \pm 0.002`$ | $`0.936 \pm 0.004`$ |
| 0.04 | 0.0625 | $`1.004 \pm 0.001`$ | $`1.002 \pm 0.002`$ | $`1.001 \pm 0.003`$ | $`0.988 \pm 0.001`$ |

By comparison, step 30's rule gives 0.995, 0.904 and 0.821 at $`t = 6`$, 12 and 24. It loses interference because a positon and a negaton that share a cell are removed, together with any variation of $`W`$ inside the cell (IL-SP1). Here nothing is ever removed. Since purity alone could conceal a wrong state, so the overlap with the exact $`W`$ was measured too: 0.999 at $`t = 24`$ for the last row.

The remaining loss comes from where a change is made. It cannot be at the wrong momentum, but it can be at the wrong position within its word, and this loss shrinks with the width of the word. With a real number at each site in place of a bit, nothing is lost up to $`t = 48`$ (the ratio is
1.016 to 1.032, an error of the grid).

**Double well** (Part F, 4 runs for each lattice, rule LW3).

| width of a word | $`h_p`$ | bits | rms error of the chance on the right |
|---|---|---|---|
| 0.16 | 0.125 | 0.07 MB | 0.053 |
| 0.08 | 0.125 | 0.14 MB | 0.026 |
| 0.08 | 0.0625 | 0.27 MB | 0.023 |
| 0.04 | 0.0625 | 0.54 MB | 0.013 |
| 0.02 | 0.0625 | 1.08 MB | 0.0077 |

**Halving the width of the word roughly halves the error, and a background at Royer's density $`2/h`$ is sufficient.** By LW4(a) the filling cannot become uneven. §7 shows why that matters.

![Purity by cell, and the double well](https://raw.githubusercontent.com/billpage/wpmw/output/figures/parity_bits_results.png)

**Figure 6.** *(a) Purity in the anharmonic well, on the lattice and with worlds at free positions (§6.2). (b) The double well on the lattice.*

**On a GPU** the words can be updated independently. The same integer arithmetic on a GTX 980 Ti gives the same bits as on the processor (Part G), at about $`10^{11}`$ worlds times steps per second, some 20 times as fast as twelve threads of that machine's processor. 2400 steps of the finest double well take 0.22 s.

### 6.2 Worlds at free positions

The first version of reading A had no lattice. Every world followed Newton's path, and the quantum part of the push was carried by exchanges of signs between neighbours in momentum (figure 1b; Lean: `exchange_net`, `exchange_number`), counted in cells. That version loses interference, and the loss is
a discretisation error due to the cells (Part E, 4 runs each, purity in the anharmonic well):

| cells | worlds per cell | $`t = 6`$ | $`t = 12`$ | $`t = 24`$ |
|---|---|---|---|---|
| $`0.25\times0.125`$ | 199 | $`0.859 \pm 0.004`$ | $`0.756 \pm 0.005`$ | $`0.637 \pm 0.009`$ |
| $`0.25\times0.125`$ | 796 | $`0.860 \pm 0.003`$ | $`0.756 \pm 0.001`$ | $`0.642 \pm 0.002`$ |
| $`0.125\times0.0625`$ | 199 | $`0.917 \pm 0.002`$ | $`0.846 \pm 0.001`$ | $`0.757 \pm 0.001`$ |
| $`0.0625\times0.03125`$ | 199 | $`0.9505 \pm 0.0002`$ | $`0.9066 \pm 0.0003`$ | $`0.844 \pm 0.001`$ |

Adding worlds does not reduce the loss. Smaller cells do, by about a third for each halving. The cause is that each exchange passes a sign to a partner at a random position in the neighbouring cell, which amounts to a small random step.

*The same in the double well*, two tunnelling periods, 80 worlds in each cell (`src/study_double_well.py`, sets 3 and 4):

| cells | runs | purity at $`t = 15`$ | at $`t = 60`$ | at $`t = 120`$ | rms error of the chance on the right |
|---|---|---|---|---|---|
| $`0.25\times0.2`$ | 4 | $`0.43 \pm 0.04`$ | $`0.20 \pm 0.03`$ | $`0.15 \pm 0.02`$ | 0.27 |
| $`0.125\times0.1`$ (figure 9b) | 4 | $`0.571 \pm 0.015`$ | $`0.254 \pm 0.013`$ | $`0.196 \pm 0.014`$ | 0.22 |
| $`0.0625\times0.05`$ | 4 | $`0.722 \pm 0.002`$ | $`0.389 \pm 0.005`$ | $`0.265 \pm 0.003`$ | 0.16 |
| $`0.03125\times0.025`$ | 3 | $`0.835 \pm 0.002`$ | $`0.549 \pm 0.002`$ | $`0.379 \pm 0.009`$ | 0.11 |

- **The loss shrinks with every halving, but full recovery is not reached.** Two periods is a long time, and even the finest cells lose most of the purity by the end. At $`t = 15`$ the logarithm of the purity falls by 42 to 45 per cent for each of the last two halvings, close to the half that a loss proportional to the width would give.
- **More worlds do not help here either.** Four times as many on the second row give 0.224 in place of 0.220 at the same step.
- **The step must shrink with the cells.** A cell cannot exchange more worlds than it holds. The table has a step of 0.005, except for 0.02 in the first row. At a step of 0.02 the force moves 2.4 of the finest cells in one step, and the error there is 0.15 in place of 0.11.
- **Using free positions is an expensive way to compute this.** The finest cells took 11 million worlds and more than two hours for each run, and reach 0.11. The coarsest lattice of §6.1, with 0.07 MB of bits, reaches 0.053.

It has not been shown that with free positions the loss vanishes in the limit of small cells.

---

## 7. The alternative: permanent answers

The rule of §3 gives up permanent signs. One can instead keep the signs permanent and let the paths bend. Classically every world is moved by the force $`-V'(X)`$. Quantum mechanics adds a further current of net sign in momentum, $`J_q`$, equal to the current of IL1 minus its classical part. It vanishes when the potential is at most
quadratic.

```math
\frac{\partial W}{\partial t} + \frac{P}{m}\frac{\partial W}{\partial X}
+ \frac{\partial}{\partial P}\bigl(-V'(X)\,W + J_q\bigr) = 0 .
```

**Proposition LW8 (two populations).** *Let half of $`J_q`$ be carried by "yes" worlds one way and half by "no" worlds the other way. Then*

```math
\frac{\partial n_\pm}{\partial t} + \frac{P}{m}\frac{\partial n_\pm}{\partial X}
+ \frac{\partial}{\partial P}\Bigl(-V'(X)\,n_\pm \pm \frac{J_q}{2}\Bigr) = 0 ,
```

*the difference of the two equations is the QLE, and the total stays at $`2/h`$ everywhere.*

*Proof.* The two currents differ by $`-V'W + J_q`$ and add up to $`-V'(X)\,(2/h)`$, which does not depend on $`P`$ (Lean: `cur_diff`, `cur_sum`). $`\square`$

These equations determine how many worlds of each kind go where, but not which individual worlds. There are two natural choices. In **reading A** the paths are fixed in advance and the answers change (§§3 to 6). In **reading B** each world keeps its answer, and each kind of world flows with its own velocity,

```math
\frac{dX}{dt} = \frac{P}{m} ,\qquad
\frac{dP}{dt} = -V'(X) \pm \frac{J_q}{2n_\pm} = -V'(X) \pm \frac{J_q}{2/h \pm W} .
```

The last term is a quantum force exerted collectively by all the worlds at $`X`$, acting in opposite directions on "yes" and "no" worlds.

**Proposition LW9 (the force is finite).** *The quantum force on a "yes" ("no") world is finite except where $`p_+`$ ($`p_-`$) is zero, that is, where the state is exactly odd (even) about that very point.*

*Proof.* RP1 with the formula above (Lean: `force`, `dens_pos`). $`\square`$

Special states do have such points: for "no" worlds the centre of a Gaussian packet is one. The usual way to define trajectories for $`W`$ is $`dP/dt = J/W`$ (Donoso and Martens 2001), which is infinite on whole curves, wherever $`W = 0`$. For that reason Oliva, Kakofengitis and Steuernagel (2018) conclude that
anharmonic systems have no trajectories in phase space. There is no conflict: the trajectories they consider belong to $`W`$, whereas those here belong to $`n_+`$ and $`n_-`$, which do not vanish where $`W`$ does.

![The same four worlds in the two readings](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_tracks.png)

**Figure 7.** *Four worlds meeting a barrier, the same four in both panels, chosen to show the effect. In (b) the two "yes" worlds cross although Newton would turn them back, and the two "no" worlds are held back although Newton would let them cross.*

This is how tunnelling appears in reading B. Of 2809 "yes" worlds followed from the incoming packet, 32.0 per cent cross instead of Newton's 25.2; of 1191 "no" worlds, 20.2 instead of 32.6. Both changes increase the excess of "yes" over "no" on the far side.

**Remark LW10 (two of three).** *Of paths given in advance by Newton, permanent signs and quantum mechanics, one can have any two. All three hold together only when $`J_q = 0`$, for instance in free or harmonic motion.*

So trajectories do not disappear, but neither are they unique. Moreover, some or all of the classical force can be transferred from the motion to the push while $`W`$ and the even filling remain unchanged; §3 transfers all of it. No observation singles out *the* path of a world, much as none singles out a gauge. This agrees with Proposition FL10 of
step 27.

### 7.1 For short times it works

![Results](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_results.png)

**Figure 8.** *Worlds at free positions. (a) A packet after meeting a barrier. (b) The anharmonic well: purity. The lines for step 30's rule and for parent events, its predecessor, are taken from step 30 §7.4; all use cells $`0.25\times0.125`$, and by §6.2 the loss in reading A belongs to them. (c), (d) $`W`$ in that well after 24
time units, exact and simulated; only the oval region was filled with worlds.*

The classical force can act on worlds as they move ("in flight") or be included in the push. Transmission at the barrier (Part C, $`N_0 = 10^4`$, cells $`0.25\times0.0625`$), and purity in the anharmonic well (Part D, $`N_0 = 2\times10^4`$, 8 runs for B and 4 for A; there "whole force" means that of the sine):

| | transmission | runs | purity, $`t = 6`$ | $`t = 12`$ | $`t = 24`$ |
|---|---|---|---|---|---|
| B, classical force in flight | $`0.504 \pm 0.003`$ | 16 | $`1.004 \pm 0.002`$ | $`1.004 \pm 0.002`$ | $`1.003 \pm 0.002`$ |
| B, whole force by push | $`0.513 \pm 0.003`$ | 16 | $`0.993 \pm 0.001`$ | $`0.998 \pm 0.001`$ | $`1.001 \pm 0.001`$ |
| A, classical force in flight | $`0.484 \pm 0.006`$ | 8 | $`0.962 \pm 0.007`$ | $`0.875 \pm 0.008`$ | $`0.783 \pm 0.003`$ |
| A, whole force by exchange | $`0.495 \pm 0.006`$ | 8 | $`0.858 \pm 0.006`$ | $`0.754 \pm 0.006`$ | $`0.628 \pm 0.009`$ |

Reading B preserves the interference, because nothing is removed and the cells are used only for counting. It has two shortcomings.

- **Noise.** One barrier run with $`N_0 = 10^4`$ has 830 000 worlds, and its transmission scatters by about 0.013. Step 30's rule at $`N_0 = 10^5`$ uses about a fifth as many worlds and scatters by about 0.001.
- **An error at finite size,** because $`2/h \pm W`$ has to be counted in cells. With the whole force by push it is the square of the cell width plus a term in one over the number $`n`$ of worlds per cell. With $`s`$ the cell area in units of the coarse cell, 2352 runs fit $`T = T_0 + 0.012\,s + 0.14/n`$ and give $`T_0 = 0.5008 \pm 0.0008`$. Without
  noise (a weighted lattice of worlds):

| cells | whole force by push | classical force in flight |
|---|---|---|
| $`0.25\times0.0625`$ | 0.5130 | 0.5051 |
| $`0.125\times0.03125`$ | 0.5034 | 0.4930 |
| $`0.0625\times0.015625`$ | 0.5007 | 0.4983 |

The first column extrapolates to 0.4998. The second changes sign on the way and cannot be extrapolated from three cells. On the finest cells it needs a step of 0.005 or less; at 0.02 it gives 0.4625.

### 7.2 For long times its filling fails

In the double well reading B is accurate for about half a period. Then the filling becomes uneven, $`\lvert W\rvert`$ exceeds $`2/h`$ in places, and by the end of the run the packet is in the wrong well.

**Proposition LW11 (an uneven filling).** *Let the worlds have density $`B + \sigma`$ instead of $`B = 2/h`$, so that $`n_\pm = \tfrac12(B + \sigma \pm W)`$, while the force on them is that of LW9, $`\pm J_q/(B \pm W)`$. Then*

```math
\text{net current} = J_q\Bigl(1 + \frac{B\,\sigma}{B^2 - W^2}\Bigr) ,\qquad
\frac{\partial\sigma}{\partial t} + (\text{classical flow}) = \frac{\partial}{\partial P}\Bigl[\frac{J_q\,W}{B^2 - W^2}\,\sigma\Bigr] .
```

*Proof.* Multiply densities by forces and add or subtract (Lean: `uneven_net`, `uneven_sum`). $`\square`$

So $`\sigma = 0`$ is a solution, but nothing restores it. Any unevenness is carried along and compressed, most strongly where $`\lvert W\rvert`$ is close to $`B`$. A packet at rest in a well is at that limit all the time.

**A deeper background helps.** Let the worlds fill phase space with density $`\nu\cdot 2/h`$, with a fraction $`\tfrac12(1 + \tfrac{h}{2}W/\nu)`$ of yes. Then $`B`$ is replaced by $`\nu B`$, and $`W`$ never comes near it. Without noise, on cells $`0.125\times0.1`$:

| depth $`\nu`$ | rms error of the chance on the right, two periods | the same, 4 times the lattice points |
|---|---|---|
| 1 (Royer) | 0.28 | 0.30 |
| 1.5 | 0.096 | |
| 2 | 0.026 | 0.018 |
| 4 | 0.016 | 0.016 |
| 8 | 0.017 | |

The run at depth 1 is chaotic: a repeat on another machine gave 0.36. At depths 2 and 4 the two machines agree to four digits.

![The double well](https://raw.githubusercontent.com/billpage/wpmw/output/figures/signs_as_parities_double_well.png)

**Figure 9.** *The chance of being in the right well, with random worlds ($`N_0 = 2\times10^4`$). (a) Reading B at depth 1 leaves the exact curve after half a period and then gives values that no probability can have. At depth 2 it follows the curve for two periods. (b) Reading A with worlds at free positions, on the same cells. The loss
shrinks with the cells (§6.2), and on a lattice reading A follows the curve (figure 6b).*

*Random worlds* (cells $`0.125\times0.1`$, 108 runs). "LW9" is the force above; "counted" uses $`n_\pm`$ counted from the worlds in place of $`\tfrac12(2/h \pm W)`$. The errors are for the mean of the runs, over all times.

| depth, force | $`N_0`$ | runs | rms error | largest error | overlap at $`t = 120`$ | purity at $`t = 120`$ |
|---|---|---|---|---|---|---|
| 1, LW9 | 20 000 | 12 | 0.24 | 0.78 | 0.54 | $`5 \pm 3`$ |
| 2, LW9 | 10 000 | 24 | 0.028 | 0.089 | 0.868 | $`0.836 \pm 0.008`$ |
| 2, LW9 | 40 000 | 16 | 0.016 | 0.049 | 0.916 | $`0.916 \pm 0.004`$ |
| 2, counted | 10 000 | 24 | 0.065 | 0.17 | 0.920 | $`0.980 \pm 0.006`$ |
| 2, counted | 40 000 | 16 | 0.021 | 0.074 | 0.985 | $`1.013 \pm 0.002`$ |
| 4, counted | 20 000 | 16 | 0.012 | 0.040 | 0.987 | $`1.008 \pm 0.004`$ |

*Finer cells* at depth 2, without noise. The force of LW9 holds if there are enough worlds in each cell. The counted force does not.

| cells | worlds per cell | force of LW9 | counted $`n_\pm`$ |
|---|---|---|---|
| $`0.125\times0.1`$ | 72 | 0.022 | 0.025 |
| $`0.0625\times0.05`$ | 18 | 0.043 | 0.24 |
| $`0.0625\times0.05`$ | 72 | **0.012** | 0.14 |
| $`0.0625\times0.05`$ | 162 | | 0.091 |

At depth 4 the counted force gives 0.010 on the finer cells with 72 worlds in each. At depth 1 it does not help (0.47).

**What this costs.** At depth 2 only half of the worlds effectively answer Royer's question, while the rest are as good as coin tosses. This raises again the question of the depth of the sea (step 24), but only if one wants permanent signs with smooth paths. The need for a deeper background is a property of reading B, not of the idea of worlds that answer.

### 7.3 The two readings on a lattice

**Remark LW12 (two readings, one operation).** *Two bits of a column that are exchanged can be read as two worlds that swap answers, or as two worlds that swap places. The array cannot tell the difference.*

The second description is reading B with jumps instead of bent paths. So choosing between reading A and reading B means deciding what a world *is*, and the numbers of §6.1 do not decide it. They do show that the simpler version, with straight paths and changing answers, passes the test that permanent signs with a smooth force fail. With leaning (§5) the
difference is less symmetric: a step on the ladder changes a single world and is not an exchange between two.

---

## 8. Relation to the other representations

| this note | step 30 | the compensated ladder (steps 14 to 26) | David Cyganski's fixed sea |
|---|---|---|---|
| a world: a site that drifts for ever | a line that may turn in time | a point with a fixed sign | a positon or a background negaton |
| positon, negaton: a world that says yes, no | forward and backward crossings of a time slice | worlds of sign $`+1`$, $`-1`$ | positons that move; a fixed, uniform background |
| where $`W = 0`$: as many yes as no | empty | whatever the ledger holds, in equal numbers | positons at the level of the sea |
| the push changes answers, or bends paths (reading B) | one unit steps between neighbouring cells | a parent emits or absorbs a pair | a pair moves by joining an occupied cell |
| the rate is linear in the net count (reading A); reading B divides by $`2/h \pm W`$ | linear | linear in the parents | a product of two occupancies; linear only for a deep sea |
| births and annihilations: none | on $`W = 0`$ | anywhere $`W \ne 0`$ | none |
| the background: $`2/h`$, set by $`\hbar`$; deeper for reading B | none | the sea of aligned pairs | a free number $`B`$ |
| a world's sign: changes, when it leans the new way | is its direction of time | permanent (WC6) | permanent |

The mean evolution is the same in every column (FL10). The last column is this note's reading of David Cyganski's August 2026 memo, slides and call of 10 November. His observation that $`W + 2/h`$ is a non-negative solution of the QLE is one of the origins of this model: $`W + 2/h = 2n_+`$. Royer encountered the same sum in 1989, as a two-slit count (supplement
§2.6). What is new here is that parity gives the background a physical meaning, and that negatons participate.

Beyond this repository:

- **Hall, Deckert and Wiseman (2014)** also have permanent worlds with forces between them, but in ordinary space and without signs. Of the two versions here, reading B is closer to theirs.
- **Donoso and Martens (2001)** move an ensemble with $`J/W`$; see LW9.
- **Lattice gases** share the structure of LW3: bits move by whole sites and then change according to a rule. In lattice gases the rule is local; here a whole column takes part.

A short search found no published model in which the even and odd populations have worlds of their own.

---

## 9. What might leaning be?

*Brainstorming, by Bill Page and Claude, 27 December 2026. Nothing in the note depends on it.*

| picture | what fits | what does not |
|---|---|---|
| **A ball in a double well, shaken by noise** (Bill Page). Two valleys are the two answers. The leaning says which side of its valley the ball is on, and the push of the other worlds tilts the landscape. | A ball near the ridge crosses first, which is exactly "leaning worlds first". | The rule has no valleys: an undisturbed world stays on its rung. The only noise comes from the rounding of the flow. |
| **A four-valued logic** (Bill Page): not possible, not certain, possible, certain; or known and not known. | Łukasiewicz's many-valued logics have evenly spaced truth values. With four, they are $`0, \tfrac13, \tfrac23, 1`$, and these are $`(v + \tfrac32)/3`$. | Belnap's better-known four values, true, false, both and neither, do not lie on a line. And no world here ever combines answers with "and" or "or". |
| **Voters.** The large answer is the vote and the leaning is the mood. | Swing voters change first. The words *vote*, *yes* and *leaning* already belong to it. | Voters are not moved by a whole column at once, with weights computed from a potential. |
| **A spin 3/2 in a magnetic field.** | Its four levels are $`-\tfrac32, -\tfrac12, +\tfrac12, +\tfrac32`$, and a transition is a step of 1. | The agreement is in the numbers only. No superposition of rungs occurs, and nothing rotates. |
| **A counter in binary.** | It is exact (LW7): a change of the large answer is a carry. | It says how, and not why. |

- **The first picture can be tested,** because it makes an additional prediction. If leaning is a position in a potential, an unpushed world should relax towards the bottom of its valley. A rule with such a relaxation would differ from LW6, and might curb the noise that still grows (LW-SP2).
- **The second picture suggests a question.** Which of the four words describes a world that says no and leans to yes: "not certain", or "not known"? The first is a statement about the world and the second about someone who asks. Since an answer in LW1 is a relation to the whole state, a leaning may reflect how far the *other* worlds have already moved.

---

## 10. What this does not explain

- **Why is probability given by an excess?** The rule "yes minus no" is a postulate. David Cyganski objects to a sea of worlds that "don't count". The objection is weaker here, since background worlds participate and answer the same question as all the others, but it is not removed.
- **Who asks a world its question?** In the laboratory one asks one question about one point, and one system gives one answer. In the model every world has its answer ready, whether or not anyone asks. That is an addition to quantum mechanics, and Royer would not have made it: for him an outcome does not show what was there before (supplement §2.5).
- **Does it explain Bell's inequality?** No. The four settings of the supplement's §3.3 are four points of the space of two particles, so they concern four different groups of worlds, and each group has the right fraction of yes. Nothing contradicts the $`2.19`$ found there. But in the laboratory a pair yields its answer only after the settings have been chosen, and
  the model does not yet explain how a measurement selects a world.
- **Where does the push come from?** Its strength is still determined by potential differences across a chord (IL-SP6), and it depends on a whole column at once, over all momenta. This reflects the non-local quantum term of the QLE, which neither version removes.
- **Not every pattern of answers corresponds to a quantum state.** The initial pattern has to be admissible, as in every model of this project.

---

## 11. Open items

- **LW-SP1.** *Which leaning world changes?* Several worlds of a word usually lean the new way, and a pseudo-random choice picks among them. So does the rounding of the flow. If every world has a definite answer, what decides?
- **LW-SP2.** *What is a leaning?* A position in a potential, a degree of certainty, or a count (§9)? A rule with relaxation would test the first. Is the ladder or the trade in the word the better model of it?
- **LW-SP3.** *Long times.* The noise on the ladder was still growing at $`t = 20`$ under both choices of world. Does it level off? Why exactly does "any world" fail?
- **LW-SP4.** *The smallest adequate background.* Most of the noise comes from worlds far from the region occupied by the state. How much of phase space has to be filled?
- **LW-SP5.** *More particles.* In $`n`$ dimensions the background has density $`(2/h)^n`$ and fills the whole space, which is worse than step 30. For two particles on a line the size of the array is squared, to about $`10^{13}`$ bits at the resolution of the barrier run, so a much coarser lattice is needed. There is one sign for each pair (supplement §3.3).
- **LW-SP6.** *Harder tests,* for both readings: two slits, more wells, and step 30's rule at equal cost.
- **LW-SP7.** *Permanent signs.* Is there a restoring force that keeps the filling of reading B even at depth 1? If not, how deep must its background be, and is there a reason for that depth? Depth 1.5 is not enough over two periods. Why does the counted force fail on finer cells at depth 2? Does reading B have an action, the one sought in IL-SP5?
- **LW-SP8.** *Measurement.* How is a single yes or no in the laboratory related to the worlds at that point? Royer's experiment (supplement §2.5) is the case to work out. The impulse shifts all worlds equally. In a harmonic well they then circle $`(X, P)`$ with their answers fixed, since there is no quantum force. The chance of level $`n`$ is an excess of yes over no, weighted by the
  $`W`$ of that level. But no individual world *has* an energy level, so the model does not yet say what happens in a single run that ends in level 3.

---

## 12. How the conclusions changed

This model was developed in the supplement between 24 and 27 December 2026 and was moved here on 27 December. Several statements made along the way were wrong. They are listed because earlier versions, commit messages and reviews still contain them.

| what was said | what is the case | corrected in |
|---|---|---|
| Reading A does not keep the interference. | The loss is an error of the cells (§6.2) and is absent on a lattice. | pull request 30 |
| The classical force in flight gets worse with finer cells (0.4640). | That number is an error of the time step (§7.1). | 26 December |
| Reading B at depth 2 fails on finer cells. | Only the counted force does (§7.2). | pull request 28 |
| The double well needs a deeper background. | Only reading B does (§§6.1 and 7.2). | pull request 30 |
| The GPU is about as fast as twelve threads. | The first program started 256 times too many threads and read each column from slow memory once for every row. It gave the right bits (§6.1). | pull request 32 |

**Old labels.** The supplement's labels for this material are retired and will not be used again.

| old | new | | old | new | | old | new |
|---|---|---|---|---|---|---|---|
| RP3 | LW1 | | RP11 | LW3 | | RP-SP1 | LW-SP4 |
| RP4 | LW2 | | RP12 | LW4 | | RP-SP2, RP-SP5, RP-SP7 | LW-SP7 |
| RP5 | LW8 | | RP13 | LW12 | | RP-SP3 | LW-SP6 |
| RP6 | LW9 | | RP14 | LW5 | | RP-SP4 | LW-SP5 |
| RP7 | LW10 | | RP15 | LW6 | | RP-SP6 | LW-SP8 |
| RP10 | LW11 | | RP16 | LW7 | | RP-SP8 | LW-SP1, LW-SP2 |

RP1, RP2, RP8 and RP9 stay in the supplement. Outputs captured below were printed before the move. They refer to "section 8" of the supplement, which is now §§6 and 7, and to RP6 and RP10, which are LW9 and LW11.

---

## 13. Verification

**Lean** (4.36.0, Mathlib v4.36.0), file `lean/Wpmw/ParityWorlds.lean`, status ok each time, axioms at most `propext`, `Classical.choice` and `Quot.sound`. What is proved is algebra and bookkeeping. The QLE itself and everything numerical are not formalised.

| results | commit | build log | axioms |
|---|---|---|---|
| LW8, LW9, one exchange of signs | `8fb8f85`, 24 December 2026 | `20261224-131928-build-wpmw/build.out` | `20261224-131943-wpmw-parity-worlds-axioms-2` |
| LW11 | `cebd229`, 26 December | `20261226-153102-build-wpmw/build.out` | `20261226-153131-wpmw-uneven-axioms` |
| LW4 | `7b94f11`, 26 December | `20261226-183343-build-wpmw/build.out` | `20261226-183359-wpmw-parity-bits-axioms` |
| LW5 | `4fb728c`, 27 December | `20261227-112214-build-wpmw/build.out` | `20261227-112246-wpmw-flips-invisible-axioms` |
| LW7 | `32c5414`, 27 December | `20261227-124952-build-wpmw/build.out` | `20261227-125005-wpmw-ladder-axioms` |

**Numbers.** All seeds are fixed. Errors are one standard error, by jackknife for the purity. Parts called exact are exact to rounding or by quadrature; everything else is numerical. The long runs were made on Bill Page's server (i7-6800K, 12 threads, GTX 980 Ti) from pinned commits.

### 13.1 The rule on a lattice

`WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_parity_bits.py`. Parts A to H at commit `7b94f11`, job `20261226-183342-parity-bits-demo`, 24 minutes on 12 threads. Times, and most rows of Part B, are left out, except in Part G, where they are those of the slow first program (§12). Later commits change only the wording of headings.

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

"T" is the transmission. "Flips refused" counts changes that were due when a word had no bit left to change; they stay in the remainder.

### 13.2 What is owed

Parts A, G and I at commit `4fb728c`, job `20261227-112214-parity-bits-remainder`, 9 minutes on the GPU. Part A repeats the output above. The rule LW3 gives the same bits as before the change of program (one barrier run). Summary (part):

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

### 13.3 Leaning

Parts G and J at commit `32c5414`, job `20261227-124952-parity-two-bits`, 24 minutes on the GPU. An error printed as 0.0000 is below 0.00005. Times are left out, since other work ran on the machine. Summary (part):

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

### 13.4 Worlds at free positions

`src/demo_signs_as_parities.py`, on two cores. Parts A to F at commit `e04fd3a`, Part H at `284f9ad`; the changes in between do not touch the earlier parts. Part A is exact or by quadrature; its other lines, and Part I, are in the supplement. In Part H the last line, 0.4640, is an error of the time step (§12).

```text
=== Part A: exact checks (part) ===
  A4 two fluids: current difference - (-V'W + Jq), current sum + V'B = 0 0
     force on a yes world - [-V' + Jq/(B + W)], on a no world - [-V' - Jq/(B - W)] = 0 0
  A5 one exchange of signs: net change (donor, receiver) = (-2, 2) , change in the
      number of worlds = (0, 0)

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
```

"Classical force in flight" means that the whole classical force acts on every world as it moves, and only $`J_q`$ is pushed. "By push" (or "by exchange") means that the force of the barrier, or of the sine wave in the well, is carried entirely by the push. "Floored" counts the kicks where $`2/h \pm W`$ was below 2 per cent of $`2/h`$ and was
raised to that.

*Error at finite size:* `src/study_parity_worlds_bias.py`, jobs `20261226-122111-parity-bias-study` (`27bfe3d`) and `20261226-142356-parity-bias-study-3` (`e782e13`), 2392 runs with seeds 0, 1, 2, ... Summary printed at `cebd229` (part):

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

*Double well, reading B by depth:* `src/study_double_well.py --sets XDS`, job `20261226-145411-double-well-depth` (`ea0ee36`); the 0.36 is from a run of the same script in Claude's workspace. Summary (part; "even" is the force of LW9, "counted" uses the counted $`n_\pm`$):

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

*Double well, finer cells and random worlds:* `--sets XN12S`, job `20261226-150634-double-well-worlds` (`596fb4c`), 91 minutes, seeds 0, 1, 2, ...; the errors over all times are from `--sets M` at `f1bd0f3`. Summary (part):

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

A lattice of 6 x 6 is counted per $`0.125\times0.1`$ and for each sign. Figure 9 shows three runs of each kind repeated in Claude's workspace (`--sets XGF`).

*Double well, reading A by size of cell:* jobs `20261227-104016-double-well-reading-a` (`--sets X3SM` at `b90a4d4`, 46 minutes) and `20261227-113718-double-well-reading-a-steps` (`--sets X4SM` at `9cf14f5`, 2 h 25 min). Summary (part; every line has 80 worlds per cell but the third, which has 318):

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

---

## 14. Sources

Full entries are in [`../../references/bibliography.md`](../../references/bibliography.md). Royer's papers and the work that followed them are listed in the supplement.

- **Royer, A.** *Phys. Rev. A* **15**, 449 (1977), https://doi.org/10.1103/PhysRevA.15.449
- Belnap, N. D. "A useful four-valued logic" (1977). Cited through the Stanford Encyclopedia entry below.
- Donoso, A.; Martens, C. C. *Phys. Rev. Lett.* **87**, 223202 (2001). https://doi.org/10.1103/PhysRevLett.87.223202
- Gottwald, S. "Many-Valued Logic," *Stanford Encyclopedia of Philosophy*. https://plato.stanford.edu/entries/logic-manyvalued/ (consulted for the truth values of Łukasiewicz's and Belnap's systems)
- Hall, M. J. W.; Deckert, D.-A.; Wiseman, H. M. *Phys. Rev. X* **4**, 041013 (2014). https://doi.org/10.1103/PhysRevX.4.041013
- Oliva, M.; Kakofengitis, D.; Steuernagel, O. *Physica A* **502**, 201 (2018). https://doi.org/10.1016/j.physa.2017.10.047
- In this repository: step 25 ([`world_clocks.md`](world_clocks.md), WC6), step 27 ([`flux_lines_and_identity.md`](flux_lines_and_identity.md), FL5 and FL10), step 30 ([`interacting_lines.md`](interacting_lines.md)), and the supplements [`signs_as_parities.md`](../supplement/signs_as_parities.md) and
  [`zero_gap_superposition.md`](../supplement/zero_gap_superposition.md).
