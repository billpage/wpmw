# Glossary

Terms used in the notes of [`analysis/`](analysis), [`supplement/`](supplement)
and [`algorithm/`](algorithm), with what each means *here*. A word is in this
list for one of three reasons:

1. it is used in **three or more notes**, and a reader has to carry it from one
   to the next;
2. it has **more than one sense**, or an ordinary English sense that misleads
   (*pair*, *row*, *floor*, *reading*);
3. it is **borrowed from outside this project's own field** and used in a
   specific sense (*eikonal*, *detailed balance*), however rarely.

Each entry says what the word denotes, where it is **defined** (the place to
read for the full statement and its hypotheses), and what to **not confuse** it
with. The entry is a pointer, not a substitute: where an entry and a note
disagree, the note is right, and the entry needs fixing.

Two companions answer related questions. **Where is a word used?** Run
`PYTHONPATH=src python3 -m wpmwlib.where_used eikonal`, which lists every file,
heading and sentence, definitional ones first, and cannot drift.
**Where is a theorem or open item?** [`analysis/INDEX.md`](analysis/INDEX.md).
**What does a symbol mean?** [`NOTATION.md`](NOTATION.md), which also states
the conventions the notes share.
**What is the project about, and in what order do the notes go?**
[`ORIENTATION.md`](../ORIENTATION.md).

This file replaces the two vocabularies that used to sit in
`ORIENTATION.md` §9 and `supplement/what_the_reach_is.md` §7; their entries
are merged here.

To suggest a term, tell whoever is editing; no process is needed. A tutorial
should still define a term in place at first use, in a sentence, and link here
for the rest.

**Status.** October 2026. Mathematical symbols are as in the notes an entry
links to. Words that are common in the notes only because they are common in
physics (*wavepacket*, *potential*, *momentum* in its ordinary sense) are not
listed; *momentum* is, for its one special sense.

[A](#a) · [B](#b) · [C](#c) · [D](#d) · [E](#e) · [F](#f) · [G](#g) · [H](#h) · [I](#i) · [K](#k) · [L](#l) · [M](#m) · [O](#o) · [P](#p) · [Q](#q) · [R](#r) · [S](#s) · [T](#t) · [U](#u) · [V](#v) · [W](#w)

---

## A

### absorbing boundary

The statement that beyond the [coherence horizon](#coherence-horizon) a world
is exactly free: all vertex activity is confined to
$`\mathrm{dist}(x, \mathrm{supp}\,V) \le L_c/2`$ (Proposition O4). A world
that leaves the active region keeps streaming; nothing eats it.

- **Defined:** [`open_position_space.md` §3](analysis/open_position_space.md#3-the-coherence-horizon),
  Proposition O4.
- **Not to confuse with:** a sponge layer or absorbing boundary condition of a
  numerical scheme.

### absorptive, emissive

The two ways to realise one residual event. Both put $`+1`$ at row
$`p + \xi_q`$ and $`-1`$ at row $`p - \xi_q`$ in the observable, so they agree in
$`W`$ and differ only in the ledger. **Emissive:** ionise a sea pair at the
parent's row; its positon becomes an unpaired world at $`p + \xi_q`$ and its negaton one
at $`p - \xi_q`$ (sea $`-1`$ pair, $`N`$ up by 2). **Absorptive:** remove a
unpaired negaton at $`p + \xi_q`$ and an unpaired positon at $`p - \xi_q`$, and a new sea
pair appears at the parent's row (sea $`+1`$ pair, $`N`$ down by 2). The
absorptive fraction is $`f`$; $`f = 1/2`$ is the sinkless case, not a law
(Theorem N3).

- **Defined:** [`ORIENTATION.md` §4](../ORIENTATION.md#4-what-the-residual-events-actually-are);
  [`stochastic_ledger.md` §1](analysis/stochastic_ledger.md#1-the-process);
  [`emission_and_absorption.md` §4](supplement/emission_and_absorption.md).
- **Not to confuse with:** absorption or emission of light. Nothing here
  radiates; the words name the sign of the sea's change. See
  [recombination](#recombination).

### action

For one world and a stretch of its trajectory, the number $`\int\mathcal L\,dt = \int(p\cdot dq - H\,dt)`$, with
the Lagrangian $`\mathcal L`$ of the whole configuration. It belongs to a trajectory and not to a point.
Divided by $`\hbar`$ it is what the world's [clock](#clock) gains, as long as no other world acts on it.

- **Defined:** P1 in [`phase_resonance_microdynamics.md` §2](analysis/phase_resonance_microdynamics.md#2-postulates);
  for a world of $`N`$ particles, [`world_clocks.md` §3](analysis/world_clocks.md#3-what-is-a-clock).
- **Not to confuse with:** the [chord action](#chord-action), which is the difference between two worlds;
  Hamilton's principal function, a field ([Hamilton's functions](#hamiltons-functions)); an *action* of
  the [four actions](#four-actions), which is a collision rule.

### admissibility

Postulate (A) of step 17: the ensembles that occur are exactly those whose
expected $`W`$ is the Wigner transform of some density operator
$`\rho \succeq 0`$. It is what makes a signed $`W`$ physical, and it is a
postulate separate from the compensated split, because compensation does not
by itself remove the possibility of an inadmissible state.

- **Defined:** [`compensated_ontology.md` §1](analysis/compensated_ontology.md#1-four-postulates);
  [`ORIENTATION.md` §7](../ORIENTATION.md#7-the-proposed-ontology).
- **Not to confuse with:** "allowed" in general. *Admissible negativity*
  (Proposition V1 of `sea_depletion.md`) means negativity that $`W`$ may have
  while $`\rho \succeq 0`$; it is the negativity the dynamics creates for free
  in a harmonic trap.

### advection

Transport of a quantity along a flow. Here: the free-streaming step
$`\partial_t W + (p/m)\,\partial_x W = 0`$ on the lattice, a shift of
position cells by an amount fixed by the row's momentum. It is exact when
$`\Delta t`$ makes the maximum shift a whole number of cells; the spectral
form is available only on a ring.

- **Defined:** [`phase_space_crystal_lattice_algorithm.md` §3a](algorithm/phase_space_crystal_lattice_algorithm.md#3a-free-streaming-advection);
  the ring and the open line in [`compensated_liouville_algorithm.md`](algorithm/compensated_liouville_algorithm.md).
- **Not to confuse with:** advection of the *world-particles*, which stream
  on Newtonian arcs and are not on a grid at all (see
  [streaming postulates](#streaming-postulates-s-s)).

### aligned pair

Two sea members, a positon and a negaton, whose clocks agree, so that their
misalignment $`\mu = 0 \pmod{2\pi}`$. Such a pair contributes exactly zero to
the observable $`E`$ (it is *dark*, and $`W`$-null) while remaining a live
participant in the dynamics. "Aligned" is the relation; "sea" says what the
pair is doing in the population; "dark" says it contributes nothing to $`W`$.
Each word is true of an aligned sea pair, and none implies the others.

- **Defined:** [`sea_phase_reference.md` §5](analysis/sea_phase_reference.md#5-definition-l0-the-sea-lock)
  (the relation, step 22); [`what_the_reach_is.md` §1.3](supplement/what_the_reach_is.md#13-three-ways-of-contributing-nothing).
- **Not to confuse with:** a *bound pair*, the older word for the same thing,
  withdrawn because nothing binds the members (step 20, open item Y-SP8); a
  *ket–bra pair*, which is a relation between two worlds about one particle (see
  [pair](#pair)); a [gray pair](#gray-pair).

### aperture

The region of phase space one event, or one reader, draws on: width $`dp`$ in
momentum and $`2y_{\max}`$ in separation, with area fixed by
$`B\,dp\,2y_{\max} = 1`$, so that at the physical density it holds **one**
pair on average. A sea of $`\beta`$ pairs per aperture is an *integer sea* of
depth $`\beta`$.

- **Defined:** [`sea_depletion.md` §5](analysis/sea_depletion.md#5-proposition-v4-granular-supply)
  (from Q9(c) of `force_blind_sea.md`).
- **Not to confuse with:** an optical aperture, or the old reading of the
  [reach](#reach) as an aperture, which
  [`what_the_reach_is.md` §3](supplement/what_the_reach_is.md) settles in
  favour of a *period*.

---

## B

### body

**Retired** (step 25, October 2026). In the ledger and sea notes it meant an
[unpaired world](#unpaired-world); in the multi-particle notes (steps 21 and
24) a physical [particle](#particle). Earlier commits keep it; current text
uses the two words, and keeps *-body* only in compounds such as *two-body*
that count a potential's arguments.

### unpaired-world inflation

The growth of the unpaired-world count $`N`$ beyond $`\lVert W\rVert_1`$: unpaired worlds of
opposite sign in one cell that could be removed without changing $`W`$. Each
unpaired world beyond the minimal ensemble is half a pair of sea debt. It also drains
the apertures a parent keeps returning to, so blocking falls as about
$`0.9\,e^{-0.55\beta}`$ rather than $`e^{-\beta}`$ (Proposition V6). The
[contact sink](#contact-sink-garbage-collection) removes it.

- **Defined:** [`sea_depletion.md` §3](analysis/sea_depletion.md#3-proposition-v2-the-seas-debt-is-the-negativity-made),
  Proposition V2 (ii); in four dimensions
  [`fourd_compensated_ledger.md` §8](analysis/fourd_compensated_ledger.md#8-corollary-m10-what-the-cost-scales-with).

---

### bond

In a world of several particles, one term of its potential: for a pair
potential, an interacting pair. The world's residual is a sum over its bonds,
each a family of exchange channels that move both particles of the bond at
once, so a world carries one bank of [integrators](#integrate-and-fire) per
bond and none per world-particle: $`N(N-1)/2`$ for $`N`$ fully coupled particles, as
an array of $`N`$ stations has $`N(N-1)/2`$ baselines.

- **Defined:** [`world_clocks.md` §5.4](analysis/world_clocks.md#54-proposition-wc4-banks-live-on-bonds),
  Proposition WC4.
- **For N particles:** all the bonds of identical particles read one kernel
  table, and a bond event moves its two momenta by $`\pm\xi_q`$, $`\mp\xi_q`$
  ([`world_clocks.md` §8.2](analysis/world_clocks.md#82-addendum-three-and-four-particles-in-many-worlds),
  Proposition WC9).
- **Not to confuse with:** a bound state, or the withdrawn *bound pair*; a bond
  is a term of the potential, not a binding.

## C

### carrier lock

Postulate (S) of **step 6**: sea particles sharing a cell and a momentum row
share a transported phase, up to the pumped misalignment. It is the
sea-wide strengthening of the per-pair darkness condition. Later notes treat
it as withdrawn or unnecessary
([`dark_sea_and_worldline_identity.md` §9](analysis/dark_sea_and_worldline_identity.md#9-three-collisions-of-notation);
[`permanent_pairing_density_matrix.md` §7](analysis/permanent_pairing_density_matrix.md#7-consequences-and-open-items)).

- **Defined:** [`relational_pairing_and_carrier_lock.md` §4](analysis/relational_pairing_and_carrier_lock.md#4-postulate-s-and-the-equivalence-theorem).
- **Not to confuse with:** the other postulate called (S), streaming
  ([streaming postulates](#streaming-postulates-s-s)); the *sea lock* of step 22
  ([sea lock](#sea-lock)); a *carrier* in the sense of
  [world](#world-carrier).

### chord

Two aligned pairs on one momentum row, at positions $`x - y`$ and $`x + y`$.
The pair of them has a misalignment $`\mu^{(P)} = \theta_i - \theta_j + Pd/\hbar`$
at any momentum $`P`$, and a chord's contribution to a [reading](#reading-reader) at
transfer $`\xi`$ is $`\propto U_{\rm res}\sin(2\xi y/\hbar + \mu)`$, with $`U_{\rm res}`$ the
potential difference across the chord, $`V(x+y) - V(x-y)`$, less its part linear
in $`y`$. A chord is a relation
between two sea pairs, not an object: it exists whenever two aligned pairs share
a row, and an unpaired world at the chord's midpoint can read it.

The half-length $`y`$ is the same coordinate as the ket–bra
[separation](#separation) of the density matrix, $`\rho(x+y, x-y)`$: the state
has nothing at those two ends, the sea has a chord there, and the chord's
winding is the phase rate the potential gives that element of $`\rho`$. The sea
reads the operator; the unpaired worlds carry the state. The difference of the
two ends' actions is the [chord action](#chord-action).

- **Defined:** [`supplement/chord_reading.md` §3](supplement/chord_reading.md#3-the-chord);
  the correspondence with $`\rho`$ in
  [§5](supplement/chord_reading.md#5-what-the-sum-over-chords-estimates).
- **Not to confuse with:** a chord of a circle or a graph; a [bond](#bond),
  two particles of one world, which has the same coordinate formulas but lies
  inside one world.

### chord action

The difference of the actions of the two worlds at the ends of a chord,
$`\Delta S = \hbar(\theta - \theta')`$, at $`\mathbf X \pm \mathbf Y`$. Its
Lagrangian splits into a part linear in $`\mathbf Y`$, whose Euler–Lagrange
equation is Newton's law (classical within a world), and the compensated
residual $`R(\mathbf X, \mathbf Y)`$ (quantum between worlds), whose transform
over $`\mathbf Y`$ is the whole event kernel. It is the one generating relation
of the world ontology; [bonds](#bond), kernel tables and banks of
[integrators](#integrate-and-fire) follow from it.

- **Defined:** [`supplement/chord_action.md` §2](supplement/chord_action.md#2-definition-ca1-and-proposition-ca2-the-chord-action-and-its-split),
  Definition CA1 and Proposition CA2; the ontology restated as Definition CA6.
- **Not to confuse with:** one world's own action, which is its
  [clock](#clock); the double path integral of Feynman and Vernon, whose
  exponent it is, but over classical histories only.

### chord-mean current

The momentum current of the Wigner continuity equation chosen by step 27: the
Wigner transform of the force averaged along the whole [chord](#chord),
$`-\tfrac12\int_{-1}^{1}\nabla V(\mathbf X + s\mathbf Y)\,ds`$, times
$`\tilde\rho`$. Its classical part is the force at the midpoint; the rest is the
quantum current, which points along momentum only. It is the mean current of
events drawn as straight momentum segments through the parent (Proposition
FL5(d)).

- **Defined:** [`flux_lines_and_identity.md` §2](analysis/flux_lines_and_identity.md#2-the-wigner-flux-form),
  Proposition FL5.
- **Not to confuse with:** the endpoint average of the force, the Wigner
  transform of the anticommutator, which does not satisfy the continuity
  equation.

### clock

Two different things.

**Phase clock** $`\theta`$. A variable that one world owns (step 25; steps 32 and 33). It shows a
[phase](#phase). By postulate P1 it runs along the world's trajectory at the rate

```math
\dot\theta = \frac{\mathcal L}\hbar = \frac{p\cdot\dot q - H}\hbar .
```

So $`\hbar\theta`$ grows by the [action](#action) of the trajectory. The clock does not run at the rate
$`H/\hbar`$, and $`\hbar\theta`$ is not Hamilton's principal function
(see [Hamilton's functions](#hamiltons-functions)). In steps 32 and 33 the exchange with other worlds adds
to the rate (Propositions OW12, HW3), and then $`\hbar\Delta\theta`$ is no longer the action.

- **It does not tell time.** Its rate varies along the trajectory, and it runs backwards where $`V`$
  exceeds the kinetic energy. The name goes back to de Broglie's internal clock, with the phase
  $`-mc^2\tau/\hbar`$ for the proper time $`\tau`$. At low speed and without the constant rest energy, what
  remains is $`\int\mathcal L\,dt/\hbar`$.
- **Its absolute value is a gauge.** A constant added to $`V`$ changes the rate of every clock alike. What is
  physical is the misalignment of two clocks carried to a common point by a [lever](#lever).
- **It belongs to the world, not to a [world-particle](#world-particle).** An interaction's energy is the
  configuration's. Clocks of world-particles either count it twice (reading the Newtonian force) or each
  carry only a share (reading a fraction of it); no shares give both (Proposition WC1(d)). A world clock
  gives both, and with the world's banks it is all the generator reads (Proposition WC8).

**Counting clock.** The [integrate-and-fire](#integrate-and-fire) integrator of Proposition Q11. It counts and
has no phase. The two are linked through chords: phase clocks, then misalignments across chords, then a
reader's interference sum, then a rate, then a count.

- **Defined:** P1 in [`phase_resonance_microdynamics.md` §2](analysis/phase_resonance_microdynamics.md#2-postulates);
  Q11 in [`force_blind_sea.md` §9.3](analysis/force_blind_sea.md#93-proposition-q11-the-resonance-condition-and-its-clock);
  the two told apart in [`world_clocks.md` §3](analysis/world_clocks.md#3-what-is-a-clock).
- **Not to confuse with:** the *reset clock* of dark catalysis (Q6) and the
  *resonance clock* of step 23's demo, which are uses of the counting sense.

### coboundary

A difference of a one-index field. The pair misalignments
$`\mu_{ij} = \Phi_i - \Phi_j`$ are the coboundary of the clock field $`\Phi`$:
they satisfy $`\mu_{ij} = -\mu_{ji}`$ and
$`\mu_{ij} + \mu_{jk} = \mu_{ik} \pmod{2\pi}`$. So a stored partnership index
carries nothing that the clocks do not already say (Proposition R1).

- **Defined:** [`relational_pairing_and_carrier_lock.md` §2](analysis/relational_pairing_and_carrier_lock.md#2-partnership-cannot-be-a-carrier-of-state),
  Proposition R1.
- **Not to confuse with:** the term of algebraic topology beyond this one
  usage; nothing more is meant than that a two-index quantity is a difference
  of a one-index one.

### coherence horizon

Definition (H): a ket–bra pair whose separation exceeds $`L_c`$ is not
instantiated. It is a maximum rung in the *relative* coordinate, not a wall
in position, and half of it is the [reach](#reach), $`y_{\max} = L_c/2`$.

- **Defined:** [`open_position_space.md` §3](analysis/open_position_space.md#3-the-coherence-horizon).
- **Not to confuse with:** a distance past which coherence is lost. Nothing
  is lost: past the horizon coherences become *indistinguishable*
  ([`what_the_reach_is.md` §2](supplement/what_the_reach_is.md)). Nor an
  *absorbing boundary*: see [absorbing boundary](#absorbing-boundary).

### commensurate window

A sharp cut-off of the ket–bra separation, of reach $`y_{\max}`$, for a potential
of period $`a`$, is *commensurate* when $`2y_{\max}`$ is an integer multiple of
$`a`$. A commensurate sharp window is exact on the momentum lattice; any other
window, sharp or tapered, is not (Proposition E1.1: commensuration, not
sharpness).

- **Defined:** [`reach_energy_coupling.md` §1](analysis/reach_energy_coupling.md#1-the-reach-is-a-period-not-an-aperture),
  Proposition E1.1.
- **Not to confuse with:** an *aperture*, which tapers; the reach is a period
  (see [reach](#reach)).

### company

In step 32: what a [world](#world-carrier) sees of the others. It is the wave function that all worlds
make together, each adding one [partner packet](#partner-packet) turned by its [clock](#clock). Since a
packet covers about one cell of area $`h`$, only the neighbourhood of a world matters to it.

- **Defined:** [`opposite_worlds.md` §16.1](analysis/opposite_worlds.md#161-each-world-alone),
  Definition OW11.
- **Not to confuse with:** the worlds at exactly the same place, which are too few, and
  agreement with them is not enough.

### compensated split

The Wigner equation written with the potential term moved to the right,

```math
\partial_t W + \frac{p}{m}\,\partial_x W - V'(x)\,\partial_p W = \mathcal R[W].
```

The left side is exactly classical Liouville transport, with the full classical
force. The right side, the *residual*, is what remains of the potential term
once its part linear in the ket–bra separation (the classical force) has been
subtracted; it carries all the non-classical content, and it is realised by
events rather than forces. "Compensated" means that subtraction.

- **Defined:** [`ORIENTATION.md` §3](../ORIENTATION.md#3-the-one-central-idea-the-compensated-split);
  [`compensated_liouville_splitting.md`](analysis/compensated_liouville_splitting.md).
- **Not to confuse with:** an expansion in $`\hbar`$. The split is exact; it
  is the odd part of the cubic Taylor remainder of $`V`$ that remains, and it
  vanishes identically for a potential of degree two or less.

### contact sink (garbage collection)

The rule that a free positon and a free negaton in one mesh cell bind at once
into a sea pair and credit the sea. It keeps the ensemble minimal, $`N = \lvert W\rvert`$,
and the sea then pays exactly half the growth of $`\lVert W\rVert_1`$ whichever
route the events take. Step 16 called it the *recombination rate*; it is not
part of the postulates.

- **Defined:** [`force_blind_sea.md` §6.2](analysis/force_blind_sea.md#62-proposition-q8-immediate-contact-recombination-as-garbage-collection),
  Proposition Q8.
- **Not to confuse with:** *recombination* in the model, which is the
  absorptive realisation of one residual event at its parent's row
  ([recombination](#recombination)). Whether the sink makes
  [gray pairs](#gray-pair) when the clocks disagree is open (Q-SP10).
- **What it costs in accuracy:** it conserves each cell's net weight but not
  the shape of $`W`$ inside a cell, so it removes interference finer than a
  cell and decoheres the ensemble: with three particles the one-body purity
  falls toward classical streaming and the deficit has a nonzero limit as
  $`\nu`$ grows at a fixed cell
  ([`world_clocks.md` §8.2](analysis/world_clocks.md#82-addendum-three-and-four-particles-in-many-worlds),
  Proposition WC10; step 21's M9). Keeping each cell's first moment as
  well, by [K1 resampling](#k1-resampling), cuts that deficit sevenfold
  ([`population_control.md`](analysis/population_control.md), Proposition PC6).

### coset invariant

Theorem O5: for an $`a`$-periodic potential every world's residue
$`\theta = p \bmod (\pi\hbar/a)`$ is constant for all time, on the whole line,
with no box and no horizon. Streaming changes only $`x`$, and every vertex
changes a momentum by an integer multiple of $`\pi\hbar/a`$. So the momentum
rows fall into sectors that never mix.

- **Defined:** [`open_position_space.md` §4.2](analysis/open_position_space.md#42-the-coset-invariant).
- **Not to confuse with:** a coset in group theory beyond this: the residue
  classes of $`p`$ modulo $`\pi\hbar/a`$.

### crossing

Two senses.

- **Crossing of worlds:** two worlds at the same configuration point at the
  same time. In one dimension it is how an absorption looks: two unpaired
  worlds on rows $`p \pm \xi_q`$ crossing at the parent and binding at its row
  (step 23, Proposition Q9(b)); crossings realise events but cannot trigger
  them (Proposition Q10). For $`N`$ particles an absorption is a vertex in
  configuration space-time where the parent's world-line meets two partners
  approaching along the bond; a chance crossing has probability zero unless
  the relative configuration space is one-dimensional. Worlds that share a
  vertex in their past (*vertex kin*) do not meet again, except where a
  harmonic flow refocuses them, but carry an exact record of the vertex; the
  only kin absorption Theorem S6 admits is the undo of an earlier event
  ([`supplement/world_crossings.md`](supplement/world_crossings.md),
  Definition CX1, Lemma CX3, Propositions CX5 and CX6).
- **Barrier crossing:** a tagged world passing a barrier, as in the
  transmission of step 20 (Theorem Y6).

- **Not to confuse with:** two trajectories of the classical flow meeting in
  *phase space*, which they never do between events.

### cross-seed estimator

The purity of an ensemble computed as the overlap of two independently
seeded runs, $`(2\pi\hbar)^2\int(\hat W_1 * G_a)(\hat W_2 * G_a)`$, instead of
one run with itself. It estimates the purity of the mean ensemble with no
variance term, which the self estimator has whenever worlds are correlated
(the two daughters of an event, the pairs a sink places).

- **Defined:** [`population_control.md` §1](analysis/population_control.md#1-setting-observables-and-the-yardstick),
  Lemma PC1.

### critical sampling

The statistical regime of a reading at the physical density. A reader's
aperture holds on average $`\nu^2 B\,dp\,\Delta x`$ chords, where $`\nu`$ is
the sea's multiplicity (density in units of the physical one); at
$`\nu = 1`$ that is about $`0.08`$. The reading is unbiased, but one reading
is a sample, not an average: an unpaired world cannot drive its own clock from its own
reading, and the estimate converges only when many worlds are read at once.

- **Defined:** [`force_blind_sea.md` §9.4](analysis/force_blind_sea.md#94-proposition-q12-the-live-reading-as-the-clocks-input),
  Q12(f); named in Proposition Q5; plainly in
  [`chord_reading.md` §4](supplement/chord_reading.md#4-the-reading).
- **Open:** whether a reading pooled over time or over worlds repairs it
  (Q-SP13).

---

## D

### dark

Present, streaming, and contributing exactly zero to $`W`$: by cancellation in
$`E`$, or by interference at $`\mu \equiv 0`$. A dark pair has a definite
momentum and a Newtonian worldline. It is neither absent nor destroyed.

|  | momentum | moves? | contributes to $`E`$ | verdict |
|---|---|---|---|---|
| self-conjugate carrier | none defined | no flux | the full probability density | **still** |
| dark sea pair | definite $`p`$, on the parent row | yes | exactly zero | **invisible** |
| free positon or negaton | definite $`p`$ | yes | $`\pm 1`$ | neither |

- **Defined:** [`what_the_reach_is.md` §1.3](supplement/what_the_reach_is.md#13-three-ways-of-contributing-nothing).
- **Not to confuse with:** *sea* (what the pair does in the population); a
  *self-conjugate carrier* (still, not dark; see [leg](#leg-arm)); dark matter.

### dark catalysis

Theorem L5: an aligned pair $`A`$ at $`(x,p)`$ fires channel $`q`$ at the
kernel's own rate, $`\lvert K_q(x)\rvert`$, with both members together. Its
positon member is realised as ionisation of a partner pair $`C`$ in $`A`$'s
row, its negaton member as recombination of exactly those two unpaired worlds back to
$`p`$. Then $`\Delta E = \Delta N = \Delta S = 0`$ in every realisation, and
$`C`$ leaves aligned. It moves phase and nothing else: the sea's one
$`E`$-neutral interaction.

- **Defined:** [`sea_phase_reference.md` §6](analysis/sea_phase_reference.md#6-theorem-l5-dark-catalysis-and-maintenance);
  its role as a reset clock in
  [`force_blind_sea.md` §8](analysis/force_blind_sea.md#8-proposition-q6-dark-catalysis-as-a-reset-clock).
- **Not to confuse with:** [dark](#dark) as a property; *catalysed
  recombination* (a different thing: [recombination](#recombination)).

### debt

The sea's global shortfall: $`D(t) = S_{\rm tot}(0) - S_{\rm tot}(t)`$ pairs.
From a minimal preparation $`D(t) \ge M_-(t) - M_-(0)`$, the growth of the
negative mass of $`W`$, with equality exactly when the ensemble stays minimal
(Proposition V2). Debt is global; the [depth](#depth) is local.

- **Defined:** [`sea_depletion.md` §3](analysis/sea_depletion.md#3-proposition-v2-the-seas-debt-is-the-negativity-made).
- **Not to confuse with:** the worst-cell deficit (depth), or a financial debt.
  A *cell in debt* is a cell whose sea density has gone negative in a run
  without a floor; the collision term then uses $`\max(s,0)`$
  ([`sea_depletion.md` §8.1](analysis/sea_depletion.md#81-the-event-step-and-collisions-on-cells-in-debt)).

### defocus, focus

**Origin: Cyganski's four actions.** Focus and Defocus are two of the four
collision rules of David Cyganski's closed four-action model (step 2), written
for occupancies $`W_{k-1}, W_k, W_{k+1}`$ at three adjacent momentum cells in
one position column. **Focus** moves one particle from each outer cell into
the middle cell, $`(W_{k-1}, W_k, W_{k+1}) \to (-1, +2, -1)`$; **Defocus** is
its reverse, $`(+1, -2, +1)`$. They are the two-body, zero-photon collisions:
momentum is conserved among the participants, and no photon is exchanged. The
other two actions, Right-Hop and Left-Hop, are one-body and one-photon. See
[four actions](#four-actions).

**Current use: pairs in the sea (step 24, Definition (C)).** The same two moves
are borrowed for *aligned pairs* on neighbouring rows. **Defocus:** two pairs
on row $`n`$ become one on row $`n - q`$ and one on row $`n + q`$. **Focus:**
the inverse. Mass-action rates in detailed balance,
$`J_{n,q} = r_q(s_n^2 - s_{n-q}s_{n+q})`$. They conserve pairs and pair
momentum and do not touch $`W`$. In step 2 the moves redistribute the tracked
particles and, with the hops, reproduce the QLE; in step 24 they act on pairs
that are $`W`$-null, and their job is to relax the sea, not to make quantum
dynamics.

- **Defined:** Cyganski's note (the project file *Bohm to Nelson and four
  action Wigner*, 3 August 2026), read in
  [`four_action_foundations.md` §8](supplement/four_action_foundations.md#8-why-these-four-actions)
  and [`four_rule_microdynamics_equivalence.md`](analysis/four_rule_microdynamics_equivalence.md)
  (step 2); the sea use in
  [`sea_depletion.md` §4.1](analysis/sea_depletion.md#41-pair-collisions-an-amended-s),
  Definition (C).
- **Not to confuse with:** *focus* and *defocus* of an optical beam.

### depth

How deep the sea must be for the [floor](#floor) never to bind. A sea of depth
$`\beta`$ has density $`\beta B`$ everywhere, and $`\lambda^*`$ is the deepest
deficit the unfloored run makes anywhere, as a multiple of $`B`$. $`E`$ is the
same bit for bit when $`\beta \ge \lambda^*`$ and differs below it. The physical
density is $`\beta = 1`$.

- **Defined:** [`sea_depletion.md` §4](analysis/sea_depletion.md#4-proposition-v3-the-floor),
  Proposition V3.
- **Not to confuse with:** the [debt](#debt), which is the sea's global
  shortfall summed over all cells (Proposition V2), not its worst cell; or
  depth in a potential well.

### detailed balance

For each transition, the rate of the forward process times the equilibrium
occupation equals that of its reverse. Definition (C) has it, so a uniform sea
is its equilibrium, and with it the collision entropy
$`\mathcal H = \int[s\ln(s/B) - s + B]`$ never increases (an *H-theorem*; see
[H-theorem](#h-theorem)).

- **Defined:** [`sea_depletion.md` §4.3](analysis/sea_depletion.md#43-proposition-v10-collisions-relax-the-sea),
  Proposition V10.
- **Source:** Boltzmann, *Sitzungsber. Akad. Wiss. Wien* **66** (1872) 275;
  Horn and Jackson, *Arch. Rational Mech. Anal.* **47** (1972) 81.

---

### dipole centre

Where K1 resampling puts the $`\pm`$ pair that carries a cell's first moment
$`\mathbf R`$: the unique point at which the pair also matches the removed
worlds' second moment along $`\mathbf R`$. A lone pair is returned where it
was, so a dipole moves with the flow instead of being pinned to the cell.

- **Defined:** [`population_control.md` §3](analysis/population_control.md#3-k1-resampling-and-the-dipole-centre),
  Lemma PC4.
- **See:** [K1 resampling](#k1-resampling).

### directed world

A world that carries its own direction in time, $`\sigma = dt/d\tau = \pm1`$,
along a parameter $`\tau`$ that always increases. Between events it moves
classically, by Hamilton's equations for $`K = \sigma(H + p_t)`$; at an event it
is reflected about the parent's momentum, $`P \mapsto 2P' - P`$, with
$`\sigma`$ kept (a kink) or flipped (a birth or an annihilation). A piece with
$`\sigma = -1`$ is a negaton read as a positon running backward. In step 30 a directed
world is the whole line, pushed in momentum by the other worlds.

- **Defined:** [`lines_that_turn_in_time.md` §8](analysis/lines_that_turn_in_time.md#8-a-world-with-a-direction-equations-of-motion),
  Definition LT2, Propositions LT3 and LT4.
- **Not to confuse with:** a line of the [flux form](#flux-form), which turns on
  the nodal set and has no vertex; a directed world turns at a parent.

## E

### eikonal

The phase a wave gains from a potential along a path. The word has two senses
and the notes use both.

- **Optical (Hamilton–Jacobi).** The full phase function $`S`$ of geometrical
  optics, $`\lvert\nabla S\rvert^2 = n^2`$; for a particle, Hamilton's principal
  function, which grows by the [action](#action) along the true, *curved* path. An unpaired world's clock
  gains the same under postulate (S).
- **Straight-line (Glauber).** The phase a plane wave gains from the potential
  along the *unbent* line, $`-\hbar^{-1}\int V\,dt`$. In scattering it is an
  approximation, valid when $`E \gg \lvert V\rvert`$. For a sea pair under (S′)
  it is **exact**, by postulate, because the pair's path does not bend.

So "a sea clock keeps its row's plane wave, up to the eikonal" means: a sea pair
that crosses a potential comes out with its clock shifted by
$`-\hbar^{-1}\int V\,dt`$ and otherwise stays on its row's wave.

- **Defined:** [`force_blind_sea.md` §4](analysis/force_blind_sea.md#4-proposition-q2-the-kinematics-of-s-and-s)
  ("Which eikonal"), Proposition Q2. Also used in Q6 and in
  [`chord_reading.md` §2](supplement/chord_reading.md#2-postulate-s-in-two-lines).
- **Sources:** Bruns, *Das Eikonal*, Abh. Kgl. Sächs. Ges. Wiss., Math.-Phys.
  Classe **21** (1895), for the optical sense; Glauber, *High-energy collision
  theory*, in *Lectures in Theoretical Physics* **1**, Interscience (1959)
  315–414, for the straight-line sense (with Molière 1947, as cited in
  `force_blind_sea.md`).

### emissive

See [absorptive, emissive](#absorptive-emissive).

### ensemble (E1, E2)

A population of world-particles, and a rule that says what it represents. Step
13 separates two. **E1** draws carriers from $`W`$, with species the sign of
$`W`$. **E2** draws them from the density matrix, with positon and negaton
naming the ket and bra legs of a pair. Theorem D0: the Weyl transform relates
the *represented objects*, not the ensembles; the species censuses are
anti-correlated and no carrier-level map exists.

- **Defined:** [`species_sectors_and_annihilation.md`](analysis/species_sectors_and_annihilation.md).
- **Not to confuse with:** a statistical ensemble in general. See
  [positon, negaton](#positon-negaton).

---

## F

### floor

Definition (F), a hypothesis tested in step 24 and not adopted: an emission must
ionise a pair in its parent's cell, and if the sea there is short the emission
does not happen and its two depositions are lost. It is step 16's Proposition S0
(co-location is forced) read literally.

- **Defined:** [`sea_depletion.md` §4](analysis/sea_depletion.md#4-proposition-v3-the-floor).
- **Not to confuse with:** a lower bound on something, or the ground state; here
  the sea is a ledger and the floor is the rule that it may not go negative.
  See [depth](#depth).

### flux form

The closed $`2n`$-form $`\Omega_W = i_{X_W}(dt\wedge\mu)`$ on extended phase
space, with $`X_W = W\,\partial_t + J`$; its closure is the Wigner equation and
its kernel is the line field of $`X_W`$. Since $`dt(X_W) = W`$, a line runs
forward in time where $`W > 0`$ and backward where $`W < 0`$.

- **Defined:** [`flux_lines_and_identity.md` §2](analysis/flux_lines_and_identity.md#2-the-wigner-flux-form),
  Definition FL3.
- **Not to confuse with:** the Poincaré–Cartan form $`\theta`$, whose vortex lines
  are the classical motion; for a classical density $`\Omega_W`$ is
  $`W(-d\theta)^n/n!`$ (Proposition FL1).

### fold

A point where a line of the [flux form](#flux-form) turns in time, on the nodal
set $`W = 0`$. Read forward in time, a fold at a minimum of $`t`$ is the birth
of a positon and a negaton at one point, and a fold at a maximum their
annihilation (Proposition FL7). Step 30 takes a fold as one world turning in time, by
the owner's decision for that branch (Definition IL0), and says why it turns
([§4.1](analysis/interacting_lines.md#41-why-a-world-turns)).

- **Defined:** [`flux_lines_and_identity.md` §3](analysis/flux_lines_and_identity.md#3-folds-where-lines-turn-in-time).
- **Not to confuse with:** the fold of a reach's window (step 11b, the
  *hard fold*), or the fold of a Lagrangian manifold onto position space.

### four actions

Focus, Defocus, Right-Hop and Left-Hop: the four collision rules of David
Cyganski's closed four-action model, the starting point of step 2. At one
position, on three adjacent momentum cells $`k-1, k, k+1`$:

| action | occupancy change | kind |
|---|---|---|
| Focus | $`(-1, +2, -1)`$ | two-body, zero photon |
| Defocus | $`(+1, -2, +1)`$ | two-body, zero photon |
| Right-Hop | $`(-1, 0, +1)`$ | one-body, one photon |
| Left-Hop | $`(+1, 0, -1)`$ | one-body, one photon |

Given the photon quantum and the triple of cells, this is the complete list of
momentum-conserving or one-photon events that keep particle number
([`four_action_foundations.md` §8](supplement/four_action_foundations.md#8-why-these-four-actions)).
For a potential with a single Fourier mode they are exactly the four available
momentum transfers (step 12, Theorem I3), so "four channels" and "four actions"
name the same thing. Step 24 borrows two of them for the sea
([defocus, focus](#defocus-focus)); [`ORIENTATION.md` §10](../ORIENTATION.md#10-what-the-compensated-model-keeps-from-the-earlier-layers)
says what the compensated model keeps of the collision layer.

- **Defined:** Cyganski's note of 3 August 2026, read in
  [`four_action_foundations.md`](supplement/four_action_foundations.md);
  the rules and their exactness in
  [`four_rule_microdynamics_equivalence.md`](analysis/four_rule_microdynamics_equivalence.md);
  realised as collisions against a pinned sea in
  [`sea_dressed_microdynamics.md`](analysis/sea_dressed_microdynamics.md).
- **Not to confuse with:** the four actions of any other model. The name
  "FAWPM" in the notes means this one.

---

## G

### garbage collection

See [contact sink](#contact-sink-garbage-collection).

### gray pair

A pair whose members' clocks are not aligned, $`\mu \ne 0`$. Its grayness is
$`\sin^2(\mu/2)`$, from 0 (dark) to 1 (fully visible). A gray pair does not
cancel in $`W`$. Pair collisions that exchange partners make gray pairs; collisions
that move each pair whole do not.

- **Defined:** open item Q-SP10 ([`force_blind_sea.md` §12](analysis/force_blind_sea.md#12-open-items));
  measured in [`sea_depletion.md` §4.5](analysis/sea_depletion.md#45-proposition-v12-the-clock-at-a-collision),
  Proposition V12.
- **Not to confuse with:** *gray* as an intermediate colour; here it names a
  phase relation, not a population.

---

## H

### H-theorem

Boltzmann's theorem that a collision entropy never increases. Here: the
functional $`\mathcal H = \int[s\ln(s/B) - s + B]`$ of the sea never increases
under Definition (C), and is constant only when $`\ln s`$ is linear along every
row, which on a periodic row means uniform (Proposition V10). Contrast Proposition V9: a *reversible* sea dynamics conserves a
depletion functional and so cannot repair depletion.

- **Defined:** [`sea_depletion.md` §4.3](analysis/sea_depletion.md#43-proposition-v10-collisions-relax-the-sea).
  See [detailed balance](#detailed-balance) and [Volterra lattice](#volterra-lattice).

### hairpin

A [directed world](#directed-world) that runs forward and back along the same
piece of trajectory: a forward and a backward piece at the same points. It is
an aligned sea pair read in $`\sigma`$, contributes nothing to $`W`$, and is
inert as a catalyst, since its two pieces would act with opposite signs. A sea
of depth $`s`$ has $`s`$ hairpins per cell; against it, a turn rate in
$`\tau`$ can be local and two-body.

- **Defined:** [`rate_law_in_tau.md` §6](analysis/rate_law_in_tau.md#6-a-sea-of-hairpins),
  Definition RL0, Proposition RL5.
- **Not to confuse with:** a fold of a line of the flux form (step 27), which
  is a single turn.

---

### Hamilton's functions

Two functions carry the name.

- **The Hamiltonian** $`H(q, p)`$ is the energy, a function on phase space. It generates Newton's motion
  within a world, by $`\dot q = \partial H/\partial p`$ and $`\dot p = -\partial H/\partial q`$. In the rate of the
  [clock](#clock) it is one of two terms: $`\hbar\dot\theta = p\cdot\dot q - H`$.
- **Hamilton's principal function** $`S(q, t)`$ is a field on *configuration* space. It obeys the
  Hamilton–Jacobi equation $`\partial_tS + H(q, \partial_qS) = 0`$ and gives each configuration one momentum,
  $`p = \partial S/\partial q`$. Along a trajectory of that family it grows by the [action](#action).

**Why $`\hbar\theta`$ is not $`S`$.** Both grow by the action along a trajectory. But worlds at one position have
many momenta, each with a clock of its own, so $`\theta`$ is a field on *phase* space. Its gradient is not
the momentum: for a Husimi ensemble of a pure state with a Gaussian packet

```math
\hbar\frac{\partial\theta}{\partial q} = p + \frac{\hbar^2}{4\sigma^2}\frac{\partial\ln n}{\partial p} ,\qquad
\hbar\frac{\partial\theta}{\partial p} = -\sigma^2\,\frac{\partial\ln n}{\partial q}
```

(OW17). The two could agree only on a surface with one momentum at each position, and worlds fill phase
space. Newton's motion carries the difference $`\hbar\,d\theta - p\cdot dq`$ along unchanged.

- **Defined:** [`husimi_worlds.md` §3](analysis/husimi_worlds.md#3-the-inter-world-force-and-the-clock) for the
  difference; [`opposite_worlds.md` §17.3](analysis/opposite_worlds.md#173-the-density-fixes-the-clocks) for OW17.
- **Not to confuse with:** $`S`$ for the number of sea pairs in a cell; the [eikonal](#eikonal).

### Husimi ensemble

In step 33: an ensemble of worlds whose density and [clocks](#clock) both come from one wave function
and one [partner packet](#partner-packet) that keeps its shape. For a Gaussian packet its density is
Husimi's function, and the condition is Bargmann's analyticity condition $`D\Phi = 0`$. Every potential
preserves it. *Husimi worlds* names the general class, for any such packet; a text says so when it
needs the Gaussian.

An *ensemble* here is the population of all worlds. They are real and interact, unlike the imagined
copies of Gibbs's ensemble in statistical mechanics.

- **Defined:** [`husimi_worlds.md` §§1 and 2](analysis/husimi_worlds.md#2-the-husimi-ensemble),
  Definition HW1 and Proposition HW2.
- **Not to confuse with:** the ensembles E1 and E2 of step 13 ([ensemble](#ensemble-e1-e2)).

## I

### identity rule

A way of dividing a realisation's signed current into worlds (Definition FL9).
**Line identity** (L): one world per line of the [flux form](#flux-form), its
sign the direction of time along it, which changes at a [fold](#fold).
**Persistent identity** (P): worlds and signs are conserved because every fold
is closed through an [aligned pair](#aligned-pair) (Proposition WC6). The rules
give the same current and the same observables (Proposition FL10).

- **Defined:** [`flux_lines_and_identity.md` §4](analysis/flux_lines_and_identity.md#4-identity-rules).

### integer sea

The sea as it is, a random configuration of whole aligned pairs, rather than a
density. At the physical density an aperture holds one pair on average, so an
emission is blocked by a floor with probability about $`e^{-\beta}`$ when the
aperture holds $`\beta`$ pairs (Proposition V4). With world-particle dynamics
(unpaired-world inflation) blocking falls as about $`0.9\,e^{-0.55\beta}`$ (V6); with
collisions, about $`1.1\,e^{-0.74\beta}`$ (V13).

- **Defined:** [`sea_depletion.md` §5](analysis/sea_depletion.md#5-proposition-v4-granular-supply).
- **Not to confuse with:** the mean-field sea ([mean field](#mean-field)),
  which is a density.

### integrate-and-fire

A deterministic clock for an event rate (Proposition Q11). Each channel of
each unpaired world carries an integrator, with a hidden initial phase, fed by the
channel's rate; when it passes a unit threshold the channel fires. The count follows the rate with error bounded by one,
instead of growing as the square root, so the clock is *quieter* than a
Poisson one. A firing is one fringe of the daughter row's interference pattern
passing the reader.

- **Defined:** [`force_blind_sea.md` §9.3](analysis/force_blind_sea.md#93-proposition-q11-the-resonance-condition-and-its-clock);
  tested on an exactly solvable problem in
  [`poisson_kicks_and_pair_branching.md`](supplement/poisson_kicks_and_pair_branching.md)
  (Proposition X7).
- **Borrowed from:** the neuron model of that name. In signal processing it is
  a sigma–delta modulator; the Poisson clock is the same construction with
  independent exponential thresholds. What it costs is ontology: every unpaired world
  carries hidden initial phases, accepted provisionally (Q-SP14).
- **In several particles:** the bank belongs to a [bond](#bond) of the world,
  not to a world-particle; a bank per world-particle realises a different generator
  ([`world_clocks.md` §7.2](analysis/world_clocks.md#72-what-q11-becomes)).

### interacting lines

The model of step 30: [directed worlds](#directed-world) that push each other in
momentum. A world is pushed at its own time and position by the net number of
worlds whose momentum chord covers its momentum ([straddle count](#straddle-count)),
and turns in time only on $`W = 0`$: a pair is born where the push finds no world to carry
it, and vanishes where a positon is pushed into a negaton. No [sea](#sea) is needed.

- **Defined:** [`interacting_lines.md` §§4, 5](analysis/interacting_lines.md#4-the-push-and-the-equations-of-motion),
  Definitions IL0, IL2 and IL4.
- **Not to confuse with:** the [interworld coupling](#interworld-coupling) $`U`$ of step 12,
  a potential difference across a ket–bra pair; and the many-interacting-worlds model of
  Hall, Deckert and Wiseman, whose worlds repel in configuration space.


### inter-world force

In step 33: the force on a world from other worlds in the same configuration, through the exchange
$`R_\kappa`$. For a potential that is at most quadratic it is $`\hbar(V'' - \kappa)\,\partial_p\theta`$. Steps 30
and 32 call it the *push*.

- **Defined:** [`husimi_worlds.md` §3](analysis/husimi_worlds.md#3-the-inter-world-force-and-the-clock), Proposition HW3.
- **Not to confuse with:** the forces between the particles of one world, which are part of $`V`$.

### interworld coupling

The potential difference a world consults: $`U = V(x_1) - V(x_2)`$ between the
two legs $`x_{1,2} = x \pm y`$ of a position pair (step 12). It vanishes at
coincidence, is antisymmetric under leg exchange, and vanishes identically for
a free particle (Proposition I1), so free wavepacket spreading is not caused by
any force one world exerts on another. The part of $`U`$ linear in the
separation is exactly the classical force (Theorem I4). The coupling exerts
no force and does no work.

- **Defined:** [`interworld_coupling.md`](analysis/interworld_coupling.md).
- **Not to confuse with:** the interworld potential of many-interacting-worlds
  models, which is what makes a free packet spread there. This one does not.
- **In the world ontology:** the chord is the first of the relations between
  worlds that carry all the quantum dynamics, with readings, emission,
  absorption, pair collisions, dark catalysis and admissibility
  ([`world_clocks.md` §8.1](analysis/world_clocks.md#81-addendum-worlds-suffice),
  Definition WC7).

### ionisation

A sea pair splits into two unpaired worlds: the positon appears at $`p + \xi_q`$ and
the negaton at $`p - \xi_q`$, both from the parent's row. It is the
microscopic realisation of an emissive event, and it is why the sea is not
optional bookkeeping: the daughters' momentum $`2p`$ has to come from
something already at $`p`$.

- **Defined:** [`ORIENTATION.md` §4](../ORIENTATION.md#4-what-the-residual-events-actually-are).
  See [absorptive, emissive](#absorptive-emissive).
- **Not to confuse with:** ionisation of an atom. No charge is involved.

---

## J

### Jordan lifting

The representation of a signed generator $`L = A - B`$ ($`A`$ Metzler,
$`B \ge 0`$) by a positive two-species process: $`W = u^+ - u^-`$ obeys
$`L`$ exactly and $`S = u^+ + u^-`$ obeys $`A + B`$. Taking $`A`$ and $`B`$ to
be the positive and negative parts of the Hahn–Jordan decomposition of the
kernel is the cheapest choice: the unpaired-world count then grows at
exactly $`\lVert J\rVert_{TV}`$, and no positive linear lifting grows more
slowly. For Takabayasi's kernel it is the emissive realisation of every event
with no sea in it.

- **Defined:** [`jordan_lifting_and_pair_chemistry.md` §§2–3](supplement/jordan_lifting_and_pair_chemistry.md#2-theorem-hj1-the-lifting),
  Theorems HJ1 and HJ2.
- **Not to confuse with:** the Hahn–Jordan split of the residual *field*
  $`\mathcal R[W]`$ on phase space, which always exists
  ([`limkumnerd_weighted_paths.md`](supplement/limkumnerd_weighted_paths.md),
  Proposition W2); the lifting splits the *kernel*, which exists only when
  it is a finite measure.

---

## K

### K1 resampling

Population control that keeps, in every cell of the relative phase space,
the signed count $`M_0`$ and the first moment $`M_1`$ of the worlds in it: the
majority sign's net worlds stay, and the removed worlds' first moment is
carried by $`\pm`$ pairs at their [dipole centre](#dipole-centre). The
[contact sink](#contact-sink-garbage-collection) is the case that keeps only
$`M_0`$. Its error is second order in the cell where the contact sink's is
first order.

- **Defined:** [`population_control.md` §3](analysis/population_control.md#3-k1-resampling-and-the-dipole-centre),
  Definition PC3; measured in Proposition PC6.
- **Not to confuse with:** the channel index $`q`$ or the kernel table
  $`K_q`$; the "1" is the order of the moments kept.

### kernel

The compensated residual kernel $`K_q`$: what is left of the QLE's potential term once
the classical force is subtracted. $`K_q(x)`$ is the signed rate, per unpaired world at
$`x`$, for a momentum transfer $`\xi_q = q\,dp`$; its modulus is the event rate.
It is odd in $`q`$, vanishes identically for a potential of degree two or less,
and is a Fourier sum over chord separations.

- **Defined:** [`ORIENTATION.md` §§3–4](../ORIENTATION.md#3-the-one-central-idea-the-compensated-split);
  the integral form in
  [`chord_reading.md` §5](supplement/chord_reading.md#5-what-the-sum-over-chords-estimates).
- **Not to confuse with:** a kernel in the sense of probability or an integral
  transform in general; here it is always the residual of the potential term.

### kink

An unpaired world's momentum changes discontinuously at an event: its worldline, drawn in
space-time with momentum as slope, changes slope. In the piecewise-worldline
reading of the compensated model (Theorem Y5), conserving world-particles
forces kinks: the two members of an ionised pair kink from $`p`$ to
$`p \pm \xi_q`$ together, co-located, of opposite species, so momentum is
conserved event by event. The extended phase of a kinked unpaired world changes by a
ramp (Theorem Y4). A *fork* is the other drawing of the same event, in which a
new pair appears and no unpaired world changes slope; a *hop*, one unpaired world carried from one
row to another, would be a single kink, and is excluded.

- **Defined:** [`dark_sea_and_worldline_identity.md` §5](analysis/dark_sea_and_worldline_identity.md#5-theorem-y4-the-kink-and-its-phase-ramp)
  and [§6](analysis/dark_sea_and_worldline_identity.md#6-theorem-y5-two-clocks-force-piecewise-worldlines);
  the pictures in [`emission_and_absorption.md` §§4, 9](supplement/emission_and_absorption.md).
- **Not to confuse with:** a kink in a field or a soliton; here a change of
  slope on a worldline. See [vertex](#vertex).

---

## L

### ladder, step, rung

The **ladder** is the numbered sequence of notes in `analysis/`; "step $`n`$"
is the $`n`$th of them, and each takes as input what its predecessor
postulated. Two of the steps are themselves called ladders: the **coherence
ladder** (step 8), which indexes $`\rho`$ by splitting rung, and the
**position-pair ladder** (step 9), a lattice of ket–bra pairs. A **rung** is a
step of whatever lattice a note is built on: an index of the ket–bra splitting
or separation in steps 8 and 9, and in the collision-layer notes also a
momentum value, which is the same as a [row](#row). A **branch** is a line of
notes that goes back to the source documents with a different reading of the
quantum Liouville equation; step 27 starts one, following the time-reversed
reading of David Cyganski's slides.

- **Defined:** [`ORIENTATION.md` §2](../ORIENTATION.md#2-how-the-repository-is-organised-and-the-words-it-uses);
  [`coherence_ladder.md`](analysis/coherence_ladder.md),
  [`position_pair_ladder.md`](analysis/position_pair_ladder.md).
- **Not to confuse with:** the *ladder* $`\mu`$, which belongs to the
  position-pair ladder of step 9, not to the ladder of notes. See
  [μ](#mu-the-two).

### leaning

On the branch that starts at step 31, a proposal: the small answer of a
[world](#world-carrier), a second bit beside its large answer, yes or no. It counts for a
fraction of an answer in the flow that changes answers, and it drifts with the world. On the
*ladder* a leaning is worth half an answer, so that a world has the four values
$`\pm\tfrac12, \pm\tfrac32`$, and its answer changes only when it already leans the new way.

- **Defined:** [`leaning_worlds.md` §5](analysis/leaning_worlds.md#5-leaning), Definition LW6
  and Proposition LW7.
- **Not to confuse with:** the ladder of notes; and the remainder of Definition LW3, which 64
  worlds share.

### ledger

The census of world-particles, per cell: $`n_+`$ unpaired positons, $`n_-`$
unpaired negatons, and $`S`$ sea pairs, with unpaired-world count $`N = n_+ + n_-`$. The
observable $`W \propto n_+ - n_-`$; the QLE says nothing about $`n_+ + n_-`$ or
$`S`$, and the ledger is everything the observable does not read. Pairs are
split and combined, never made from nothing, so $`S + n_+`$ and $`S + n_-`$
are conserved in exact integers (Theorem N1).

- **Defined:** [`ORIENTATION.md` §8](../ORIENTATION.md#8-the-ledger-and-why-it-is-invisible);
  [`stochastic_ledger.md`](analysis/stochastic_ledger.md).
- **Not to confuse with:** a *minimal ledger*, which is a ledger run on a
  minimal ensemble ([minimal ensemble](#minimal-ensemble)).

### leg, arm

*Leg* has three senses in the notes, and context decides.

1. **A leg of a ket–bra pair** (steps 7 to 13 and the current notes): one end
   of the pair, a place and a clock. The two positions $`x \pm y`$ are two
   *branches'* answers to where the one particle is, not two particles. In
   ensemble E2 the positon is the ket leg and the negaton the bra leg. A
   **self-conjugate carrier** is a carrier with coincident legs: it holds the
   full probability density and no current, which is *still*, not the same as
   [dark](#dark).
2. **A leg of a worldline** (step 4): a maximal segment of a worldline along
   which the momentum is continuous, ended at each end by a [vertex](#vertex).
   In step 4 it is a constant-momentum segment; in the compensated notes it is
   a classical arc between [kinks](#kink). A worldline is a chain of legs, and a pair is two worldlines, one per species, each currently on
   some leg. The phase-alignment specification's "both legs at row $`r'`$" is
   in this sense.
3. **The legs of one event** (`emission_and_absorption.md` §3): the two
   co-located deposits of one residual event, $`+1`$ at $`p + \xi_q`$ and
   $`-1`$ at $`p - \xi_q`$. They are not two events.

*Arm* is older and worse than *leg*, since it suggests a limb.

- **Defined:** (1) [`what_the_reach_is.md` §1](supplement/what_the_reach_is.md#1-first-what-is-separated);
  (2) [`phase_resonance_microdynamics.md` §3](analysis/phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem);
  (3) [`emission_and_absorption.md` §3](supplement/emission_and_absorption.md#3-what-an-event-is).
- **Not to confuse with:** a leg of a journey or a graph; the *members* of a
  sea pair (two world-particles, not two branches).

### lever

The momentum $`P`$ used to carry two clocks to a common point before they are
compared. Two partners $`i, j`$ at separation $`d = x_j - x_i = 2y`$ have the
misalignment

```math
\mu^{(P)}_{ij} = \theta_i - \theta_j + \frac{P\,d}{\hbar},
```

where $`Pd/\hbar`$ is the phase a plane wave of momentum $`P`$ gains across the
chord. The lever is therefore the wavevector at which a clock is extrapolated
over the chord. The clocks do not fix it: P2 gives each unpaired world an extended phase
at its *own* wavevector, but a comparison of two unpaired worlds needs one choice, and
whoever makes it is the [reader](#reading-reader) (Theorem L8). Three readers
are distinguished:

| reader | lever | reads at re-lock |
|---|---|---|
| inertial | the row's momentum | the full $`U`$: the uncompensated split |
| parent | the parent's momentum, which streams under (S) | $`U_{\rm res}`$ exactly: the compensated split |
| partners' own | each partner's own momentum, $`\bar p = (p_i + p_j)/2`$ | $`U`$ less the trapezoid rule's share: no split at all |

So the compensated split is the choice of the parent as reader. Two further
uses: reading a chord against the daughter row $`p + \xi_q`$ instead of its own
shifts the lever by $`\xi_q`$ and adds $`\xi_q d/\hbar`$, which is the
channel's Fourier phase (Proposition Q5(a)); and in the Wigner transform the
lever $`2py`$ belongs to the Wigner point.

- **Defined:** [`sea_phase_reference.md` §8](analysis/sea_phase_reference.md#8-theorem-l8-the-readers-frame),
  Theorem L8; as a parameter of the chord in
  [`chord_reading.md` §3](supplement/chord_reading.md#3-the-chord).
- **Origin:** the word enters the notes in the step 22 addendum of September
  2026 that adds Theorem L8; the earlier sections "used each partner's own
  momentum without saying so". The notes give no etymology. The image is a
  lever arm, with the chord as the arm and $`P`$ setting how far the phase
  moves across it; it is loose, since nothing is balanced and no force is
  transmitted.
- **Not to confuse with:** a mechanical lever, or the ordinary idiom in step
  13 ("broken detailed balance is not the lever either"), which means only the
  cause. Nor with *momentum* as a thing an unpaired world carries: the lever is a choice
  of reference, and may be the parent's, not the partners'.

---

## M

### mean field

A description by densities instead of counts. The ledger notes run $`u^\pm(x,p)`$
and $`S(x,p)`$ as real-valued fields on a mesh, updated by a tau-leap (see
[tau-leap](#tau-leap)); that is the right tool for fidelity and the wrong one for
questions about integers, births and deaths, and fluctuations. In step 2 the
*mean-field generator* of a rule is the expected rate of change of the
occupancies under it.

- **Defined:** [`stochastic_ledger.md` §0](analysis/stochastic_ledger.md#0-what-this-note-settles-and-what-it-corrects);
  [`four_rule_microdynamics_equivalence.md` §3](analysis/four_rule_microdynamics_equivalence.md#3-mean-field-generator-of-a-focushop-scheme).
- **Not to confuse with:** mean-field theory in condensed matter. Here it means
  only "density in place of counts"; it is the opposite of an
  [integer sea](#integer-sea).

### microdynamics

The particle-level rules (events and their rates) whose ensemble average
reproduces a given equation of motion. "Four-rule microdynamics", "sea-dressed
microdynamics", "phase-alignment microdynamics" are successive proposals for
the QLE; a **gauge freedom of the microdynamics** is a family of different
rate assignments with the same average.

- **Defined:** [`ORIENTATION.md` §2.1](../ORIENTATION.md#21-a-ladder-in-three-layers)
  (the collision-microdynamics layer, steps 2–10).

### minimal ensemble

A world-particle ensemble with $`N = \lVert W\rVert_1`$: no cell holds both a
positon and an unpaired negaton, so nothing can be removed without changing $`W`$.
Its debt is exactly the growth of negative mass, $`\Delta\delta/2`$ in terms of
Kenfack and Życzkowski's negativity indicator $`\delta = \lVert W\rVert_1 - 1`$.
The [contact sink](#contact-sink-garbage-collection) keeps an ensemble minimal.

- **Defined:** [`sea_depletion.md` §3](analysis/sea_depletion.md#3-proposition-v2-the-seas-debt-is-the-negativity-made),
  Proposition V2.

### momentum, in the ladder notes

In the position-pair ladder (step 9), momentum is not a quantity an unpaired world
carries: it is the misalignment $`\bar p = \hbar\mu/a`$ of a pair of legs,
with $`\mu`$ the ladder $`\mu`$. In the world-particle notes, by contrast, a
world has a momentum as a coordinate, and the sea's rows are values of it.

- **Defined:** [`position_pair_ladder.md`](analysis/position_pair_ladder.md).
- **Not to confuse with:** the pair $`\mu`$, which gives the *splitting*
  $`\Delta p`$ of two members, not a total.

### Moyal equation, QLE

See [QLE](#qle-quantum-liouville-equation).

### $`\mu`$, the two

Two different quantities are written $`\mu`$, and conflating them produces a
picture that looks coherent and is wrong.

| | **Pair $`\mu`$** (step 5) | **Ladder $`\mu`$** (step 9) |
|---|---|---|
| Definition | $`\mu = \Phi_a - \Phi_b \pmod{2\pi}`$, the misalignment of the transported clock phases of a pair's two members $`a`$, $`b`$ | $`\mu = \arg\rho(X,X')`$, the phase of the density matrix between two leg positions $`X`$, $`X'`$ |
| Between | two **members** of a sea pair: two worlds, two clocks | two **legs** of a ket–bra pair: one particle, two branches |
| Lives in | the phase-resonance and phase-alignment formulation, steps 4–8 | the position-pair ladder, step 9 |
| Winds at | $`\partial_x\mu = \Delta p/\hbar`$, the *splitting* $`\Delta p = p_a - p_b`$; along a path of velocity $`v`$, $`d\mu/dt = \Delta p\,(v - \bar v_{\rm pair})/\hbar`$ | $`\partial\mu/\partial X = p/\hbar`$, the *total* momentum; $`\bar p = \hbar\mu/a`$ with $`a`$ the position spacing |
| $`\mu = 0`$ means | $`\lvert\Psi\rvert = 2\lvert\sin(\mu/2)\rvert = 0`$: **dark** | $`p = 0`$: no current |
| Conjugate to | — | the separation $`y`$ the compensated kernel integrates over |

Both are gauge-invariant relative phases of a two-ended object, whose gradient
is the momentum conjugate to the ends' separation, and whose vanishing is a
kind of invisibility: same structure, different variable. If a summary runs
"reach $`\to \Delta p \to \mu`$-winding $`\to`$ dark sea $`\to`$ residual
ionisation" as one chain, it has crossed between the two.

- **Defined:** [`what_the_reach_is.md` §1.2](supplement/what_the_reach_is.md#12-two-quantities-are-called-mu);
  pair $`\mu`$ in [`phase_alignment_microdynamics.md`](analysis/phase_alignment_microdynamics.md),
  ladder $`\mu`$ in [`position_pair_ladder.md`](analysis/position_pair_ladder.md).
- **Open:** whether the phase machinery of steps 4–8, built on a vertex in
  which the excess particle changes momentum, transplants onto the compensated
  model's mediated-jump vertex is unresolved (J-SP4 of
  [`emission_and_absorption.md`](supplement/emission_and_absorption.md)).

---

## O

### observable map

The map $`\mathcal E`$ from an ensemble to $`W`$. It reads $`n_+ - n_-`$ and
nothing else. What it cannot see (the unpaired-world count $`N`$, the sea $`S`$, which
realisation of an event happened) lies in its kernel, and that is where the
[ledger](#ledger) lives: the two realisations of an event move the observable
identically (Theorem N2).

- **Defined:** [`ORIENTATION.md` §8](../ORIENTATION.md#8-the-ledger-and-why-it-is-invisible).
- **Not to confuse with:** an observable in the quantum-mechanical sense, an
  operator; and with the *kernel* of [kernel](#kernel), which is the residual
  kernel $`K_q`$. "In the kernel of the observable map" is the null space.

---

## P

### opposite worlds

In the direction that starts at step 32, a proposal: two [worlds](#world-carrier) at places
$`z`$ and $`z'`$ of phase space with a given point $`Z`$ half way between them. The parity of the
state about $`Z`$, and so $`W(Z)`$, is read from the angle between the [clocks](#clock) of such pairs,
summed over all of them. No world need be at $`Z`$, and no world has a sign.

- **Defined:** [`opposite_worlds.md` §5](analysis/opposite_worlds.md#5-reading-parity),
  Proposition OW6; worlds with clocks in Definition OW3; explained step by step in
  [`pairs_of_worlds.md`](supplement/pairs_of_worlds.md).
- **Not to confuse with:** a pair of worlds of opposite *sign*; a [pair](#pair) of the sea.

### pair

**Three different things in this project.** A *ket–bra pair* is a relation
between two worlds about one particle, with separation $`2y`$. A *sea pair* is two
world-particles, a positon and a negaton, aligned or not. Different in kind;
the older notes use the bare word for either. An *opposite pair* of step 32 is any
two worlds with clocks, asked about the point half way between them. It is a way of reading
$`W`$ and not a thing: nothing holds the two together (Proposition PW1).

- **Defined:** the ket–bra pair in
  [`ORIENTATION.md` §3](../ORIENTATION.md#3-the-one-central-idea-the-compensated-split);
  the sea pair in [`ORIENTATION.md` §2.3](../ORIENTATION.md#23-the-cast) and
  at [aligned pair](#aligned-pair); the opposite pair in
  [`pairs_of_worlds.md` §2](supplement/pairs_of_worlds.md#2-how-a-pair-is-represented)
  and at [opposite worlds](#opposite-worlds).
- **Not to confuse with:** two unpaired worlds. Neither kind is.

### particle

A **particle** $`i`$ is the identity that recurs in every world, with its
mass and couplings (Definition WC0). It has no state of its own: what can be
said of it is the marginal of the signed ensemble over worlds, its reduced
Wigner function. Particle $`i`$ in one world is a
[world-particle](#world-particle).

- **Defined:** [`world_clocks.md` §1](analysis/world_clocks.md#1-worlds-world-particles-and-particles).
- **Not to confuse with:** a world. In the one-particle notes bare
  "particle" almost always means *world* (a one-particle world has one
  world-particle), and where it means *leg* it is doubly wrong. The signed
  objects of the signed-particle Monte Carlo literature are worlds.

### partner (packet)

In step 32: a second, fictitious system with one coordinate for each coordinate of the first. The
amplitude of worlds on phase space describes the two together, and nothing measurable depends on the
partner. Its state, the *partner packet*, is even, and it runs backwards in a harmonic well of
stiffness $`\kappa`$.

- **Defined:** [`opposite_worlds.md` §§3 and 4](analysis/opposite_worlds.md#3-worlds-with-clocks),
  Definition OW3 and Proposition OW4.
- **What it does to the density of worlds:** a Gaussian packet makes it Husimi's function, $`W`$ blurred over
  one cell ([§17](analysis/opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function), Proposition OW15).
- **What it does to a finite population:** it sets the shape of a world's company, the neighbourhood of worlds that
  supplies its amplitude ([step 33 §2](analysis/husimi_worlds.md#partner-configuration-and-company)).
- **What fixes its well:** the shape of the packet, $`(\hbar^2/2m)\,g''/g`$ up to a constant
  ([step 34 §2](analysis/quantum_residual.md#2-the-exchange-is-forced), Proposition QR2).
- **Not to confuse with:** the two *partners* of a sea [pair](#pair).

### phase

An angle, defined up to $`2\pi`$. The notes use the word for four things.

- **Of a world:** what its [clock](#clock) shows, $`\theta`$.
- **Of the ensemble, on phase space:** $`\arg\Phi(q, p)`$, for the amplitude of steps 32 and 33. The clock of a
  world shows its value at the point where the world is (Proposition OW12).
- **Of the wave function, on configuration space:** $`\arg\psi(x)`$. No single clock shows it. It is made by all
  the worlds together (Definition OW11).
- **Between two worlds:** a difference, such as the misalignment $`\mu`$ ([μ, the two](#mu-the-two)) or the angle
  between the clocks of a pair. Only differences are physical.

- **Not to confuse with:** *phase space*, the space of positions and momenta, which has nothing to do with
  an angle.

### population

The world-particle count $`N`$ of the ledger notes. In density-matrix usage it
is also the standard name for a diagonal element of $`\rho`$, in the sense of
Bloch and Fano. The notes write the second out rather than use the word.

- **Defined:** see [ledger](#ledger).

### positon, negaton

In the ledger and sea notes: a [world](#world-carrier) of sign $`+1`$
(positon) or $`-1`$ (negaton); *positon* is short for *positon world*. A
world's sign is permanent: no event changes it (Proposition WC6). Neither is
a particle, a hole or a charge. The observable is $`n_+ - n_-`$, counted over
[unpaired worlds](#unpaired-world). On the branch that starts at step 27, under
line identity, the sign is the direction of time along a line of the
[flux form](#flux-form) and changes at a [fold](#fold); see
[identity rule](#identity-rule). On the branch that starts at step 31
([`leaning_worlds.md`](analysis/leaning_worlds.md)), a proposal, the sign is
a world's answer, yes or no, to the question whether the state is unchanged by
half a turn of phase space about that world, and it can change (see
[leaning](#leaning)). In step 32, also a proposal, worlds have no sign (see
[opposite worlds](#opposite-worlds)).

- **Not to confuse with:** the second sense, from step 13's density-matrix
  ensemble E2, in which positon and negaton name the *ket and bra legs of a pair*
  (see [ensemble](#ensemble-e1-e2)). The Weyl transform relates the two ensembles' represented objects, not the
  ensembles (Theorem D0), so the word is a homonym across the two layers.

---

## Q

### QLE (quantum Liouville equation)

The equation of motion of the Wigner function, the Wigner transform of the
von Neumann equation; also called the **Moyal equation**, since its potential
term is the Moyal bracket's. It is the reference theory that the model
reproduces exactly in expectation. Its **Moyal series** is the expansion of
that potential term in powers of $`\hbar`$; the
compensated split is not that expansion (see
[compensated split](#compensated-split)).

- **Defined:** [`ORIENTATION.md` §3](../ORIENTATION.md#3-the-one-central-idea-the-compensated-split);
  the Moyal series matched to the lattice in
  [`phase_space_crystal_lattice_supplement.md` §3](supplement/phase_space_crystal_lattice_supplement.md#3-matching-xfp-to-the-moyal-series-of-the-qle).
- **Source:** Moyal, *Proc. Cambridge Philos. Soc.* **45** (1949) 99.

---

## R

### reach

The greatest half ket–bra separation instantiated, $`y_{\max}`$. Equivalently the period of the
separation: $`\Delta p = \pi\hbar/2y_{\max}`$ is the spacing of the momentum
rows. $`y_{\max} = L_c/2`$, half the [coherence horizon](#coherence-horizon).

- **Defined:** [`ORIENTATION.md` §6](../ORIENTATION.md#6-the-reach) and
  [`what_the_reach_is.md`](supplement/what_the_reach_is.md).
- **Not to confuse with:** how far a world can see or act, or an aperture. That
  wording was retracted (Theorem E1 of step 11b) and survives in Definition (R)
  only with a superseding note. The **reach ceiling** is two different
  numbers, and the tighter one is not a bound on the theory
  ([`what_the_reach_is.md` §5](supplement/what_the_reach_is.md)).

### reading, reader

A **reader** is whoever supplies the [lever](#lever): so far an unpaired world (a
sea pair as a reader is proposed and open, V-SP13). Its **reading** is the sum
over the chords of the sea around it, which estimates the kernel $`K_q`$ at its position: the sea
computes the Fourier transform of the kernel by interference (Theorem L1,
Proposition Q5). A reading is a rate estimate, not a measurement outcome.

- **Defined:** [`chord_reading.md` §4](supplement/chord_reading.md#4-the-reading).
- **Not to confuse with:** a measurement result; a reading of the QLE as a
  statement about what the sea *is*. What it estimates is the *generator*, not
  the state ([`chord_reading.md` §5](supplement/chord_reading.md#5-what-the-sum-over-chords-estimates)).

### recombination

Two senses, both in the notes.

- **Catalysed recombination:** the absorptive realisation of one residual event
  (see [absorptive, emissive](#absorptive-emissive)): an unpaired world of each sign
  combines into a sea pair at its *parent's* row.
- **Contact recombination:** two unpaired worlds in one cell combining with no
  parent: the sink of the ledger. The collision layer (steps 3, 13, 16 and 18)
  carried it as a *recombination channel* or $`\kappa`$ *sink*. It is not part
  of the postulates ([contact sink](#contact-sink-garbage-collection)).

Step 20 separates the two as *catalysed* and *contact*.

- **Defined:** [`ORIENTATION.md` §§4, 8](../ORIENTATION.md#4-what-the-residual-events-actually-are).

### re-locking

The rule that an unpaired world or pair, on joining a row, sets its clock to that row's
plane wave: to the circular mean of the row's sea clocks within a window, or,
for a whole pair that collides into a new row, to the new row's wave. On
recombination both members take the parent row's value. Only whole pairs
re-locked to their new row keep the sea dark after a collision (Proposition V12).

- **Defined:** [`sea_phase_reference.md` §6](analysis/sea_phase_reference.md#6-theorem-l5-dark-catalysis-and-maintenance);
  at a collision, [`sea_depletion.md` §4.5](analysis/sea_depletion.md#45-proposition-v12-the-clock-at-a-collision).
- **Borrowed from:** injection locking (Adler 1946), to which the notes
  compare it.

### residual, residual event

The right side $`\mathcal R[W]`$ of the [compensated split](#compensated-split),
and the events that realise it. A **residual channel** $`q`$ transfers
momentum $`\xi_q`$ with signed weight $`K_{\rm res}(q)`$. The kernel is real
and odd, hence signed, so it cannot be a one-body Markov jump generator: the
negative part is supplied by the sea.

- **Defined:** [`ORIENTATION.md` §4](../ORIENTATION.md#4-what-the-residual-events-actually-are).
- **In steps 32 to 34** there are no such events. The residual is a property of a *pair* of worlds,
  $`V(X + y) - V(X - y) - 2V'(X)\,y`$, where the half chord $`y`$ is half the separation of the worlds plus
  the displacement of the [partner](#partner-packet). Clocks, Newton's forces and the exchange share it
  ([step 34 §4](analysis/quantum_residual.md#4-the-residual-belongs-to-pairs), Proposition QR4). It is not the
  odd part of the exchange.
- **Not to confuse with:** a numerical residual or error.

### row

One value of the discrete momentum grid, $`p = n\,dp`$ with
$`dp = \pi\hbar/2y_{\max}`$. A sea pair sits on a row. Under (S′) a pair keeps
its row between events; collisions move pairs between rows. *Row-locked* means
a pair's clock is that of its row's plane wave. The older notes call a row a
*rung*.

- **Defined:** [`force_blind_sea.md` §4](analysis/force_blind_sea.md#4-proposition-q2-the-kinematics-of-s-and-s).
- **Not to confuse with:** a row of a matrix, or a row of cells in space.

---

## S

### sea

The background population of neutral sea pairs that fills every cell of phase
space at density $`B = 1/\pi\hbar`$ whether or not $`W`$ is there. It is the
partner population the residual events consume and return, and the
observable $`E`$ never reads it (Proposition Q1).

- **Defined:** [`ORIENTATION.md` §2.3](../ORIENTATION.md#23-the-cast);
  [`sea_depletion.md` §0](analysis/sea_depletion.md#0-what-this-note-asks-settles-and-leaves-open).
- **Not to confuse with:** *dark* (a phase relation, [aligned pair](#aligned-pair)),
  or a Dirac sea.

### sea lock

Definition L0: the sea is *locked* when each aligned pair's clock equals its
row's plane-wave phase at the pair's position, up to a constant per row. Within
a pair the members are aligned; the lock is the further relation *between*
pairs in one row. A **gas** sea has every pair dark but mutually random.

- **Defined:** [`sea_phase_reference.md` §5](analysis/sea_phase_reference.md#5-definition-l0-the-sea-lock).
- **Not to confuse with:** the *carrier lock* of step 6
  ([carrier lock](#carrier-lock)), a different and older postulate.

### self-conjugate carrier

See [leg, arm](#leg-arm).

### separation

The ket–bra half-separation $`y`$ (or $`2y`$): the off-diagonal coordinate of
$`\rho(x+y, x-y)`$, conjugate to $`p`$ in the Wigner transform. As a property
of the state it is a path difference between two branches: nothing of the
state is at both ends at once. Its counterpart in the sea is a
[chord](#chord) of the same half-length, two aligned pairs that *are* at
$`x \pm y`$, whose clocks drift apart at the potential difference that the
potential applies to this element of $`\rho`$.

- **Defined:** [`ORIENTATION.md` §3](../ORIENTATION.md#3-the-one-central-idea-the-compensated-split);
  the correspondence with chords in
  [`supplement/chord_reading.md` §5](supplement/chord_reading.md#5-what-the-sum-over-chords-estimates).
- **Not to confuse with:** the distance between two objects. A chord's ends
  are objects, but they carry the operator, not the state.

### separatrix

The curve in phase space that divides trajectories which cross a barrier from
those that do not: the classical boundary between transmission and reflection.
In the Eckart-barrier notes tunnelling appears as an imbalance in separatrix
traffic, and unpaired worlds cross it in both directions.

- **Defined:** [`eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md);
  who crosses, in [`dark_sea_and_worldline_identity.md` §7](analysis/dark_sea_and_worldline_identity.md).
- **Not to confuse with:** a wall; worlds cross it (Theorem Y6).

### sinkless

The case in which no channel other than the residual events removes unpaired worlds:
$`R_{\rm sink} = 0`$. Theorem N3, $`\Gamma_{\rm tot}(1-2f) = R_{\rm sink}`$,
then gives the absorptive fraction $`f = 1/2`$. It is a special case, not a
universal law; any sink forces $`f < 1/2`$.

- **Defined:** [`ORIENTATION.md` §8](../ORIENTATION.md#8-the-ledger-and-why-it-is-invisible);
  [`stochastic_ledger.md` §4](analysis/stochastic_ledger.md#4-theorem-n3-the-sum-rule-and-what-it-corrects).

### straddle count

The net number of worlds at one time and position whose momentum lies within
$`\xi`$ of a given momentum $`P`$, $`N_\xi = \int_{P-\xi}^{P+\xi}W\,dP'`$: the worlds
whose momentum chord covers $`P`$. The momentum current is the push strength
$`\Theta_V`$ times this count (Proposition IL1).

- **Defined:** [`interacting_lines.md` §1](analysis/interacting_lines.md#1-symbols-and-words-from-the-start).

### streaming postulates (S), (S′)

The letter (S) is used for **two** postulates in the notes.

- **(S), streaming (step 17):** between events every world-particle obeys
  $`\dot q = p/m`$, $`\dot p = -\nabla V`$: the full classical force.
- **(S′), force-blind sea (step 23):** unpaired worlds as in (S); each member of an
  aligned pair instead moves inertially, $`\dot p = 0`$, while its clock still
  winds. **Amended in step 24:** an aligned pair also changes momentum, and
  only, in collisions with other aligned pairs ([defocus, focus](#defocus-focus)).
- **(S), carrier lock (step 6):** see [carrier lock](#carrier-lock).

- **Defined:** [`compensated_ontology.md` §1](analysis/compensated_ontology.md#1-four-postulates);
  [`force_blind_sea.md` §1](analysis/force_blind_sea.md#1-postulate-s);
  the double use is recorded in [`INDEX.md` §2](analysis/INDEX.md#2-prefix-registry).
- **Not to confuse with:** Theorems S0–S9 of step 16, whose prefix is also S
  (`INDEX.md` §2).

### sub-Poissonian

A count whose variance is less than its mean: a Fano factor below 1, where a
Poisson process has 1. The [integrate-and-fire](#integrate-and-fire) clock gives
Fano factors of 0.03 to 0.3 in the measured channels, against 1.17 measured for
a Poisson clock at the same rate (Proposition Q11(c)).

- **Defined:** [`force_blind_sea.md` §9.3](analysis/force_blind_sea.md#93-proposition-q11-the-resonance-condition-and-its-clock).

---

## T

### tau-leap

Advancing a stochastic process by many events at once, with event counts
drawn or averaged at rates held fixed over a step $`\Delta t`$ (the
$`\tau`$-leap). The ledger runs on the mesh are *mean-field tau-leaps*. The
exact alternative is an event-by-event simulation (Gillespie), which has no
time-step error and is what `demo_stochastic_ledger.py` runs.

- **Defined:** [`stochastic_ledger.md` §0](analysis/stochastic_ledger.md#0-what-this-note-settles-and-what-it-corrects);
  [`emission_and_absorption.md` §4](supplement/emission_and_absorption.md).
- **Source:** Gillespie, *J. Phys. Chem.* **81** (1977) 2340, for the exact
  algorithm (see `references/bibliography.md`).

### truncation

Cutting off the ket–bra separation at the [coherence horizon](#coherence-horizon).
Signed world number is conserved exactly by it (Proposition O3). For an
unbounded $`V`$ it is constitutive: there is nothing to refine towards, since
for a polynomial $`V`$ there is no jump measure without a reach (Theorem E7).

- **Defined:** [`open_position_space.md` §3](analysis/open_position_space.md#3-the-coherence-horizon);
  Theorem E7 in [`eckart_barrier_compensated.md`](analysis/eckart_barrier_compensated.md).
- **Not to confuse with:** truncation of a series, an approximation to be
  refined away.

---

## U

### unpaired world

A world that is not half of an [aligned pair](#aligned-pair): an unpaired
positon or negaton, one that contributes to the observable. The ledger
counts unpaired worlds per cell, $`n_+`$ and $`n_-`$, with
$`N = n_+ + n_-`$; the observable reads only $`n_+ - n_-`$. Under (S′) an
unpaired world feels the full classical force and an aligned pair does not.

- **Defined:** [`ORIENTATION.md` §2.3](../ORIENTATION.md#23-the-cast);
  [`world_clocks.md` §1](analysis/world_clocks.md#1-worlds-world-particles-and-particles).
- **Not to confuse with:** a free particle. Earlier versions of the notes
  called an unpaired world a *body* or a *free body*; "free" there meant
  unpaired, not force-free, and under (S′) it is exactly the unpaired worlds that feel the
  force.

---

## V

### vertex

The point at which a world's momentum changes discontinuously, where the continuous
classical momentum legs of a worldline join. The word has **two senses**, one in the
collision layer and one in the compensated model, and whether they describe the same
event is open.

- **Collision layer, steps 4 to 8: the swap.** An excess particle sharing a
  cell with a sea partner exchanges momentum with it. Requiring the pair's
  misalignment $`\mu`$ to hold still during the exchange forces it to be a
  *swap* (Theorem 4 of step 5): the particle takes the struck partner's
  momentum, the partner takes its mate's, and the pair exits aligned. Momentum
  and energy are conserved because a swap permutes momenta among worldlines.
  In absorption (K3) the excess particle's in-leg meets the excited partner of
  a beating pair, leaves at a lower momentum, and the pair exits dark; emission
  (K4) is the time reverse. The *vertex midpoint* $`n`$ is the row halfway
  between the two rows exchanged.
- **Open line and compensated model, steps 11 on: the kink.** By default an
  event in the compensated model is a birth or a death, and no unpaired world changes
  momentum. A vertex exists there only under the *piecewise-worldline*
  reading (Theorem Y5), which keeps every world-particle and reads an
  ionisation or a recombination as two unpaired worlds [kinking](#kink) at once, to
  $`p \pm \xi_q`$. A one-body hop is not available, because the kernel is
  signed. The *vertex rate* is the rate of residual events, read from $`V`$ at
  the world's own $`x`$ (so it needs no boundary, Proposition O4), and each
  vertex changes a momentum by an integer multiple of $`\pi\hbar/a`$ for an
  $`a`$-periodic potential (Theorem O5). From step 22, "what a vertex reads"
  is the sea: the chords around the parent, which acts as the reader.
- **Open:** the K3 vertex has the excess particle exit at a different
  momentum, while the compensated event moves a momentum only by the paired
  kinks of the piecewise reading. The two formulations are
  equivalent as generators, but whether the phase machinery of steps 4 to 8
  transplants onto the mediated-jump vertex is unresolved (J-SP4).

- **Defined:** [`dark_sea_and_worldline_identity.md` §6](analysis/dark_sea_and_worldline_identity.md#6-theorem-y5-two-clocks-force-piecewise-worldlines)
  for the piecewise reading; [`phase_alignment_microdynamics.md` §1.5](analysis/phase_alignment_microdynamics.md#15-the-vertex-is-a-momentum-exchange)
  and [`phase_resonance_microdynamics.md` §4](analysis/phase_resonance_microdynamics.md#4-vertices-absorption-emission-resonance)
  for the swap; [`phase_alignment_microdynamics_algorithm.md` §5](algorithm/phase_alignment_microdynamics_algorithm.md#5-the-vertex)
  for the specification; [`open_position_space.md` §3](analysis/open_position_space.md#3-the-coherence-horizon)
  for the vertex rate; the open question in
  [`emission_and_absorption.md`](supplement/emission_and_absorption.md#j-sp4--two-vertices-are-called-absorption).
- **Not to confuse with:** a vertex of a mesh or lattice, a point of the grid.
  See also [leg](#leg-arm), [four actions](#four-actions) and
  [residual event](#residual-residual-event).

### Volterra lattice

A chain of coupled rates of the form
$`\partial_t s_n = \tfrac{s_n}{B}\sum_q c_q (s_{n-q} - s_{n+q})`$: the
Kac–van Moerbeke system. It is reversible and conserves
$`\sum_n s_n`$ and $`\sum_n \ln s_n`$ on every row, hence a depletion
functional, so a Volterra sea cannot repair depletion (Proposition V9). Cyganski's
*copy-left* and *copy-right* actions, applied to whole pairs, are of this form.

- **Defined:** [`sea_depletion.md` §4.2](analysis/sea_depletion.md#42-proposition-v9-a-reversible-sea-cannot-repair-depletion).
- **Source:** Kac and van Moerbeke, *Adv. Math.* **16** (1975) 160.

---

## W

### Wigner function

The phase-space quasi-probability $`W(x,p)`$ of a state with density matrix
$`\rho`$: the Fourier transform of $`\rho(x+y, x-y)`$ in the half-separation
$`y`$. It has the right marginals in $`x`$ and $`p`$ and can be negative. The
notes carry it as the expectation of a signed ensemble of worlds.

- **Defined:** [`ORIENTATION.md` §1](../ORIENTATION.md#1-what-the-project-is-trying-to-do).
- **Source:** Wigner, *Phys. Rev.* **40** (1932) 749.

### world (carrier)

A point of the whole configuration's phase space with a sign and a clock:
for $`N`$ particles in three dimensions, $`(\mathbf x, \mathbf p) \in \mathbb R^{6N}`$
with $`\varepsilon = \pm1`$ and a phase $`\theta`$ winding at the Lagrangian
rate. A signed atom of the counting measure whose expectation is $`W`$. A
[positon](#positon-negaton) is a world of sign $`+1`$, a negaton one of sign
$`-1`$. The older notes say *carrier*; the one-particle notes also say
*world-particle*, which for one particle names the same point.

- **Defined:** [`ORIENTATION.md` §2.3](../ORIENTATION.md#23-the-cast);
  [`world_clocks.md` §1](analysis/world_clocks.md#1-worlds-world-particles-and-particles),
  Definition WC0, with its history under (S′) in Proposition WC6.
- **Not to confuse with:** a particle with a position and a velocity: a world
  is a signed sample of $`W`$. *Carrier* also has a density-matrix sense, a
  matrix element $`\rho_{nm}`$; it conveys nothing, and the word names an
  index pair.

### world-particle

One [particle](#particle) as it appears in one [world](#world-carrier):
particle $`i`$ in world $`w`$, the point
$`(\mathbf x_i^w, \mathbf p_i^w) \in \mathbb R^6`$. It has no sign, clock or
bank of its own; the $`N`$ world-particles of a world share its sign and its
clock. World-particles are never created or destroyed singly. Within its
world every world-particle moves on Newtonian arcs while the world is
unpaired and inertial arcs while it is dark, kinked only at events and only
along a bond (Proposition WC6).

- **Defined:** [`world_clocks.md` §1](analysis/world_clocks.md#1-worlds-world-particles-and-particles),
  Definition WC0 (October 2026).
- **Not to confuse with:** a world. Until step 25 the repository used
  *world-particle* for the world itself, which is the same thing only when
  $`N = 1`$; the one-particle ladder reads correctly either way.

---

## Suggested by readers

(none yet)
