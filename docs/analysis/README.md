# docs/analysis

Mathematical derivations and detailed review notes.

This directory holds the worked-out mathematics behind the algorithms. It
began as review notes on the source documents — term-by-term matches between
the extended Fokker–Planck (xFP) expansion and the Moyal series for the Wigner
Quantum Liouville Equation, and moment-problem analyses for jump densities
under polynomial potentials. Most of it is now a **derivation ladder**: a
sequence of notes, each taking as input something its predecessor postulated,
and each ending with the open items that motivate the next.

Terms are defined in the [glossary](../GLOSSARY.md); to look up a theorem or
open item by its label, use [`INDEX.md`](INDEX.md).

## The ladder

Newest first: the most recent step is at the top, and the list runs back to
step 1 at the bottom. To follow the argument from its beginning, read from the
bottom up. Each note states in its §0 what it inherits and what it retracts.

- **34.** **[`quantum_residual.md`](quantum_residual.md)** \
  A draft that continues step 33 and takes up the quantum residual, the motion
  with `V''' != 0`. **Proposition QR1** compares the two laws: the quantum
  Liouville equation for `W` contains only odd orders, because it compares the
  potential on both sides of a point, while the rule for the amplitude of worlds
  contains all orders, because a world sees one side only. **Proposition QR2**
  (Lean) is the main result: if worlds drift with `p/m`, their clocks have the
  kinetic rate, the law is linear and acts at one position, and a Husimi ensemble
  stays one, then the rest of the law is fixed. The force must be Newton's, the
  exchange must be that of step 32 with all its orders, and the wave function
  obeys Schrödinger's equation. The quantum residual is therefore not an addition
  to the model but a consequence of the condition that defines its ensemble.
  **Proposition QR3** (Lean in part): each order of the exchange repairs the
  damage that the order before does to that condition, and the odd part can be
  left out only if `V''' = 0`. **Proposition QR8**: by a condition that Van
  Herstraeten and Chabaud found for the Husimi function of a pure state, the
  density of worlds alone decides whether clocks can exist. **Proposition QR4**
  (Lean): in a pair of worlds the half chord of the quantum Liouville equation is
  half the separation of the worlds plus the displacement of the partner, so that
  the residual is shared among the clocks, Newton's forces, the even part and the
  odd part. **Proposition QR5** (Lean in part): for a cubic potential the direct
  share of the odd part is zero, and for a stiff partner the whole residual is
  carried by the clocks. This corrects step 33 and the supplement on the Husimi
  literature, which identified the odd part with the quantum residual.
  **Proposition QR6**: to leading order a world feels the force at a displaced
  place. **Proposition QR7** and a simulation: two nuclei bound by a Morse
  potential with the parameters of the hydrogen molecule. After 33 fs, 50 000
  worlds that store nothing but their places and clocks have an overlap of 0.996
  with the exact state, and 0.64 (10 000 worlds) without the exchange. Open: what
  the best stiffness is (QR-SP1), which assumptions of QR2 can be weakened
  (QR-SP2), and a bond that breaks (QR-SP3).

- **33.** **[`husimi_worlds.md`](husimi_worlds.md)** \
  A draft that continues step 32 and takes the ensemble of worlds as its subject.
  The density of worlds is Husimi's function, or a function of the same class, and
  the clock of a world is a primitive variable. **Definition HW1** states the
  postulates: a world is a point in the phase space of all particles and carries
  one clock; all worlds are real and have the same weight; they move according to
  Newton's equations and an inter-world force acting between worlds in the same
  configuration; and the probability of a recorded result is its relative
  frequency in the ensemble. This draft treats only motions without a quantum
  residual. **Proposition HW2** (Lean): density and clocks must be consistent with
  each other, a condition that defines a Husimi ensemble and is preserved by every
  potential. **Proposition HW3** (Lean in part) gives the inter-world force and
  the rate of the clock for a potential that is at most quadratic. **Proposition
  HW4**: for a pure state the force has the form of a pressure force in a gas, and
  in free flight the effective pressure is negative, `P = -(1/2) hbar Omega n`, so
  that worlds are driven towards higher density. **Proposition HW5** (Lean): in
  the ground state of an oscillator of frequency `omega`, worlds orbit with the
  frequency `sqrt(omega Omega)`, where `Omega` is the frequency of the partner.
  **Proposition HW6**: after a long flight the relative frequencies of worlds in a
  Husimi ensemble are Born's probabilities for the momentum, including
  interference; for non-interacting worlds they never are. **Proposition HW7**
  (Lean in part): although the distribution converges, the result of a single
  world does not; it oscillates within its fringe, according to Newton's law in
  the logarithm of the time. **Proposition HW8**: two entangled particles with no
  force between them have nonlocal trajectories, while their marginals obey
  no-signalling. The whole description is equivalent to Schrödinger's equation and
  does not derive it. In a run with 20 000 worlds the relative rms error against
  `|psi|^2` is 0.029 for a Husimi ensemble (sampling noise 0.032) and 0.615
  without interaction. Open: what fixes the stiffness of the partner (HW-SP1) and
  a Bell test by relative frequencies (HW-SP4). The residual (HW-SP3) is taken up
  in step 34.
- **32.** **[`opposite_worlds.md`](opposite_worlds.md)** \
  A second step from Royer's parity, in a different direction from step 31.
  There a world at a point holds the answer, yes or no, to whether the state is
  unchanged by half a turn about that point. Here no world holds the answer:
  parity is a relation between two worlds opposite each other about the point,
  and what a world carries is the clock of postulate P1. A proposal.
  **Proposition OW1** (Lean): along Newton's path the parity about the moving
  point changes only through the part of the potential that is odd about it,
  beyond the force. **Proposition OW2** (Lean): no flow can carry parity
  unchanged unless `V''' = 0`, so there must be an interaction. **Definition
  OW3**: the worlds at `(q, p)` are described by their number and their clock
  reading, combined in `Phi(q, p)`; `Phi` is built from the wave function and a
  partner packet. **Proposition OW4** (Lean, Maple): Schrödinger's equation is
  then exactly Newton's motion, clocks that run at the Lagrangian rate, and an
  exchange between worlds at the same position. The exchange vanishes when the
  potential is at most quadratic (**Corollary OW5**). **Proposition OW6**
  (Lean): the parity at `Z`, and so `W(Z)`, is obtained from exactly opposite
  worlds. Phase space need not be filled, and no world has a sign. **Proposition
  OW7** (Lean): the exchange moves number between two groups at a rate that is
  the sine of the angle between their clocks, and turns the clocks at a rate
  that is its cosine. **Proposition OW8** (Lean): the clocks of an opposite pair
  differ by the chord action of CA1, which gives equation (21) of Rios and
  Ozorio de Almeida. Single worlds can be moved by pushes or by jumps
  (**Proposition OW9**), and the same rule holds for `N` particles
  (**Proposition OW10**). Numerical results, with no use of Schrödinger's
  equation in the rule: step 30's barrier transmits 0.4996 (exact 0.4997); two
  tunnelling periods of a double well have an rms error of 0.0001, and 0.0028
  with ten million whole worlds and nothing else; two particles become entangled
  as quantum mechanics requires (purity 0.5382, exact 0.5382). The rule is
  equivalent to Schrödinger's equation and does not derive it. **Addendum**
  (§16): with pushes every world can own its clock (**Definition OW11**),
  because worlds at one place have always been together (**Proposition OW12**),
  and an error of a clock neither heals nor grows (**Proposition OW13**, Lean).
  This is the preferred version; with jumps a newly arrived world has to adopt
  the clock reading of its company. A hundred thousand worlds that share nothing
  keep an overlap of 0.955 with the exact state over two tunnelling periods.
  With two particles every world holds two world-particles and has one clock,
  and parity belongs to a pair of worlds (§10); a question about one particle is
  answered by pairs of worlds in which the other world-particles are at the same
  place (**Proposition OW14**, Lean in part). **Addendum** (§17): the density of
  worlds is Husimi's function, `W` blurred by one cell (**Proposition OW15**).
  It corresponds to the lowest energy level in Royer's well, while all the
  levels together give the parity (**Proposition OW16**); for a pure state it
  fixes the clocks (**Proposition OW17**); and counting worlds gives Born's
  probabilities for an amplified result (**Proposition OW18**). Open: what the
  partner is (OW-SP2), and how fast such errors build up (OW-SP9).
- **31.** **[`leaning_worlds.md`](leaning_worlds.md)** \
  First note of a new branch, which starts from Royer's interpretation of the
  Wigner function (supplement `signs_as_parities.md`): `W` at a point is `2/h`
  times the chance that the state is even about that point minus the chance that
  it is odd. A proposal, not adopted. It develops IL-SP7 and would replace both
  premises of step 30: a push acts in opposite senses on the two kinds of world,
  and no world turns in time. **Definition LW1**: worlds fill phase space
  evenly, and each answers yes (a positon) or no (a negaton); `W` is the excess
  of yes. Free interference needs only motion in straight lines with fixed
  answers (Remark LW2). **Definition LW3**: one world at each site of a lattice;
  each momentum row drifts by a whole number of sites, and a push changes
  answers, through a flow to which every row of a column contributes.
  **Proposition LW4** (Lean): the filling stays even by construction, and what
  is conserved is yes minus no together with the part of a change still owed,
  the remainder. The remainder can belong to the worlds if it both pushes and
  travels with them; it then counts as a fraction of an answer (**Proposition
  LW5**, Lean). **Definition LW6** gives each world a second bit, its leaning.
  **Proposition LW7** (Lean): if a leaning is worth half an answer, a world has
  four evenly spaced values and keeps its own count, and its answer changes only
  when it already leans the new way. Numerical results for one particle on a
  line: a Gaussian barrier transmits 0.4998(1) with remainders and 0.4984(9) on
  the ladder (exact 0.4997); the purity in step 28's well, which step 30 loses,
  is kept to `t = 48`; two tunnelling periods of a double well are followed with
  rms errors of 0.0077 and 0.0130, or 0.0064 when words of 64 worlds trade small
  answers of 1/8. On the ladder this works only if leaning worlds change first.
  The alternative, permanent answers and bent paths (**Propositions LW8, LW9**,
  Lean), also keeps the purity, but with the background at Royer's `2/h` it
  fails in the double well, because nothing restores an even filling
  (**Proposition LW11**, Lean); a background twice as deep suffices there.
  Relaxes, in this branch, the rule that a world's sign is permanent (WC6).
  Open: which leaning world changes, and what a leaning is (LW-SP1, LW-SP2),
  long times (LW-SP3), more particles (LW-SP5) and what a measurement does
  (LW-SP8).
- **30.** **[`interacting_lines.md`](interacting_lines.md)** \
  Fourth note of the branch of step 27. Takes the density that a turning line
  needs from the other worlds, by counting them, instead of from a solved field,
  the future or a sea (step 29). Written to be read on its own: §1 defines `W`, a
  world, the line parameter `s`, the path time `tau` and a fold in terms of time,
  position and momentum. **Definition IL0** records two premises of the owner:
  worlds push each other in momentum, and a fold is one world turning in time.
  **Proposition IL1** (Lean): the momentum current at `P` is the push strength
  `Theta_V(X, xi)`, fixed by the potential, times the net number of worlds at the
  same position within `xi` of `P`; so the worlds that turn a line are the parents
  of step 28. **Definition IL2**: equations of motion, `dt/ds = W`,
  `dX/ds = (P/m) W`, `dP/ds = sum Theta_V N_xi`, or `i_v Omega_C = 0` with the flux
  form built from the worlds themselves. **Proposition IL3**: if no world has an
  end inside the interval, `W` obeys the quantum Liouville equation. **Definition
  IL4**: a rule for finitely many worlds, in which a unit of flux is a world
  stepping to the next momentum cell, or two worlds vanishing, or, if there is no
  world to move, a pair born. **Proposition IL5** (Lean): the mean obeys the lattice
  equation, each cell keeps one sign, the population is the least one its net
  counts allow, and a pair is born only where there is nothing to move.
  **Proposition IL6**: why step 2's no-go lemma and Theorem RL3 do not apply, and
  the rule as the one-step form of David Cyganski's four actions (Lean). Measured:
  on step 29's model the births are the exact number of folds (1.111 against 1.110
  per initial world; parent events make 9.5) with no sea; on step 28's run they
  come down to 0.215 against an exact 0.189 (parents 2.1), at a median `abs(W)` of
  0.017 of its maximum (parents 0.46), and the lines join into exactly `N0` worlds
  that carry probability; a Gaussian barrier transmits 0.488 and 0.494 at two cell
  sizes against 0.500 exact and 0.250 classical.
  Relaxes, in this branch, postulate (S)'s ban on momentum steps (S6). Open: the
  decoherence made by cancelling in cells (IL-SP1), a rule without cells (IL-SP2),
  standard results (IL-SP3), two particles (IL-SP4), an action (IL-SP5), why
  worlds push with this strength (IL-SP6) and whether a world's sign is a parity
  (IL-SP7).
- **29.** **[`rate_law_in_tau.md`](rate_law_in_tau.md)** \
  Third note of the branch of step 27, and a tutorial step. Takes up LT-SP1:
  can the turns of a directed world follow a rate law in `tau` that is local, or
  must it be mean-field? Only the one-time `W` has to be reproduced. Model: the
  single-mode QLE term at a fixed position (the Raman–Nath limit),
  `dW_j/dt = gamma (W_{j+1} - W_{j-1})`, solved exactly by `J_{-j}(2 gamma t)`.
  **Proposition RL1**: the turns must carry the chord flux
  `Theta(X, xi) W(P')`, linear in `W` at the midpoint, with no factor for the
  density at the departure point. **Theorem RL3** (proved in Lean): no rule with
  one rate per world reproduces it, since the chord matrix is odd with zero
  diagonal and so is not a rate matrix with either sign; with step 2's lemma
  against pairwise mass action, the rate must be linear in a mediator.
  **Proposition RL2**: read in `tau`, a backward piece meets its turn with
  Kolmogorov's reversed hazard `h = b/n_-`, a ratio of densities that depends on
  the state, as Nelson's osmotic velocity does. **Proposition RL4**: that density
  can be solved for (mean-field), supplied by the future (a two-time problem) or
  pinned by a reservoir. **Definition RL0**: a sea of hairpins, worlds that run
  forward and back along the same trajectory, of depth `s`. **Proposition RL5**:
  against such a sea a mass-action rule has the local hazard `|Theta| c/s` and an
  error of order `1/s`; a catalyst-initiated rule is exact once `s` exceeds the
  deepest deficit, but its hazard needs the actual count. Numerical: the
  Kolmogorov hazard reproduces `W` to Monte Carlo noise; mass action against an
  unpinned sea has error slope `-1.03` in the depth; catalyst-initiated is exact
  above `d* = 0.29`. Open: a rule local in both readings, streaming, and what
  fixes the depth.
- **28.** **[`lines_that_turn_in_time.md`](lines_that_turn_in_time.md)** \
  Second note of the branch started in step 27, and a tutorial step: it
  explains step 27's folds before it extends them. Why a line of the Wigner flux
  form can run backward in time, told three ways: as Stueckelberg's (1941) and
  Feynman's (1949) reading of pair creation, as readings (2) and (4) of David
  Cyganski's slides, and from Cartan's equations of motion. **Lemma LT1**: on a
  slice of fixed time `i_X vol_E` restricts to `dt(X) mu`, so a line turns in time
  exactly where the form, seen in one slice, vanishes; the classical form
  `(-d theta)^n/n!` never does, the Wigner form does on `W = 0`, where the quantum
  current still flows. Relativity is not needed, only a density that can change
  sign. Two worked examples: a toy on the `(t, p)` plane whose lines are the level
  sets of the cumulative distribution, so that a fold is Feynman's switchback, and
  the first excited oscillator state with a cubic term, whose node circle has
  three birth arcs and three annihilation arcs with equal fluxes
  `kappa (4 - sqrt 2) e^(-1/2) / (18 pi)`. Then each world is given its own
  direction in time. **Definition LT2**: a directed world, with
  `sigma = dt/dtau = +-1` and P1's clock. **Proposition LT3**: equations of motion
  in Stueckelberg's form, Hamilton's equations for `K = sigma (H + p_t)` on
  `K = 0` between events (a lapse taken from `W` instead cannot fold), and at an
  event of the ladder a reflection about the parent's momentum, `P -> 2P' - P`,
  with `sigma` kept (a kink) or flipped (a birth or an annihilation); the four
  choices change `W` alike, and in the parent's frame a fold is the time reversal
  of the world's relative motion; the law is the Galilean limit of the point
  reflection `2 gamma Y - X` of 4-velocities. **Proposition LT4**: a directed
  world's net crossing of a slice depends only on its ends, so the worlds that
  carry probability are conserved and every extra positon–negaton pair is a loop.
  LT3(b), (c) and LT4 are proved in Lean. Numerical: a signed-particle run of
  40 000 worlds and 84 675 births joins into exactly 40 000 carriers and 3 275
  loops from the future. The clock is Oziewicz's, a body `(X, alpha)` read by the
  laboratory. Open: a rate law that runs in `tau` itself (LT-SP1), and turns at
  parents only (LT-SP2).
  Addendum (§13), a turn as a moving mirror: **Proposition LT5**: a turn moves
  the momentum by `2(P' - P_in)`, `hbar k` for a single mode, is elastic in
  the parent's frame and changes the kinetic energy by `v' . Delta P` in the
  laboratory, kink or fold; **Proposition LT6**: in the mean the turns deliver
  the classical force and its power `-v' . grad V`, the potential energy the
  parent loses in flight (with the compensated kernel, neither); **Proposition
  LT7**: with a pair potential every turn and every line conserves `P1 + P2`
  exactly, and the energy `Delta P1 . (v1' - v2')` is stored in `V` in the
  mean. Proved in Lean; measured in David Cyganski's cosine basin, `+0.320`
  from events against `-0.315` in flight. Open: an energy ledger per turn
  (LT-SP3).
- **27.** **[`flux_lines_and_identity.md`](flux_lines_and_identity.md)** \
  First note of a branch that goes back to David Cyganski's slides on the
  readings of a Wigner particle interaction and follows the time-reversed one,
  keeping its relation to the other readings (§4.1). The Wigner equation
  written without coordinates, and what that says about the identity of
  worlds. On extended phase space `E = R x T*Q`, with the Poincaré–Cartan form
  `theta = p dq - H dt`, **Proposition FL1**: Liouville's equation is the
  closure of `W (-d theta)^n / n!`, Cartan's vortex lines weighted by the
  density, and P1's clock is `theta` integrated along a world (**Corollary
  FL2**), so the chord action of CA1 is a difference of two Poincaré–Cartan
  integrals. **Definition FL3** and **Proposition FL4**: the Wigner equation
  is the closure of the flux form `Omega_W = i_X vol_E`, with `X = W d_t + J`
  and `J` the Wigner current; its kernel is the line field of `X`, exact,
  linear in `W` and regular where `W = 0`. **Proposition FL5**: the momentum
  current is the Wigner transform of the *chord-mean force*, the force
  averaged along the chord; it equals the Moyal series term by term, it is the
  only current in one dimension whose position part is classical (postulate
  (S)) and which vanishes at large momentum, and in any dimension it is the
  mean current of WPMW's events drawn as straight momentum segments through
  the parent. **Proposition FL6**: on that current `theta(X) = W L`, so the
  phase clock winds at `L/hbar` per unit time along every line. **Proposition
  FL7**: a line reverses its direction in time exactly where it crosses the
  nodal set `W = 0`, moving there purely in momentum; a birth (a minimum of
  `t` along the line) is where the quantum current points from `W < 0` to `W >
  0`, and the two halves separate as the square root of the time since the
  birth. With `deg V <= 2` there are no folds at all (G2, V1). **Proposition
  FL8**: the negative mass `M` of `W` changes at the birth flux minus the
  annihilation flux across the nodal set, and the lines are always minimal, so
  the line picture is the equality case of V2 at every instant. **Definition
  FL9** calls an identity rule a decomposition of a signed current into
  oriented curves with a `W`-null completion, and sets three side by side:
  line identity (one world per line, sign the direction of time along it),
  time-monotone segments, and persistent identity (WC6). **Proposition FL10**:
  persistent identity is the statement that every fold of the signed current
  is the visible half of an aligned pair; WPMW's current has the folds at its
  parents, opened by `+-xi_q`, and they cancel in the mean everywhere except
  on the nodes. Schrödinger runs: in the Pöschl–Teller well of step 24 the line rule
  makes births of 2.49 and annihilations of 1.89 by `t = 12`, against a growth
  of `M` of 0.57, and WPMW's gross event count is 5.5, 24 and 69 times the
  births at reach `pi`, `2pi`, `4pi` by `t = 24`; on the Eckart summit of step
  16 the births are 0.40 against a growth of 0.23, and the event count 7, 22
  and 51 times as large. All 30 turns of the lines traced fall on the nodal
  set with the sign FL7 predicts. Addendum (§11, open item FL-SP1): in more
  than one dimension the continuity equation fixes only the radial part of the
  current's multiplier in chord variables. **Proposition FL11**: rotation
  covariance and smoothness do not single out the chord mean, and the smallest
  current, the one with no curl in momentum, is not smooth at zero chord, so
  it would move even the classical flow. **Theorem FL12**, proved in Lean for
  a twice differentiable potential in any finite dimension: the chord mean is
  the only differentiable multiplier with a symmetric derivative (a gradient
  in the chord) that satisfies continuity; with it, FL5(a), (c) and the
  chord-variable form of (d) are proved in Lean for any dimension. Rule (L) is
  therefore canonical for any number of particles once the current is asked to
  be a gradient in the chord. Checked independently in Sage (58 checks in two
  and three dimensions).
  Second addendum (§12, FL-SP3 for one degree of freedom): **Proposition
  FL13**: `Omega_W = d alpha_W` with `alpha_W = G dt - F dx`, `F` and `G` the
  cumulative integrals of `W` and `(p/m) W` in momentum; **Proposition FL14**:
  the lines are the vortex lines of `alpha_W`, as classical motions are those
  of `theta`, and the extremals of `int alpha_W`, an action with no clock, so
  its extremals fold; it is built from the state, so it is not an action for
  `W`, and CA-SP2 stays open.

- **26.** **[`population_control.md`](population_control.md)** \
  Population control for the world ensemble of step 25 without the contact
  sink's decoherence (open item WC-SP9). The contact sink keeps only each
  cell's net count, the zeroth moment of the signed worlds in it.
  **Proposition PC2**: a sink that keeps the moments up to order `K` changes a
  smooth observable by at most the cell to the power `K + 1`, so the contact
  sink's error is first order in the cell, as WC10 measured. **Definition
  PC3**, K1 resampling: in each cell keep the majority sign's net worlds and
  add ± pairs that carry the first moment of the removed worlds. **Lemma PC4**
  places each pair at the *dipole centre*, the unique point at which it also
  matches the removed worlds' second moment along the dipole, so a lone pair
  is returned unchanged and a dipole moves with the flow instead of being
  pinned to its cell. **Lemma PC1**: the overlap of two independently seeded
  ensembles estimates the purity of the mean ensemble with no variance term;
  it agrees with the self estimator of step 25 to 0.012. **Proposition PC5**,
  absorption with a tolerance `delta` (a daughter realised by removing a world
  of the other sign within `delta` of it), measured with three particles: the
  absorbed share stays at 0.31 to 0.44, below the one half Theorem N3
  requires, so absorption alone does not hold the population, and its bias is
  at least that of a contact sink of cell `2 delta`. Matching the
  event's dipole does not help, because the error left is the event's dipole
  moved by up to `delta`, on the scale of the fringes the events write. The
  ledger's absorptive branch is exact only where a mesh puts partners on the
  targets. **Proposition PC6**, measured on [problem G](world_clocks.md#test-problems-the-moshinsky-harmonic-model-q-and-the-smoothed-contact-interaction-g) of step 25 at reach `2
  pi` against the 4D mesh: K1 at cell 0.7, with the grid shifted every ten
  steps, leaves a global-purity deficit of -0.020 at `t = 3` and `nu = 1e6`,
  against -0.143 for the contact sink at cell 0.35, at 1.37 against 1.22
  worlds per `nu`; the one-body purity is held to -0.012 against -0.082. The
  deficit is -0.022 at `nu = 1e5`, so it is the rule's limit at that cell, and
  it shrinks with the cell to -0.014 at cell 0.5. With too few worlds per cell
  K1 makes the ensemble too pure (PC-SP1). **Proposition PC7**, recorded for
  completeness: retaining part of each cell's opposite-sign pairs for
  absorption, and absorbing within the K1 cell with the first-moment error
  credited to K1, raises the absorbed share past one half but never improves
  on K1s10 (-0.054 to -0.064 against -0.022); without the credit it is a
  contact sink.
- **25.** **[`world_clocks.md`](world_clocks.md)** \
  Is the reader — its lever, chords and bank of integrators — a property of a
  particle, or a relation between worlds that a particle inherits? With two
  particles and a pair potential the question has an answer. **Definition
  WC0** fixes the words, for `N` particles in three dimensions: a *world* is a
  signed point of the whole configuration's phase space `R^6N` with one clock;
  a *world-particle* is one particle as it appears in one world, with no sign,
  clock or bank of its own; a *particle* is the identity that recurs in every
  world, whose only state is the marginal of the signed ensemble; a *positon*
  or *negaton* is a world of sign +1 or -1, and an *unpaired world* is one
  that is not half of an aligned pair. **Proposition WC6** gives a world's
  history under (S′) with persistent identity: worlds and their signs are
  conserved, every world-particle moves on Newtonian arcs while its world is
  unpaired and on inertial arcs while it is dark, momenta kink only at events
  and only along a bond, the parent of an event never kinks, and all worlds
  share one time. Two things are called a clock: the phase clock of P1, which
  winds at the Lagrangian rate and is a gauge except in misalignments across
  chords, and Q11's counting clock, an integrate-and-fire counter; they are
  linked through chords, so the counter is the accumulator of a reading,
  located where a chord's midpoint is. **Proposition WC1**: the phase clock
  belongs to the world — world-particle clocks count an interaction twice or
  each carry a share of it, and clocks split along the Lagrangian's sectors
  (centre of mass, relative motion), not along particles. Unlike Poirier's
  labelled trajectories or Hall, Deckert and Wiseman's sorted worlds, WPMW
  asks of the set of worlds only midpoints and difference vectors, plus a
  phase per world; the VLBI analogy (stations with their own clocks,
  information only on baselines, a correlator per pair, closure phases) is set
  out term by term. **Theorem WC2**: reading the joint chord (W) and reading
  each world-particle's own chord with its clock carrying the whole
  interaction (B1) agree only at linear order; exactly and to all orders, B1's
  relative motion is the QLE at `hbar/2`, and B1 adds a coupling `3 d_P^2
  d_pr` between centre of mass and relative motion that QM lacks; splitting
  the interaction between the clocks (B2) halves both and reads half the
  force. **Corollary WC3**, measured on a `(P, r, p_r)` mesh from a product
  state QM keeps stationary and separable: W stays separable to `7e-15` while
  B1's defect is 0.2 by `t = 0.5`; B1 follows the exact `hbar/2` von Neumann
  reference within the mesh's error and sits 0.17 to 0.18 from QM at every
  reach; in the Eckart pair collision B1 transmits 0.517 against W's 0.549 at
  reach `8 pi`, exact 0.5120 and 0.5441. **Proposition WC4**: for pair
  potentials a world carries one bank per bond, `N(N - 1)/2` for `N` particles
  like the baselines of an array, and none per world-particle; Q11's bank per
  unpaired world is the one-particle case. **Proposition WC5**, ensemble runs
  with integrate-and-fire banks on Kaggle: the world bank never moves a
  daughter off its parent's centre-of-mass momentum, the world-particle banks
  always do; each realises its own generator up to the contact sink's bias
  (B1's covariance of `P^2` with `v` is -0.472 ± 0.003 against -0.501 on the
  mesh at `t = 0.25`, W's 0.002 ± 0.001 against 0); at `nu = 1e5` the
  world-particle banks carry 2.8 times the worlds and 36 times the unsigned
  `<P^2>` by `t = 1`, heating the ensemble's centre of mass while the signed
  marginal stays exact. A reader is a world, reading the chords of its own
  configuration along the directions in which its potential has terms.
  **Addendum (October 2026).** **Definition WC7** states the ontology as
  worlds alone — each carrying its point, sign, clock and banks, with
  world-particles, centre of mass and relative coordinates derived from the
  point — and a list of relations between worlds that carries all the quantum
  dynamics: chords, readings, emission, absorption, pair collisions, dark
  catalysis and admissibility. **Proposition WC8**: the generator reads only
  world-clock misalignments across chords, so a world-particle phase is either
  redundant (separable potentials) or wrong (shared terms, where WC1(d) shows
  no shares give both the action and the forces). **Corollary WC8.1**: a chord
  that moves only some particles reads only the terms of the potential that
  act on them, so locality comes from the geometry of chords, not from phases
  attached to particles. Identical particles and spin are left as relations
  between worlds still to be specified (WC-SP7, WC-SP8).
  **Second addendum (October 2026): three and four particles.** Particles in
  a harmonic trap are quenched by a pair interaction. **Proposition WC9**: the
  compensated residual is a sum over bonds of one two-variable function, so
  every bond's bank reads one kernel table, and a quadratic interaction (the
  Moshinsky model) entangles with no events at all; worlds reproduce its
  exact purity to `3e-3` for three and four particles. For a Gaussian pair
  interaction, the bond-sum generator on a 4D Jacobi mesh converges to the
  exact three-particle Schrödinger dynamics as `1/y_max^2` (purity error at
  `t = 3`: -0.117, -0.039, -0.009 at reach `2 pi`, `4 pi`, `8 pi`). The world
  ensemble follows it early and falls below it late. **Proposition WC10**: the
  contact sink keeps each cell's net weight but not the shape of `W` inside
  it, so it removes interference finer than a cell and decoheres the
  ensemble. The global purity at a fixed resolution falls below the mesh's,
  and the one-body purity falls toward classical streaming. The deficit does
  not depend on the time step or on how often the sink acts, does not vanish
  as `nu` grows at a fixed cell, and in six relative dimensions (four
  particles) leaves only 15 per cent of the quantum correction at `t = 1`.
  The note compares the results with the exact Moshinsky solution, the grid
  TDSE and MCTDH(B), and with the signed-particle Wigner methods of Sellier
  and Dimov and of Shao and Xiong, whose histogram annihilation has the same
  limit. It closes with what an `N`-particle algorithm specification needs;
  population control is the part still open (WC-SP9 to WC-SP12).
- **24.** **[`sea_depletion.md`](sea_depletion.md)** \
  Empty space is not empty here: a cell that holds no `W` still holds aligned
  pairs at density `B`. Could the sea's depletion or excess ever be seen? By
  Proposition Q1 the observable never reads the sea, so only a rule that reads
  it could show either; a rule that reads its level, Theorem S5's throttle, is
  already excluded, so excess is unobservable. **Proposition V1**: admissible
  negativity is free. For a potential of degree two or less the compensated
  kernel vanishes identically (Theorem G2), so a cat state held in a harmonic
  trap makes no event and touches no pair; the sea pays only for the negativity
  the dynamics makes, where `V''' != 0`, and in an anharmonic well a cat makes
  events 1.4 times as fast as one packet because its fringes are parents too.
  **Proposition V2**: from a minimal preparation the sea's debt is at least the
  growth of the negative mass of `W`, with equality exactly when the ensemble
  stays minimal; unpaired-world inflation is sea debt, so a finite sea would make garbage
  collection a requirement. **Proposition V3**: under a floor — no pair, no
  ionisation, Proposition S0 read literally — `E` is unchanged bit for bit while
  the sea is at least as deep as the depth `lambda*` the unfloored run needs,
  and departs below it through a spurious force, an energy drift and a change of
  negativity, never through the norm. On the Eckart summit `lambda*` is 1.10
  under (S) and 0.65 under (S′); in an anharmonic well it climbs without
  levelling off, to 2.2 and 2.9 by `t = 96`, and it grows with the reach as
  Theorem G5's census does, which answers Q-SP2. **Proposition V4**: the sea is
  granular, and the event aperture of Q9(c) holds one pair on average at the
  physical density, so an integer sea of `beta` pairs per aperture blocks close
  to `e^-beta` of emissions and moves `E` by `C e^-beta`, `C` from 1.4 to 6.8 —
  by 37 to 88 per cent at `beta = 1`. The physical density cannot be a strict
  supply; a sea that is one must be seven to nine pairs per aperture deep to
  hide below a part in a thousand, and only an experiment could bound that
  depth, from below. **Proposition V6**: integer worlds at the physical density,
  over many seeds, block emissions as about `0.9 e^-0.55beta`, not `e^-beta`,
  because unpaired-world inflation drains the apertures a parent keeps returning to; the
  observable still follows V4's mean field, but blocking fewer than one emission
  in a thousand takes about twelve pairs per aperture. **Proposition V5**:
  entanglement made by a pair potential costs the sea exactly the negativity of
  the relative motion. **Proposition V7**: when the centre of mass and the
  relative motion couple, V2 and V3 hold unchanged in four dimensions, and two
  particles in an anharmonic well need a deeper sea than one under every
  realisation; the physical density is short in all three. **Propositions V8 to
  V10** (second addendum) amend (S′): an aligned pair changes momentum only in
  collisions with other pairs, Cyganski's Focus and Defocus at mass-action rates
  with detailed balance. Collisions are `W`-null (V8). A reversible sea
  dynamics, such as a Volterra lattice on the pairs, conserves a depletion
  functional and cannot repair depletion (V9); collisions obey an H-theorem and
  relax the sea (V10), and in every case run at the default reach the depth the
  floor needs stops growing below the physical density — 0.25 against 2.9 in the
  well at `t = 96` — whether they run at the kernel's rate or at a uniform rate
  between neighbouring rows. **Propositions V11 to V14** (third addendum) test
  the amendment. At the kernel's rate the depth stays below one half on the
  Eckart summit from reach `pi` to `8pi`, where (S′) unamended needs up to 17; a
  uniform rate, which does not keep pace with the events, fails in the well at
  `4pi` (V11). Of the clock rules tried at a collision, only whole pairs
  re-locked to their new row keep the sea dark and the readings live (V12). In
  an integer sea collisions steepen blocking to about `1.1 e^-0.74beta`, about
  9.5 pairs per aperture for one emission in a thousand (V13). Two coupled
  particles need 0.20 to 0.54 of the physical density with collisions, against 1.86
  to 3.98 without (V14). Where to look is where negativity is made fastest —
  diffraction, Kerr revivals, tunnelling, collisions — but the model's
  regulators have no laboratory values, so no bound follows yet; a null result
  is expected, and says the sea's depth, like its motion and its phases, is not
  fixed by the observable. Step 16's ledger books transport ringing as sea
  traffic (S-SP7), over a quarter of the sea's debits on Theorem S8's run; the
  minimal ledger used here does not.

- **23.** **[`force_blind_sea.md`](force_blind_sea.md)** \
  Postulate (S) gives every world-particle the full classical force, the
  members of an aligned sea pair included, and nothing in the QLE asks for
  that: a pair is `W`-null, and the Moyal equation fixes `u+ - u-` and says
  nothing about `u+ + u-`. This note provisionally adopts **(S′)**: unpaired
  worlds obey the full force, aligned pairs move inertially — advecting at
  `p/m` with no drift in `p` — while their clocks still wind with `V`, so the
  sea is force-blind but potential-sensitive; a motionless pair would need a
  Hamiltonian clock, and a potential-blind one would leave the kernel nothing
  to be read from. **Proposition Q1** organises everything: in every ledger of
  the chain the sea enters an event only as its source or its sink and is
  never read, so the unpaired-world fields — and with them `E`, `N` and `f` — are
  independent of how it moves, verified bitwise; the exceptions are exactly
  where the sea is read, a throttled rate, a sea-weighted kernel, its phases
  and identity. **Proposition Q2** gives the kinematics: under (S′) a sea
  clock stays on its row's plane wave up to the eikonal phase and a same-row
  pair winds at exactly `U`, so Theorem L8's drift term vanishes; under (S)
  `d(hbar theta - p x) = -H dt - x dp`, a uniform force keeps the row lock,
  and the mismatch begins at `V''`, which is the row mixing step 22 measured.
  **Proposition Q3**: what changes is the sea itself — deficits stay in their
  rows, Theorem S8's early dip goes but the worst cell hovers near zero, and
  fast recombination repairs it where slow does not. **Proposition Q4**: with
  step 20's tags now conserved, tagged unpaired worlds cross the Eckart barrier inside
  dark pairs, through the summit — `T_tag` 0.89 against 0.34 at `E0 = V0/2`,
  with only 9 per cent of the tag above the barrier energy — while `T_E` is
  unchanged, so individual crossing is still not tunnelling. **Proposition
  Q5** says what the sea computes: the Fourier phase of channel `q` is the
  daughter row's P2 lever, `mu^(p) + xi_q d/hbar = mu^(p + xi_q)`, the jump
  rate is the rate of change of the row's interference sum read against the
  daughter, `K_q = d(Re z_q)/dt / (B dp dx)` at re-lock, and the sea's density
  is the one at which the channel basis is orthogonal on the reach — a
  Fraunhofer transform formed by superposition, at critical sampling.
  **Proposition Q6** says what dark catalysis is for: left alone, the
  force-blind sea relaxes exactly to each row's eikonal wave, and the reading
  needs the free one; dark catalysis is the reset clock that puts it back, the
  misalignment it leaves enters the reading as a quadrature term linear in the
  mean reset time, gauge invariance selects its relative resets over absolute
  ones, and near the Eckart barrier the kernel's own rate falls short (0.846
  against a control of 0.880) while six times it nearly suffices; step 22's
  plateau was the unpaired worlds read as partners, not incomplete resetting.
  **Propositions Q7 and Q8** turn to the sea's population. The `kappa` of the
  step 16 comparison is the contact sink, which is not in the model, and dark
  catalysis, with `dS = 0`, cannot touch the population at all; the model's
  own clocks are the event rate and the rate at which force-feeling unpaired worlds
  slip across force-blind rows, which are of the same order by construction
  (`Gamma ~ |V'|/dp`), so under (S′) the sea's deficits are shallow but never
  refilled. An immediate contact sink would be garbage collection — the
  signed-particle method's same-cell annihilation with a pair ledger added —
  keeping the ensemble minimal, making absorption redundant for the unpaired worlds,
  and fixing the sea's total at half the growth of `||W||_1`; a pair formed
  that way is generically gray, and whether it is force-blind on joining or
  only on alignment is left open. **Propositions Q9 to Q12** ask what decides
  when and where an event happens. An absorption is two unpaired worlds crossing
  at the parent on rows `p ± xi_q` and giving up exactly their relative
  kinetic energy, within tolerances `dp` and `y_max` whose product is `h/2`;
  but crossings only realise events, since a crossing-triggered rate is mass
  action and `E` would no longer close. The trigger is the parent's reading:
  channel `q` is phase-matched to the residual phase screen at wavenumber `2
  xi_q/hbar` — the prism removed, the cubic mask of an Airy beam left — and
  one integrator per channel per unpaired world, firing at integer crossings, realises
  the rate exactly in mean with sub-Poissonian counts, so a rate needs an
  integrator, not a die. Fed by the kernel it beats Poisson triggering. Fed by
  the sea's own live reading it converges open loop, `1 - corr` falling as
  `1/nu`, but fails closed loop: the busy sea reads low before any feedback,
  acting on the reading costs as much again, and at the physical density a
  reader has 0.08 chords. A deeper sea at fixed sampling is no remedy: it
  dilutes the traffic of other unpaired worlds but not a reader's own, and leaves the
  excess firing, so the sea's density stays at `B = 1/(pi hbar)`. Four demo
  defects are repaired: a species mask read at the destination row, the whole
  of step 22's drift of `Sum E` (L-SP8); the tag bookkeeping of step 20's Part
  E; the plane-wave lock on a periodic box; and the particle model's event
  rate, twice the kernel's, which re-measures Q6. Section 11 lists the
  corrections to steps 15, 16, 17, 20 and 22 that (S′) would require, and
  those the rate defect makes to step 22 and the algorithm specification.

- **22.** **[`sea_phase_reference.md`](sea_phase_reference.md)** \
  Whether the
  residual-kernel weights, which the compensated algorithm reads from the
  potential as a precomputed field, could instead emerge from the
  world-particles themselves, and what the sea would have to be for that to
  work. Theorem L1 writes each weight as a sum over contacts,
  `K_q(x) = -(B dp/hbar) int dy U_res(x,y) w(y) sin(2 xi_q y/hbar)`, in which
  the prefactor `B = 1/(pi hbar)` is the sea's own density and the strip the
  kernel sweeps holds exactly one aligned pair, `B dp 2 y_max = 1`; but by
  Proposition L2 sampling those contacts impulsively costs about `10^5` contacts
  per unit time to match the exact kernel, because each weight is a signed
  interference sum whose cancellations are the point, while replacing the pinned
  density `B` by the actual ledger sea costs almost nothing. Theorem L3 shows
  why per-world phases are the natural carrier: at their midpoint two unpaired worlds'
  extended phases wind apart at their energy difference, which for partners in
  one momentum row is the kernel's own `U(x,y)`. Theorem L4 is the obstacle it
  meets: with species signs, every aligned pair cancels exactly in any pair sum,
  so the sea can serve only as a set of unsigned clocks — a phase reference,
  invisible as amplitude. Definition L0 makes the required relation precise: the
  **sea lock**, each aligned pair's clock sampling its row's plane wave, which
  classical flow carries as a smooth phase field `theta = S/hbar` over phase
  space that folds only when projected onto position. A gas of random phases
  never locks under the event rules; a locked sea largely persists. Theorem L5
  introduces **dark catalysis**, an interaction between aligned pairs at the
  kernel's own rate in which both members of a pair fire together and their
  deposits cancel exactly, so it moves phase and nothing else; by Proposition L6
  it couples nearly the whole sea near the barrier, makes created pairs dark,
  and at reach scale maintains the lock against the damage events do — 0.470
  against 0.461 with no events at all and 0.395 with co-located coupling.
  **Theorem L7 is the negative result.** A freshly locked sea dephases at a rate
  that is a force-free pair sum linear in `V`, reproduced to correlation 0.999,
  but the force it subtracts is the partners' rather than the parent's: it is
  the trapezoid rule's error for `U = int V' dx'` over the chord where the
  compensated kernel is the midpoint rule's, so its third moment — the leading
  quantum correction — is about `-2` times the kernel's. **Theorem L8 removes
  the obstacle.** Comparing two clocks at a distance needs a lever momentum, and
  whoever supplies it is the reader: an inertial reader reads the full `U`, each
  partner's own lever reads the trapezoid residual, and a reader streaming with
  the parent under (S) reads `U_res` exactly at re-lock, to all orders in `y`.
  The compensated split is therefore the choice of the parent as reader, the sea
  at the vertex is a set of clocks at positions, the leg-force term is how fast
  the lever mismatch grows, not a postulate, and the reader's lever is P2
  applied to the reader, not a new rule. **Proposition L9** caps the drift of
  that reading by the row for the partners a vertex actually reads, so in the
  particle model the limit is the lock itself: more than half of the ceiling
  near 0.46 came from the continuous momenta within each row of the initial
  lock, and a sea that keeps its rows, re-locked at the kernel's own rate, reads
  0.82 against a control of 0.89 — but keeping its rows means its momenta ignore
  the force, which (S) does not allow. Sections 5, 8 and 9 carry the figures,
  and §5 an interactive page of the phase field.

- **21.** **[`fourd_compensated_ledger.md`](fourd_compensated_ledger.md)** \
  The
  compensated world form taken out of 1+1 dimensions for the first time: two
  particles on a line, the ledger run on exact integer counts with unpaired worlds
  carrying their own sub-cell positions, and the one cell size nothing fixes
  — the bin area `A` in the centre-of-mass directions — scanned. Proposition
  M1: for a pair potential the residual symbol depends on the ket–bra
  separation only through `y1 - y2`, so every event moves relative momentum
  and leaves `P` untouched, and Theorem M2 collapses step 10's leak law:
  under (S) every event is momentum-neutral in every direction and the
  field's share goes wholly through the force. Corollary M3 turns step 10's
  worst case into a free one — the harmonic sector carries no events, so
  Theorem D and the ring-seam obstruction do not arise — while Proposition M4
  records that the residual is not always cheaper than the uncompensated
  kernel on the same lattice (0.83 for a cosine, 2.8 for the attractive
  Poeschl–Teller well at the ledger runs' reach, as Theorem C4 of step 14
  predicts). **Proposition M5 is the note's centre**: the equilibrium unpaired-world
  count is proportional to the number of occupied joint cells, 2.4 to 4.6
  unpaired worlds per cell, so shrinking `A` from infinity to `h` and `h/4` multiplies
  it by 4.8 and 13.2, with fidelity error growing as its square root.
  Proposition M6: the cells filled are those escaped unpaired worlds reach, not the
  state's support, and doubling the window raises the count again.
  Proposition M7 restricts N4 and N5: under real streaming, partner
  availability is structural, 0.55 to 0.74 whether the mean occupancy of a
  requested cell is 1.3 or 10.3. Proposition M8 answers step 10's open item 1
  for this layer: at `A` infinite, partners drawn from the wrong
  centre-of-mass component move the conditional potential energy by 4 within
  a quarter time unit, so co-location in the centre of mass is not a gauge
  choice. Proposition M9 finds the same trade-off inside the 1D cell, which
  the mesh ledger cannot show. Corollary M10: the cost is a product over
  degrees of freedom — the exponential of step 10's Propositions B2 and B3,
  returned as unpaired-world inflation now that the sea is no longer a partner.

- **20.** **[`dark_sea_and_worldline_identity.md`](dark_sea_and_worldline_identity.md)**
  — Whether the phase machinery transplants from the phase-resonance formulation
  onto the compensated one, and what the sea's darkness is a statement about.
  Theorem Y1 answers the sharpest test first, negatively for the no-go: the
  compensated kernel is read from the potential directly, `K(lam V) = lam K(V)`
  to machine precision, so the phase-blind no-go (Theorem 2) does not reach it,
  and the phase it needs is not absent: the potential acts on the density matrix
  only by winding its phase, the ladder `mu = arg rho`, and the Wigner transform
  turns that winding into the real, signed kernel `K`, while `arg rho` itself
  survives as the sign structure of `W`. By Corollary Y1.1 a particle-level
  phase can therefore never be *necessary* for `E`, and any phase rule lives in
  the kernel of the observable map — where, by Theorem N2, the realisation
  choice already lives. Theorem Y2 asks what the sea's ineligibility for
  recombination is worth, since all four ways of settling the two legs move `E`
  identically: with the sea eligible there are realisations with `dN = dS = 0`
  whose effect on the counts is exactly the excluded hop, and which conserve
  momentum by shifting one aligned pair a row, while `P = S + N/2` stays
  conserved throughout — so ineligibility, not arithmetic, is what gives
  postulate (S) and Proposition K8 their content, and with it every event
  carries `|dS| = 1`. Theorems Y3 and Y4 supply the phase account darkness was
  missing: the two unpaired worlds a catalysed recombination consumes are a winding pair
  whose midpoint is the parent's own row, with `|Psi| = 2|sin(mu/2)|` and an
  envelope drifting at the parent's velocity, and a momentum kink of `+-xi`
  carries a phase ramp pinned at the point where it happens, so the created
  pair's misalignment freezes at `mu(x_k)` and is dark exactly when the kink
  sits at a node — a node-located kink and a phase reset at the parent's
  position being one freedom seen twice, not two rules. **Theorem Y5 is the
  cost.** If world-particles are conserved and none ever changes momentum at an
  event, per-row species counts are event-invariant and the residual channel can
  do nothing; so the two-clock reading forces piecewise worldlines, and the
  alternative is birth and death. Theorem Y6 prices that choice with tagged
  positons at the Eckart barrier: the individual momentum walk is driftless
  (`sum_q xi_q K_q = 0`) with diffusion `D_p = (1/2) sum_q xi_q^2 |K_q|`, an
  *unsigned* moment `E` never feels; `Gamma(0) = 0`, so no kink ever happens at
  the summit and an individual crosses by flank activation and classical
  passage, never through; and the measured crossing of tagged positons — 0.327
  against 0.213 for `E` and 0.069 classically at `E_0 = V_0/2` — tracks neither
  the classical nor the quantum transmission, falling *below* both above the
  barrier, and is insensitive to the sea's momentum profile. Tunnelling
  therefore survives as a demographic account of `E` and not as a statement
  about identity, which corrects `eckart_barrier_compensated.md` §8.3 and the
  ledger note's "the diffusion in the phase variables is identically zero".
  Section 8 records a defect found along the way: the population clamp in
  `demo_emission_and_absorption.py` costs 16 per cent of `E` in 250 steps and
  biases `f`.

- **19.** **[`soft_core_coulomb.md`](soft_core_coulomb.md)** \
  The potential open
  item K-LS5 nominated, put through the geometry the Eckart note put
  `V0 sech^2(r/a)` through. Theorem Z1: for `-Z/sqrt(r^2 + eps^2)` the third
  derivative is `(Z/eps^4) u (6u^2 - 9) (1+u^2)^(-7/2)` with `u = r/eps`, so it
  vanishes at `r = 0` and `r = +- eps sqrt(3/2)` and the soft core carries
  **four** emission lobes — the same count K7 found for sech², but with a quiet
  radius set by the softening length alone and carrying no `Z` at all. Pure
  Coulomb has `V''' = -6Z/r^4`, one sign on each half-line and no interior zero,
  so it carries two: the inner pair of lobes is manufactured by the softening
  and collapses onto the origin as `eps -> 0`, which makes the soft core a
  source of structure rather than a regularisation convenience. Theorem Z2:
  `Gamma(0) = 0` identically at every reach, so the nucleus is dark exactly as
  the sech² summit is, and the interior quiet ring survives the horizon,
  drifting outward by 0.4 per cent at `y_max = eps/4` and 6.1 per cent at
  `y_max = 0.99 eps`. **Theorem Z3 is what this potential can raise and sech²
  cannot**: by Corollary K1.2 the reach ceiling is `R(x) = sqrt(x^2 + eps^2)`,
  which *varies with position*, so either the momentum quantum
  `dp = pi hbar / 2 y_max` varies with `x` — and the phase-space crystal is not
  uniform — or a single uniform lattice must take the infimum `y_max < eps`, the
  tightest ceiling in the problem and located at the one point where nothing is
  emitted anyway. Theorem Z4 prices the uniform choice: the well is harmonic for
  `eps >> a0` with `sigma_r = eps^(3/4)/sqrt2`, so resolving the ground state to
  `k` rungs per `sigma_p` needs `eps >= k^4 pi^4 / 4` in units
  `a0 = hbar^2 / mu Z` — 24.35 `a0` for one rung, 389.6 for two, the cost
  quartic in resolution; measured crossings 34.6 and 432.9, the ratio to
  prediction falling from 1.42 to 1.11 as the anharmonic correction dies. An
  unsoftened atom therefore cannot live on a uniform reach-limited crystal at
  all. Theorem Z5 is the consolation and the reason this is the right vehicle
  for S-SP6: at threshold the horizon spans 2.8 `sigma_r` and
  `Gamma(sigma_r)/Gamma_max = 0.974`, so unlike the Eckart barrier — where
  K-LS2's ceiling and resolution conditions have no common ground — the window
  where the lattice works is *not* the window where the demographic channel is
  empty. Leaves the non-uniform lattice as Z-LS1 and the transmission
  calculation, which has no closed form and needs a split-operator reference, as
  Z-LS2.

- **18.** **[`stochastic_ledger.md`](stochastic_ledger.md)** \
  The ledger run as an
  exact Markov jump process on integer counts, rather than as a mean field on a
  mesh. Answers the standing request for a formal stochastic treatment of the
  unpaired-world and sea-pair populations, and corrects the law it was meant to
  confirm. Theorem N1 strengthens J1: `P = S + N/2` is conserved *pathwise*, in
  exact integers, on every trajectory and not merely in expectation — a
  deterministic invariant of the generator, not a martingale. Theorem N2 is why
  the ledger is invisible: both realisations of an event move `E` by `+1` at the
  upper daughter and `-1` at the lower, so the Bernoulli(`f`) choice between
  them lies entirely in the kernel of the observable map, and the only noise `W`
  ever sees is Poisson event-timing noise common to both branches. The framing
  consequence is worth stating plainly — this is not a stochastic mechanics in
  Nelson's sense: trajectories are exactly Newtonian by (S), the diffusion in
  the phase variables is identically zero, and the whole stochastic content is
  demographic. **Theorem N3 is the note's centre and a correction to S7.**
  Stationarity of the unpaired-world count gives `Gamma_tot (1 - 2f) = R_sink` with no
  closure and nothing about the potential, where `R_sink` is the total rate of
  every *other* unpaired-world-removing channel — so `f = 1/2` is the sinkless special
  case and not the law, and any `kappa > 0` forces `f < 1/2` by a computable
  amount, verified to between 0.01 and 0.9 per cent over a fortyfold range of
  `kappa`. That invalidates the argument S-SP3 used to rule out a floor — that a
  systematic leak cannot change sign — because S-SP7 identifies a sink *and* a
  source, and their difference changes sign freely. Theorems N4 and N5 close the
  availability question: `f` is the probability that both legs find a partner,
  which under an independent-occupancy closure is `(1 - e^-lam)^2`, so `f = 1/2`
  pins `lam* = -ln(1 - 2^-1/2) = 1.227947` unpaired worlds per species per cell,
  `f'(lam*) = sqrt2 - 1` exactly, `Var(Lambda)/M = 1/f' = 2.414214`, and a Fano
  factor `0.983028`, slightly sub-Poissonian — five numbers carrying no free
  constant, measured at 2.4487 against 2.4559 in the well-mixed limit and flat
  across `Q = 1` to `12`, as a closure with no channel index in it requires. In
  world-particles that is 2.456 unpaired worlds against exactly two sea pairs per Planck
  cell, the low end of K9's empirical window. Theorem N6 reassigns a role the
  project had given to recombination: with transport off, per-cell occupancy is
  a reflected critical random walk whose spread grows without bound, `kappa`
  damps it only partly and drags `f` to 0.32, and turning streaming on instead
  holds the spread flat and leaves `f` at 0.5005. Streaming, not recombination,
  is the local regulator — and by N3 no sink could have been, since every sink
  moves `f` off one half.

- **17.** **[`compensated_ontology.md`](compensated_ontology.md)** \
  The ladder's
  picture stated as a proposed ontology, and bounded. Four postulates: (E)
  the world is a signed counting measure on phase space; (A) only ensembles
  whose expectation is a Wigner function of some `rho >= 0` occur; (S) every
  world-particle streams on a Newtonian arc under the *full* classical
  force; (D) pairs are ionised from and recombined into the sea at rate
  `Gamma = sum_q |K_res|`, absorptive fraction `f = 1/2`. Theorem G1 is only
  an assembly of C1–C3, K4, K8 and S7, and the note is really about what
  G1 leaves out. **Theorem G2**: for quadratic `V` the demographic channel
  is *empty*, measured at 1.2e-15 at every reach — while the published
  field-less signed-particle formulation has a rate of O(100) for the same
  system, which is the sharpest available argument that the compensated
  split is ontology and not numerics. So creation and annihilation cannot be
  the whole of the quantum, and **Theorem G3** locates the rest: the
  residual generator and the admissibility constraint are independent
  functions of `hbar`, and a quartic sweep closes the first continuously
  while the second does not move. Proposition G3.1 exhibits four Gaussians
  the dynamics cannot tell apart, differing by a factor eight in phase-space
  area; the inequality that separates them is exactly the Wigner bound
  `|W| <= 2/h`. **Theorem G4** was not anticipated and is the note's own
  contribution: admissibility is preserved by (S)+(D) and *not* by (S)
  alone, the least eigenvalue of the reconstructed `rho` going from the 1e-8
  grid floor to -0.10 under classical carrier transport — so the residual
  channel is doing kinematic work, and the sea is not optional. **Theorem
  G5** records the outstanding defect: `Gamma` grows roughly linearly with
  the coherence reach while the generator converges to 1e-14, so how many
  worlds exist is a property of the regulator. Corrects the framing that
  prompted it — the compensated split eliminates quantum *force*, not
  quantum *kinematics* — and leaves the split gauge-invariance theorem
  (G-SP1) as the load-bearing open item. §8 delimits the scope: `N` particles
  verbatim, spin not at all, measurement untouched, and states narrowly what
  survives a survey of the signed-particle, Bell-type-QFT, Dirac-sea and
  negative-probability literatures now recorded in
  [`../../references/bibliography.md`](../../references/bibliography.md).

- **16.** **[`sea_population_equilibrium.md`](sea_population_equilibrium.md)** \
  What
  the signed residual channel costs the *ledger*, as opposed to the
  observable. Prices open item CLA3 of the compensated specification. The
  Moyal equation fixes `u+ - u-` and says nothing about `u+ + u-`, so the
  population is extra structure; S1 shows any `E`-preserving sink is
  bilinear, which is exactly the class Proposition U1 left open. Momentum
  conservation forces the consumed sea pair to sit on the parent's own row
  (S0), making "ionisation" a derivation rather than a metaphor. The spec's
  rate `R = sum_q |K_res|` silently selects the **emissive** realisation of
  every event, and that choice is ruinous: the sea is relocated, not
  consumed, with the worst-cell deficit growing without bound (S4), and
  throttling by a finite sea moves `W` by 40 per cent in the core while
  leaving norm and `<p>` exact (S5). The **absorptive** realisation —
  a deposition of `-1` realised by removing a positon rather than adding a
  negaton — is identical in the observable and opposite in the ledger, so
  debit and credit both land on row `p`. It is per event and not per leg
  (S6, unpaired-world momentum), hence supply limited. Theorem S7 is the note's
  centre: with absorptive fraction `f`, `dN = 2(1-2f) n_ev` and
  `dS = (2f-1) n_ev`, so `f = 1/2` closes both ledgers at once. Measured
  `f = 0.434`, and absorption already restores QLE fidelity by four orders
  at fixed `dt` — the emissive gap being the sign problem showing up as
  integration error rather than variance. S9 then shows `f` is an
  *attractor*: `f > 1/2` drains unpaired worlds and so removes partners, `f < 1/2`
  does the reverse, and a twentyfold padding of the initial ensemble and the
  minimal one converge on the same value from opposite sides. Closure
  therefore needs no tuning — and, for the same reason, says nothing about
  the one dimensionless constant the recombination rate still carries.

- **15.** **[`eckart_barrier_compensated.md`](eckart_barrier_compensated.md)** \
  The
  first open-line test problem that actually exercises the hop channel
  against a closed form. Theorem E7 rules out polynomials (no jump measure
  without a reach) and Theorem I4 rules out the harmonic and inverted
  harmonic alike (no jump channel at all), which between them had left the
  project without one. The Eckart pair barrier `V₀ sech²(r/a)` is bounded,
  asymptotically free on both sides, has a non-vanishing third derivative,
  and has an exact transmission coefficient. Theorem K1 generalises C6: the
  reach ceiling is the distance to the nearest *complex* singularity of
  `V`, so Coulomb's real-axis pole is the special case, sech² has the
  uniform ceiling `y_max < πa/2`, and for a soft core the softening length
  **is** the ceiling — with the corollary that `Δp > ℏ/a`, so fewer than
  `β` rungs span the barrier's own momentum scale and a reach-limited
  lattice cannot resolve the packet at all. Theorem K2 gives the exact
  far-field law, the hyperbolic continuation of Lemma C0, and corrects §5.1
  of the splitting note: for an exponential tail the reach *rescales* the
  interaction profile rather than translating it. Theorem K3: weighted by
  the potential's own spectrum the budget ratio saturates at 1 from below,
  so on the open line compensation never loses — the opposite of the ring,
  where §6.3 pins it at 1. Theorems K4–K6 are the point. The classical
  outcome functional is exactly invariant under streaming plus
  deterministic acceleration, so the entire quantum correction to the
  transmission is delivered by the residual channel (0.044475 measured
  against a closed-form 0.044134); that correction arrives as a small
  imbalance between two large opposed flows of positon–negaton pairs across
  the classical separatrix, net/gross = 0.19; and the cancellation tightens
  as `1/β`, because a packet centred on the barrier kills the slope term
  and leaves only the Jacobian `dp/dE` across the tunnelling window — so
  resolving `T` to fixed relative accuracy costs `β²` particles, and the
  semiclassical limit is the expensive one. Extended after the fact with §8.4, which
  prices the classical-trajectory ontology on this barrier: Proposition K8
  shows momentum conservation forces the emitted pair to be an *ionised*
  neutral pair co-located with the parent, and that `Gamma` is a horizon
  parameter rather than a property of the potential. Theorem K9 gives the
  supply condition `min(u+, u-) >= (dt/2)(|K| * N)` for the ledger to close
  with every trajectory Newtonian; it fails only where the minority species
  is exactly zero, which for a positive initial `W` is everywhere at `t=0`,
  so the ensemble must bootstrap. A standing dressed population `rho` of 3
  to 10 at reach `4 pi a` is the usable window, and in world-particles that
  is three to ten unpaired worlds against a sea of exactly two pairs per
  Planck cell.

- **14.** **[`compensated_liouville_splitting.md`](compensated_liouville_splitting.md)** \
  The classical force as
  deterministic acceleration. In the variable `s` conjugate to momentum the
  whole potential term is multiplication by
  `M(x,s) = (i/ℏ)[V(x+y) − V(x−y)]` with `y = ℏs/2` the half ket–bra
  separation — so a world consults V only within its own reach, and no
  Fourier decomposition of V is needed anywhere. Subtracting the part linear
  in `y` splits off the classical Liouville force with the *full* `V′`; both
  factors are diagonal in the same variables, so the factorisation carries
  no Trotter error within the potential substep (C1; §2.1 spells out in
  which representation, why the symbol's independence of `p` is what
  makes the two factors commute, and why the free/potential Strang error
  is untouched; §2.2 says what the operator actually does to worlds —
  a convolution in momentum whose kernel is real and odd, hence signed,
  hence never a one-body Markov jump generator), and the residual is
  exactly the odd part of the
  cubic Taylor remainder of V (C2). Theorem C3 is the point: restricted to a
  bounded coherence reach the residual kernel has zero zeroth *and* first
  moments, so it is a bounded signed jump measure that conserves worlds and
  carries no net momentum — a focus-and-hop that delivers no force, leaving
  the entire classical force in the deterministic step. This is the
  phase-space analogue of the Bohm–Nelson classical/quantum split, with the
  difference that the quantum part is an interaction rather than a force,
  and the price of that difference is a condition on the reach (C4): the
  split gains for `k·y_max ≪ π` and loses beyond `π/2`, and reach and
  momentum quantum are the same parameter, `Δp = πℏ/(2y_max)`. Theorem C5:
  the reach `y_max = L_c/2` of Definition (R) is the one parameter
  everything depends on, and
  a ring pins every world at `u = qπ` for every mode — the two ket–bra arms
  meet at the antipode, so the symbol vanishes and the residual exactly
  cancels the classical term — which is why the reorganisation looks empty
  when tested on a ring, and why a ring is not a valid testbed for the reach
  condition. Theorem C7 is the open-line payoff: if `V‴` vanishes on
  `[x−y_max, x+y_max]` then a world at `x` takes no events at all, and for a
  barrier the interaction region is the barrier profile translated outward
  by exactly the reach — the finite-reach refinement of Theorem O1, and the
  sense in which the coherence horizon restores locality in position. Closes
  with Coulomb, whose Moyal series is geometric and converges iff the reach
  misses the nucleus.

  *Promoted to a specification.*
  [`../algorithm/compensated_liouville_algorithm.md`](../algorithm/compensated_liouville_algorithm.md)
  turns this note into an implementable open-line algorithm and records what
  the continuum argument leaves out: the reach fixes the momentum grid
  outright, the compensation must be taken against the kernel's own first
  moment rather than `V′(x)`, the Nyquist rung must be zeroed, and — an
  erratum for §4 here — the total-variation figures tabulated in this note
  are functions of the rung count rather than absolute numbers, because
  under a *hard* coherence horizon the event rate diverges logarithmically
  and the momentum churn linearly. Read that specification's §4.4 before
  quoting any event budget from §4 below.

- **13.** **[`species_sectors_and_annihilation.md`](species_sectors_and_annihilation.md)**
  — What world-particle *species* is, what sectors the excess population
  divides into, and what it takes to add an annihilation process. Two
  ensembles are separated first and must not be conflated: E1 draws carriers
  from the quasi-density `W(x, p)` with species the sign of `W` and structure
  group `Z2`, while E2 draws from the density matrix with positon and negaton
  naming the ket and bra legs and structure group `U(1)`. Theorem D0 shows
  the Weyl transform relates the represented objects but *not* the ensembles
  — the species censuses are anti-correlated, so no carrier-level map exists
  and "positon" in the two layers is a homonym. Theorem D1: species and phase
  are one degree of freedom in conjugate bases, the decisive case being the
  cat at rest whose pair phase is identically zero everywhere and whose
  negativity is 0.29. Theorem D2.1: an operator is dark under every
  Hamiltonian iff it is `c·1`, so the neutral sea (`c = 0`, invisible in the
  observable but live in the dynamics) and the crystal shift (`c = 2`,
  visible and provably inert) differ only in `c` — and since `2·1` commutes
  with everything it cannot be the pumped medium the sea-dressed layer needs.
  Theorem D3 extends I2/I5 to arbitrarily many modes. Theorems D8–D10 split
  the excess into an unpaired sector carrying the Born density (the diagonal
  of `rho`, never negative in any position column) and a column-balanced
  sector carrying all the coherence (the off-diagonal), and show the jump
  substep conserves every column sum while streaming conserves every row sum
  — `2(M + N)` free invariants. Theorem D15: the four actions *split and
  combine* bound sea pairs rather than creating them, so positon and negaton
  number are each exactly conserved. Theorem D16 gives the sizing floor in
  units of the Wigner capacity, and Theorem D17 an adaptive per-cell
  allocation that reproduces the accuracy at 0.7 to 1.8 per cent of the
  world-particle count. Section 10 specifies the annihilation substep for the
  algorithm notes, including the orphans-only requirement whose violation
  drives the sea negative while leaving the observable exactly right.

  *This note replaces an earlier step 13, `species_phase_duality.md`; its
  §0.3 records what changed.*

- **12.** **[`interworld_coupling.md`](interworld_coupling.md)** \
  Why four rules, and why not more. Reads
  the potential as a coupling between the two legs of a position pair,
  `U = V(x₁) − V(x₂)`, in midpoint and *full* separation coordinates
  `X = (x₁+x₂)/2`, `Y = x₁−x₂`. Proposition I1: the coupling vanishes at
  coincidence, is antisymmetric under leg exchange, and vanishes
  identically for a free particle — the last being the sharpest available
  test of any proposed interworld force law, and the point of difference
  from many-interacting-worlds models, whose interworld potential is what
  makes a free packet spread. Proposition I2: for one cosine mode the
  coupling factorises into a midpoint amplitude (the classical force) and a
  separation grating of *twice* the potential's period, because each leg
  moves only `Y/2` — which derives the half-quantum offset that the
  sea-dressed note postulates. Theorem I3: the available momentum channels
  are exactly the Fourier spectrum of the coupling in `Y`, so they are
  discrete iff the coupling is periodic; hence `M` modes give `2M` shifts
  and `4M` rules, and a one-mode potential has exactly four. Theorem I4:
  the Moyal series *is* the odd-power expansion in `Y`, so a coupling
  linear in the separation is exactly classical — which is why the harmonic
  and inverted harmonic alike have no jump channel, and why the inverted
  pair barrier cannot test the four rules. Theorem I5: the coupling exerts
  no force and does no work; it is the winding rate of the misalignment,
  `dμ/dt = −U/ℏ`. Contradicts the hypothesis that prompted it — the four
  rules need no non-linear interworld force, the apparent four-wave mixing
  being the bilinearity of `ρ` rather than a `χ⁽³⁾` medium — and states
  plainly which of its claims are theorems, which are Fourier-dual
  restatements, and which is the interpretive postulate that reading `Y` as
  a physical separation requires.

- **11b.** **[`reach_energy_coupling.md`](reach_energy_coupling.md)** \
  What the
  reach actually controls, prompted by the question of whether the
  coherence horizon of `open_position_space.md` §3 is necessary at all.
  Settles open items 1 and 4 of that note and corrects three of its
  statements. Theorem E1: the reach is a *period*, not an aperture — a
  momentum lattice exists iff the difference field `D_x(y) = V(x+y) − V(x−y)`
  is periodic in the half separation `y`, with `Δp = πℏ/period`, and the ring,
  the periodicity of `V` and the postulated horizon are one mechanism with
  three sources for that period; a window of finite support does not by itself
  deliver a lattice. Proposition E1.1: a sharp window
  is exact on the lattice when `2y_max` is a whole number of periods of
  the potential and fails otherwise, so commensuration, not sharpness, is
  what matters, and Theorem E2 makes the fold of a decaying potential's
  tail back into one period exact. Theorem E3: signed world number and
  energy are reach-independent for *every* even window, both being moment
  conditions that follow from oddness — which closes open item 4, and
  contradicts an earlier draft of the note that expected the reach to
  couple to the energy balance once `V` has more than one harmonic.
  Theorem E4 extends the four-action energy ledger to any number of modes:
  for the symmetric member the focus channel does no net work and the hop
  channel delivers the whole classical power. The coupling that does exist
  lives one order higher. Theorem E5 finds a `1/y_max²` contamination of
  the third moment when a horizon profile is applied to the *full* kernel,
  and Theorem E6 shows it vanishes exactly when the profile is applied to
  the compensated residual instead. Theorem E7: for a polynomial `V` the
  Moyal series terminates, so there is no jump measure on the open line
  until a reach is imposed. Theorem E8: under the compensated split the
  residual event budget grows without bound with the reach for every `V`
  with `V′(x) ≠ 0` — linearly for bounded `V`, cubically for the quartic
  double well.

- **11.** **[`open_position_space.md`](open_position_space.md)** \
  What happens when position space is not
  closed. Separates the two jobs the periodic box has been doing: fixing
  the momentum quantum, and keeping worlds in view. Only the first is real,
  and it has three independent sources — ring circumference, coherence
  horizon, and periodicity of `V` — of which the last works on all of ℝ.
  Definitions (H) and (R) in §3 fix the coherence horizon `L_c` and the
  **reach** `y_max = L_c/2`, the greatest half ket–bra separation a world
  instantiates and hence the greatest distance at which it consults the
  potential; the reach is the central parameter of step 14.
  Theorem O1: the Wigner kernel's modulus is independent of position for
  *every* potential, so a world far from a localised scatterer is struck at
  full rate and its free behaviour is a cancellation whose fringe frequency
  grows as 2x/ℏ; the escape problem is therefore not a boundary problem and
  no absorber can fix it. Theorem O5: for an `a`-periodic potential every
  world's `p mod (πℏ/a)` is exactly conserved with no box at all, so an
  L = na ring is not an approximation to open space but exactly `n` of its
  sectors — the modular companion to Theorem A3. Corrects the algorithm
  specifications on both points, retracts open item 4 of the inverted-pair
  supplement, and records that the sea-dressed layer does *not* generalise
  naively, its constant background having infinite total on non-compact
  phase space.

- **10.** **[`fourd_microdynamics.md`](fourd_microdynamics.md)** \
  The ladder pushed into four-dimensional
  phase space: two particles on a line, and one particle in the plane.
  Everything above generalises under one substitution — the shift operator
  becomes shift-by-`q` for a *vector* wavevector — so the exactness family,
  the participant-locality selection of the symmetric member, and endpoint
  locality all survive unchanged (Theorem A1). What does not survive is the
  4-D supplement's framing: Theorem A3 shows a momentum direction is
  conserved iff it is orthogonal to every active mode wavevector, so the
  2p/1D-versus-1p/2D distinction dissolves — the two are the same equation,
  verified to zero. Corrects the four-rule note's claim that the hop channel
  cannot be a particle–particle exchange (true for external modes only), and
  shows that Theorem 4 of the phase-alignment note is unique **only in one
  spatial dimension**: in d ≥ 2 its conditions leave a (d−1)-parameter
  family whose every member conserves energy and does not dephase, so the
  swap must be postulated (exchange-only). Establishes that the sea is not
  merely convenient but the *only* available collision partner once N > 1,
  that the crystal shift does not commute with products, and that peak
  |W|/(2/h)^d is the state purity — so entanglement is literally
  excess-to-background loss. Closes with the harmonic potential: exactly
  classical in the mean (the Moyal bracket truncates), and the
  microdynamics' worst case, since the per-mode injected momentum variance
  is 2mω²ℏ independent of q and the total therefore grows linearly in the
  mode cutoff.

- **9.** **[`position_pair_ladder.md`](position_pair_ladder.md)** \
  The same construction in the *position*
  representation, ρ(X, X'), where each leg carries a place and a clock and
  nothing else. The potential and the kinetic operator swap jobs: the
  potential only winds μ, and all motion is four one-leg hops of amplitude
  ±iJ/ħ. Momentum turns out not to be carried at all — it is the
  misalignment of a nearest-neighbour conjugate pair, p̄ = ħμ/a — and the
  Euler force term follows from the pump alone. Corrects four statements of
  the density-matrix algorithm specification, in particular that the
  continuum's missing uniform bound is restored on the lattice, and that the
  spec's mean-field pair-Bohm machinery is unnecessary. Ends on two
  obstructions: hop *probability* is second order in δt, and local gauge
  sweeps arg ρ around the whole circle, so no positon-only sea exists here.
  The observable sector survives as a genuine positive-rate particle process
  guided by sin μ; the coherence sector does not.

- **8.** **[`coherence_ladder.md`](coherence_ladder.md)** \
  Indexes ρ by splitting rung and derives the
  complete first-order channel table of the pairing vertex from
  stationarity: exact (K3), leg-local ladder, and compound classes. Proves
  the ladder theorem — four leg-local channels (struck leg ket/bra ×
  direction), sea strikers for interior edges, phase continuity, conjugate
  bra factors and one constant reproduce the commutator elementwise at
  machine precision, freezing exactly at V = 0. Corrects five earlier
  statements, including the spec's "sea–sea optional" (the sea is the
  interior engine) and its erase amplitude (all transfers carry μ₁, by the
  licensing argument). Leaves open: striker back-reaction neutrality and
  compound-channel cancellation.

- **7.** **[`permanent_pairing_density_matrix.md`](permanent_pairing_density_matrix.md)** \
  Reinstates permanent pairing
  under a density-matrix reading: a pair is a sampled element of ρ (positon =
  ket leg, negaton = bra leg, μ = arg ρ), an excess particle a diagonal
  sample. Retracts two *inferences* of its predecessor while keeping its
  calculations: pairing adds nothing to the one-particle marginal but is the
  entire content of the two-point function; and the pump — whose sidebands
  *are* split-pair amplitudes — is the source Corollary R5.1 declared
  absent. Derives the stencil and the mediated counting from one-leg hops of
  bound pairs, shows storage feasibility is exactly the Wigner bound
  |W| ≤ 2/h (the same inequality as W' ≥ 0), makes postulate (S)
  unnecessary, and leaves one load-bearing theorem: split pairs mediate with
  the same vertex constant as pump-excited pairs.

- **6.** **[`relational_pairing_and_carrier_lock.md`](relational_pairing_and_carrier_lock.md)** \
  Removes stored partnership
  from the algorithm specification (§2.2), at the cost of one postulate (S),
  the sea carrier lock. Proposition R1 shows a partner index carries no
  relational state; Theorem R4 factorises the vertex weight through a
  per-cell, per-row order parameter `Z_r`, cutting the encounter loop from
  `O(N_exc · B)` to `O(N_exc + N_sea)`; and §8 records a defect the indexed
  formulation concealed — under permanent partnership the sea is a
  consumable resource with no source, short by ≈770× for the cosine-well
  parameters.

- **5.** **[`phase_alignment_microdynamics.md`](phase_alignment_microdynamics.md)** \
  A change of variables on the
  predecessor: the beat, the grating and the resonance condition are replaced
  by a single scalar, the misalignment `μ` of two transported clock phases.
  No new postulates and no different predictions, but Theorem 4 is stronger
  than what it replaces: requiring `μ` to hold still through a vertex forces
  the vertex to be a **momentum swap**, from which energy conservation and
  the selection rule follow rather than being imposed.

- **4.** **[`phase_resonance_microdynamics.md`](phase_resonance_microdynamics.md)** \
  Derives that polarisation rather
  than postulating it, by making phase a particle-level property (P0–P5,
  Theorems 1–3). Contains the parity result (fundamental particles occupy
  even momentum sites), the rate-table no-go (Theorem 2: phase-blind
  transition rules cannot reproduce linear rates), and the dark-sea lemma.

- **3.** **[`sea_dressed_microdynamics.md`](sea_dressed_microdynamics.md)** \
  Takes the step that lemma leaves open.
  Realises the collision term as sixteen local, two-body,
  momentum-conserving channels against a pinned Dirac sea of positon–negaton
  pairs, exact at pinned sea. Postulates the sea's polarisation: the rate
  field `Γ_q(x)`, its sign structure, and the half-quantum stencil offsets
  all enter as assumptions.

- **2.** **[`four_rule_microdynamics_equivalence.md`](four_rule_microdynamics_equivalence.md)** \
  Analysis of Cyganski's
  proposal (Zoom, 2026) to replace the single mediated-jump rule with four
  two-body rules (Focus, Defocus, Right-Hop, Left-Hop). Proves exact
  equivalence at any particle number `ν`, shows the four-rule form is ≈5.6×
  quieter, and identifies the `G`-freedom — a family of exact rate
  assignments of which the single rule is the `G = 0` member. Ends on a no-go
  lemma: pairwise mass action among tracked particles is quadratic in
  occupancy while the QLE generator is linear, so a fully collision-based
  microdynamics needs a species whose density is *pinned*.

- **1.** **[`phase_space_crystal_lattice_review.md`](phase_space_crystal_lattice_review.md)** \
  Review of the two source
  documents (Cyganski's *Extended Fokker–Planck Eq. and the QLE V2* memo and
  the *Wigner Collisions Diagram* Sozi deck), cross-referenced at the
  equation-and-page level. The entry point for anyone tracing a claim back to
  its origin.

## Index

[`INDEX.md`](INDEX.md) lists every labelled theorem, proposition, lemma,
corollary, definition, postulate and open item in these notes, each with a
section reference, a one-line statement and a *standing* — whether a later
note corrected, restricted, superseded or retracted it, or which open item it
feeds. It also carries the prefix registry (which theorem letters are
reused), a ledger of what each note corrected, and the open items with their
equivalents in the algorithm and supplement folders. Use the ladder above to
read; use the index to look a label up.

The index is updated in the same patch as the note it indexes, alongside
that note's ladder entry above and the abstract blockquote under its title.
Both are checked:

```bash
PYTHONPATH=src python3 -m wpmwlib.check_abstracts docs/analysis
PYTHONPATH=src python3 -m wpmwlib.check_index docs/analysis
```

## Companion code

Every note lists its verifying script in §0 and its numerical results in a
late section. In ascending step order: `src/demo_four_rule_equivalence.py`,
`src/demo_sea_dressed_dynamics.py`, `src/demo_phase_resonance_rates.py`,
`src/demo_phase_alignment.py`, `src/demo_relational_pairing.py`,
`src/demo_pairing_resource_arithmetic.py`,
`src/demo_coherence_ladder.py`,
`src/demo_position_pair_ladder.py`,
`src/demo_fourd_microdynamics.py`,
`src/demo_open_position_space.py`,
`src/demo_reach_energy_coupling.py`,
`src/demo_interworld_coupling.py`,
`src/demo_species_sectors_and_annihilation.py`,
`src/demo_compensated_liouville_splitting.py`,
`src/demo_compensated_liouville_algorithm.py`,
`src/demo_eckart_barrier_compensated.py`,
`src/demo_compensated_ontology.py`,
`src/demo_stochastic_ledger.py`,
`src/demo_soft_core_coulomb.py`, `src/demo_world_clocks.py`,
`src/demo_three_worlds.py`, `src/demo_population_control.py`,
`src/demo_interacting_lines.py`. All
non-trivial claims in these notes are verified numerically before inclusion.

## Related

Drawings of the elementary processes of the phase-alignment layer are in
[`../supplement/phase_alignment_interaction_diagrams.md`](../supplement/phase_alignment_interaction_diagrams.md); the simulation
counterparts of the ladder are in [`../algorithm/`](../algorithm/README.md).
