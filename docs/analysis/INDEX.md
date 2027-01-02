# Index of results and open items

This index lists every labelled result (theorem, proposition, lemma, corollary, definition, postulate) and every labelled open item in the [analysis notes](README.md), each with a section reference, a one-line paraphrase and a standing. It exists because the notes cite each other by label — Theorem K4, S-SP3, C2 — faster than a reader can hold the labels in mind. For a label it answers three questions: what does it say, where is it, and is it still true.

**Read the note before relying on a result.** The statements here identify a result; they do not carry its hypotheses. The *Standing* column is the reason the index exists: it records where a later note corrected, restricted, superseded or retracted something, which the note itself cannot say.

1. [How to read this index](#1-how-to-read-this-index)
2. [Prefix registry](#2-prefix-registry)
3. [Postulates and definitions](#3-postulates-and-definitions)
4. [Results by note](#4-results-by-note)
5. [No-go and negative results](#5-no-go-and-negative-results)
6. [Corrections and retractions](#6-corrections-and-retractions)
7. [Open items](#7-open-items)
8. [Defects found in demos](#8-defects-found-in-demos)
9. [Cited from outside this folder](#9-cited-from-outside-this-folder)
10. [Maintaining this index](#10-maintaining-this-index)

---

## 1. How to read this index

- **Steps** are the ladder numbers of the [README](README.md). Step 11b, [`reach_energy_coupling.md`](reach_energy_coupling.md), sits between 11 and 12 so that no existing step number changes.
- **Types** are abbreviated Thm, Prop, Lem, Cor, Def, Post. A label such as `C2` is only unambiguous with its step; §2 lists the labels that are reused.
- **ID** links to the heading that contains the statement. **§** is that heading's number in the note.
- **Says** paraphrases the statement in a line. **Standing** is `—` when nothing is recorded, and otherwise says what a later (or the same) note did to it, or which open item it feeds.
- **Open-item status** is what the notes themselves say. `open` means no note claims to have closed it; it does not mean someone has checked that it is still open.
- Symbols are as in the notes. `abs(x)` stands for the modulus, to keep the tables valid.
- **Words** are defined in the [glossary](../GLOSSARY.md), not here. To find where a word is used, run `PYTHONPATH=src python3 -m wpmwlib.where_used WORD`.

## 2. Prefix registry

Theorem and open-item labels are shared across the whole of `docs/`. Each note uses its own letter, with the exceptions below. The project's rule is that prefixes do not collide; the reuses below are the exceptions. **Nothing is renamed here.** Cite a reused label with its step, for example `C2 (splitting)`.

| Prefix | Where defined | Note |
|---|---|---|
| A, B | step 10 (A1–A3, B1–B3) | — |
| C | step 8 (C1–C2); step 10 (C1–C4); step 14 (C0–C9) | Three notes. Cite as 'C2 (splitting)' or 'C2 (coherence)'. Step 9 cites step 8's C2 as 'Theorem C2'; later notes (for example steps 15, 17 and 19) cite step 14's. |
| D | step 10 (Theorem D); step 13 (D0–D18) | Two notes. |
| E | step 11b (E1–E8) | Also the observable E = n+ − n− of the ledger notes and the ensembles E1/E2 of step 13, neither a theorem. |
| G | step 17 (G1–G5) | Not the test problem G of step 25 (below). |
| I | step 12 (I1–I5, I5a) | — |
| K | step 15 (K1–K9) | Also the vertex channels K1–K4 of steps 4 to 8 (K3 absorption, K4 emission), which are not theorems. |
| N | step 18 (N1–N6) | — |
| O | step 11 (O1–O5) | — |
| P | step 9 (P1–P7); postulates P0–P3, P5 in step 4 | Step 4's postulates and step 9's theorems share P1–P5. There is no postulate P4. |
| R | step 6 (R1–R5); supplement/representation_cost_and_annihilation (R2–R6) | Different folders. |
| S | step 16 (S0–S9); postulate (S) in steps 6 and 17 | Two postulates are called (S): the sea carrier lock (step 6) and streaming (step 17). Step 20 §9 records this. |
| U | step 13 (U1) | — |
| Y | step 20 (Y1–Y6) | — |
| M | step 21 (M0–M10) | Not to be confused with the symbol M(x, s), the hops M± of the algorithm specification §5.3, or the moments M0 and M2 of step 11b; none of those is a label. |
| L | step 22 (L0–L9) | Not to be confused with a length L or a Lagrangian; neither is a label. The open-item series is L-SP, not the -LS suffix. |
| Q | step 23 (Q1–Q12); postulate (S′) in step 23, amended in step 24 | Not the channel index q of the kernel, nor the channel set Q of the demos, nor the test problem Q of step 25 (below). |
| V | step 24 (V1–V10); Definitions (F) and (C); the amendment of (S′) | Not the conditions (V1)–(V4) of step 4 §13, nor the potential V(x); neither is a label. Definition (F) is not the field F of any note, and Definition (C) is not a constant C. |
| Z | step 19 (Z1–Z5) | — |
| WC | step 25 (WC0–WC10) | The first two-letter prefix: every single letter is taken. "World clock". |
| PC | step 26 (PC1–PC7) | "Population control". Not the PC of particle-in-cell codes cited in that note. |
| FL | step 27 (FL0–FL14) | "Flux lines". First note of the branch that follows the time-reversed reading of David Cyganski's slides. Not the Fokker–Planck abbreviation xFP. |
| LT | step 28 (LT1–LT7) | "Lines that turn". Second note of the branch of step 27, and a tutorial step. Not L of step 22. |
| RL | step 29 (RL0–RL5) | "Rate law". Third note of the branch of step 27. Not R of step 6, nor L of step 22. |
| IL | step 30 (IL0–IL6) | "Interacting lines". Fourth note of the branch of step 27. Not I of step 12, nor L of step 22. |
| LW | step 31 (LW1–LW12) | "Leaning worlds". First note of the branch that starts from Royer's parity. Not L of step 22. |
| QR | step 34 (QR1–QR8) | "Quantum residual". Continues HW. Not Q of step 23, nor R of step 6. |
| HW | step 33 (HW1–HW8) | "Husimi worlds". Continues OW; not HL of the supplement on the literature. |
| OW | step 32 (OW1–OW18) | "Opposite worlds". Starts from Royer's parity in another direction than step 31. Not O of step 11, nor WC of step 25. |
| CX | supplement/world_crossings.md (CX1–CX6) | "Crossing". Cited from step 26 (PC-SP4); see §9. |
| HJ | supplement/jordan_lifting_and_pair_chemistry.md (HJ1–HJ5) | "Hahn–Jordan". Not H (Holland supplement) or J (emission and absorption supplement). |
| CA | supplement/chord_action.md (CA0–CA7) | "Chord action". Restates WC7; not the channel or cell symbols of the demos. |
| ZG | supplement/zero_gap_superposition.md (ZG0–ZG8) | "Zero gap". A worked example for V1 and R2; no new postulate. |
| RP | supplement/signs_as_parities.md (RP1, RP2, RP8, RP9, RP17 to RP19) | "Royer parity". Established physics. RP3 to RP7, RP10 to RP16 and RP-SP1 to RP-SP8 are retired; step 31 §12 lists their LW labels. |
| PW | supplement/pairs_of_worlds.md (PW1 to PW3) | "Pairs of worlds". A tutorial for step 32. Not P of step 9, nor the pairs of the sea. |
| HL | supplement/husimi_literature.md (HL1 to HL3) | "Husimi: literature". The exchange of step 32 split into an even and an odd part (their roles corrected by QR4 and QR5), and the flow of worlds compared with other flows. |
| WB | supplement/worlds_benchmarks.md (WB1, WB2) | "Worlds: benchmarks". Numerical tests of step 32, two particles, and the number of worlds needed. Not W of the Limkumnerd supplement, nor WC of step 25. |
| Thm 1–4, Lem 0–5, Prop 1–3, Cor 4.x | steps 4 and 5 | Numbered without a letter; later notes cite them as 'Theorem 4', 'Lemma 4', 'Proposition 3'. |
| F, H, J, T, W | supplement: four_action_foundations (F1–F4), holland_two_fluid_correspondence (H1–H7), emission_and_absorption (J1–J2), takabayasi_1954_stochastic_picture (T-series), limkumnerd_weighted_paths (W1–W5) | Cited from the analysis notes; see §9. |

**Test problems Q and G (the Moshinsky harmonic model; the smoothed contact interaction).** Not labels. "Problem Q" and "problem G" name the two pair interactions of the three-particle test: N unit-mass particles on a line in a harmonic trap of unit frequency, quenched from the product of trap ground states. **Q** is the Moshinsky model v(r) = k r²/2 with k = 2 (exact); **G** is the Gaussian v(r) = g exp(−r²/2s²)/(√(2π) s) with g = 2 and s = 0.7 (no closed form). Defined in [`world_clocks.md`, Test problems](world_clocks.md#test-problems-the-moshinsky-harmonic-model-q-and-the-smoothed-contact-interaction-g), §8.2; the code is `src/demo_three_worlds.py` (`G_INT`, `S_INT`). Used by steps 25 and 26 and by the world-crossings supplement. Cite them by name, not as "G" alone.

Open-item ID series, all of the form `<note prefix><suffix><n>`. The suffixes `SP` and `LS` are not explained in the notes; the two series behave alike.

| Suffix | Where used |
|---|---|
| -SP | G-SP (step 17), S-SP (16), N-SP (18), Y-SP (20), M-SP (21), L-SP (22), Q-SP (23), V-SP (24), WC-SP (25), PC-SP (26), FL-SP (27), LT-SP (28), RL-SP (29), IL-SP (30); supplement: CX-SP, J-SP, H-SP, W-SP, R-SP, HJ-SP, CA-SP, ZG-SP, RP-SP |
| -LS | K-LS (step 15), Z-LS (step 19) |
| CLS | step 14 |
| CLA | docs/algorithm/compensated_liouville_algorithm.md |
| bare numbers | steps 2 to 13 and 11b: an ordered list, cited as 'open item 3 of the phase-alignment note' |

Vocabulary, including the words that mislead (particle, pair, reach, mu, dark, population), is in the [glossary](../GLOSSARY.md) and is not repeated here.

## 3. Postulates and definitions

Kept apart from the results because a postulate is what everything else assumes, and because two different postulates are both called (S).

### Step 4 — [Phase resonance](phase_resonance_microdynamics.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Post P0](phase_resonance_microdynamics.md#2-postulates) | 2 | Ontology: two species, positon (ε = +1) and negaton (ε = −1); state (x, p, θ, ε). | there is no P4 |
| [Post P1](phase_resonance_microdynamics.md#2-postulates) | 2 | Winding law: θ̇ = (p²/2m − V)/ℏ along a worldline. | Lem 0 shows it is forced |
| [Post P2](phase_resonance_microdynamics.md#2-postulates) | 2 | Extension: a particle's extended amplitude is ε·exp(i[p(x − x_j)/ℏ + θ]). | — |
| [Post P3](phase_resonance_microdynamics.md#2-postulates) | 2 | Single-valuedness of extended amplitudes on the ring. | Thm 1 derives the pair-level relaxation |
| [Post P5](phase_resonance_microdynamics.md#7-postulate-p5-the-vertex-weight) | 7 | Vertex weight w(δ) = ½(1 + C cos δ), with δ the encountered beat's pattern phase and C its contrast: a local, two-body, Born-type interference rule. | reduced in §13: shape forced by (V1)–(V4), offset δ0 = 0 from Hermiticity of the contact coupling; what remains is generic quantum probability for one binary contact |
| [Def (leg)](phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem) | 3 | A maximal constant-momentum segment of a worldline, carrying (x(t), p, θ(t), ε) and ended at each end by a vertex; a worldline is a chain of legs and a pair is two worldlines, one per species. | — |
| [Def (pair states)](phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem) | 3 | With pair amplitude Ψ = ψa + ψb: dark (equal momenta, gauge-matched phases, Ψ = 0), beating (unequal momenta), gray (equal momenta, gauge-mismatched: uniform residue 2 abs(sin(Δφ/2))). | — |
| [Def (beat, restated)](phase_resonance_microdynamics.md#4-vertices-absorption-emission-resonance) | 4 | A beat is the class (Δp, n̄, χ): it has no worldline; beat number is not conserved, worldline number is. | retired in step 5 (replaced by μ) |
| [Def (absorption, K3)](phase_resonance_microdynamics.md#4-vertices-absorption-emission-resonance) | 4 | Two-body vertex: the excess particle meets the excited partner of a phase-matched beating pair; the pair exits dark. | exit is aligned only for this channel (step 8) |

### Step 5 — [Phase alignment](phase_alignment_microdynamics.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def (transported phase)](phase_alignment_microdynamics.md#2-the-misalignment) | 2 | Φ_j(x, t) = θ_j + (p_j (x − x_j) − E_j t)/ℏ on a leg with reference data (x_j, p_j, θ_j): a rewriting of P2, not an addition to it. | — |
| [Def (misalignment)](phase_alignment_microdynamics.md#2-the-misalignment) | 2 | μ = Φ_a − Φ_b (mod 2π) at an event, for a pair of positon a and negaton b. | the relational variable used from step 5 on; the two senses of μ (ladder versus pair) are separated in supplement/what_the_reach_is.md §1.2 |

### Step 6 — [Relational pairing and carrier lock](relational_pairing_and_carrier_lock.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Post (S)](relational_pairing_and_carrier_lock.md#4-postulate-s-and-the-equivalence-theorem) | 4 | Sea carrier lock: sea particles sharing a cell and a momentum row share a transported phase, up to the pumped misalignment. | unnecessary under permanent pairing (step 7); withdrawn in the phase-alignment algorithm spec; NOT the streaming (S) of step 17 |

### Step 11 — [Open position space](open_position_space.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def (H)](open_position_space.md#3-the-coherence-horizon) | 3 | Coherence horizon L_c: a conjugate ket–bra pair with separation above L_c is not instantiated; in position-pair language a maximum rung abs(k) at most L_c/a. A bound on the relative coordinate, not a wall in position. | profile of the cutoff open (CLS4 = CLA1, CLA1b); hard-horizon rate and churn figures: step 14 §4 erratum |
| [Def (R)](open_position_space.md#3-the-coherence-horizon) | 3 | Reach y_max = L_c/2, half the horizon. Earlier drafts read it as the greatest distance from its own position at which a world consults V. | aperture wording superseded by E1: the reach is a period (step 11b) |

### Step 17 — [Compensated ontology](compensated_ontology.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Post (E)](compensated_ontology.md#1-four-postulates) | 1 | Existence: the world is a locally finite signed counting measure on phase space; no other species or attributes. | — |
| [Post (A)](compensated_ontology.md#1-four-postulates) | 1 | Admissibility: only ensembles whose expectation is the Wigner function of some ρ at least 0 occur. | independent of (S) + (D) (G3.1); particle-level statement open (G-SP2) |
| [Post (S)](compensated_ontology.md#1-four-postulates) | 1 | Streaming: between events every world-particle obeys the full classical force; momentum is continuous along every worldline. | NOT the sea carrier lock of step 6; the notation collision is recorded in step 20 §9; provisionally replaced for aligned pairs by (S′), step 23 |
| [Post (D)](compensated_ontology.md#1-four-postulates) | 1 | Demography: a parent ionises a neutral sea pair on its own row at rate Γ = sum of abs(K_res); recombination is the reverse; absorptive fraction f = 1/2. | f = 1/2 is the sinkless case (N3) |

### Step 21 — [Compensated ledger in four dimensions](fourd_compensated_ledger.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def M0](fourd_compensated_ledger.md#23-definition-m0-the-matching-cell) | 2.3 | The matching cell: r-bin, p_r row, and a centre-of-mass bin of area A in (X, P); A = ∞ is the 1D ledger. | only the p_r row is forced (by the reach) |

### Step 22 — [The sea as a phase reference](sea_phase_reference.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def L0](sea_phase_reference.md#5-definition-l0-the-sea-lock) | 5 | The sea lock: each aligned pair's clock equals its row's plane-wave phase at its position, θ = px/ℏ up to a constant per row; a relation between pairs, not within one. | carried by classical flow as the phase field S/ℏ; eroded inside a potential when read in its members' own frames (L7); in the parent's frame the drift is the kernel (L8); its erosion in the particle model is mostly within-row momentum spread and row mixing by the force (L9) |

### Step 23 — [The force-blind sea](force_blind_sea.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Post (S′)](force_blind_sea.md#1-postulate-s) | 1 | Streaming with a force-blind sea: unpaired worlds obey the full classical force; each member of an aligned pair moves inertially (dq/dt = p/m, dp/dt = 0) while its clock still winds at p²/2m − V. | provisional; replaces (S) of step 17 for aligned pairs; amended in step 24 §4.1: aligned pairs also change momentum in pair–pair collisions |

### Step 24 — [Depletion and excess](sea_depletion.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def (F)](sea_depletion.md#4-proposition-v3-the-floor) | 4 | The floor: an emission ionises a pair in its parent's cell; if the sea there is short the emission does not happen and its two depositions are lost; absorption and the contact sink's credit unchanged. | S0 read literally; a hypothesis tested, not adopted |
| [Post (S′)](sea_depletion.md#41-pair-collisions-an-amended-s) | 4.1 | As amended in step 24. Unpaired worlds obey the full classical force; an aligned pair is force-blind, moves inertially between its events with its clock winding by P1, and changes momentum only in a collision with another aligned pair (Definition (C)). | adopted October 2026; the clock rule at a collision is V-SP8 |
| [Def (C)](sea_depletion.md#41-pair-collisions-an-amended-s) | 4.1 | Pair collisions: two aligned pairs in one position cell, Defocus (two on row n → one each on n ± q) and Focus (the inverse), mass action with detailed balance, J = r_q (s_n² − s_{n−q}s_{n+q}); rate law a choice (kernel rate r_q B = abs(K_q)/2, or uniform between neighbouring rows). | Cyganski's Focus and Defocus moved to the dark pairs; rate law is V-SP9 |

### Step 25 — [Worlds, particles and clocks](world_clocks.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def WC0](world_clocks.md#1-worlds-world-particles-and-particles) | 1 | For N particles in three dimensions: a world is a point of R^6N with a sign and one phase clock (and its banks, one per bond); a positon or negaton is a world of sign ±1; a world-particle is particle i in world w, with no sign, clock or bank of its own; a particle is the identity recurring in every world, its state a marginal; an unpaired world is one not half of an aligned pair. | amended October 2026 (world-particle redefined; *body* retired, WC-SP1) |
| [Def WC7](world_clocks.md#81-addendum-worlds-suffice) | 8.1 | The world ontology (addendum): the only carriers are worlds, each with its point in R^6N, sign, clock and one bank per term of the potential; world-particles, centre of mass, total momentum, relative coordinates and energy are derived from the point (sector clocks only where the Lagrangian separates); the quantum content is a list of relations between worlds — chord (2), reading (reader and chords), emission and absorption (3), pair collision (4), dark catalysis (4), admissibility (all). | October 2026 |

### Step 26 — [Population control below the cell](population_control.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def PC3](population_control.md#3-k1-resampling-and-the-dipole-centre) | 3 | K1 resampling: in each cell holding both signs keep abs(m) random worlds of the majority sign and add k = ceil(abs(R)_inf / c) ± pairs carrying the removed worlds' first moment R, centred at the dipole centre (Lemma PC4); M0 and M1 of every cell are unchanged and the cell keeps abs(m) + 2k worlds. | October 2026; answers WC-SP9 in part |

### Step 27 — [The flux form and identity](flux_lines_and_identity.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def FL0](flux_lines_and_identity.md#1-extended-phase-space-and-its-forms) | 1 | Extended phase space E = R x T*Q with the Poincaré–Cartan form theta = p.dq − H dt, the Liouville volume mu = omega^n/n! and vol_E = dt ^ mu; dt is the clock. | December 2026 |
| [Def FL3](flux_lines_and_identity.md#2-the-wigner-flux-form) | 2 | The flux form of a density W and current J: X_W = W d_t + J, Omega_W = i_(X_W) vol_E. | December 2026 |
| [Def FL9](flux_lines_and_identity.md#4-identity-rules) | 4 | An identity rule writes a realisation's signed current as oriented curves with a W-null completion: (L) line identity, sign = sign W where the line crosses the slice; (T) time-monotone segments; (P) persistent identity, every fold closed through an aligned pair (WC6). | December 2026 |

### Step 28 — [Lines that turn in time](lines_that_turn_in_time.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def LT2](lines_that_turn_in_time.md#8-a-world-with-a-direction-equations-of-motion) | 8 | A directed world: a curve in E with a parameter tau that always increases, a direction sigma = dt/dtau = +-1 constant between turns, and P1's clock; a piece with sigma = −1 is a negaton read as a positon running backward. | December 2026 |

### Step 29 — [A rate law in τ](rate_law_in_tau.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def RL0](rate_law_in_tau.md#6-a-sea-of-hairpins) | 6 | A hairpin: a directed world running forward and back along the same piece of trajectory (an aligned sea pair read in sigma); W-null and inert as a catalyst. A sea of depth s has s hairpins per cell. | December 2026; not needed in step 30 |

### Step 30 — [Interacting lines](interacting_lines.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def IL0](interacting_lines.md#4-the-push-and-the-equations-of-motion) | 4 | The branch's premises: (a) at equal time and position, a world pushes in momentum the worlds within its chord, with strength Theta_V(X, xi) and the sign of the pushing crossing; (b) a fold is one world turning in time (rule (L) of FL9). | the owner's decisions, 23 December 2026; for this branch only |
| [Def IL2](interacting_lines.md#4-the-push-and-the-equations-of-motion) | 4 | Equations of motion: dt/ds = W, dX/ds = (P/m) W, dP/ds = sum Theta_V N_xi, with W and the straddle counts N_xi counted from all worlds at the same t; i_v Omega_C = 0 for the flux form built from the worlds. | December 2026 |
| [Def IL4](interacting_lines.md#5-the-rule-for-finitely-many-worlds) | 5 | The rule for finitely many worlds: units cross momentum faces at the rate N0 h_x abs(J_P); each is a positon's step, a negaton's step back, a pair vanishing, or, if there is nothing to move, a pair born. | December 2026; a numerical realisation of IL2 while it needs cells (IL-SP2) |

### Step 33 — [Husimi worlds](husimi_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def HW1](husimi_worlds.md#1-the-postulates) | 1 | Husimi worlds: a point in the phase space of N particles with one clock of its own; an ensemble that starts as a Husimi ensemble; Newton and an inter-world force at one configuration; probability as relative frequency, parity by pairs. | a proposal, draft; the clock is a primitive variable and the name stands for the general class, by the owner's decision (31 December 2026); equivalent to OW4 with OW11 |

### Step 32 — [Opposite worlds](opposite_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def OW3](opposite_worlds.md#3-worlds-with-clocks) | 3 | A world has a place (q, p) and a clock; worlds at one place share its reading; number and clock make the amplitude Phi, which is the wave function together with an even partner packet g. | a proposal; relaxes the sign of WC0 and WC6 in this direction; with pushes the shared reading follows from own clocks (Prop OW12); what g is, is OW-SP2 |
| [Def OW11](opposite_worlds.md#16-addendum-worlds-that-own-their-clocks) | 16 | Each world has a clock of its own; its company is the wave function that all worlds make together, one partner packet each, turned by its clock. | a proposal; with pushes, the preferred reading of step 32 (28 December 2026) |

### Step 31 — [Leaning worlds](leaning_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Def LW1](leaning_worlds.md#1-worlds-that-answer) | 1 | Worlds fill phase space evenly at density N0 × 2/h; each answers yes (positon) or no (negaton) to whether the state is unchanged by half a turn about it; the fraction p_± of RP1 says yes, no; probability is yes minus no over N0. | a proposal, not adopted; would replace IL0 |
| [Def LW3](leaning_worlds.md#3-the-rule-drift-and-push) | 3 | One world per lattice site. A step: every word of 64 worlds votes, a flow through each momentum face is a weighted sum of the votes of the whole column, each word changes answers by what it gains, keeping the remainder; then row j drifts by j sites. | a proposal; relaxes WC6 in this branch |
| [Def LW6](leaning_worlds.md#5-leaning) | 5 | Each world has a large answer s = ±1 and a small one c = ±1, its leaning; its value s + c/K makes the flow; no other remainder. | a proposal; which rule for the leanings is LW-SP2 |

## 4. Results by note

Theorems, propositions, lemmas and corollaries, in ladder order. Within a note the rows follow the document, except where the note's own summary order is kept.

### Step 1 — [Source-document review](phase_space_crystal_lattice_review.md)

No labelled results. See the note's own sections.

### Step 2 — [Four-rule microdynamics](four_rule_microdynamics_equivalence.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm (complete solution family)](four_rule_microdynamics_equivalence.md#4-exactness-theorem) | 4 | Every rate assignment reproducing the QLE stencil exactly is the G-family; the single mediated-jump rule is the G = 0 member. | confirmed on the full slide, Aug 2026 (§0) |
| [Lem (no-go)](four_rule_microdynamics_equivalence.md#62-the-mediation-is-relocated-not-eliminated) | 6.2 | Rates that are multilinear of degree 2 or more in the occupancies (pairwise mass action) cannot equal the linear QLE stencil; a collision microdynamics needs a species whose density is pinned. | loophole (a pinned species) taken up in step 3 |

### Step 3 — [Sea-dressed microdynamics](sea_dressed_microdynamics.md)

No labelled results. See the note's own sections.

### Step 4 — [Phase resonance](phase_resonance_microdynamics.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem 0](phase_resonance_microdynamics.md#2-postulates) | 2 | P1 forces the plane-wave form exp(i(px − Et)/ℏ); any other winding law makes relative phases at meetings frame-dependent. | — |
| [Lem 1](phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem) | 3 | A co-located, equal-momentum, equal-phase pair has Ψ = 0 for all x, t (dark) and stays dark under any local winding law; a separated dark pair de-phases at (V(xa) − V(xb))/ℏ into the gray state. | — |
| [Prop 1](phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem) | 3 | Legs with p+ − p− = 2q·dp form a full-contrast grating at wavelength L/q whose envelope drifts at the mean velocity p̄/m. | recast as a change of variables in step 5 |
| [Thm 1](phase_resonance_microdynamics.md#3-kinematics-pairs-beats-and-the-parity-theorem) | 3 | Single-valuedness puts a lone particle on the even sites of the Wigner half-grid dp = πℏ/L; a beat between even sites lives at their midpoint, whose parity is that of q. | — |
| [Prop 2](phase_resonance_microdynamics.md#4-vertices-absorption-emission-resonance) | 4 | A hop's ΔE/Δp is the midpoint velocity of its two rows and a beat's is its drift velocity, so only co-moving beats can drive a hop (row-resonance selection rule). | strengthened to the exchange theorem (step 5, Thm 4) |
| [Lem 2](phase_resonance_microdynamics.md#5-the-pump-coherence-for-free-populations-untouched) | 5 | Every pumped pair's beat has pattern phase sKx + π/2 − sK v̄ t, independent of where the pair started: coherence of the grating is derived, not postulated. | restated as Lem 5 of step 5 |
| [Lem 3](phase_resonance_microdynamics.md#5-the-pump-coherence-for-free-populations-untouched) | 5 | Sideband occupancies are (Vp τp/2ℏ)²: at first order the pump changes no (x, p) populations, only phases. | true of leg populations, false of pair configurations (step 7 §5.2) |
| [Thm 2](phase_resonance_microdynamics.md#6-theorem-2-no-go-phase-blindness-cannot-be-linear-in-the-potential) | 6 | No-go: no phase-blind rule can be linear in the potential, so phase sensitivity of the event rule is necessary. | does not reach the compensated kernel (Y1) |
| [Thm 3](phase_resonance_microdynamics.md#8-theorem-3-the-rate-law) | 8 | Rate law: the rate field is proportional to sin(Kx), i.e. −V′(x); direction, the per-channel factor and the transfer 2q·dp are all derived. | — |

### Step 5 — [Phase alignment](phase_alignment_microdynamics.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem 4](phase_alignment_microdynamics.md#2-the-misalignment) | 2 | μ is the pair's entire gauge-invariant relational content (unchanged by global gauge and by re-referencing). | used by step 6 |
| [Prop 3](phase_alignment_microdynamics.md#3-the-three-states-and-the-disposal-of-the-beat) | 3 | Winding rates: ∂μ/∂x = Δp/ℏ, and along a path of velocity v, dμ/dt = (Δp/ℏ)(v − v̄_pair). | holds for any index pair (R1.2) |
| [Cor (the beat is dispensable)](phase_alignment_microdynamics.md#3-the-three-states-and-the-disposal-of-the-beat) | 3 | The beat class is Prop 3 plus one constant of integration; Prop 1 of step 4 says μ advances 2π per h/Δp and holds still at v̄. | — |
| [Thm 4](phase_alignment_microdynamics.md#41-statement) | 4.1 | Momentum conservation plus stationarity of μ through a vertex force the vertex to be a momentum swap. | unique only in one spatial dimension (fourd C1) |
| [Cor 4.1](phase_alignment_microdynamics.md#41-statement) | 4.1 | A swap permutes the momentum multiset, so energy conservation is automatic. | selects nothing in d ≥ 2 (fourd C2) |
| [Cor 4.2](phase_alignment_microdynamics.md#41-statement) | 4.1 | After the swap both partners sit at the mate's momentum: the pair exits aligned. | scope: exact (K3) channel only; the write/K4 exit is a winding pair (step 8 §0) |
| [Cor 4.3](phase_alignment_microdynamics.md#41-statement) | 4.1 | The transfer available at a vertex is abs(Δp), exactly 2q·dp for a q-mode pumped pair, with no separate Bragg principle. | — |
| [Lem 5](phase_alignment_microdynamics.md#5-locality-of-the-misalignment) | 5 | After the pump every pumped pair at (x, t) has the same μ = sKx + π/2 − sK v̄ t, so μ is a local datum. | Lemma 2 of step 4 restated |

### Step 6 — [Relational pairing and carrier lock](relational_pairing_and_carrier_lock.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop R1](relational_pairing_and_carrier_lock.md#2-partnership-cannot-be-a-carrier-of-state) | 2 | The two-index misalignments μ_ij are the coboundary of a one-index field Φ, exactly and at every event. | kept, at the level of the one-particle marginal (step 7) |
| [Cor R1.1](relational_pairing_and_carrier_lock.md#2-partnership-cannot-be-a-carrier-of-state) | 2 | A stored partnership index carries no relational information beyond {Φ_j}; it can only select which pairs are admissible. | the reading 'pairing adds no information' retracted in step 7 |
| [Cor R1.2](relational_pairing_and_carrier_lock.md#2-partnership-cannot-be-a-carrier-of-state) | 2 | The winding laws of Prop 3 hold for arbitrary index pairs, not only partners. | — |
| [Prop R2](relational_pairing_and_carrier_lock.md#3-the-obstruction-a-free-carrier-per-pair) | 3 | Residual gauge: a sea of B dark pairs carries U(1)^B (one free phase per pair), not a single global U(1). | — |
| [Cor R2.1](relational_pairing_and_carrier_lock.md#3-the-obstruction-a-free-carrier-per-pair) | 3 | The naive all-pairs proposal fails: with a private random carrier per pair the all-pairs average of cos μ vanishes as 1/B. | cured by (S) here, made unnecessary by permanent pairing (step 7) |
| [Thm R3](relational_pairing_and_carrier_lock.md#4-postulate-s-and-the-equivalence-theorem) | 4 | Under (S) the all-pairs and partnered averages of cos μ coincide, both equal cos μ(x, t); no earlier result stated in μ changes value. | — |
| [Cor R3.1](relational_pairing_and_carrier_lock.md#4-postulate-s-and-the-equivalence-theorem) | 4 | The indexed rule of the specification is the fully ordered limit of the relational rule; (S) is exactly the condition for Lemma 5. | — |
| [Thm R4](relational_pairing_and_carrier_lock.md#5-the-factorisation-theorem) | 5 | Factorisation: the total affine weight over all mediating pairs is w0 N_{r+2sq} N_r + κ Re(Z_{r+2sq} conj Z_r), with Z the per-cell, per-row order parameter. | kept as an implementation device (step 7) |
| [Cor R4.1](relational_pairing_and_carrier_lock.md#5-the-factorisation-theorem) | 5 | The vertex firing probability follows from the factorised weight. | — |
| [Cor R4.2](relational_pairing_and_carrier_lock.md#5-the-factorisation-theorem) | 5 | The encounter loop falls from O(N_exc · B) to O(N_exc + N_sea). | — |
| [Cor R4.3](relational_pairing_and_carrier_lock.md#5-the-factorisation-theorem) | 5 | A sea with random phases has abs(Z) of order N^(−1/2), so an incoherent sea is dark without a separate postulate. | — |
| [Prop R5](relational_pairing_and_carrier_lock.md#8-correction-the-indexed-sea-is-a-consumable-resource) | 8 | Under permanent partnership a pair mediates at most one vertex in its history (a struck pair exits with Δp = 0). | arithmetic confirmed independently in step 7 |
| [Cor R5.1](relational_pairing_and_carrier_lock.md#8-correction-the-indexed-sea-is-a-consumable-resource) | 8 | The pump writes only phases, so a spent pair is never replenished: the split population is non-increasing. | retracted in step 7: sidebands are split-pair amplitudes, so the pump is the source |

### Step 7 — [Permanent pairing, density-matrix reading](permanent_pairing_density_matrix.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem (no-go for lone hoppers)](permanent_pairing_density_matrix.md#4-one-leg-hops-derive-the-stencil-and-the-mediated-counting) | 4 | Any per-particle hop process with position-dependent rates matched to the QLE drift has a symmetric part of coefficient at least abs(Γq)/2: irreducible spurious diffusion. | the load-bearing theorem for the direct proof (split pairs mediate with the pump-excited vertex constant) is stated, not proved (§7) |

### Step 8 — [Coherence ladder](coherence_ladder.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem C1](coherence_ladder.md#2-the-channel-table-lemma-c1) | 2 | At first order in the pump a vertex has exactly three admissible striker momenta: the exact (K3) channel, the leg-local ladder (struck leg's own sideband) and the compound channel (mate's sideband). | label also used in steps 10 and 14 (see registry) |
| [Thm C2](coherence_ladder.md#3-the-ladder-theorem-theorem-c2) | 3 | Ladder theorem: four leg-local channels, sea strikers, phase continuity, conjugate bra factors and one constant reproduce the commutator on every element of every state, to machine precision, freezing exactly at V = 0. | standard of proof reused in step 9; label also used in steps 10 and 14 |

### Step 9 — [Position-pair ladder](position_pair_ladder.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm P1](position_pair_ladder.md#3-theorem-p1-four-one-leg-hops-and-a-diagonal-pump) | 3 | The lattice von Neumann generator is exactly four one-leg hop channels (amplitude ±iJ/ℏ) plus one diagonal pump. | — |
| [Thm P2](position_pair_ladder.md#4-theorem-p2-momentum-is-the-misalignment-of-a-rung-1-pair) | 4 | Lattice probability current j = (2Ja/ℏ) Im ρ_{m+1,m} = (ℏ/ma) abs(ρ1) sin μ: momentum is the misalignment of a rung-1 pair, and the population equation is exactly lattice continuity. | — |
| [Prop P3](position_pair_ladder.md#5-proposition-p3-no-noise-no-force-transposed) | 5 | The pump alone reproduces the Euler force term (second-order convergence in a). | — |
| [Prop P4](position_pair_ladder.md#7-proposition-p4-two-obstructions) | 7 | No fixed background makes ρ + b lie on one ray for all states: no positon-only sea exists in the position representation. | with P5, the two obstructions of §7 |
| [Prop P5](position_pair_ladder.md#8-proposition-p5-resource-arithmetic-and-the-rate-comparison) | 8 | Of the three representations only the position one has an elementary vertex rate with no continuum limit. | — |
| [Thm P6](position_pair_ladder.md#9-theorem-p6-statistical-equivalence) | 9 | The expected empirical ρ of the pair ensemble equals ρ(t) on every element of every state (up to a growth factor carried outside). | — |
| [Cor P7](position_pair_ladder.md) | 10 | The observable sector is a genuine positive-rate particle process guided by sin μ; the coherence sector is not. | — |

### Step 10 — [Four-dimensional phase space](fourd_microdynamics.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm A1](fourd_microdynamics.md#21-the-exactness-theorem-lifts-verbatim) | 2.1 | With shift-by-q for a vector wavevector, the exactness family, participant-locality selection of the symmetric member and endpoint locality all lift unchanged. | — |
| [Prop A2](fourd_microdynamics.md#22-modes-fibre-the-lattice-and-different-modes-fibre-it-differently) | 2.2 | Mode q decomposes the joint momentum lattice into disjoint chains (lines along q); the four-action process runs independently on each. | — |
| [Thm A3](fourd_microdynamics.md#23-what-leaks-the-mode-wavevector-decides) | 2.3 | Leak law: a momentum direction u is conserved event by event iff u is orthogonal to every active mode wavevector; focus and defocus never change u·P. | corrects the 4-D supplement's 2p/1D versus 1p/2D table (§0.1); modular companion is O5; collapses to its neutral half under (S) (step 21 M2) |
| [Prop B1](fourd_microdynamics.md#31-the-joint-sea-is-a-product-sea-but-the-shift-is-not-a-product) | 3.1 | For a product state the joint sea is not the product of single-particle seas: the missing cross terms are −(2/h)(W1 + W2). | — |
| [Prop B2](fourd_microdynamics.md#32-the-sixteen-channels-lift-and-the-sea-stops-being-optional) | 3.2 | Excess worlds per cell fall as W times (M_x M_p) to the power −dN: excess–excess collisions essentially never occur once N > 1, so the sea is the only collision partner. | — |
| [Prop B3](fourd_microdynamics.md#33-the-cost-stated-plainly) | 3.3 | For a Gaussian the peak of abs(W) in units of (2/h)^d equals the state's purity: entanglement is excess-to-background loss. | — |
| [Thm C1](fourd_microdynamics.md#42-theorem-4-loses-its-uniqueness) | 4.2 | In d ≥ 2 the two conditions of Thm 4 leave a (d − 1)-parameter family of vertices. | corrects the uniqueness of step 5 Thm 4 (d = 1 only); label collides with steps 8 and 14 |
| [Cor C2](fourd_microdynamics.md#42-theorem-4-loses-its-uniqueness) | 4.2 | Every member of that family conserves energy identically, so energy does not select the swap. | label collides with steps 8 and 14 |
| [Prop C3](fourd_microdynamics.md#42-theorem-4-loses-its-uniqueness) | 4.2 | The swap is the unique member whose out-momenta are a permutation of the in-momenta. | — |
| [Prop C4](fourd_microdynamics.md#43-what-the-transverse-parameter-is) | 4.3 | Every member gives the excess particle the same transfer; at a transversally uniform sea the family is invisible to the QLE. | invisibility fails in a live 4-D sea (open item 1); does not transfer to the compensated ledger (step 21 M8) |
| [Thm D](fourd_microdynamics.md#55-the-cost-an-exact-mean-bought-with-unbounded-noise) | 5.5 | Mode-independent noise: for the ring harmonic, rate amplitude times squared hop displacement is 2mω²ℏ for every q, so injected momentum variance grows linearly with the mode cutoff. | label collides with step 13; does not arise under (S) (step 21 M3) |

### Step 11 — [Open position space](open_position_space.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm O1](open_position_space.md#2-the-wigner-kernel-has-no-position-envelope) | 2 | The Wigner kernel has modulus independent of position for every potential, so a distant world is struck at full rate and the escape problem is not a boundary problem: no absorber can fix it. | finite-reach refinement is C7 |
| [Cor O1.1](open_position_space.md#2-the-wigner-kernel-has-no-position-envelope) | 2 | The total vertex rate per world saturates to a constant as abs(x) grows. | — |
| [Thm O2](open_position_space.md#2-the-wigner-kernel-has-no-position-envelope) | 2 | The kernel's first moment is exactly the classical force while the zeroth and second moments of abs(V_W) are flat, so signal-to-noise of any signed-particle force estimator decays like V′. | — |
| [Prop O3](open_position_space.md#3-the-coherence-horizon) | 3 | Truncation is not absorption: a windowed kernel stays odd in ξ, so signed world number is conserved exactly for every L_c and x. | energy conservation closed by E3 (step 11b) |
| [Prop O4](open_position_space.md#3-the-coherence-horizon) | 3 | Under a coherence horizon all vertex activity is confined to dist(x, supp V) at most L_c/2. | extended by C7; the edge becomes a profile edge if CLA1b is adopted |
| [Thm O5](open_position_space.md#42-the-coset-invariant) | 4.2 | Coset invariant: each world's residue p mod πℏ/a is constant for all time on all of the real line, with no box and no horizon. | modular companion of A3; survival under the compensated split is CLS3/CLA5 (C9) |
| [Cor O5.1](open_position_space.md#43-the-ring-is-a-sector-not-an-approximation) | 4.3 | An L = na ring is exactly n independent copies of the a-ring problem at different offsets, not an approximation to open space. | — |

### Step 11b — [What the reach controls](reach_energy_coupling.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm E1](reach_energy_coupling.md#1-the-reach-is-a-period-not-an-aperture) | 1 | Momentum transfers form a lattice iff D_x(y) = V(x+y) − V(x−y) is periodic in y, with Δp = πℏ/period; ring, periodic potential and horizon are three sources of one period. | restates Def (R) as a period, not an aperture (§0) |
| [Prop E1.1](reach_energy_coupling.md#1-the-reach-is-a-period-not-an-aperture) | 1 | A sharp window is exact on the lattice iff 2y_max is a whole number of the potential's periods: commensuration, not sharpness. | corrects step 11 §3.2 |
| [Thm E2](reach_energy_coupling.md#2-folding-and-the-trilemma) | 2 | Folding identity: folding a decaying D_x into one period gives exactly the lattice kernel of the periodised potential. | folding under the compensated split is open item 5 |
| [Thm E3](reach_energy_coupling.md#3-conservation-does-not-depend-on-the-reach) | 3 | For any even window (sharp, tapered or folded) M0 = M2 = 0: signed world number and energy are reach-independent. | closes open item 4 of step 11 |
| [Thm E4](reach_energy_coupling.md#4-the-four-action-ledger-with-more-than-one-mode) | 4 | For the symmetric four-rule member, per mode: the focus channel does no net work and the hop channel delivers the whole classical power. | closed lattice only (open item 1) |
| [Thm E5](reach_energy_coupling.md) | 5 | An even horizon profile applied to the full kernel contaminates the third momentum moment of ℏ²V‴/4 by a term of order 1/y_max². | — |
| [Thm E6](reach_energy_coupling.md#6-compensation-removes-it-exactly) | 6 | Applied to the compensated residual instead, the third moment is exactly ℏ²V‴/4 with no y_max dependence: the reach is inert at order ℏ². | second justification for the compensated split |
| [Thm E7](reach_energy_coupling.md#7-a-polynomial-potential-has-no-jump-measure-at-all) | 7 | For a polynomial V the Moyal series terminates, so there is no jump measure on the open line until a reach is imposed (quartic double well worked). | used by step 15 §0.2 |
| [Thm E8](reach_energy_coupling.md#8-what-the-reach-buys-and-what-it-costs) | 8 | Under the compensated split the residual event budget grows without bound with the reach for every V with V′(x) not zero (linearly for bounded V, cubically for the quartic). | — |

### Step 12 — [Interworld coupling](interworld_coupling.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop I1](interworld_coupling.md#1-tutorial-the-only-way-the-potential-can-enter) | 1 | The coupling U = V(x1) − V(x2) vanishes at coincidence, is antisymmetric under leg exchange and vanishes for a free particle. | the free-particle property is the sharpest test of any interworld force law |
| [Prop I2](interworld_coupling.md#2-midpoint-and-separation) | 2 | For one cosine mode the coupling factorises into a midpoint amplitude (the classical force) and a separation grating of twice the potential's period. | derives the half-quantum offset that step 3 postulates |
| [Thm I3](interworld_coupling.md#3-theorem-i3-channels-are-the-separation-spectrum) | 3 | The available momentum channels are exactly the Fourier spectrum of the coupling in the separation Y: discrete iff the coupling is periodic. | rigorous; reading Y as a physical separation is an interpretive postulate (§0) |
| [Cor I3.1](interworld_coupling.md#3-theorem-i3-channels-are-the-separation-spectrum) | 3 | M active modes give 2M shifts and 4M rules: a one-mode potential has exactly four; a non-periodic one has a continuum. | — |
| [Thm I4](interworld_coupling.md#4-theorem-i4-the-moyal-series-is-the-separation-expansion) | 4 | The Y^(2l+1) term of the coupling is the l-th Moyal term: a coupling linear in Y is exactly classical, so harmonic and inverted-harmonic potentials have no jump channel. | used by G2 and step 15 |
| [Prop I5a](interworld_coupling.md#5-what-a-genuine-pair-interaction-would-look-like-for-contrast) | 5 | A pair potential gives an anti-correlated, total-momentum-conserving pair shift: a focus/defocus channel and nothing else. | — |
| [Thm I5](interworld_coupling.md#6-theorem-i5-the-coupling-winds-it-does-not-push) | 6 | Under the potential term alone abs(ρ) is constant and dμ/dt = −U/ℏ: the coupling winds the misalignment, exerts no force and does no work. | — |

### Step 13 — [Species, sectors, annihilation](species_sectors_and_annihilation.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm D1](species_sectors_and_annihilation.md#1-theorem-d1-species-and-phase-are-conjugate-not-paired) | 1 | Species of a Wigner world-particle and the phase of a relational pair are one degree of freedom in conjugate bases; no carrier holds both sharply. | — |
| [Thm D0](species_sectors_and_annihilation.md#2-theorem-d0-the-two-ensembles-have-no-carrier-correspondence) | 2 | No map sends E1 (Wigner) carriers to E2 (density-matrix) carriers one at a time: the species censuses are anti-correlated and 'positon' in the two layers is a homonym. | structural question open (item 1) |
| [Cor D0.1](species_sectors_and_annihilation.md#2-theorem-d0-the-two-ensembles-have-no-carrier-correspondence) | 2 | Results proved in one ensemble do not transfer to the other without a separate derivation. | — |
| [Thm D2](species_sectors_and_annihilation.md#3-theorem-d2-what-is-dark-and-which-sea-is-which) | 3 | The crystal shift W → W + 2/h is ρ → ρ + 2·1: inert because the identity commutes with every Hamiltonian; in the pair basis it sits at zero leg separation. | replaces the supplement's §6 admissibility argument |
| [Thm D2.1](species_sectors_and_annihilation.md#3-theorem-d2-what-is-dark-and-which-sea-is-which) | 3 | An operator is dark under every Hamiltonian iff it is c·1. | — |
| [Thm D2.2](species_sectors_and_annihilation.md#3-theorem-d2-what-is-dark-and-which-sea-is-which) | 3 | The neutral sea (c = 0) and the crystal shift (c = 2) have near-opposite roles; 2·1 cannot be the pumped medium. | — |
| [Cor D2.3](species_sectors_and_annihilation.md#3-theorem-d2-what-is-dark-and-which-sea-is-which) | 3 | The number 2/h plays three roles: the bound abs(W) at most 2/h, the shift value and the reservoir capacity per cell (borrowing the first, not the second). | — |
| [Cor D2.4](species_sectors_and_annihilation.md#3-theorem-d2-what-is-dark-and-which-sea-is-which) | 3 | Non-compactness: the identity is not trace class, which is why the sea-dressed layer does not generalise naively to open space. | — |
| [Thm D3](species_sectors_and_annihilation.md) | 4 | I2 and I5 extend to arbitrarily many cosine modes. | — |
| [Prop D4](species_sectors_and_annihilation.md) | 4 | A background of finite coherence length ε is not dark: its winding rate is linear in ε; only exactly zero separation is dark. | an earlier Cor D4.1 was withdrawn (§0) |
| [Thm D5](species_sectors_and_annihilation.md#5-theorems-d5-and-d6-the-reach-of-annihilation) | 5 | A Wigner-basis annihilation event is local in (X, p) but its Weyl image has support of order the coherence length: it cannot be local in both descriptions. | — |
| [Cor D5.1](species_sectors_and_annihilation.md#5-theorems-d5-and-d6-the-reach-of-annihilation) | 5 | Anonymity is exact: two opposite-species E1 carriers in a cell are interchangeable for all future time; annihilation never needs the original partner. | voids criterion (ii) of supplement §7.4 |
| [Cor D5.2](species_sectors_and_annihilation.md#5-theorems-d5-and-d6-the-reach-of-annihilation) | 5 | The crystal is still needed: on a continuous position axis coincidence has measure zero. | — |
| [Thm D6](species_sectors_and_annihilation.md#5-theorems-d5-and-d6-the-reach-of-annihilation) | 5 | Convolving W with a Gaussian of width σ_p multiplies the pair kernel by exp(−σ_p² Y²/2ℏ²): an imposed leg coherence length ℏ/σ_p (the soft blob). | — |
| [Thm D8](species_sectors_and_annihilation.md) | 6 | The net excess positon count in a position column is exactly the diagonal of ρ, hence non-negative. | — |
| [Thm D9](species_sectors_and_annihilation.md) | 6 | Diagonal ρ gives W at least 0; the off-diagonal part has vanishing column sums: the excess splits into a Born-density sector and a column-balanced coherence sector. | — |
| [Thm D10](species_sectors_and_annihilation.md) | 6 | Complementary conservation: the jump substep conserves every column sum and streaming every row sum, giving 2(M + N) free invariants. | — |
| [Prop U1](species_sectors_and_annihilation.md#7-proposition-u1-why-a-quadratic-channel-is-unavoidable) | 7 | No unravelling linear in the ensemble is L1-stationary: the expected L1 ledger grows at exponent ρ(abs(L)) = 2.341. | does not obstruct the stabiliser (S1.1) |
| [Thm D12](species_sectors_and_annihilation.md) | 8 | Species conjugation is momentum reflection: the species label is the orientation of the momentum transfer, not an independent charge. | — |
| [Thm D13](species_sectors_and_annihilation.md) | 8 | A signed carrier carries a phase offset restricted to 0 or π by Hermiticity: structure group Z2 for E1 versus U(1) for E2. | — |
| [Thm D14](species_sectors_and_annihilation.md) | 8 | Species is relational, not the carrier's own handedness sign(p). | — |
| [Thm D15](species_sectors_and_annihilation.md) | 9 | The four actions split and combine bound sea pairs rather than creating them, so positon and negaton numbers are each exactly conserved. | — |
| [Thm D16](species_sectors_and_annihilation.md) | 9 | Sizing floor: the sea is a finite local reservoir; in units of the Wigner capacity the blocked-split fraction is universal. | — |
| [Prop D7](species_sectors_and_annihilation.md#104-what-it-preserves) | 10.4 | Same-cell annihilation is exactly unbiased: it changes E, W and every moment by zero. | — |
| [Thm D11](species_sectors_and_annihilation.md#104-what-it-preserves) | 10.4 | Every member of the annihilation family from cell-exact to whole-column leaves the diagonal of ρ invariant; they differ only in how much off-diagonal they destroy. | — |
| [Thm D17](species_sectors_and_annihilation.md#11-theorem-d17-adaptive-sea-allocation) | 11 | Injecting or removing a bound pair changes E by zero, so sea size is a representational choice, free per cell and step (0.7–1.8 per cent of the world-particle count suffices). | — |
| [Prop D18](species_sectors_and_annihilation.md#11-theorem-d17-adaptive-sea-allocation) | 11 | Part J: the adaptive scheme reproduces the uniform sea's error (0.0093) at 1.3–1.8 per cent of its peak particle count (η = 30 to 100). | — |

### Step 14 — [Compensated Liouville splitting](compensated_liouville_splitting.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm C1](compensated_liouville_splitting.md#2-the-split) | 2 | M_cl and M_res are multiplication operators in the same variables, so they commute exactly: the classical force splits off with no Trotter error. | label collides with steps 8 and 10 |
| [Thm C2](compensated_liouville_splitting.md) | 2.2 | M_res is exactly the odd part of the cubic Taylor remainder of V about x. | label collides with steps 8 and 10 |
| [Thm C3](compensated_liouville_splitting.md#3-the-reach-theorem) | 3 | Reach theorem: at bounded reach the residual kernel has zero zeroth and first moments, a bounded signed jump measure that conserves worlds and carries no net momentum. | — |
| [Lem C8](compensated_liouville_splitting.md#31-the-residual-has-no-hop-rate-on-the-momentum-lattice) | 3.1 | For every member of the FR family the focus channel carries no first moment: the classical force sits necessarily in the one-photon hop channel. | half-settles CLS2 |
| [Thm C9](compensated_liouville_splitting.md#31-the-residual-has-no-hop-rate-on-the-momentum-lattice) | 3.1 | The compensating term Γ u/sin u is non-periodic and singular, so no compensated member is a finite-range lattice rate law; the lattice survives only as a transfer spectrum. | resolves CLS3 (see CLA5) |
| [Thm C4](compensated_liouville_splitting.md#4-the-reach-condition) | 4 | Per mode the residual-to-classical ratio is abs(sin u − u)/u, about u²/6 for u = k·y_max; the split gains for u well below π and loses beyond π/2; reach and momentum quantum are one parameter. | TV table grid-dependent: erratum in §4, see algorithm spec §4.4 |
| [Thm C7](compensated_liouville_splitting.md#5-the-quiet-region) | 5 | Quiet region: if V‴ vanishes on [x − y_max, x + y_max] a world at x takes no events and moves on an exact Newtonian trajectory. | §5.1's 'translated by the reach' corrected by K2; finite-reach refinement of O1, extends O4 |
| [Thm C5](compensated_liouville_splitting.md#6-the-ring-as-a-diagnostic) | 6 | On a circle the residual vanishes iff V is constant: a ring pins every world at u = qπ, so it is not a valid testbed for the reach condition. | — |
| [Prop C6.1](compensated_liouville_splitting.md#61-the-bowtie-c7-where-the-potential-is-nowhere-quadratic) | 6.1 | On the ring M_res is exactly zero iff abs(x) + abs(y) is below L/2 (the bowtie). | label belongs to §6.1, not to Thm C6 |
| [Cor C6.2](compensated_liouville_splitting.md#61-the-bowtie-c7-where-the-potential-is-nowhere-quadratic) | 6.1 | A coherence horizon puts the ring seam out of reach: the periodised parabola is exactly Newtonian for abs(x) below L/2 − L_c/2. | label belongs to §6.1, not to Thm C6 |
| [Lem C0](compensated_liouville_splitting.md#62-modes-cancel-and-badly) | 6.2 | For one cosine mode the finite-difference stencil is an identity, not an approximation, so the mode sum reproduces the whole Moyal series. | supplement §6.1 wording needs an erratum (CLS5) |
| [Thm C6](compensated_liouville_splitting.md#7-coulomb) | 7 | For V = −Z/x the Moyal series is geometric and converges iff the reach misses the nucleus. | generalised by K1 (nearest complex singularity) |

### Step 15 — [Eckart barrier](eckart_barrier_compensated.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm K1](eckart_barrier_compensated.md#2-theorem-k1-the-reach-ceiling-is-the-analyticity-strip) | 2 | The Moyal series in the half separation converges at x iff the reach is below the distance to the nearest complex singularity of V (the reach ceiling). | generalises C6 |
| [Cor K1.1](eckart_barrier_compensated.md#2-theorem-k1-the-reach-ceiling-is-the-analyticity-strip) | 2 | For sech² the ceiling is y_max below πa/2, which with E1 gives Δp above ℏ/a: a reach-limited lattice cannot resolve the barrier's own momentum scale. | sharpened by Z4 (K-LS2, CLA7) |
| [Cor K1.2](eckart_barrier_compensated.md#2-theorem-k1-the-reach-ceiling-is-the-analyticity-strip) | 2 | Soft-core Coulomb has ceiling R(x) = sqrt(x² + ε²); at the origin the ceiling is the softening length. | realised in step 19 (Z3) |
| [Thm K2](eckart_barrier_compensated.md#3-theorem-k2-the-far-field-and-an-erratum) | 3 | Far field: the residual decays at exactly V's own rate, so for an exponential tail the reach rescales the interaction profile rather than translating it. | corrects splitting §5.1 |
| [Thm K3](eckart_barrier_compensated.md#4-theorem-k3-on-the-open-line-the-split-never-loses) | 4 | For the Eckart barrier the spectrum-weighted budget ratio saturates at 1 from below: on the open line compensation never loses (opposite of the ring). | — |
| [Thm K4](eckart_barrier_compensated.md#5-theorem-k4-the-deterministic-step-carries-no-tunnelling) | 5 | The classical outcome functional is exactly invariant under streaming plus deterministic acceleration, so the whole quantum–classical transmission gap comes from the residual channel. | — |
| [Thm K5](eckart_barrier_compensated.md#6-theorem-k5-two-large-flows-one-small-difference) | 6 | The quantum correction to transmission is the time-integrated imbalance of two flows of pairs across the separatrix, each several times larger than their difference (net/gross about 0.19). | — |
| [Thm K6](eckart_barrier_compensated.md) | 7 | For a packet centred on the barrier top with σ_r = a, net/gross tends to c/β with c about 0.55: fixed relative accuracy in T costs β² particles. | off-centre dependence open (K-LS3) |
| [Prop K8](eckart_barrier_compensated.md#81-a-jump-is-not-a-hop) | 8.1 | If an event conserves unpaired-world momentum and the parent streams on, the pair it produces is ionised from a bound sea pair at the parent's own row. | its content rests on the sea's ineligibility for recombination (Y2) |
| [Thm K7](eckart_barrier_compensated.md#82-theorem-k7-the-emission-bias-reverses-four-times) | 8.2 | For V0 sech²(r/a) the emission rate vanishes and the sign of K_q reverses at r = 0 and r = ±a·artanh(sqrt(2/3)): four lobes and a quiet summit. | nodes are minima, not exact zeros of Γ, at finite reach (Z-LS5) |
| [Thm K9](eckart_barrier_compensated.md#84-what-the-classical-trajectory-reading-costs) | 8.4 | Supply condition for the ledger to close with every trajectory Newtonian; a standing dressed population of 3–10 unpaired worlds at reach 4πa is the usable window. | population fixed by N5 (λ* = 1.228 per species per cell) |

### Step 16 — [Sea population equilibrium](sea_population_equilibrium.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop S0](sea_population_equilibrium.md#3-what-an-event-is) | 3 | If an event conserves unpaired-world momentum and the parent streams on, the bound pair it consumes sits at the parent's own momentum row. | — |
| [Thm S1](sea_population_equilibrium.md#1-the-ledger-and-why-it-is-not-determined-by-the-dynamics) | 1 | A removal channel preserves E for arbitrary ensembles iff it removes positons and negatons in coincident pairs. | — |
| [Cor S1.1](sea_population_equilibrium.md#1-the-ledger-and-why-it-is-not-determined-by-the-dynamics) | 1 | Prop U1 does not obstruct the stabiliser; it names the class the stabiliser must lie outside. | — |
| [Thm S2](sea_population_equilibrium.md#4-the-two-field-split-and-the-fixed-point) | 4 | The E equation is closed and exactly the QLE whatever N does; N obeys the absolute-value kernel with a closed-form local fixed point. | — |
| [Thm S3](sea_population_equilibrium.md#4-the-two-field-split-and-the-fixed-point) | 4 | Two relaxation laws: exponential at rate about κ·abs(E) inside the emitting region, and N tending to 2/(κt) where Γ = E = 0. | — |
| [Thm S4](sea_population_equilibrium.md#5-the-emissive-unravelling-fails) | 5 | Under the emissive unravelling the sea is relocated, not consumed: the worst-cell deficit drains monotonically without bound. | verdict unaffected by the demo repair (§0 erratum) |
| [Thm S5](sea_population_equilibrium.md#5-the-emissive-unravelling-fails) | 5 | Throttling the rate by actual occupancy makes the E equation no longer the QLE: 40 per cent error in the core, norm and ⟨p⟩ exact. | — |
| [Thm S6](sea_population_equilibrium.md#6-the-other-realisation) | 6 | An event is wholly emissive or wholly absorptive (a mixed one would change unpaired-world momentum by 2ξ); absorption needs a partner at both daughters and is supply-limited. | — |
| [Thm S7](sea_population_equilibrium.md#6-the-other-realisation) | 6 | Ledger identity: with absorptive fraction f, dN = 2(1 − 2f) n_ev and dS = (2f − 1) n_ev, so f = 1/2 closes both ledgers. | corrected: f = 1/2 is the sinkless case; the law is N3 (erratum §0) |
| [Thm S8](sea_population_equilibrium.md#6-the-other-realisation) | 6 | Absorptive unravelling on the Eckart summit restores QLE fidelity by four orders at fixed dt (measured f = 0.434). | figures improved by the transport/kernel repair (erratum §0) |
| [Thm S9](sea_population_equilibrium.md#6-the-other-realisation) | 6 | f is an attractor near 1/2, approached from both sides and independent of the initial ensemble; so closure carries no information about the recombination constant. | attractor sits slightly below 1/2 (S-SP3); reached only once the population fills its reachable cells (step 21 M5, M6) |

### Step 17 — [Compensated ontology](compensated_ontology.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm G1](compensated_ontology.md#2-g1-the-postulates-give-the-qle-and-this-is-not-new-work) | 2 | Assembly: under (E), (S), (D) the expectation of the world measure solves the QLE exactly. | an assembly of C1–C3, K4, K8 and S7 |
| [Thm G2](compensated_ontology.md#3-g2-the-demographic-channel-is-empty-for-quadratic-hamiltonians) | 3 | For quadratic V the demographic channel is empty at every reach (1.2 × 10⁻¹⁵): creation and annihilation cannot be the whole of the quantum. | same obstruction as I4 |
| [Thm G3](compensated_ontology.md) | 4 | The residual generator and the admissibility constraint are independent functions of ℏ: the first can go to zero continuously while the second is held fixed. | — |
| [Prop G3.1](compensated_ontology.md#5-postulate-a-is-independent-and-the-violated-inequality-is-the-wigner-bound) | 5 | (A) is not derivable from (S) + (D): four Gaussians the dynamics cannot tell apart differ by a factor eight in phase-space area; the separating inequality is abs(W) at most 2/h. | — |
| [Thm G4](compensated_ontology.md#6-g4-streaming-alone-leaves-the-admissible-set) | 6 | (A) is propagated by (S) + (D) but not by (S) alone: the least eigenvalue of ρ goes from 1e-8 to −0.10 under classical transport. | quantification open (G-SP3) |
| [Thm G5](compensated_ontology.md#7-g5-the-census-is-a-regulator-and-the-generator-is-not) | 7 | Γ grows without bound with the coherence reach while the generator converges to 1e-14: how many worlds exist is a property of the regulator. | the outstanding defect: G-SP1 (= CLA10) |

### Step 18 — [Stochastic ledger](stochastic_ledger.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm N1](stochastic_ledger.md#2-theorem-n1-the-pair-count-is-a-pathwise-invariant) | 2 | P = S + N/2 is conserved pathwise, in exact integers, on every trajectory: a deterministic invariant of the generator, not a martingale. | strengthens J1 |
| [Thm N2](stochastic_ledger.md#3-theorem-n2-the-realisation-is-a-null-direction) | 3 | Both realisations of an event move E identically, so the Bernoulli(f) choice lies in the kernel of the observable map; the only noise W sees is Poisson event timing. | not a stochastic mechanics in Nelson's sense (§6.2) |
| [Thm N3](stochastic_ledger.md#4-theorem-n3-the-sum-rule-and-what-it-corrects) | 4 | Sum rule: in any stationary state Γ_tot (1 − 2f) = R_sink, the rate of every other unpaired-world-removing channel; f = 1/2 is the sinkless case. | corrects S7 and the sign-change argument of S-SP3 |
| [Thm N4](stochastic_ledger.md#51-the-closure) | 5.1 | The availability closure contains no channel index, so the standing population is independent of the number of channels. | restricted: under streaming availability is structural, not Poisson (step 21 M7) |
| [Thm N5](stochastic_ledger.md#52-five-numbers) | 5.2 | Under independent occupancy f = (1 − e^(−λ))², so f = 1/2 fixes λ* = 1.227947 unpaired worlds per species per cell, f′(λ*) = √2 − 1, Var/M = 2.414214 and Fano factor 0.983028, with no free constant. | N-SP2, N-SP3 open; restricted with N4 (step 21 M7) |
| [Thm N6](stochastic_ledger.md#7-theorem-n6-transport-is-the-local-regulator) | 7 | Transport, not recombination, is the local regulator: recombination damps per-cell spread only partially and by N3 costs f; streaming holds the spread flat at no cost. | sea side untested (R-SP7) |

### Step 19 — [Soft-core Coulomb](soft_core_coulomb.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm Z1](soft_core_coulomb.md#1-theorem-z1-the-quiet-points) | 1 | V‴ of −Z/sqrt(r² + ε²) is (Z/ε⁴) u (6u² − 9)(1 + u²)^(−7/2): zeros at r = 0 and ±ε·sqrt(3/2), so the soft core carries four emission lobes with a quiet radius set by ε alone. | — |
| [Cor Z1.1](soft_core_coulomb.md#1-theorem-z1-the-quiet-points) | 1 | Pure Coulomb has V‴ = −6Z/r⁴ and two lobes; softening manufactures the inner pair, which collapses onto the origin as ε → 0. | — |
| [Thm Z2](soft_core_coulomb.md#2-theorem-z2-the-nucleus-is-dark-and-the-ring-survives) | 2 | Γ(0) = 0 at every reach: the nucleus is dark exactly as the sech² summit is; the interior quiet ring drifts outward by 0.4 per cent at y_max = ε/4 and 6.1 per cent at 0.99ε. | quiet points are minima, not exact nodes (Z-LS5) |
| [Thm Z3](soft_core_coulomb.md#3-theorem-z3-a-ceiling-that-moves) | 3 | The ceiling R(x) = sqrt(x² + ε²) varies with position, so the momentum quantum cannot be both position-independent and everywhere maximal: a non-uniform lattice, or a uniform y_max below ε. | non-uniform lattice deferred (Z-LS1) |
| [Thm Z4](soft_core_coulomb.md#4-theorem-z4-the-softening-threshold) | 4 | For a uniform reach below ε, resolving the ground state to k rungs per σ_p needs ε at least k⁴π⁴/4 in units of a0 (24.35 for one rung, 389.6 for two); an unsoftened atom cannot live on a uniform reach-limited crystal. | soft-core form of K-LS2 |
| [Thm Z5](soft_core_coulomb.md#5-theorem-z5-but-the-channel-is-not-empty-there) | 5 | At the tightest uniform reach the horizon spans 2.8 σ_r and Γ(σ_r)/Γ_max = 0.974: unlike the Eckart barrier, the window where the lattice works is not the window where the demographic channel is empty. | makes this the vehicle for S-SP6 (Z-LS4) |

### Step 20 — [Dark sea and worldline identity](dark_sea_and_worldline_identity.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm Y1](dark_sea_and_worldline_identity.md#2-theorem-y1-the-no-go-does-not-reach-the-compensated-kernel) | 2 | The compensated kernel is linear in the potential, K(λV) = λK(V), so the phase-blind no-go (step 4 Thm 2) does not reach it. | answers J-SP4 in part; wording of §2 corrected in step 22 |
| [Cor Y1.1](dark_sea_and_worldline_identity.md#2-theorem-y1-the-no-go-does-not-reach-the-compensated-kernel) | 2 | A particle-level phase cannot be necessary for E; any phase rule lives in the kernel of the observable map. | — |
| [Thm Y2](dark_sea_and_worldline_identity.md#3-theorem-y2-what-the-seas-ineligibility-buys) | 3 | All realisations move E identically and conserve P; with the sea ineligible every event has abs(ΔS) = 1, with it eligible some have ΔN = ΔS = 0 and reproduce the excluded hop. | ineligibility is what gives (S) and K8 their content |
| [Thm Y3](dark_sea_and_worldline_identity.md#4-theorem-y3-the-consumed-unpaired-worlds-are-a-pair) | 4 | The two unpaired worlds a catalysed recombination consumes are a winding pair with splitting 2ξ and midpoint at the parent's row: abs(Ψ) = 2 abs(sin(μ/2)), envelope drifting at the parent's velocity. | — |
| [Thm Y4](dark_sea_and_worldline_identity.md#5-theorem-y4-the-kink-and-its-phase-ramp) | 5 | A momentum kink of ±ξ carries a phase ramp pinned where it happens, so the created pair's μ freezes at μ(x_k): dark exactly when the kink sits at a node. | — |
| [Cor Y4.1](dark_sea_and_worldline_identity.md#5-theorem-y4-the-kink-and-its-phase-ramp) | 5 | A phase reset at the parent's position and a node-located kink are one freedom seen twice. | — |
| [Thm Y5](dark_sea_and_worldline_identity.md#6-theorem-y5-two-clocks-force-piecewise-worldlines) | 6 | If world-particles are conserved and no unpaired world changes momentum at an event, per-row species counts are event-invariant and the residual channel can do nothing: conservation forces kinks. | the alternative is birth and death |
| [Thm Y6](dark_sea_and_worldline_identity.md#7-theorem-y6-who-crosses-the-barrier) | 7 | Under piecewise worldlines a tagged unpaired world's momentum walk has zero drift and diffusion D_p = (1/2) sum of ξ_q² abs(K_q); tagged crossing (0.327) tracks neither classical (0.069) nor quantum (0.213) transmission. | corrects Eckart §8.3 and the ledger note §1 |

### Step 21 — [Compensated ledger in four dimensions](fourd_compensated_ledger.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop M1](fourd_compensated_ledger.md#21-proposition-m1-the-pair-kernel-moves-relative-momentum-only) | 2.1 | For a pair potential the residual symbol depends on s only through s1 − s2: every event transfers (ξ, −ξ), moves p_r, and leaves X, P and r unchanged. | compensated counterpart of step 10's A2 and §4.4; pair by pair for N particles in Prop WC4 |
| [Thm M2](fourd_compensated_ledger.md#22-theorem-m2-every-event-is-momentum-neutral) | 2.2 | Under (S) every event leaves every momentum functional unchanged; all exchange with the field goes through the force. | collapses step 10's A3 to its neutral half |
| [Cor M3](fourd_compensated_ledger.md#31-corollary-m3-the-quadratic-sectors-are-free) | 3.1 | Quadratic sectors carry no events, so step 10's Theorem D and its §5.4 and §5.6 obstructions do not arise. | from G2 and I4 |
| [Prop M4](fourd_compensated_ledger.md#32-proposition-m4-the-event-budget-depends-on-the-reach) | 3.2 | Measured on a common lattice at y_max = 2π: residual over uncompensated maximal rate is 0 (harmonic), 0.834 (cosine), 2.825 (Pöschl–Teller). | as step 14's C4 predicts; M-SP4 |
| [Prop M5](fourd_compensated_ledger.md#4-proposition-m5-the-population-fills-cells) | 4 | Measured: unpaired-world count proportional to occupied joint cells (2.4 to 4.6 per cell); A = h and h/4 multiply the saturated count by 4.8 and 13.2; error grows about as √N. | the note's centre |
| [Prop M6](fourd_compensated_ledger.md#51-proposition-m6-the-cells-are-the-windows) | 5.1 | Measured: the cells filled are those escaped unpaired worlds reach, not the state's support; doubling the window raises the count. | M-SP1, M-SP2 |
| [Prop M7](fourd_compensated_ledger.md#52-proposition-m7-availability-is-structural) | 5.2 | Measured: under streaming, per-leg availability stays 0.55 to 0.74 for mean requested occupancy 1.3 to 10.3; not Poisson. | restricts N4, N5 |
| [Prop M8](fourd_compensated_ledger.md#6-proposition-m8-co-location-in-the-centre-of-mass-is-not-a-gauge-choice) | 6 | Measured: at A = ∞, partners from the wrong centre-of-mass component shift the conditional ⟨V⟩ by about 4 within a quarter time unit. | answers step 10 open item 1 for this layer; C4 does not transfer |
| [Prop M9](fourd_compensated_ledger.md#7-proposition-m9-sub-cell-positions) | 7 | Measured: with sub-cell positions, cell-level matching biases ⟨V⟩ by +0.133 at t = 1; finer matching cells reduce it at 1.7 to 4.2 times the unpaired worlds. | sharpens N-SP2; bears on Y-SP1; M-SP6 |
| [Cor M10](fourd_compensated_ledger.md#8-corollary-m10-what-the-cost-scales-with) | 8 | The world form's cost scales with the occupied joint cells, a product over degrees of freedom that M8 prevents coarse binning from keeping small. | the exponential of step 10's B2, B3, returned as unpaired-world inflation |

### Step 22 — [The sea as a phase reference](sea_phase_reference.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Thm L1](sea_phase_reference.md#1-theorem-l1-the-kernel-as-a-sum-over-contacts) | 1 | K_q(x) = −(B dp/ℏ)∫dy U_res w sin(2ξ_q y/ℏ): the kernel is a sum over contacts; B dp 2y_max = 1, one aligned pair per strip. | — |
| [Prop L2](sea_phase_reference.md#2-proposition-l2-contact-noise-and-the-measure) | 2 | Measured: contact sampling is unbiased but needs about 1.7 × 10⁵ contacts per unit time; weighting by the actual sea costs little (2.9 → 3.8 per cent); single contacts carry a force. | open item L-SP8 |
| [Thm L3](sea_phase_reference.md#3-theorem-l3-what-two-clocks-carry) | 3 | Two Lagrangian clocks at x ∓ y wind apart by the kernel's U(x, y); their midpoint misalignment winds at the energy difference. | visible only for same-row partners |
| [Thm L4](sea_phase_reference.md#4-theorem-l4-darkness-annihilates-signed-pair-sums) | 4 | Any ε-weighted pair sum vanishes on aligned pairs, so the sea can enter a vertex only as unsigned clocks. | L-SP6 answered by §8: clocks at positions, read against the reader's P2 amplitude |
| [Thm L5](sea_phase_reference.md#6-theorem-l5-dark-catalysis-and-maintenance) | 6 | Dark catalysis: an aligned pair fires at the kernel's rate with both members together; ΔE = ΔN = ΔS = 0, momentum conserved, the partner pair leaves aligned. | open item L-SP2 |
| [Prop L6](sea_phase_reference.md#6-theorem-l5-dark-catalysis-and-maintenance) | 6 | Measured: dark catalysis couples 87–95 per cent of the sea near the barrier; at reach scale it maintains a lock against event damage (0.470 against 0.461 with no events); co-located coupling does not (0.395). | answers Y-SP2 in part; §9 traces the ceiling to the initial lock's within-row spread and to row mixing |
| [Thm L7](sea_phase_reference.md#7-theorem-l7-the-dephasing-of-a-locked-sea) | 7 | A freshly locked sea dephases at the trapezoid residual U − y[V′(x−y) + V′(x+y)]: force-free, but its third moment is about −2 times the compensated kernel's. | the trapezoid rule's error where the kernel is the midpoint rule's (§7); sign of one measured correlation corrected (§7); the own-frame reading of L8 (c), resolved by L8 (b) |
| [Thm L8](sea_phase_reference.md#8-theorem-l8-the-readers-frame) | 8 | A reader with momentum p_ref comparing two same-row clocks sees ℏμ̇ = V(x_j) − V(x_i) + 2y ṗ_ref + (p_j − p_i)(2p_ref − p_i − p_j)/2m: an inertial reader reads U, a reader streaming with the parent reads U_res exactly at re-lock, the partners' own levers read L7's trapezoid residual. | answers L-SP1 and L-SP6 (the reader's lever is P2 applied to the reader); its fixed-pair drift does not bind a vertex (Prop L9) |
| [Prop L9](sea_phase_reference.md#9-proposition-l9-the-reader-in-the-particle-model) | 9 | For a reader and partners in one row of width dp the drift term of L8 is below dp²/m, so a vertex reading its row reads U_res from clock rates; measured: the drift is 0.11 per cent of U_res, and the lock limits the reading — 0.45 for the sea of §6, 0.82 for a sea that keeps its rows, at the kernel's re-locking rate, against a 0.89 control. | answers L-SP7 and L-SP9; opens L-SP10 |

### Step 23 — [The force-blind sea](force_blind_sea.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop Q1](force_blind_sea.md#3-proposition-q1-the-observable-is-blind-to-the-seas-motion) | 3 | In a ledger whose events take their counts from the unpaired worlds and the kernel alone, the unpaired-world fields — so E, N and f — are independent of how the sea moves; verified bitwise. Exceptions: a rate throttled by the sea (S5), a kernel weighted by it (L2(a)), readings of its phases, and identity. | S2, S7, S8, S9, G1 and T_E stand under (S′) |
| [Prop Q2](force_blind_sea.md#4-proposition-q2-the-kinematics-of-s-and-s) | 4 | Under (S′) a sea clock stays on its row's plane wave up to the eikonal phase −∫V dt/ℏ and a same-row pair winds at exactly U + 2y dP/dt, so L8's drift term vanishes; a motionless pair would need a Hamiltonian clock. Under (S), d(ℏθ − px) = −H dt − x dp: a uniform force keeps the row lock, and the mismatch begins at V″. | checked with SymPy, and (a) against the particle model to correlation 1.0000; its eikonal is the straight-line (Glauber) one |
| [Prop Q5](force_blind_sea.md#5-proposition-q5-what-the-sea-computes) | 5 | What the sea computes: the channel's Fourier phase is the daughter row's P2 lever, μ^(p) + ξ_q d/ℏ = μ^(p+ξ_q); at re-lock K_q = d(Re z_q)/dt / (B dp Δx), with z_q the row's interference sum read against the daughter; the channels are orthogonal on the reach exactly when dp y_max is a multiple of πℏ/2, L1's strip. | checked with SymPy and against the code's K_q (5.5 × 10⁻⁷ at q = 1); critically sampled, so statistical (L2) |
| [Prop Q3](force_blind_sea.md#6-proposition-q3-what-s-does-to-the-sea) | 6 | Measured: under (S′) sea deficits stay in their rows; S8's early dip goes (−0.06 B against −0.34 B) but the worst cell hovers near zero; a fast contact sink (outside the model) keeps it non-negative, a slow one does not; S5's throttling error is 0.29–0.30 against 0.25. | the published S5 table is stale under either motion |
| [Prop Q7](force_blind_sea.md#61-proposition-q7-the-clocks-of-the-seas-population) | 6.1 | The sea's population runs on its own clocks: the event rate Γ and the slip of force-feeling unpaired worlds across force-blind rows, abs(V′_eff)/dp, are of the same order by construction (median ratio 0.70 to 1.13 over grids and barriers), so under (S′) deficits are shallow but not refilled; with the contact sink the sign of the (S′) worst cell follows κ·abs(E) against the slip rate. Dark catalysis (ΔS = 0) cannot act on the population. | measured with the split s = B − D + C; the κ of Q3 is the contact sink, outside the model; Γ counts legs, so events fire at Γ/2 (third addendum) |
| [Prop Q8](force_blind_sea.md#62-proposition-q8-immediate-contact-recombination-as-garbage-collection) | 6.2 | An immediate contact sink is garbage collection: N = abs(W) at every step, absorption redundant for unpaired worlds and E, and S_tot = S_tot(0) − (L1(W) − L1(W0))/2 by J1; the realisation decides only where the sea is credited. | the signed-particle method's same-cell annihilation with a pair ledger; f becomes representation-dependent (N3); open item Q-SP10 |
| [Prop Q4](force_blind_sea.md#7-proposition-q4-identity-crosses-in-the-dark) | 7 | Measured, tags conserved: under (S′) tagged unpaired worlds cross the Eckart barrier inside dark pairs, through the summit (T_tag 0.89–0.91 below and at the barrier, against 0.34–0.42 under (S)); T_E unchanged. | corrects Y6's mechanism provisionally; Y6's transmissions under (S) survive the tag repair |
| [Prop Q6](force_blind_sea.md#8-proposition-q6-dark-catalysis-as-a-reset-clock) | 8 | Dark catalysis as a reset clock. Left alone, the (S′) sea relaxes exactly to each row's eikonal wave (reading 0.778 against a 0.880 control). (a) Poisson resets leave an amplitude compression of second order and a quadrature term linear in ⟨τ⟩, weighted by U·U_res, not sign-definite, so not a decoherence; (b) only relative resets are invariant under V → V + c; (c) measured: relative resets at the kernel's rate read 0.846, twice it 0.863, six times 0.875, ten times the control; with events the sea-only reading reaches its own control. | (c) re-measured in the third addendum at the corrected event rate (the first version's κ were half the rates run); step 22 §9's plateau was the unpaired worlds read as partners; open items Q-SP7 to Q-SP9 |
| [Prop Q9](force_blind_sea.md#91-proposition-q9-where-an-event-can-happen) | 9.1 | One event changes the kinetic energy of all world-particles by (ξ²/2m)ΔN and the W-weighted kinetic energy by 2pτξ/m for either realisation; an absorption is two unpaired worlds crossing on rows p ± ξ and giving up their relative kinetic energy ξ²/m; the tolerances are dp and y_max, conjugate on L1's strip (dp·2y_max = h/2); q = 0 is the contact sink. | checked with SymPy (demo Part A2) |
| [Prop Q10](force_blind_sea.md#92-proposition-q10-crossings-realise-events-but-cannot-trigger-them) | 9.2 | A crossing-triggered absorption gives dE_a/dt = κ(N_a E_b − E_a N_b)/2: mass action, so E is not closed and S2 fails. Crossings realise events; the parent's reading must trigger them. | checked with SymPy (Part A3); step 2's no-go lemma at the level of one event |
| [Prop Q11](force_blind_sea.md#93-proposition-q11-the-resonance-condition-and-its-clock) | 9.3 | The resonance clock: channel q is phase-matched (Bragg) to the residual phase screen at wavenumber 2ξ_q/ℏ; one integrator per channel per unpaired world, dC_q/dt = K_q, firing at integer crossings, realises the rate within one count and exactly in mean; the bank must not be reset as a whole; counts are sub-Poissonian (Fano 0.035 one channel, 0.30 all); the integrand must be read from chords (gauge). | Parts A1, B; integrate-and-fire, a sigma–delta modulator; unbiased on the solvable cosine-plus-harmonic problem (supplement X7, fourth addendum); the bank is provisional ontology (Q-SP14); in several particles one bank per bond, not per unpaired world (Prop WC4) |
| [Prop Q12](force_blind_sea.md#94-proposition-q12-the-live-reading-as-the-clocks-input) | 9.4 | Measured: integrators fed by the kernel realise the QLE target with no excess and less noise than Poisson; fed by the live sea reading they converge open loop (1 − corr ∝ 1/ν) but fail closed loop (slope 0.37–0.67 at ν = 64, firing 1.7–1.9 times too often); the busy sea reads low before feedback (shadow 0.68–0.84) and acting costs as much again; at ν = 1 a reader has 0.08 chords. (vi), fourth addendum: a deeper sea at fixed sampling dilutes other unpaired worlds' traffic but not a reader's own (event-made share 0.27/β + 0.14) and leaves the excess firing, so it is no remedy and B stays. | open items Q-SP11 to Q-SP13 |

### Step 24 — [Depletion and excess](sea_depletion.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop V1](sea_depletion.md#2-proposition-v1-admissible-negativity-is-free) | 2 | For deg V ≤ 2 the compensated residual kernel vanishes identically, so free and harmonic evolution make no event and touch no sea pair whatever W is: admissible negativity is free to hold; elsewhere the sea is spent at Γ(x) per unpaired world, so a state's fringes cost too (a cat in a well makes events 1.4 times as fast as one packet). | (a) is Thm G2 of step 17; max abs(K)/max abs(V′) = 1.3 × 10⁻¹⁴ on the mesh (Part A) |
| [Prop V2](sea_depletion.md#3-proposition-v2-the-seas-debt-is-the-negativity-made) | 3 | From a minimal preparation the sea's global debit is at least the growth of the negative mass of W, with equality iff the ensemble stays minimal; the global excess never exceeds M₋(0); unpaired-world inflation is sea debt. | equality is Q8; verified in the minimal ledger to 3 × 10⁻¹², with the transport's own change of the sampled L1 norm booked apart |
| [Prop V3](sea_depletion.md#4-proposition-v3-the-floor) | 4 | Under (F) with the sea at depth βB, E equals the unfloored E bit for bit iff β ≥ λ*, the depth the unfloored run needs; below it the norm stays exact while ⟨p⟩, the energy, the negative mass and the transmission move. Measured λ*: Eckart summit 1.10 (S), 0.65 (S′); Pöschl–Teller well 1.29 (S), 0.76 (S′); emissive realisation higher. | answers Q-SP2: λ* grows with time in the bound well (2.2 to 2.9 by t = 96) and with the reach, as G5's census does |
| [Prop V4](sea_depletion.md#5-proposition-v4-granular-supply) | 5 | The event aperture holds one pair on average at density B (Q9(c)); an integer sea of β pairs per aperture blocks close to e^−β of emissions and moves the expected E by C e^−β, C = 1.4 to 6.8: by 37 to 88 per cent at β = 1. | mean-field expectation; the integer worlds block 0.9 e^−0.55β instead (V6), while the observable follows the mean field where resolved |
| [Prop V5](sea_depletion.md#6-proposition-v5-two-particles) | 6 | Two particles with a pair potential from W_cm ⊗ W_rel, W_cm ≥ 0, minimal ensemble: the joint sea deficit is W_cm times the relative problem's, so entanglement made by the pair potential costs exactly the relative motion's negativity, and the joint λ* (against B²) is at most the relative one. | from M1 and V1; the coupled case is V7 |
| [Prop V6](sea_depletion.md#51-proposition-v6-the-integer-sea-at-the-physical-density) | 5.1 | Measured, integer worlds at ν = 1 (unpaired worlds and sea pairs as points, Poisson sea of β pairs per aperture, paired floored and unfloored worlds): without the floor the worlds reproduce the QLE in mean up to the particle model's baseline; under (F) the share of emissions blocked falls as about 0.9 e^−0.55β, not e^−β, because unpaired-world inflation (f ≈ 0.21, tens of unpaired worlds a world) drains the apertures a parent returns to; the observable's departure follows V4's mean field where resolved (β ≤ 2). | 136 000 worlds on the Eckart summit, 8000 in the well, Kaggle; answers V-SP2; about twelve pairs per aperture to block fewer than one emission in a thousand |
| [Prop V7](sea_depletion.md#61-proposition-v7-two-coupled-particles) | 6.1 | Two particles in the Pöschl–Teller well with a soft Gaussian repulsion, so the centre of mass and the relative motion couple: V2 and V3 hold in four dimensions (their proofs do not use the dimension), and measured λ* against B² is 1.57 (S), 1.31 → 1.86 (S′), 2.74 → 3.98 (emissive) at t = 5 → 12, above the one-body well's 1.29, 0.76, 0.99 in every realisation; the physical density is short in all three by t = 4. | 48⁴ mesh on a T4 (Kaggle); V2 residual below 10⁻⁹, threshold bit for bit at 1.02 λ*; the mesh follows Schrödinger to t = 5 only; answers V-SP1; for (S′) unamended: with collisions at the kernel's rate λ* is 0.20 to 0.54 (V14) |
| [Prop V8](sea_depletion.md#41-pair-collisions-an-amended-s) | 4.1 | Pair collisions move whole pairs, so in any ledger whose events read only the unpaired worlds and the kernel, E, N and f are those of (S′) bit for bit; under a rule that reads the sea, the floor included, they are not, and depth no longer adds a constant. | Q1; max abs(ΔE) = 0 in every run of Part G |
| [Prop V9](sea_depletion.md#42-proposition-v9-a-reversible-sea-cannot-repair-depletion) | 4.2 | A Volterra lattice on the pair density, any signed channel rates, conserves Σ s and Σ ln s on every row, hence the depletion functional Φ = ∫[s − B − B ln(s/B)] ≥ 0; streaming conserves it too, an empty cell stays empty, and the linearisation conserves the L2 deviation. Measured: halves λ* in the well (1.35 against 2.90 at t = 96) but does not bound it. | SymPy (7 rows, 2 channels); Φ constant to 10 digits on a 64-row test; a no-go for reversible sea dynamics |
| [Prop V10](sea_depletion.md#43-proposition-v10-collisions-relax-the-sea) | 4.3 | Under Definition (C) pairs and pair momentum are conserved per event and the collision entropy ℋ = ∫[s ln(s/B) − s + B] never increases (Boltzmann; Horn and Jackson 1972), with equality only for a uniform row; the linear symbol is −4 r_q s̄ (1 − cos qθ)². Measured: λ* stops growing below the physical density in every case run — well 0.251 (kernel rate) and 0.468 (uniform, rB = 1) against 2.902 at t = 96; Eckart 0.275 and 0.376; bound holds down to a tenth of the kernel's rate. | SymPy; one-row conservation to round-off; "every case run" holds at the default reach: at 4π in the well uniform collisions fail (V11); rate law is V-SP9 |
| [Prop V11](sea_depletion.md#44-proposition-v11-the-reach-in-long-runs) | 4.4 | Measured to t = 96 at reaches π to 8π: collisions at the kernel's rate keep λ* below 0.5 on the Eckart summit at every reach (0.425 absorptive first, 0.499 emissive at 8π, against 5.7 and 17 without) and hold the well's absorptive depth at 0.36 at 4π; uniform collisions, whose rate does not keep pace with the events, hold π and 2π but fail at 4π in the well (emissive 6.0 and rising); the emissive deviation keeps creeping under either law. | Kaggle; well beyond 2π limited by the event step (§8.1, V-SP11); answers V-SP9 in part |
| [Prop V12](sea_depletion.md#45-proposition-v12-the-clock-at-a-collision) | 4.5 | The clock at a collision: whole pairs keep each misalignment, exchange gives the products the chord's misalignment with μ₁ + μ₂ = μ_C + μ_D + o 2ξd/ℏ (exact); in step 23's particle model whole pairs keep the sea dark but drop the lock (0.40 → 0.09), exchange keeps neither, and only whole pairs re-locked to the destination row keep dark, lock (0.70) and live reading; an aligned pair that fires and takes a partner from its own row or row n + 2tq realises Definition (C) as a two-body event in detailed balance, a catalysed three-body realisation does not. | SymPy; ν = 32, κ = 0, 2, 6, four seeds (Kaggle); chord-level firing would run 8.6 to 16.2 times the kernel; answers V-SP8 in part; re-locking not derived |
| [Prop V13](sea_depletion.md#52-proposition-v13-collisions-in-an-integer-sea) | 5.2 | Collisions between point pairs keep a Poisson sea Poisson and, in the floored integer worlds, steepen blocking from 0.91 e^−0.55β to about 1.10 e^−0.74β (kernel rate; 1.06 e^−0.72β uniform), about 9.5 pairs per aperture for one emission in a thousand; the column about a parent is 5 per cent short, the aperture on its row 28 per cent, so the deficit is between rows and collisions refill it in part; the observable's departure is unchanged within errors. Without the contact sink a world inflates to 54 unpaired worlds instead of 31 and blocks more; the sea's net debit is (N − 1)/2 either way. | 12 000, 3000 and 4000 worlds (Kaggle); answers V-SP10; the sink's scale is V-SP12 |
| [Prop V14](sea_depletion.md#62-proposition-v14-two-coupled-particles-with-collisions) | 6.2 | Two coupled particles with Definition (C) along the three families' momentum directions: E unchanged bit for bit; λ* against B² is 0.198 (absorptive first) and 0.540 (emissive) at the kernel's rate, against 1.859 and 3.982 without; uniform collisions give 0.342 and 2.379, the latter set by t = 4. | 48⁴ on a T4 (Kaggle); with collisions the physical density suffices for two unpaired worlds as for one |

### Step 25 — [Worlds, particles and clocks](world_clocks.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop WC1](world_clocks.md#34-proposition-wc1-the-phase-clock-belongs-to-the-world) | 3.4 | The P1 clock belongs to the world. World-particle clocks sum to it only without interaction; for a pair potential world-particle clocks either count the interaction Lagrangian twice (each with the whole v) or each wind with a share α_i, and a world-particle's own misalignment winds at α_i U, not U. Clocks split along the Lagrangian's additive sectors (centre of mass, relative motion), not along particles. | (d) added October 2026: no shares give world-particle clocks both the action (α₁ + α₂ = 1) and the Newtonian force (α₁ = α₂ = 1) |
| [Thm WC2](world_clocks.md#52-theorem-wc2-what-a-world-particle-reads) | 5.2 | Pair potential, three readings: the joint chord (W), each world-particle's own chord with the whole v (B1), with v split (B2). B1 agrees with W only at linear order (difference −a₃y₁y₂(y₁ − y₂) + O(y⁵)); B2 reads half the force. B1's relative marginal obeys the QLE with ℏ → ℏ/2 in the residual, exactly; B1 leaves the P-marginal alone and adds 3∂_P²∂_pr ℏ²v‴/24, a centre-of-mass–relative coupling QM lacks. | extends Prop M1 |
| [Cor WC3](world_clocks.md#53-corollary-wc3-what-b1-does-to-a-state-quantum-mechanics-keeps-fixed) | 5.3 | From g(P) ⊗ W_χ: W keeps the product; B1's relative marginal is the ℏ/2 von Neumann evolution of ρ′(a, b) = χ((3a − b)/2)χ*((3b − a)/2); B1 correlates P with the relative motion. Measured: separability 7×10⁻¹⁵ (W) against 0.2 (B1); B1 follows the exact ℏ/2 reference within the mesh's error and sits 0.17–0.18 from QM; Eckart transmission 0.517 (B1) against 0.549 (W) at reach 8π, exact 0.5120 and 0.5441. | — |
| [Prop WC4](world_clocks.md#54-proposition-wc4-banks-live-on-bonds) | 5.4 | For pair potentials the world's residual is a sum of pair-exchange symbols, so a world carries one bank per bond (N(N − 1)/2 for N fully coupled particles), none per world-particle; a three-body term's bank lives on the triple, a general V's on the joint chord. | restates Prop Q11 for several particles (§7.2) |
| [Prop WC5](world_clocks.md#73-proposition-wc5-banks-in-the-world-ensemble-part-c) | 7.3 | Measured with Q11's integrate-and-fire banks (8 seeds, ν = 10⁵ and 10⁶): world banks never move a daughter off its parent's P, world-particle banks always do; each realises its own generator up to the contact sink's bias (B1's cov(P², v) −0.472 ± 0.003 against −0.501 on the mesh at t = 0.25; W's 0.002 ± 0.001 against 0); world-particle banks carry more worlds and heat the unsigned ⟨P²⟩ (76 against 2.1 at t = 1, ν = 10⁵) while the signed marginal stays exact; the sink biases ⟨v⟩ by +0.19 to +0.28 at t = 4 (M9). | — |
| [Prop WC6](world_clocks.md#11-proposition-wc6-a-worlds-history) | 1.1 | Under (E), (S′) as amended in step 24 and (D) read with persistent identity: worlds and their signs are conserved (ΔN + 2ΔS = 0); between events every world-particle is Newtonian while its world is unpaired and inertial while it is dark, its clock winding by P1; at an event positions are continuous and momenta jump only along the event's term (a bond: ±ξ, ∓ξ, total momentum unchanged), moving the members of an aligned pair (emission) or two unpaired worlds (absorption), never the parent; all worlds share one time. | — |
| [Prop WC8](world_clocks.md#81-addendum-worlds-suffice) | 8.1 | Worlds suffice: the compensated symbol on R^6N, every kernel and every bank's integrand is a function of world-clock misalignment rates across chords (ħμ̇ = −[V(X+Y) − V(X−Y)] for two worlds on one row, any lever); world-particle clocks are a redundant decomposition for separable V and cannot be right for shared terms (WC1(d), WC2); so no world-particle phase enters the generator. | — |
| [Cor WC8.1](world_clocks.md#81-addendum-worlds-suffice) | 8.1 | Locality from chords: a chord that moves only the particles of a set A reads exactly the terms of V that involve a particle of A; every other term cancels. | — |
| [Prop WC9](world_clocks.md#82-addendum-three-and-four-particles-in-many-worlds) | 8.2 | Bonds suffice for N particles: with a pair potential and a harmonic trap the compensated residual is a sum over bonds of one function ρ_v(r_b, η_b), η_b = y_i − y_j, the trap contributing nothing; one kernel table serves every bond, a bond event moves (p_i, p_j) by (±ξ_q, ∓ξ_q) and leaves P and the centre of mass alone, and a quadratic v gives no events, its entanglement coming from classical streaming alone. Checked to 1e-14 (N = 3, 4); Moshinsky worlds match the exact purity to 3e-3 with no events; the bond-sum generator on the 4D Jacobi mesh converges to the exact three-particle TDSE as 1/y_max² (purity error at t = 3: −0.117, −0.039, −0.009 at 2π, 4π, 8π). | makes Prop WC4 specific |
| [Prop WC10](world_clocks.md#82-addendum-three-and-four-particles-in-many-worlds) | 8.2 | The contact sink decoheres: it keeps each cell's net weight but replaces the sub-cell shape of W by the majority sign's, removing interference finer than a cell. Measured with three particles: the ensemble's global purity at resolution 0.25 falls below the mesh's (−0.14 at c = 0.35, −0.21 at c = 0.7, t = 3) and the one-body purity falls toward classical streaming; the deficit is independent of Δt and sink frequency, has a nonzero limit as ν grows at fixed cell, and shrinks slowly with the cell. Four particles at ν = 5e4, c = 0.7: the worlds keep 15 per cent of the quantum correction at t = 1 while N/ν reaches 12 by t = 1.5. | sharpens Prop M9, M-SP6; Cor M10; explained by Prop PC2 and remedied in part by K1 resampling, Prop PC6 (step 26) |

### Step 26 — [Population control below the cell](population_control.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem PC1](population_control.md#1-setting-observables-and-the-yardstick) | 1 | The cross-seed estimator: the product of two independently seeded ensembles estimates the purity of the mean ensemble with no variance term; the self estimator with self-pairs removed is unbiased only for independent worlds. Measured, the two differ by at most 0.012 in the global purity. | confirms the step 25 figures |
| [Prop PC2](population_control.md#2-proposition-pc2-what-a-sink-keeps-decides-its-error) | 2 | A sink that keeps a cell's signed moments to order K changes any C^(K+1) observable by at most (4r)^(K+1)/(K+1)! times the largest (K+1)-th derivative times the worlds touched; the contact sink keeps only M0, so its error is first order in the cell. | explains Prop WC10's roughly linear deficit |
| [Lem PC4](population_control.md#3-k1-resampling-and-the-dipole-centre) | 3 | The dipole centre: the unique centre at which a pair of moment R matches the removed worlds' second moment A along R, c'.R = R^T A R / (2 abs(R)^2), c' = (A R − R (c'.R)) / abs(R)^2; a lone pair is returned unchanged, so a dipole moves with the flow instead of being pinned. | — |
| [Prop PC5](population_control.md#4-proposition-pc5-absorption-with-a-tolerance) | 4 | Absorption with a tolerance δ (a daughter realised by removing a world of the other sign within δ): its error is the event's dipole moved by up to δ; measured, the absorbed share stays at 0.31 to 0.44, below the 1/2 of Theorem N3, and the bias is at least that of a contact sink of cell 2δ; matching the event's dipole does not help. | answers the absorptive candidate of WC-SP9 (negative off a mesh) |
| [Prop PC6](population_control.md#5-results) | 5 | Measured, [problem G](world_clocks.md#test-problems-the-moshinsky-harmonic-model-q-and-the-smoothed-contact-interaction-g) at reach 2π against the 4D mesh: K1 at cell 0.7, dipole centre, grid shifted every ten steps, leaves a global-purity deficit of −0.020 at t = 3 and ν = 1e6 (−0.022 at 1e5) against −0.143 for the contact sink at cell 0.35, at N/ν = 1.37 against 1.22; one-body purity −0.012 against −0.082; at ν = 1e6 the deficit shrinks with the cell (−0.099, −0.020, −0.014 at c = 1.0, 0.7, 0.5). | too few worlds per cell make K1 too pure (PC-SP1) |
| [Prop PC7](population_control.md#51-proposition-pc7-retention-and-credited-absorption) | 5.1 | Retention (K1 leaves a fraction of each cell's opposite-sign pairs as unpaired worlds) and paired absorption within the K1 cell, with the first-moment error credited to K1 (mode C) or not (mode W). (a) Mode C followed by K1 keeps every cell's M0 and M1 exactly as emission followed by K1 (checked to 1.4e-13). (b) Measured at cell 0.7, ν = 1e5, t = 3: retention 0.25, 0.5 gives −0.029, −0.046; mode C −0.054 to −0.064 with f = 0.38 to 0.57; mode W −0.206, a contact sink; K1s10 alone −0.022. Above f = 1/2 the K1 step is a net source (Theorem N3). | recorded for completeness; the rule stays K1s10 (Prop PC6) |

### Step 27 — [The flux form and identity](flux_lines_and_identity.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop FL1](flux_lines_and_identity.md#1-extended-phase-space-and-its-forms) | 1 | i_(X_H) vol_E = (−d theta)^n/n!, and d(W (−d theta)^n/n!) = X_H(W) vol_E: Liouville's equation is the closure of the weighted Cartan form. | exact (SymPy, n = 1, 2) |
| [Cor FL2](flux_lines_and_identity.md#1-extended-phase-space-and-its-forms) | 1 | P1's clock is the integral of theta along a world; CA1's chord action is a difference of two such integrals; theta → theta + dF shifts a misalignment by F(x) − F(x'), for a boost the lever of L8. | restatement |
| [Prop FL4](flux_lines_and_identity.md#2-the-wigner-flux-form) | 2 | d Omega_W = (d_t W + div J) vol_E, so the continuity equation is its closure; X_W spans its kernel; dt(X_W) = W, so lines run forward where W > 0 and backward where W < 0. | exact (SymPy, n = 1, 2) |
| [Prop FL5](flux_lines_and_identity.md#2-the-wigner-flux-form) | 2 | The chord-mean current, J_P the Wigner transform of the force averaged along the chord, satisfies continuity exactly, equals the Moyal series current term by term, is the only current with J_X = PW/m vanishing at large P in one dimension, and in any dimension is the mean current of events drawn as straight momentum segments through the parent. | exact (SymPy); (a), (c) and the chord form of (d) proved in Lean; n ≥ 2 uniqueness: Thm FL12 |
| [Prop FL6](flux_lines_and_identity.md#2-the-wigner-flux-form) | 2 | Under the second-order condition dq(X) = (p/m) dt(X), theta(X) = L dt(X); along a line of Omega_W the P1 clock winds at L/hbar per unit time on both sides of a node. | exact (SymPy, n = 1, 2) |
| [Prop FL7](flux_lines_and_identity.md#3-folds-where-lines-turn-in-time) | 3 | A line crossing the nodal set reverses in time and moves there purely in momentum; a birth where J_P^Q.grad_P W > 0, an annihilation where < 0; the halves separate as sqrt(t − t*); no folds for deg V ≤ 2. | 30 of 30 traced turns agree (numerical) |
| [Prop FL8](flux_lines_and_identity.md#3-folds-where-lines-turn-in-time) | 3 | dM/dt = B − A, births minus annihilations across the nodal set; the line picture is minimal at every instant, the equality case of V2. | numerical check to 4.1 and 2.8 per cent rms (well, Eckart) |
| [Prop FL10](flux_lines_and_identity.md#4-identity-rules) | 4 | The three identity rules give the same current; persistent identity is the statement that every fold is closed through the sea; WPMW's current has its folds at its parents, opened by ±xi_q, and its mean is Omega_W of the realised generator. | measured: WPMW's events 5.5 to 69 times the line rule's births |
| [Prop FL11](flux_lines_and_identity.md#11-addendum-what-fixes-the-current-in-more-than-one-dimension-fl-sp1) | 11 | In two or more dimensions continuity fixes only the radial part of the current's multiplier; the momentum-curl-free (smallest) current is not smooth at zero chord; a rotation-covariant tangential addition keeps continuity, smoothness and evenness, so these do not single out the chord mean; continuity with a symmetric derivative leaves no freedom in a polynomial ansatz. | exact (SymPy; Sage, 58 checks, n = 2, 3) |
| [Thm FL12](flux_lines_and_identity.md#11-addendum-what-fixes-the-current-in-more-than-one-dimension-fl-sp1) | 11 | For V of class C² in any finite dimension, the chord mean is the only differentiable multiplier with a symmetric derivative (a gradient in the chord) that satisfies continuity. | proved in Lean (Wpmw.FluxLines.chordMean_unique, commit 639cda6); answers FL-SP1 |
| [Prop FL13](flux_lines_and_identity.md#12-second-addendum-the-lines-as-vortex-lines-of-a-1-form-fl-sp3-one-degree-of-freedom) | 12 | For one degree of freedom Omega_W = d alpha_W, alpha_W = G dt − F dx with F, G the cumulative integrals of W and (p/m) W in momentum, iff d_t F + d_x G + J_P = 0 (the QLE integrated from p = −infinity); the primitive with alpha(d_p) = 0. | exact (SymPy); numerical: built from a cosine-basin run, the remaining component agrees to 4e-9 of max J_P |
| [Prop FL14](flux_lines_and_identity.md#12-second-addendum-the-lines-as-vortex-lines-of-a-1-form-fl-sp3-one-degree-of-freedom) | 12 | For n = 1 the lines of Omega_W are the vortex lines of alpha_W and the extremals of S_W = int alpha_W with fixed ends; S_W needs no parametrisation, so its extremals fold; alpha_W(X_W) = −(W/m) int F vanishes on N, so it gives no clock. | exact (SymPy, Euler–Lagrange); numerical: line through a birth traced both ways agrees to 1.5e-9 |

### Step 28 — [Lines that turn in time](lines_that_turn_in_time.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Lem LT1](lines_that_turn_in_time.md#4-cartans-equations-of-motion-where-and-when) | 4 | On a slice t = const, i_X vol_E restricts to dt(X) mu: a line of a flux form turns in time exactly where the form, seen in the slice, vanishes. The classical form restricts to mu and never turns; Omega_W restricts to W mu and turns on W = 0 where J^Q is not zero. | exact (SymPy, n = 1, 2); restates FL4(c) |
| [Prop LT3](lines_that_turn_in_time.md#8-a-world-with-a-direction-equations-of-motion) | 8 | Equations of motion of a directed world: Hamilton's equations for K = sigma (H + p_t) on K = 0 between turns (lapse sigma; a lapse W cannot fold); at an event P -> 2P' − P about the parent's momentum with sigma kept or flipped, the four choices changing W alike; in the parent's frame a fold reverses sigma and P − P' together; Galilean limit of 2 gamma Y − X. | (b), (c) proved in Lean (Wpmw.DirectedWorlds.four_readings, reflect_boost, fold_smooth_in_parent_frame, commit 7bae5f6); (a), (d) exact (SymPy); reflection law measured at 84 675 births |
| [Prop LT4](lines_that_turn_in_time.md#8-a-world-with-a-direction-equations-of-motion) | 8 | The net crossing of a slice by a directed world depends only on its ends: carriers +1, loops 0; with W(0) ≥ 0 sampled by N0 positons there are exactly N0 carriers and as many loops from the future as negatons at T. | proved in Lean (Wpmw.DirectedWorlds.net_crossing, commit 7bae5f6); measured: 40 000 carriers, 3 275 loops, slice counts exact |
| [Prop LT5](lines_that_turn_in_time.md#13-addendum-a-turn-as-a-moving-mirror) | 13 | A turn as a moving mirror: Delta P = 2(P' − P_in) (hbar k for a single mode), elastic in the parent's frame, Delta T = v'.Delta P in the laboratory, for kinks and folds alike; in (t, x) the parent's line bisects the incoming and outgoing velocities. | proved in Lean (Wpmw.MovingMirror.mirror_elastic, mirror_energy_mass, commit 6c79bc9); measured: reflection law to 9e-16 at 368 795 events |
| [Prop LT6](lines_that_turn_in_time.md#13-addendum-a-turn-as-a-moving-mirror) | 13 | Per unit parent weight the full kernel's turns move the mean momentum at −grad V and the mean kinetic energy at −v'.grad V = −dV/dt along the flight; the compensated kernel's at neither; Delta T varies turn by turn; along a line of step 27 dH/ds = (P/m) J^Q_P. | mean = v'.(mean transfer) proved in Lean (mean_energy); first moments exact (SymPy, Moyal series to hbar^6); measured: +0.320 from events, −0.315 in flight, cosine basin |
| [Prop LT7](lines_that_turn_in_time.md#13-addendum-a-turn-as-a-moving-mirror) | 13 | Pair potential V(x1 − x2): every turn and every line conserves P1 + P2 exactly; Delta T = Delta P1.(v1' − v2'), Galilean invariant, equal in the mean to −dV(r)/dt. | proved in Lean (pair_force_cancel, two_body_energy, rel_velocity_boost); kernel support exact (SymPy); measured: P1 + P2 unchanged to 12 digits |

### Step 34 — [The quantum residual in a Husimi ensemble](quantum_residual.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop QR1](quantum_residual.md#1-two-laws-two-kinds-of-orders) | 1 | The QLE has only odd orders in the momentum derivative, the rule for the amplitude of worlds has all; in odd order r the coefficients differ by 2^(r−1). | exact (SymPy to order 5) |
| [Prop QR2](quantum_residual.md#2-the-exchange-is-forced) | 2 | Drift p/m, the kinetic clock, linearity and action at one position, with the condition that one Husimi ensemble without zeros stays one, fix the law: F = U(q + s) − (hbar^2/2m) g''/g, hence Newton's force, the exchange R_kappa and Schrödinger's equation. | proved in Lean (kinetic_cancels, exchange_forced, exchange_is_remainder, commit 32030f3); converse of Prop HW2 |
| [Prop QR3](quantum_residual.md#3-each-order-repairs-the-one-before) | 3 | Each order of the exchange repairs what the order before does to D Phi = 0; cut off after order r the rate is V^(r+1) s^r/r!. Newton alone is enough only for V'' = kappa, and no odd part only for V''' = 0. | (c), (d) in Lean (no_exchange_quadratic, no_odd_quadratic); (a) SymPy to order 6; measured in Part B |
| [Prop QR8](quantum_residual.md#what-the-density-alone-can-tell) | 3 | For a density n > 0 on a region without holes a clock with D Phi = 0 exists exactly where the second condition of Van Herstraeten and Chabaud, M_2[n] = 0, holds: the density decides whether clocks can exist. | proof in the note from OW17; identity in SymPy; measured in Part B |
| [Prop QR4](quantum_residual.md#4-the-residual-belongs-to-pairs) | 4 | The half chord of the QLE is half the separation of a pair of worlds plus the displacement of the partner; the residual splits exactly into shares of the clocks, Newton's forces, the even and the odd part, and kappa cancels. | splitting in Lean (pair_split), the rest in the note from OW6; corrects HL (supplement) and step 33 §3 |
| [Prop QR5](quantum_residual.md#5-who-carries-it) | 5 | Direct shares: for a cubic potential that of the odd part is zero; for a stiff partner the clocks carry the whole residual, with corrections of order sigma^2 that cancel. | (a) in Lean (odd_average_zero); (b) SymPy to degree 6; measured in Part C |
| [Prop QR6](quantum_residual.md#6-the-force-on-one-world) | 6 | Force on a world: exact to third order; to leading order in all orders −V'(q + sbar) + kappa sbar, with sbar = −hbar times the momentum gradient of the clock. | (b) SymPy; (c) leading order only, correlation 0.97 to 0.997 in Part D |
| [Prop QR7](quantum_residual.md#8-two-nuclei-and-a-bond) | 8 | Two particles and a bond: its exchange can be realised by opposite pushes; a harmonic bond in a matching trap leaves a product state a product. | proof in the note; Morse bond with the parameters of H2 in Part E |

### Step 33 — [Husimi worlds](husimi_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop HW2](husimi_worlds.md#2-the-husimi-ensemble) | 2 | Every potential preserves a Husimi ensemble: for any packet that keeps its shape, and for a Gaussian as the analyticity condition D Phi = 0, any deviation from which is constant in norm. | proved in Lean from the commutators (partner_lowering, packet_kept, husimi_kept, commit 0b441f9); SymPy to degree 5 |
| [Prop HW3](husimi_worlds.md#3-the-inter-world-force-and-the-clock) | 3 | For a potential at most quadratic: the inter-world force is hbar (V'' − kappa) times the momentum gradient of the phase, and the clock runs at L/hbar plus (hbar/2)(V'' − kappa)(gradient squared + curvature of sqrt(n) over sqrt(n)). | proof in the note; clock in Lean (clock_along_path); SymPy for two coordinates; phases right to 1e-8 at t = 500 (Part C) |
| [Prop HW4](husimi_worlds.md#4-a-gas-with-negative-pressure) | 4 | For a pure state and a Gaussian packet the inter-world force is −(1/n) dP/dq with the effective pressure P = (V'' − kappa) sigma^2 n; in free flight P = −(1/2) hbar Omega n, driving worlds towards higher density. | from HW3 and OW17; pressure_free in Lean |
| [Prop HW5](husimi_worlds.md#5-oscillators) | 5 | In a ground state of frequency omega worlds orbit with the frequency sqrt(omega Omega), Omega the partner's; the same about the mean of a coherent state. | proof in the note, its algebra in Lean (ground_state_turns); measured in Part E |
| [Prop HW6](husimi_worlds.md#6-time-of-flight-and-borns-probabilities) | 6 | After a long time of flight the relative frequencies of m q/t are Born's probabilities for the momentum in a Husimi ensemble; for non-interacting worlds (kappa = 0) they remain convolved with the momentum density of the packet. | proof in the note from OW15; measured in Parts B and C |
| [Prop HW7](husimi_worlds.md#7-does-the-result-of-a-single-world-converge) | 7 | In the far field a world moves by Newton's law in ln t in the potential −(hbar/2 sigma)^2 ln of Born's density of the momentum: its result does not converge, though the distribution does. | asymptotic; equations of motion in Lean (far_field_place, far_field_velocity); measured in Part D |
| [Prop HW8](husimi_worlds.md#8-two-particles-without-a-force) | 8 | Two particles without a force between them: the marginal of one never depends on what is done to the other (no signalling); the inter-world force on one is independent of the other in every world only for a product state (kappa not V''). | proof in the note; measured in Part F |

### Step 32 — [Opposite worlds](opposite_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop OW1](opposite_worlds.md#2-can-particles-carry-parity) | 2 | Along Newton's path the parity about the moving point changes at the rate (2i/hbar) <R Pi>, with R the part of V odd about the point, less the force. | proof in the note, its algebra in Lean (odd_rate, commit 8ad8357); measured in Part B4 |
| [Prop OW2](opposite_worlds.md#2-can-particles-carry-parity) | 2 | If one flow carries W for every state, with or without a factor, then the third derivative of V is zero. | proof in the note, its core in Lean (flow_kills_cube, third_derivative_cube) |
| [Prop OW4](opposite_worlds.md#4-the-rule) | 4 | For every V, Phi obeys Newton's motion, clocks at the rate L/hbar, and an exchange R_kappa(q, i hbar d_p) between worlds at one position. Conversely any such Phi gives a W that obeys the QLE. | SymPy to degree 6, Maple for any V, kinetic part in Lean (kinetic_split) |
| [Cor OW5](opposite_worlds.md#4-the-rule) | 4 | R_kappa = 0 when V is quadratic with curvature kappa, or linear with kappa = 0: no exchange. | proved in Lean (remainder_quadratic) |
| [Prop OW6](opposite_worlds.md#5-reading-parity) | 5 | With an even partner packet, the parity at Z is the overlap of Phi with itself at exactly opposite places, and p_± are the bright and dark outputs of these pairs. | proved in Lean (amplitude_halfTurn); explains RP9 |
| [Prop OW7](opposite_worlds.md#6-the-law-of-exchange) | 6 | Number flows between two groups as sqrt(n_i n_j) times the sine of the angle between their clocks, and their clocks turn as its cosine; the number at each position is conserved. | proved in Lean (weight_rate, flow_antisymm, total_weight, flow_sine, clock_cosine); a reason for it is OW-SP3 |
| [Prop OW8](opposite_worlds.md#7-two-tips-of-a-chord) | 7 | Without exchange the clocks of a pair drift apart by the chord action of CA1; with the area of a triangle this is equation (21) of Rios and Ozorio de Almeida (2002). | (21) proved in Lean (rios_ozorio_21) |
| [Prop OW9](opposite_worlds.md#9-what-one-world-does) | 9 | Worlds moved by Newton and by pushes that keep their order in momentum, or by jumps at Bell's rates, stay distributed as their number. | proof in the note; net of the rates in Lean (jumps_both_ways); measured in Part F2 |
| [Prop OW10](opposite_worlds.md#10-more-than-one-particle) | 10 | The same holds for N particles, with exchange at one configuration. | proof in the note; two particles measured in Part H |
| [Prop OW12](opposite_worlds.md#16-addendum-worlds-that-own-their-clocks) | 16 | With Newton and pushes, worlds at one place have always been together, and a clock that turns with the phase of its company keeps the right reading. | proof in the note; measured in src/study_own_clocks.py, set C |
| [Prop OW13](opposite_worlds.md#16-addendum-worlds-that-own-their-clocks) | 16 | The exchange does not pull clocks into step: an error stays as it is, or sqrt(n) times it does under the cosine law with the clock's own reading. | proved in Lean (own_clock_error, error_times_root, commit 5babcbe); measured in set N |
| [Prop OW14](opposite_worlds.md#10-more-than-one-particle) | 10.3 | The parity of some of the particles is read from pairs of worlds whose world-particles of those kinds are opposite and whose other world-particles are at the same place. | proof in the note; the step for single worlds in Lean (packet_halfTurnOn, commit 65d9998); measured with 3000 worlds |
| [Prop OW15](opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function) | 17.1 | At every time the density of worlds is W smoothed by the Wigner function of the partner packet (Husimi's function for a Gaussian); its marginal and its current are rho and j blurred by the packet. Not for an amplitude that is not a product. | known for the function (Royer 1985, (8)); proof in the note, a step in Lean (current_real_packet, commit d74fc99); measured in demo_density_of_worlds.py, Parts B, D |
| [Prop OW16](opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function) | 17.2 | In Royer's well with the partner's stiffness, the chance of the lowest level is the number of worlds n, and all levels with alternating signs give (h/2)W; so (h/2)W >= 2n - 1, and W < 0 only where n < 1/2. | the two equations are Royer's (1985); bound proved in Lean for finitely many levels (parity_ge); measured in Part C |
| [Prop OW17](opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function) | 17.3 | For a pure state and a Gaussian packet the slopes of ln n fix the slopes of the clock. | known (García de Polavieja 1996, (7) and (8); signal processing); proof in the note, its steps in Lean (window_analytic, clock_from_number); one state in SymPy; measured in Part B |
| [Prop OW18](opposite_worlds.md#17-addendum-the-density-of-worlds-is-husimis-function) | 17.4 | Counting worlds by the place of a pointer moved by G x gives rho with a blur of variance proportional to 1/G^2. | known (Drummond and Reid 2020, Friederich 2021); proof in the note; random numbers in Part E |

### Step 31 — [Leaning worlds](leaning_worlds.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop LW4](leaning_worlds.md#3-the-rule-drift-and-push) | 3 | A push keeps one world at every site and conserves the sum of votes plus twice the remainders in each column; the changes made in a word follow its gains to within one, as long as no word is full. | (b), (c) proved in Lean (push_conserves, flips_track, remainder_le_half, commit 7b94f11) |
| [Prop LW5](leaning_worlds.md#4-what-is-owed-and-to-whom) | 4 | If votes plus twice the remainders make the flow, a push changes these totals in a way that does not depend on which answers change. | proved in Lean (flips_invisible, commit 4fb728c) |
| [Prop LW7](leaning_worlds.md#5-leaning) | 5 | With a leaning worth half an answer a world has four evenly spaced values; a step up adds 1 and changes the answer iff the world says no and leans to yes. | proved in Lean (rung_stepUp, answer_changes, commit 32c5414) |
| [Prop LW8](leaning_worlds.md#7-the-alternative-permanent-answers) | 7 | Half the quantum current carried by yes worlds one way and half by no worlds the other gives the QLE as the difference and keeps the total at 2/h. | proved in Lean (cur_diff, cur_sum, commit 8fb8f85) |
| [Prop LW9](leaning_worlds.md#7-the-alternative-permanent-answers) | 7 | With permanent answers the quantum force on a world is finite except where the state is exactly even or odd about that point. | proved in Lean (force, dens_pos, commit 8fb8f85) |
| [Prop LW11](leaning_worlds.md#72-for-long-times-its-filling-fails) | 7.2 | Under the force of LW9 an uneven filling is carried along and squeezed, and nothing restores it. | proved in Lean (uneven_net, uneven_sum, commit cebd229); measured: permanent answers fail in a double well at depth 1 and hold for two periods at depth 2 |

### Step 30 — [Interacting lines](interacting_lines.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop IL1](interacting_lines.md#4-the-push-and-the-equations-of-motion) | 4 | The momentum current at P is the push strength Theta_V(X, xi) times the net number of worlds at X within xi of P, summed over half-widths; for slowly varying W it is −V' W + (hbar²/24) V''' d_P² W. FL5(d) read from the side of the world that is pushed. | proved in Lean (straddle_deriv, flux_divergence, commit fb12904); transform and limit exact (SymPy; Gaussian in Maple) |
| [Prop IL3](interacting_lines.md#4-the-push-and-the-equations-of-motion) | 4 | If a continuum of worlds obeys IL2 and none has an end inside 0 < t < T, W satisfies the QLE. | proof in the note |
| [Prop IL5](interacting_lines.md#5-the-rule-for-finitely-many-worlds) | 5 | The four realisations of a crossing change the net counts alike and the expected counts obey the lattice QLE at any population; each cell keeps one sign and the population is the least its net counts allow; a pair is born iff the donor has no positon and the receiver no negaton. | proved in Lean (cross_net, cross_single, cross_minimal, cross_birth, flux_divergence, commit fb12904), except linearity of the expectation; measured: births equal the exact fold flux on step 29's model |
| [Prop IL6](interacting_lines.md#6-why-the-no-go-results-do-not-apply) | 6 | The rule meets neither RL3's hypothesis (a rate fixed by a world's own position) nor step 2's (degree two or more); for one mode its flux between neighbouring cells, −kappa (W_k + W_(k+1)), is the net flux of the four actions. | (b) proved in Lean (four_actions_flux, commit fb12904) |

### Step 29 — [A rate law in τ](rate_law_in_tau.md)

| ID | § | Says | Standing |
|---|---|---|---|
| [Prop RL1](rate_law_in_tau.md#2-the-flux-the-turns-must-carry) | 2 | The QLE quantum term is the momentum divergence of chord transfers Phi(P'+xi -> P'-xi) = Theta(X, xi) W(P'): linear in W at the midpoint, with no factor for the density at the departure point; by LT3(b) the turns must carry it. | exact (SymPy, lattice single mode) |
| [Prop RL2](rate_law_in_tau.md#4-read-backward-a-history-needs-a-density) | 4 | Read in tau, a backward piece of a history generated in laboratory time meets its turn with Kolmogorov's hazard h = b/n_- (event density over backward-piece density); on the lattice h = gamma [n+(j-1) + n-(j+1)]/n-(j), which depends on the state. | exact (Kolmogorov reversal; SymPy); measured: Monte Carlo in tau reproduces W to noise |
| [Thm RL3](rate_law_in_tau.md#3-one-rate-per-world-cannot-carry-it) | 3 | No one-body jump rule, with any generators for forward and backward pieces, reproduces the single-mode term: closure forces G+ = A, G- = -A, and A, odd with zero diagonal, is not a generator with either sign. The one-body complement of step 2's no-go lemma. | proved in Lean (Wpmw.RateLaw.no_one_body_rule, commit 5168754, 9 Dec 2026) |
| [Prop RL4](rate_law_in_tau.md#5-where-the-missing-information-can-live) | 5 | A turn rate in tau needs the backward-piece density at the turn; it can come from a solved density (mean-field), the future (a two-time problem) or a reservoir of pinned density (a local two-body rule). | argument; covers one-body rates and two-body encounters only; step 30 adds a fourth source, the other worlds counted (Prop IL1) |
| [Prop RL5](rate_law_in_tau.md#6-a-sea-of-hairpins) | 6 | Against a sea of hairpins of depth s: mass action (rate Theta/s per pair) has the local hazard Theta c/s and error (H - s)/s; catalyst-initiated (rate Theta per unpaired world) is exact iff the depth exceeds the deepest deficit, but its hazard Theta c/H needs the actual count. | exact flux formulas (SymPy); measured: mass-action error slope -1.03 in d, catalyst-initiated exact above d* = 0.29 |

## 5. No-go and negative results

Results that say something cannot be done. Each is as valuable as a positive result, and several are the reason a later step exists.

| Where | What it rules out | Escape or consequence |
|---|---|---|
| Step 2 — [no-go lemma](four_rule_microdynamics_equivalence.md#62-the-mediation-is-relocated-not-eliminated) | Collision rates that are pairwise mass action (degree 2 or more in the occupancies) cannot give the linear QLE generator. | Needs a species whose density is pinned: the sea (step 3). |
| Step 4 — [Thm 2](phase_resonance_microdynamics.md#6-theorem-2-no-go-phase-blindness-cannot-be-linear-in-the-potential) | A phase-blind event rule cannot be linear in the potential. | Phase is necessary there; Y1 shows the compensated kernel is not covered. |
| Step 6 — [Cor R2.1](relational_pairing_and_carrier_lock.md#3-the-obstruction-a-free-carrier-per-pair) | An all-pairs relational average with a private carrier per pair vanishes as 1/B. | Postulate (S), then permanent pairing (step 7). |
| Step 6 — [Prop R5](relational_pairing_and_carrier_lock.md#8-correction-the-indexed-sea-is-a-consumable-resource) | Under indexed permanent partnership a pair mediates once: the sea is consumable (short by about 770 times). | Arithmetic stands; the inference R5.1 is retracted in step 7. |
| Step 7 — [no-go for lone hoppers](permanent_pairing_density_matrix.md#4-one-leg-hops-derive-the-stencil-and-the-mediated-counting) | Lone-particle hopping with position-only rates has irreducible spurious diffusion. | Pairs, not lone hoppers. |
| Step 9 — [Prop P4](position_pair_ladder.md#7-proposition-p4-two-obstructions), [Prop P5](position_pair_ladder.md#8-proposition-p5-resource-arithmetic-and-the-rate-comparison) | No positon-only sea in the position representation; the vertex rate has no continuum limit. | The observable sector still works (P7); the coherence sector does not. |
| Step 10 — [Prop B1](fourd_microdynamics.md#31-the-joint-sea-is-a-product-sea-but-the-shift-is-not-a-product), [Prop B2](fourd_microdynamics.md#32-the-sixteen-channels-lift-and-the-sea-stops-being-optional) | A joint sea is not a product of seas; excess–excess collisions vanish for N above 1. | The sea is the only collision partner. |
| Step 10 — [Thm C1](fourd_microdynamics.md#42-theorem-4-loses-its-uniqueness) | The exchange vertex is not unique in d of 2 or more. | Swap must be postulated (open item 1). |
| Step 11 — [Thm O1](open_position_space.md#2-the-wigner-kernel-has-no-position-envelope) | No absorbing layer can cure the escape of worlds: the kernel modulus is flat in position. | Horizon on the separation, not on position. |
| Step 11b — [Thm E7](reach_energy_coupling.md#7-a-polynomial-potential-has-no-jump-measure-at-all) | A polynomial potential has no jump measure on the open line. | A reach must be imposed. |
| Step 11b — [Thm E8](reach_energy_coupling.md#8-what-the-reach-buys-and-what-it-costs) | The compensated residual budget diverges with the reach for every V with V′ not zero. | Reach is a regulator (G5). |
| Step 12 — [Thm I4](interworld_coupling.md#4-theorem-i4-the-moyal-series-is-the-separation-expansion) | Harmonic and inverted-harmonic potentials have no jump channel; a coupling linear in Y is exactly classical. | Such potentials cannot exercise the hop channel; the Eckart barrier (step 15) is the first open-line test that does. |
| Step 13 — [Thm D0](species_sectors_and_annihilation.md#2-theorem-d0-the-two-ensembles-have-no-carrier-correspondence), [Prop U1](species_sectors_and_annihilation.md#7-proposition-u1-why-a-quadratic-channel-is-unavoidable) | No carrier-level map between the Wigner and density-matrix ensembles; no unravelling linear in the ensemble is L1-stationary. | Separate derivations per ensemble; stabiliser outside the linear class (S1). |
| Step 14 — [Thm C5](compensated_liouville_splitting.md#6-the-ring-as-a-diagnostic) | A ring cannot test the reach condition: the residual vanishes only for constant V. | Open-line test problems (steps 15, 19). |
| Step 14 — [Thm C9](compensated_liouville_splitting.md#31-the-residual-has-no-hop-rate-on-the-momentum-lattice) | No compensated member is a finite-range lattice rate law. | The momentum lattice survives only as a transfer spectrum (CLS3, CLA5). |
| Step 15 — [Cor K1.1](eckart_barrier_compensated.md#2-theorem-k1-the-reach-ceiling-is-the-analyticity-strip) | A reach-limited lattice cannot resolve the Eckart barrier's own momentum scale. | Sharpened in Z4; open as K-LS2 and CLA7. |
| Step 16 — [Thm S4](sea_population_equilibrium.md#5-the-emissive-unravelling-fails), [Thm S5](sea_population_equilibrium.md#5-the-emissive-unravelling-fails) | The emissive unravelling relocates the sea without bound; throttling by occupancy breaks the QLE. | Absorptive unravelling (S6–S9). |
| Step 17 — [Thm G2](compensated_ontology.md#3-g2-the-demographic-channel-is-empty-for-quadratic-hamiltonians) | For quadratic V creation and annihilation do nothing, yet the theory is quantum. | Admissibility (A) carries the rest (G3). |
| Step 17 — [Prop G3.1](compensated_ontology.md#5-postulate-a-is-independent-and-the-violated-inequality-is-the-wigner-bound), [Thm G4](compensated_ontology.md#6-g4-streaming-alone-leaves-the-admissible-set) | (A) cannot be derived from (S) + (D); (S) alone leaves the admissible set. | (A) is a separate postulate; the residual channel does kinematic work. |
| Step 18 — [Thm N6](stochastic_ledger.md#7-theorem-n6-transport-is-the-local-regulator) | Recombination cannot regulate the local ledger. | Transport does. |
| Step 19 — [Thm Z4](soft_core_coulomb.md#4-theorem-z4-the-softening-threshold) | An unsoftened atom cannot live on a uniform reach-limited crystal. | Non-uniform lattice (Z-LS1), deferred. |
| Step 20 — [Thm Y5](dark_sea_and_worldline_identity.md#6-theorem-y5-two-clocks-force-piecewise-worldlines), [Thm Y6](dark_sea_and_worldline_identity.md#7-theorem-y6-who-crosses-the-barrier) | World conservation with no momentum change makes the residual channel inert; tagged crossing tracks neither classical nor quantum transmission. | Kinks (piecewise worldlines) or birth and death; tunnelling is a statement about E, not identity. |
| Supplement — Prop T3 (takabayasi_1954_stochastic_picture) | The residual generator is never a one-body Markov jump generator (cited in the splitting note §2.2). | Signed ensemble. |
| Step 22 — [Thm L7](sea_phase_reference.md#7-theorem-l7-the-dephasing-of-a-locked-sea) | Reading the compensated kernel off the dephasing of a sea that streams under its own forces: it measures the partners' accelerations, not the parent's, and gets the quantum correction wrong by a factor of about −2. | Read the partner clocks with the parent's momentum as the lever: [Thm L8](sea_phase_reference.md#8-theorem-l8-the-readers-frame), which answers L-SP1. |
| Step 22 — [Prop L2](sea_phase_reference.md#2-proposition-l2-contact-noise-and-the-measure) | Generating kernel weights by sampling sea contacts impulsively: unbiased, but about 10⁵ contacts per unit time are needed. | Phase accumulated continuously along worldlines (§3). |
| Step 23 — [Prop Q10](force_blind_sea.md#92-proposition-q10-crossings-realise-events-but-cannot-trigger-them) | Triggering absorptions by crossings of unpaired worlds: mass action, so E is no longer closed. | The parent's reading triggers; crossings realise (Q11). |
| Step 23 — [Prop Q12](force_blind_sea.md#94-proposition-q12-the-live-reading-as-the-clocks-input) | Driving the integrators by the sea's own live reading, closed loop: half the target at best, with excess firing; at the physical density the reading is critically sampled. | Mesh-fed integrators work; Q-SP11 to Q-SP13. |
| Step 24 — [Prop V9](sea_depletion.md#42-proposition-v9-a-reversible-sea-cannot-repair-depletion) | A reversible (Volterra) dynamics of the pair density repairing sea depletion: it conserves the depletion functional Φ, and an empty cell stays empty. | A dissipative one: pair collisions with detailed balance (V10). |
| Step 24 — [Prop V4](sea_depletion.md#5-proposition-v4-granular-supply) | A sea at the physical density B that is a strict integer supply: one pair per event aperture blocks about e⁻¹ of emissions and moves E by 37 to 88 per cent. | The sea is a ledger, not a supply, or a supply deep enough to hide (seven to nine pairs per aperture for a part in a thousand in E; about twelve to block fewer than one emission in a thousand, V6). Two coupled particles need more (V7). |
| Step 24 — [Prop V12](sea_depletion.md#45-proposition-v12-the-clock-at-a-collision) | Pair collisions realised as catalysed three-body events (a third pair fires the kernel, two others donate): no allocation gives zero flux on a uniform row, and absorptive first clumps the sea. Also a chord firing its own event one for one, which runs 8.6 to 16.2 times the kernel. | A two-body sea reader: the firing pair moves itself and one partner (V12(c)); the kernel is the chords' interference sum, not their gross count. |
| Step 24 — [Prop V11](sea_depletion.md#44-proposition-v11-the-reach-in-long-runs) | Uniform pair collisions, at a rate that does not grow with the event rate, bounding the sea's depth at large reach in a bound system. | Collisions at the kernel's rate, which keeps pace by construction. |
| Step 25 — [Thm WC2](world_clocks.md#52-theorem-wc2-what-a-world-particle-reads), [Prop WC4](world_clocks.md#54-proposition-wc4-banks-live-on-bonds) | A bank (or reading) owned by a world-particle cannot realise a pair potential's residual beyond linear order, under any split of the interaction between particle clocks. | Banks belong to the world's bonds; readings to the world's joint chord. |
| Step 25 — [Prop WC1](world_clocks.md#34-proposition-wc1-the-phase-clock-belongs-to-the-world)(d), [Prop WC8](world_clocks.md#81-addendum-worlds-suffice) | Clocks owned by world-particles that both sum to the world's action and read the Newtonian force, for any potential with a shared term. | The world clock, read across joint chords, gives both; world-particle phases are dropped from the ontology. |
| Step 25 — [Prop WC10](world_clocks.md#82-addendum-three-and-four-particles-in-many-worlds) | Population control by contact annihilation on cells of the relative phase space, as a route to the generator's dynamics: at a fixed cell the deficit in entanglement does not vanish as ν grows, and the cost of refining the cell is exponential in the relative dimension. | A rule that conserves W below cell resolution, or a resolution test (the global purity at fixed resolution) in every run (WC-SP9). |
| Step 26 — [Prop PC5](population_control.md#4-proposition-pc5-absorption-with-a-tolerance) | Absorption off a mesh, with a tolerance δ, as population control: the absorbed share stays below one half, so the population grows, and the bias is at least that of a contact sink of cell 2δ; dipole matching does not remove it. | K1 resampling (Prop PC6); exact absorption needs partners on the targets, as on a mesh (PC-SP4). |
| Step 26 — [Prop PC7](population_control.md#51-proposition-pc7-retention-and-credited-absorption) | Leaving part of each cell's opposite-sign population to absorption, with K1 correcting the first moment (retention, credited absorption within the cell): f passes one half but the deficit more than doubles; uncredited, it is a contact sink. | K1s10 alone (Prop PC6). |
| Step 29 — [Thm RL3](rate_law_in_tau.md#3-one-rate-per-world-cannot-carry-it) | A rule with one rate per world (one-body jump generators for forward and backward pieces) cannot give the single-mode term. | With step 2's lemma: the rate must be linear in a mediator; read in tau it then needs a density (Prop RL2) unless a sea is pinned (Prop RL5). |
| Step 32 — [Prop OW2](opposite_worlds.md#2-can-particles-carry-parity) | Worlds that carry the parity about their own place unchanged, along any flow that is the same for every state, unless the third derivative of V is zero. | They carry a clock, and exchange at one position (Prop OW4). |
| Step 34 — [Prop QR3](quantum_residual.md#3-each-order-repairs-the-one-before) | An exchange without its odd part, or none at all, that preserves a Husimi ensemble in an anharmonic potential. | The full exchange, which QR2 shows to be the only one. |

## 6. Corrections and retractions

What each note corrected in an earlier statement, most of which the earlier statement does not record. The earlier rows in §4 carry a matching *Standing*.

| Note | Corrects | What changed |
|---|---|---|
| Step 2 | its own reconstruction from page 3 of 4 of the slide deck | Page 4 (Aug 2026) confirms it, including the centre-indexing: the symmetric member is the intended one, open item 1 is closed, and the slide-indexed member of §4(c) is not what was intended. The claim that momentum and energy balance determine the rates is audited in supplement/four_action_foundations.md §1. [§0](four_rule_microdynamics_equivalence.md#0-status-and-provenance). |
| Step 4 | step 3 (superelastic reading of the hop channels) | Superseded; open items 1, 3, 5 of step 3 advanced. See the update in [§12](sea_dressed_microdynamics.md#12-open-items). |
| Step 5 | its own first statement of the exchange rule | Roles of particle and struck partner had been reversed; settled by demo Part C. [§4.3](phase_alignment_microdynamics.md#43-a-caveat-on-translating-to-row-indices). |
| Step 6 | algorithm spec §2.2 (stored partner index); its own first revision | Partnership is not a carrier of state (R1); index arithmetic corrected July 2026; consumable-sea defect recorded. [§0](relational_pairing_and_carrier_lock.md#0-status-and-provenance), [§8](relational_pairing_and_carrier_lock.md#8-correction-the-indexed-sea-is-a-consumable-resource). |
| Step 7 | step 6 | Retracts two inferences, not calculations: 'pairing adds no information' (from R1) and Cor R5.1. Makes (S) unnecessary. [§0](permanent_pairing_density_matrix.md#0-what-this-note-inherits-and-retracts). |
| Step 8 | the revised algorithm spec, and step 5 Cor 4.2 | Five corrections: ladder climbing is leg-local; the sea–sea channel is not optional; the erase amplitude; the parity claim; Cor 4.2 holds for the exact (K3) channel only. [§0](coherence_ladder.md#0-what-this-note-inherits-retracts-and-corrects). |
| Step 9 | density_matrix_microdynamics_algorithm.md §2.3, §3–4, §7.1, §0 | A uniform bound does exist on the lattice; the pair-Bohm machinery is unnecessary; the position-side sign problem is structurally irremovable. Also: self-conjugate particles are not the movers. [§0](position_pair_ladder.md#0-what-this-note-inherits-retracts-and-corrects). |
| Step 10 | the 4-D supplement §6; step 2 §6.1; step 5 Thm 4 | Table organised along the wrong axis (mode wavevector decides); hop channel is a particle–particle exchange for pair-potential modes; Thm 4 is unique only in d = 1. [§0.1](fourd_microdynamics.md#01-corrections-recorded-here). |
| Step 11 | inverted_pair_barrier.md §7 item 4; two algorithm specs | No absorbing layer is needed (retracted); the box is one of three sources of the momentum quantum; the K-fold sub-lattice refinement interleaves copies. [§0](open_position_space.md#0-what-this-note-inherits-retracts-and-corrects). |
| Step 11b | step 11 Def (R), §3.2, §4.1 | Reach is a period, not an aperture; a commensurate sharp window is exact; the three mechanisms are one. Closes open items 1 and 4 of step 11; its own first draft's energy coupling is withdrawn. [§0](reach_energy_coupling.md#0-what-this-note-settles-retracts-and-corrects). |
| Step 12 | the hypothesis that prompted it | No non-linear interworld force is needed; the apparent four-wave mixing is the bilinearity of ρ. Corrects nothing in the repository. [§0](interworld_coupling.md#0-what-this-note-inherits-supplies-corrects-and-concedes). |
| Step 13 | supplement §7.4(ii), N1 (naming and mean-field inference), §6; its own earlier version | Anonymous annihilation is licensed (D5.1); the outward action is defocus; admissibility of the shift is D2. Replaces the earlier step 13 (species_phase_duality); the earlier Cor D4.1 is withdrawn. [§0.4](species_sectors_and_annihilation.md#04-what-this-note-corrects-elsewhere). |
| Step 14 | the previous revision (commit 71d6dce); the prompting question's framing | Inter-mode cancellation exists on a ring, not on the open line; negativity of W is not the sharp criterion of quantumness. TV table is grid-dependent (algorithm §4.4). [§0](compensated_liouville_splitting.md#0-what-this-note-inherits-and-corrects). |
| Step 15 | splitting §5.1; Thm C6 | For an exponential tail the reach rescales the interaction profile (K2); the Coulomb ceiling is a special case of K1. [§0.4](eckart_barrier_compensated.md#04-what-this-note-corrects), [§3](eckart_barrier_compensated.md#3-theorem-k2-the-far-field-and-an-erratum). |
| Step 16 | its own figures; Thm S7 (later) | Two demo defects (transport in x only; kernel ordering) repaired after the fact; then S7's f = 1/2 recognised as the sinkless case and S-SP3's argument withdrawn. [§0](sea_population_equilibrium.md#0-what-this-note-settles-and-what-it-corrects). |
| Step 17 | the slogan 'no new physics' | The correct slogan is 'no new force': (A) is non-dynamical and not derivable from (S) + (D). [§0](compensated_ontology.md#0-what-this-note-settles-and-what-it-corrects). |
| Step 18 | S7; S-SP3; the informal reading of κ | f = 1/2 is a special case (N3); the sign-change argument fails; recombination does not hold the local population steady (N6). [§0](stochastic_ledger.md#0-what-this-note-settles-and-what-it-corrects). |
| Step 19 | K7's 'exact zeros' (a gloss, not an error) | Nodes of V‴ are not nodes of Γ at finite reach; K-LS7 should carry a depth. [§2](soft_core_coulomb.md#2-theorem-z2-the-nucleus-is-dark-and-the-ring-survives). |
| Step 20 | Eckart §8.3; step 18 §1; step 5 §6; demo_emission_and_absorption.py | Individual crossing happens under piecewise worldlines; 'diffusion identically zero' holds only under birth and death; dark creation is a rule, not a consequence; the population clamp breaks E. [§0](dark_sea_and_worldline_identity.md#0-what-this-note-settles-and-what-it-corrects), [§8](dark_sea_and_worldline_identity.md#8-a-defect-in-the-mean-field-demo). |
| Step 21 | step 18 N4, N5; step 16 S9; step 10 C4 (transfer only) | The availability closure does not describe the ledger under real streaming (M7); S9's attractor is reached only after the population fills its reachable cells (M5, M6); step 10's transverse freedom is visible in the compensated layer (M8). [§0](fourd_compensated_ledger.md#0-what-this-note-settles-and-what-it-corrects) |
| Supplement R-SP5 | step 11b was missing from the ladder | Resolved: added to the ladder as step 11b in the same patch as this index. |
| Step 22 | step 20 §2 and abstract (Y1 wording); step 20 §6 (the two recombinations) | The ladder μ is not 'integrated out' into the kernel: the kernel holds the potential's rule for winding it, and arg ρ survives as the sign structure of W. The contact (κ) recombination of §6 is not part of the model (ORIENTATION). [§0](sea_phase_reference.md#0-what-this-note-asks-settles-and-leaves-open). |
| Step 22 (addendum) | its own §7 (the L7 verification table) | The correlation of the dephasing kernel with K_res was printed as +0.29 to +0.38; in Theorem L1's sign it is −0.38 to −0.29, an anti-correlation, as the third-moment ratio says. [§7](sea_phase_reference.md#7-theorem-l7-the-dephasing-of-a-locked-sea). |
| Step 22 (second addendum) | its own §8 and L-SP7 as restated by the first addendum | The first addendum drew a re-lock interval short against 1/ω (ω² = V″/m) from the drift of pairs followed from re-lock, and called the ceiling near 0.46 an own-frame effect. Neither holds: a vertex reads same-row partners, for which the drift is capped by the row (Prop L9), and the two frames read the same ceiling. [§9](sea_phase_reference.md#9-proposition-l9-the-reader-in-the-particle-model). |
| Step 23 | step 22 L-SP8 and Prop L2(a) | The drift of Σ E to 1.0010 was a demo defect, a species mask read at the destination row; with it repaired Σ E = 1.0000 and L2(a)'s other figures are unchanged. [§10](force_blind_sea.md#10-demo-defects). |
| Step 23 | step 20 Thm Y6 | Part E did not conserve tags (total grew to 2.25 times); repaired, Y6's transmissions under (S) move by about 0.01 but its kink counts were inflated about twofold. Under (S′) its mechanism, never through the summit, fails. [§7](force_blind_sea.md#7-proposition-q4-identity-crosses-in-the-dark). |
| Step 23 | step 16 Thm S5 table | The published throttling errors (0.402, 0.414) predate the transport repair of step 16's erratum; the current code gives 0.251 and 0.244. [§6](force_blind_sea.md#6-proposition-q3-what-s-does-to-the-sea). |
| Step 23 (addendum) | step 22 §9 (the row-keeping sea's plateau near 0.85) | Not incomplete resetting: the sea-only reading reaches its own μ = 0 control; the gap is the unpaired worlds read as partners, which are not sea clocks and are not reset, and events lower the control by thinning the sea. Step 22's particle tables were also measured without the box's lock fix (below). [§8.5](force_blind_sea.md#85-how-fast-it-must-be). |
| Step 23 (third addendum) | step 22 particle tables; Thm L5's rate | The particle model drew events and dark catalysis at Σ_{q≠0}abs(K_q), twice the per-parent rate (an event has two legs): step 22's particle tables ran events at twice the kernel's rate and dark catalysis at twice each stated multiple; not re-measured. [§10](force_blind_sea.md#10-demo-defects), [§11](force_blind_sea.md#11-corrections). |
| Step 23 (third addendum) | algorithm spec §4.3 (world-ensemble sampling) | Drew an event time from R = Σ_{q≠0}abs(K_q); the per-parent rate is R/2. Erratum in the specification. [§11](force_blind_sea.md#11-corrections). |
| Step 23 (third addendum) | its own §8.5 and Prop Q6(c); Prop Q7's Γ | Q6(c) re-measured at the corrected rate (kernel's own rate 0.846, not 0.863; six times nearly suffices, not three); Q7's Γ is the leg rate. [§8.5](force_blind_sea.md#85-how-fast-it-must-be). |
| Step 23 (second addendum) | its own §6 (Proposition Q3) | The κ of Q3's contact-sink table is step 16's contact recombination, which is not in the model (ORIENTATION §8); the statement now says so, and §6.1 explains the sign pattern by the slip rate. [§6.1](force_blind_sea.md#61-proposition-q7-the-clocks-of-the-seas-population). |
| Step 24 | step 16 S4, S8, S9 (sea profiles and unpaired-world counts); step 23 Prop Q3's tables and Part F's profiles | Measured with S-SP7's negative-cap leakage, which books transport ringing as sea traffic: over a quarter of the sea's debits on S8's row have no event behind them. Results about E stand; not re-measured (V-SP5). [§8](sea_depletion.md#8-a-demo-defect-ringing-booked-as-sea-traffic). |
| Step 24 | step 23 §9.4(g) ("depth is no observable") and Q-SP2 | Holds for every rule that does not read the sea; under a floor, depth is observable below λ* (mean field) and below about ln(C/δ) for an integer sea. Q-SP2 answered: supply becomes limiting below λ*, which grows with time in a bound anharmonic system. [§9](sea_depletion.md#9-corrections). |
| Step 24 (second addendum) | step 23 Props Q3, Q7 (deficits stay in their rows, not refilled), Q4 and §§8–9 | Describe (S′) as first stated; under the amendment (pair collisions) deficits relax and the depth the floor needs stops growing (V10). Q4's tagged crossings and the readings of §§8–9 ran with pairs keeping their rows; not re-measured (V-SP8). [§9](sea_depletion.md#9-corrections). |
| Step 24 (third addendum) | its own §4.3 (4π row of the reach table), §0 and V10(d) ("every case run"), §6.1 ("short in all three") | The 4π row ran at Δt = 0.02, about 5 per cent off (0.426, not 0.446, emissive with collisions; §8.1). "Every case run" holds at the default reach; at 4π in the well uniform collisions fail (V11). The physical density is short for two coupled particles only under (S′) unamended (V14). [§9](sea_depletion.md#9-corrections). |
| Step 30 | step 29 Prop RL4 (three places for the density a turn needs) | A fourth: the ensemble of worlds itself, counted (Prop IL1, Def IL4). RL4 had said it did not exclude many-body rules. The aim of LT-SP1, a rate law in tau, is not needed for the statistics: worlds interact at equal t. [§0](interacting_lines.md#0-what-this-note-asks-settles-and-leaves-open). |
| Step 31 | its own earlier form in the supplement `signs_as_parities.md` (labels RP3 to RP7, RP10 to RP16, RP-SP1 to RP-SP8) | Labels retired and replaced. "Changing answers lose interference" was an error of the cells; "the double well needs a deeper background" holds for permanent answers only. [§12](leaning_worlds.md#12-how-the-conclusions-changed). |
| Step 25 (amendment) | ORIENTATION §2.3 and the glossary (world-particle = world); the word *body* in all notes | A world-particle is one particle in one world, not the world; the two coincide only for one particle, so no one-particle result changes. *Body* is retired: *unpaired world* in the ledger sense, *particle* in steps 21 and 24 (Def WC0, WC-SP1). |
| Step 34 | step 33 §3; supplement/husimi_literature.md §3 | The odd part of the exchange is not the quantum residual. The residual belongs to pairs of worlds, and the odd part has only a small or no direct share in it (QR4, QR5). Both texts were changed. [§4](quantum_residual.md#4-the-residual-belongs-to-pairs). |

## 7. Open items

Labelled items link to their line; the unlabelled items of the older notes are given by number, as those notes cite them. The section heading of each note's list is linked. Equivalent items under different IDs are marked `=`.

### Step 2 — [Four-rule microdynamics](four_rule_microdynamics_equivalence.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Page 4 of the slide deck: second bias rate and indexing | resolved (Aug 2026) | — |
| 2 | Variance-optimal member of the G-family | open | — |
| 3 | Self-consistent N-body case | open | — |
| 4 | Fermionic or multi-DOF extension | open | — |

### Step 3 — [Sea-dressed microdynamics](sea_dressed_microdynamics.md#12-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Level 3: self-consistent sea | advanced by step 4 | steady state still open (step 4 item 2) |
| 2 | Quantify the Bose bilinear (1/𝒩 scaling) | open | — |
| 3 | Excitation momentum ledger | advanced by step 4 | row-resolved form; step 6 Z_r |
| 4 | Variance structure (pinned run pays 1.45 times) | open | — |
| 5 | Streaming conventions for composites | advanced by step 4 | — |
| 6 | Canonical identity unravelling (tagged-particle demo) | begun in step 20 | Y6 |

### Step 4 — [Phase resonance](phase_resonance_microdynamics.md#11-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Reduce P5 | resolved in §13 | residue: Born resolution of a binary contact |
| 2 | Steady state (L3 proper) | open | — |
| 3 | Row-resolved ledger | refined in step 6 | Z_r, Thm R4 |
| 4 | Amplitude bookkeeping at finite B | open | — |
| 5 | Multi-mode potentials | open | also step 5 item 3, step 6 item 4 |
| 6 | Gray pairs | open | — |

### Step 5 — [Phase alignment](phase_alignment_microdynamics.md#11-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Row-index translation of Thm 4 | open | slide convention since confirmed (step 2) |
| 2 | Misalignment ledger | revised by step 6 | Z_n order parameter |
| 3 | Multi-mode superposition | open | — |
| 4 | Decoherence signatures | open | — |
| 5 | Uniformly offset pairs | revised by step 6 | — |

### Step 6 — [Relational pairing and carrier lock](relational_pairing_and_carrier_lock.md#11-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Species bookkeeping in Z | open | step 7 proposes ket/bra |
| 2 | Phase continuity at the vertex | open | assumed in step 8 Thm C2 |
| 3 | Dynamics of (S) | dissolved if permanent pairing is adopted | step 7 |
| 4 | Multi-mode potentials | open | — |

### Step 7 — [Permanent pairing, density-matrix reading](permanent_pairing_density_matrix.md#7-consequences-and-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | (S) becomes unnecessary; does the spec §2.2 revert? | decision pending | — |
| 2 | Species = ket or bra side of ρ | adopted for the E2 ensemble | step 13 D0, D13 |
| 3 | Split pairs mediate with the pump-excited vertex constant | open (load-bearing) | step 8 §8 item 2 |
| 4 | Pair-ensemble Monte Carlo with permanent partners | open | sharper target in step 8 |

### Step 8 — [Coherence ladder](coherence_ladder.md#8-consequences-and-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 2 | Striker back-reaction neutrality; compound-channel cancellation; licensing lemma; bare-churn balance at V = 0; steady state | open | — |
| 3 | Reproduce Thm C2 fluxes stochastically | open | — |

### Step 9 — [Position-pair ladder](position_pair_ladder.md#12-consequences-and-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 3 | The number-conserving vertex | open | — |
| 4 | Is the divergence of Λ physical or a nearest-neighbour artefact? | open | — |
| 5 | Compact-momentum reading (j proportional to sin μ) | open | — |
| 6 | Species = ket or bra | second vote for ket/bra | adopted for E2 in step 13 |

### Step 10 — [Four-dimensional phase space](fourd_microdynamics.md#8-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Postulate (X): exchange-only, or transverse family physical | open for the phase-alignment layer; answered for the compensated ledger by step 21 M8 | live 4-D run |
| 2 | Directional sea ledger | open | subsumes step 5 item 3, step 3 item 3 |
| 3 | Joint sea instantiation | open | — |
| 4 | Classical-drift/quantum-remainder splitting | developed in step 14 | variance measurement open |
| 5 | Promote the exact jump substep to the library | open | — |
| 6 | Vector potentials | open | — |

### Step 11 — [Open position space](open_position_space.md#9-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | A tapered horizon | resolved in step 11b | don't taper (E1.1, E2) |
| 2 | The sea per unit length | open | cf. K-LS8 |
| 3 | Half-jump or full-jump (modulus πℏ/a or 2πℏ/a) | open | — |
| 4 | Energy under the horizon | resolved in step 11b | E3 |
| 5 | Sampling the θ integral | open | — |
| 6 | Two horizons in the two-body problem | open | — |

### Step 11b — [What the reach controls](reach_energy_coupling.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Open momentum lattice: E4 with capped end cells | open | — |
| 2 | Profile with vanishing second derivative at the edge (q^−4 tail) | open | = R-SP4 |
| 3 | Live quartic double-well benchmark | open | — |
| 4 | Variance, not event count | open | — |
| 5 | Folding under the compensated split | open | — |

### Step 12 — [Interworld coupling](interworld_coupling.md#9-consequences-and-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | Is the coupling U unique? | open | — |
| 2 | Pair stability | open | (S) looked load-bearing; see step 7 |
| 3 | The continuum case | open | horizon of step 11 is the candidate |
| 4 | Third-moment test for a mechanical model | open | cf. E5, E6 |

### Step 13 — [Species, sectors, annihilation](species_sectors_and_annihilation.md#13-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| 1 | The E1/E2 relationship | open (structural) | R-SP8 |
| 2 | Adaptive scheme's lookahead | open | — |
| 3 | Plateau test with transport | open | — |
| 4 | The third regularisation | open | — |
| 5 | Cost in the pair basis (conjecture) | open | — |
| 6 | Amplitude of the near-dark tail | open | — |
| 7 | Many particles | open | — |

### Step 14 — [Compensated Liouville splitting](compensated_liouville_splitting.md#9-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [CLS1](compensated_liouville_splitting.md#9-open-items) | Best quadratic fit on the reach interval instead of the osculating quadratic | open | — |
| [CLS2](compensated_liouville_splitting.md#9-open-items) | Mean-field versus shot-noise reading of the split | half settled by C8 | — |
| [CLS3](compensated_liouville_splitting.md#9-open-items) | Sub-Δp acceleration on the momentum lattice | resolved by C9 | = CLA5 (lattice-resident version open) |
| [CLS4](compensated_liouville_splitting.md#9-open-items) | What sets L_c physically | open | = CLA1 |
| [CLS5](compensated_liouville_splitting.md#9-open-items) | Erratum line for supplement §6.1 (stencil is an identity) | open | — |
| [CLS6](compensated_liouville_splitting.md#9-open-items) | Quiet region of positive measure without V‴ vanishing | open | — |
| [CLS7](compensated_liouville_splitting.md#9-open-items) | Does the horizon restore locality for the two-body kernel | open | — |
| [CLS8](compensated_liouville_splitting.md#9-open-items) | Momentum-space locality: touching a cell versus consuming its object | open | — |

### Step 15 — [Eckart barrier](eckart_barrier_compensated.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [K-LS1](eckart_barrier_compensated.md#10-open-items) | Flux ledger closes only to 3.8 per cent | open | — |
| [K-LS2](eckart_barrier_compensated.md#10-open-items) | Reach-limited transmission: ceiling and resolution conditions seem incompatible | open | sharpened by Z4, Z5; = CLA7 |
| [K-LS3](eckart_barrier_compensated.md#10-open-items) | Scaling of the K6 constant with packet offset and width | open | — |
| [K-LS4](eckart_barrier_compensated.md#10-open-items) | Initial state with genuine negativity | open | — |
| [K-LS5](eckart_barrier_compensated.md#10-open-items) | Soft-core Coulomb as the next test case | answered by step 19 | — |
| [K-LS6](eckart_barrier_compensated.md#10-open-items) | Lobe count versus cancellation depth | open | Z1 gives a second lobe count |
| [K-LS7](eckart_barrier_compensated.md#10-open-items) | Does the sea inherit the lobes (exact holes)? | open | restated by Z-LS5; with N-SP4 |
| [K-LS8](eckart_barrier_compensated.md#10-open-items) | The box: sea scales with window volume | open | = CLA8 |

### Step 16 — [Sea population equilibrium](sea_population_equilibrium.md#8-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [S-SP1](sea_population_equilibrium.md#8-open-items) | The supra-minimal ensemble | resolved, against the prediction | S9; constant fixed by N5 |
| [S-SP2](sea_population_equilibrium.md#8-open-items) | Tension with the sea-dressed note's live ledger | open | — |
| [S-SP3](sea_population_equilibrium.md#8-open-items) | Does the shortfall vanish? | resolved by measurement; one argument withdrawn | N3; direct test is N-SP1 |
| [S-SP4](sea_population_equilibrium.md#8-open-items) | Mean-field caps and channel ordering | resolved, with a caveat | ledger is order-dependent |
| [S-SP5](sea_population_equilibrium.md#8-open-items) | A genuine ensemble against the mesh | open | = CLA2 |
| [S-SP6](sea_population_equilibrium.md#8-open-items) | S4 on a bound state | vehicle built in step 19 | = Z-LS4 |
| [S-SP7](sea_population_equilibrium.md#8-open-items) | Negative-cap leakage | open; its effect on the sea measured in step 24 §8 | cf. Y-SP6, V-SP5 |

### Step 17 — [Compensated ontology](compensated_ontology.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [G-SP1](compensated_ontology.md#10-open-items) | Split gauge invariance | open (load-bearing) | = CLA10 |
| [G-SP2](compensated_ontology.md#10-open-items) | Particle-level statement of (A) | open | — |
| [G-SP3](compensated_ontology.md#10-open-items) | Quantify G4 | open | — |
| [G-SP4](compensated_ontology.md#10-open-items) | Finite-dimensional systems (spin) | open | — |
| [G-SP5](compensated_ontology.md#10-open-items) | Soft-horizon variant of the fold | open | prerequisite for a clean G5 |

### Step 18 — [Stochastic ledger](stochastic_ledger.md#9-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [N-SP1](stochastic_ledger.md#9-open-items) | Instrument the sum rule in the mesh demo | open (highest value) | settles S-SP3 exactly |
| [N-SP2](stochastic_ledger.md#9-open-items) | The dictionary between lattice occupancy and Wigner units, hence κ | open | J-SP3; sharpened by step 21 M9 |
| [N-SP3](stochastic_ledger.md#9-open-items) | Measure the Fano factor properly | open | — |
| [N-SP4](stochastic_ledger.md#9-open-items) | Transport that is transport | open | with K-LS7; answered in part by step 21 M7 |
| [N-SP5](stochastic_ledger.md#9-open-items) | The two legs are not independent | open | J-SP1 |

### Step 19 — [Soft-core Coulomb](soft_core_coulomb.md#8-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [Z-LS1](soft_core_coulomb.md#8-open-items) | The non-uniform lattice | deferred by decision | — |
| [Z-LS2](soft_core_coulomb.md#8-open-items) | Transmission against a split-operator reference | planned next | — |
| [Z-LS3](soft_core_coulomb.md#8-open-items) | The lobe ledger | open | — |
| [Z-LS4](soft_core_coulomb.md#8-open-items) | The ground state as a stationary ledger | open | = S-SP6 |
| [Z-LS5](soft_core_coulomb.md#8-open-items) | Quiet points are minima, not nodes | open | restates K-LS7 |
| [Z-LS6](soft_core_coulomb.md#8-open-items) | Repulsive core and scattering | open | — |

### Step 20 — [Dark sea and worldline identity](dark_sea_and_worldline_identity.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [Y-SP1](dark_sea_and_worldline_identity.md#10-open-items) | Does a world-particle carry a position below cell resolution? | open | Z-LS1; measured consequence in step 21 M9 |
| [Y-SP2](dark_sea_and_worldline_identity.md#10-open-items) | Creation rule: forced or free | answered in part | step 22 §6: re-locking makes dark creation and lock maintenance one rule (free branch) |
| [Y-SP3](dark_sea_and_worldline_identity.md#10-open-items) | Is the ±ξ²/m per event the same 1/2 as N3's? | open | — |
| [Y-SP4](dark_sea_and_worldline_identity.md#10-open-items) | Does T_tag converge as dp → 0 and as the reach grows? | open | — |
| [Y-SP5](dark_sea_and_worldline_identity.md#10-open-items) | Repeat §7 on the exact integer ledger | open | — |
| [Y-SP6](dark_sea_and_worldline_identity.md#10-open-items) | The clamp of §8 | open | S-SP7 |
| [Y-SP7](dark_sea_and_worldline_identity.md#10-open-items) | Phase-gated allocation changes T_tag and leaves E exactly | open | — |
| [Y-SP8](dark_sea_and_worldline_identity.md#10-open-items) | Vocabulary: 'aligned' for 'bound'; a rename for the carrier lock | open | R-SP6 |

### Step 21 — [Compensated ledger in four dimensions](fourd_compensated_ledger.md#10-open-items)

| ID | Item | Status | See |
|---|---|---|---|
| [M-SP1](fourd_compensated_ledger.md#10-open-items) | The open line: any ledger equilibrium for a bound problem when escaped unpaired worlds cannot return? | open | CLA8 |
| [M-SP2](fourd_compensated_ledger.md#10-open-items) | Contact recombination for the escaped population: revisit its exclusion? | open | ORIENTATION §8 |
| [M-SP3](fourd_compensated_ledger.md#10-open-items) | The Eckart pair collision through the ledger, against Part E's verified reference | open | — |
| [M-SP4](fourd_compensated_ledger.md#10-open-items) | The scan at a reach where M4's ratio is below one | open | CLA7 |
| [M-SP5](fourd_compensated_ledger.md#10-open-items) | A non-separable problem; bins in particle coordinates | open | — |
| [M-SP6](fourd_compensated_ledger.md#10-open-items) | A matching rule that removes M9's bias without multiplying the population | open | Y-SP1, N-SP2 |
| [M-SP7](fourd_compensated_ledger.md#10-open-items) | Fidelity per unit cost as a function of ν once cells set the population | open | — |
| [M-SP8](fourd_compensated_ledger.md#10-open-items) | Event-ordering sensitivity of the unpaired-world counts | open | S-SP4 |

### Step 22 — [The sea as a phase reference](sea_phase_reference.md#10-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [L-SP1](sea_phase_reference.md#10-open-items) | Can partner clocks be referred to the parent's frame, or is the leg-force term a vertex postulate? | answered: the parent's frame; the leg-force term is how fast the lever mismatch grows (Thm L8) | Thm L7, Thm L8 |
| [L-SP2](sea_phase_reference.md#10-open-items) | Reach-scale dark catalysis: how is the partner chosen, and what is its standing? | open | Thm L5 |
| [L-SP3](sea_phase_reference.md#10-open-items) | The particle model's events fail 20–45 per cent of the time and E is unchecked; repeat on the exact ledger. | open | Y-SP5 |
| [L-SP4](sea_phase_reference.md#10-open-items) | Does co-located coupling coarsen to the reach scale from a gas at long times? | open | Prop L6 |
| [L-SP5](sea_phase_reference.md#10-open-items) | Is a locked sea an admissible initial state, a boundary condition? | open | Def L0 |
| [L-SP6](sea_phase_reference.md#10-open-items) | The sea at the vertex as unsigned clocks while dark as amplitude: postulate or reading of P2? | answered: a reading of P2 — the lever is P2 applied to the reader, compared at meetings (§8) | Thm L4, Thm L8 |
| [L-SP7](sea_phase_reference.md#10-open-items) | Is any locked reference maintainable inside a potential under (S)? | answered for this model: not under (S) at the kernel's rate; a sea that keeps its rows nearly does (Prop L9) | Prop L6, Thm L7, Prop L9 |
| [L-SP8](sea_phase_reference.md#10-open-items) | Σ E drifts to 1.0010 in the sea-weighted kernel run although every event deposits ±1. | answered: a demo defect, the species mask read at the destination row (step 23 §10) | Prop L2 |
| [L-SP9](sea_phase_reference.md#10-open-items) | Re-locking against the parent-frame drift, relative size −3V″t²/m: does dark catalysis renew the lock often enough, or is the exact reading (A′) needed? | answered: neither — the drift is capped by the row for the partners a vertex reads, and the limit is the lock (Prop L9) | Thm L8, Thm L5, Prop L9 |
| [L-SP10](sea_phase_reference.md#10-open-items) | May the sea keep its rows, its momenta blind to the force, against postulate (S)? | answered provisionally: step 23 adopts (S′) | Prop L9, Thm L4, Thm L8 |

### Step 23 — [The force-blind sea](force_blind_sea.md#12-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [Q-SP1](force_blind_sea.md#12-open-items) | Replace the spectral transport of tags by a positivity-preserving one and confirm Prop Q4 without the ripple correction. | open | Prop Q4 |
| [Q-SP2](force_blind_sea.md#12-open-items) | Under (S′) the sea's worst cell hovers near zero: does supply for emission become limiting in longer or deeper runs? | answered in step 24 (Prop V3, Part E): under a floor, below λ*, which grows with time in a bound anharmonic system | Prop Q3, Prop V3 |
| [Q-SP3](force_blind_sea.md#12-open-items) | An aligned pair's energy is not conserved under (S′): does that break any quantity the project has treated as conserved? | open | Post (S′) |
| [Q-SP4](force_blind_sea.md#12-open-items) | Carry out the corrections to steps 15, 16, 17, 20 and 22 once (S′) is confirmed. | open | Prop Q1 |
| [Q-SP5](force_blind_sea.md#12-open-items) | The frozen comb: under (S′) a row's pattern of separations is frozen between events, so a co-moving parent's sampling noise is correlated in time; measure it against (S). | open | Prop Q5, Prop L2 |
| [Q-SP6](force_blind_sea.md#12-open-items) | Could the reach horizon emerge, for instance from the fall of the lock's coherence with separation, rather than be imposed? | open | Prop Q5 |
| [Q-SP7](force_blind_sea.md#12-open-items) | Measure the spurious force 2 Σ ξ_q δK_q that the quadrature leakage becomes in a ±1 event realisation, against ⟨τ⟩. | open | Prop Q6 |
| [Q-SP8](force_blind_sea.md#12-open-items) | Why do relative resets lag absolute ones increasingly with rate? Test the diffusion picture by resolving the misalignment field along a row. | open | Prop Q6 |
| [Q-SP9](force_blind_sea.md#12-open-items) | What fixes the dark rate, which the observable does not? About six times the kernel's rate is needed near the Eckart barrier. | open | Prop Q6, Prop Q1 |
| [Q-SP10](force_blind_sea.md#12-open-items) | Gray pairs: does a pair formed on contact become force-blind on joining (W-null) or only on alignment (darkness as a limit)? | open | Prop Q8, Post (S′) |
| [Q-SP11](force_blind_sea.md#12-open-items) | The closed-loop shortfall: under the traffic it triggers the live reading reads low before feedback, and acting on it costs as much again; find the repair. | open | Prop Q12 |
| [Q-SP12](force_blind_sea.md#12-open-items) | A matched test of the observable for the closed loop, on the exact ledger. | open | Prop Q12, L-SP3 |
| [Q-SP13](force_blind_sea.md#12-open-items) | Critical sampling: at ν = 1 a reader has about 0.08 chords; can a reading pooled over time or over worlds drive an unpaired world's integrators? | open | Prop Q12, Q-SP5 |
| [Q-SP14](force_blind_sea.md#12-open-items) | The bank of integrators, provisional: can it be the sea's own interference sum rather than per-world memory? | open; restated by step 25 §7.2, continues as WC-SP3 | Prop Q11, Prop WC4 |

### Step 24 — [Depletion and excess](sea_depletion.md#10-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [V-SP1](sea_depletion.md#10-open-items) | A four-dimensional sea ledger: two particles in a non-quadratic external potential, where Prop V5 does not apply; measure λ* against B² in a minimal ensemble. | answered by Prop V7: V2 and V3 hold; λ* exceeds the one-body value in every realisation | Prop V5, Cor M10 |
| [V-SP2](sea_depletion.md#10-open-items) | The integer world ensemble at ν = 1, with sea pairs as points and the aperture of Q9(c), over many seeds: check V4's e^−β and the depletion of an aperture by its own events. | answered by Prop V6: blocking 0.9 e^−0.55β, from unpaired-world inflation | Prop V4, Q-SP13 |
| [V-SP3](sea_depletion.md#10-open-items) | The regulators' laboratory values: until the reach is derived, ε(β) cannot be compared with an experimental resolution. | open | Prop V4, Q-SP6 |
| [V-SP4](sea_depletion.md#10-open-items) | Which realisation is ontological? Absorptive-first and emissive realisations place the sea's credit differently and change λ*; a floor makes the choice observable in principle. | open | Prop V3, Prop Q8 |
| [V-SP5](sea_depletion.md#10-open-items) | Re-measure the sea-profile figures of steps 16 and 23 (S4, S8, S9, Q3, Q7) without the negative-cap leakage. | open | S-SP7, Prop Q3 |
| [V-SP6](sea_depletion.md#10-open-items) | The four-dimensional ledger past t = 5, where the 48⁴ mesh leaves Schrödinger: a finer mesh, and the three channel families' shares of the worst cell's debit. | open | Prop V7, Prop M1 |
| [V-SP7](sea_depletion.md#10-open-items) | The integer worlds' unfloored transmission on the Eckart summit is 4σ below the mesh QLE's: check against Q-SP12's classical-baseline offset with events switched off. | open | Prop V6, Q-SP12 |
| [V-SP8](sea_depletion.md#10-open-items) | The clock at a pair collision: a rule consistent with Q2's row lock, the misalignment collisions bring against Q6's resets, and §§8–9 of step 23 and Q4 re-measured with collisions on. | answered in part by Prop V12: whole pairs re-locked to their new row keep dark, lock and reading; re-locking not derived; Q4 not re-measured | Post (S′) amended, Prop Q2, Prop Q6 |
| [V-SP9](sea_depletion.md#10-open-items) | The collision rate: which law (kernel rate, uniform, other) and what fixes its constant; the emissive depth against the reach in long runs; whether the deviation under uniform collisions settles. | answered in part by Prop V11: at the kernel's rate the emissive depth stops growing with the reach on the summit; a uniform rate fails at 4π in the well; the law is open | Def (C), Prop V10, Q-SP9 |
| [V-SP10](sea_depletion.md#10-open-items) | Collisions in an integer sea: do they refill the apertures that unpaired-world inflation drains (V6), and how does blocking then fall with β? | answered by Prop V13: collisions refill a parent's row in part; blocking about 1.1 e^−0.74β | Prop V6, Prop V10 |
| [V-SP11](sea_depletion.md#10-open-items) | The well beyond 2π: the ledger's explicit event step grows errors at ω²Δt/2 and at 4π the debt still moves with Δt at 0.0025; a higher-order or exponential step, or Δt ≲ 10⁻³ with a convergence check, then 8π. | open | Prop V11, §8.1 |
| [V-SP12](sea_depletion.md#10-open-items) | The contact sink's scale: one mesh cell now; would a sink at the aperture's scale keep the worlds' mean and cut blocking, and how should its products' clocks be set, given gray pairs? | open | Prop V13, Prop Q8, Q-SP10 |
| [V-SP13](sea_depletion.md#10-open-items) | Aligned pairs as readers: build the sea reader of V12(c) in the particle model; which frame (U or U_res) it integrates, whether it fires at the kernel's rate, and whether critical sampling allows it at ν = 1. | open | Prop V12, Prop Q11, Q-SP13, Q-SP14 |

### Step 25 — [Worlds, particles and clocks](world_clocks.md#11-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [WC-SP1](world_clocks.md#11-open-items) | Vocabulary: keep *body* for an unpaired world and *particle* for a constituent across the glossary and steps 21 and 24? | answered: *body* retired for *unpaired world* and *particle*; world-particle redefined (Def WC0, October 2026) | Def WC0 |
| [WC-SP2](world_clocks.md#11-open-items) | The live reading in four dimensions: can a sea whose chords lie along the relative direction feed a bond's bank at a usable density (Q12 for two particles)? | open | Prop Q12, Q-SP13 |
| [WC-SP3](world_clocks.md#11-open-items) | Where a bank's memory is held: by the reader, or by the chords it reads; would the latter remove Q11's hidden initial phases? | open | Q-SP14 |
| [WC-SP4](world_clocks.md#11-open-items) | Three-body and general potentials: channels indexed by joint transfers; how do the channel count and cost scale with the order of the interaction? | open | Prop WC4 |
| [WC-SP5](world_clocks.md#11-open-items) | Is B1, or its ℏ/2 relative motion, the Wigner image of a recognised mean-field approximation? | open | Thm WC2 |
| [WC-SP6](world_clocks.md#11-open-items) | The world-particle-bank ensemble's cost at longer times, with an absorptive ledger in place of emission and a contact sink. | open | Prop WC5 |
| [WC-SP7](world_clocks.md#11-open-items) | Identical particles as a relation between a world and its permutations: which relation gives Bose and Fermi statistics, how chords between w and πw carry it, and what it costs the sea. | open for chords and the sea; for the worlds of step 32 the relation is stated in its §10.4: equal numbers, and clocks that agree (Bose) or are half a turn apart (Fermi) | Def WC7, Prop WC8 |
| [WC-SP8](world_clocks.md#11-open-items) | Spin as discrete labels on world-particles, with phases between spin components carried by chords between worlds whose labels differ; the Pauli term in the compensated split; bonds for spin–spin interactions. | open | Def WC7 |
| [WC-SP9](world_clocks.md#11-open-items) | A population-control rule that conserves W below the cell's resolution — annihilating only near-coincident pairs, moment-preserving resampling, or the absorptive ledger at the parent's row — tested by the global purity at fixed resolution. | partly answered (step 26: K1 resampling, Prop PC6; absorption off a mesh fails, Prop PC5) | Prop WC10, M-SP6, Prop PC6 |
| [WC-SP10](world_clocks.md#11-open-items) | Population control in high relative dimension (6 for four particles on a line, 12 for three in space): cells on bond coordinates, or on a factorised partition, instead of the joint relative phase space? | open | Prop WC10, Cor M10 |
| [WC-SP11](world_clocks.md#11-open-items) | The contact limit: the largest rate of a Gaussian of width s grows as s⁻²; is there a compensated form of the delta interaction, a boundary condition on the bond, with finite rate? | open | Prop WC9 |
| [WC-SP12](world_clocks.md#11-open-items) | An independent check of the four-particle generator (a 6D Jacobi mesh, or MCTDHB) to separate its error from the realisation's. | open | Prop WC9 |

### Step 26 — [Population control below the cell](population_control.md#9-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [PC-SP1](population_control.md#9-open-items) | K1 makes the ensemble slightly too pure early on (+0.010 at t = 1, cell 0.7) and markedly too pure when cells hold few worlds (cell 0.5 at ν = 1e5); only under repeated application. The second moment across the dipole (a K2 rule), the integrator phases reset on every new pair, or noise in R carried as signal? How many worlds per cell are enough? | open | Prop PC6 |
| [PC-SP2](population_control.md#9-open-items) | K1 costs up to 2k worlds per cell holding both signs: is that affordable in six or twelve relative dimensions, and should the cells be on bond coordinates? | open | WC-SP10, Cor M10 |
| [PC-SP3](population_control.md#9-open-items) | A principled schedule for shifting the grid (every ten steps is empirical): shift when a dipole would cross a face? | open | Def PC3 |
| [PC-SP4](population_control.md#9-open-items) | Exact absorption off a mesh: can events be kept on a momentum lattice so that daughters and partners coincide? | open; see supplement/world_crossings.md (CX3: no chance crossings for n ≥ 2; CX5: vertex kin carry an exact record, but the only kin absorption S6 admits is an undo, under 1 % of events) | Prop PC5, Thm N3 |

### Step 27 — [The flux form and identity](flux_lines_and_identity.md#9-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [FL-SP1](flux_lines_and_identity.md#9-open-items) | In more than one dimension, what singles out the chord-mean current besides its realisation by straight segments? Decides whether rule (L) is canonical for several particles. | answered: Thm FL12 (Lean); why a gradient is physical stays open | Prop FL5, Thm FL12 |
| [FL-SP2](flux_lines_and_identity.md#9-open-items) | Can WPMW's events be realised with their folds concentrated on the nodes, and can a line be made to turn only where a world of the other direction passes (David Cyganski's readings (2), (4))? | first half answered in step 30, numerically: the rule of IL4 bears pairs on the nodes, at the exact fold flux in step 29's model; the vertex is the set of worlds whose chords cover the point (Prop IL1). Step 28 took it up for discrete events (Prop LT3) | Prop FL10; PC-SP4 |
| [FL-SP3](flux_lines_and_identity.md#9-open-items) | Omega_W = d alpha locally, alpha linear in W: is alpha the bilinear action of CA-SP2? | answered for n = 1: alpha_W = G dt − F dx (Prop FL13), an action for the lines of a given state, not for the state (Prop FL14); CA-SP2 open; n ≥ 2 has no 1-form primitive | CA-SP2 |
| [FL-SP4](flux_lines_and_identity.md#9-open-items) | Two particles: does the fold flux in relative coordinates account for V5? | open | Prop V5 |

### Step 28 — [Lines that turn in time](lines_that_turn_in_time.md#10-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [LT-SP1](lines_that_turn_in_time.md#10-open-items) | A rate law in tau: can a directed world's turns be drawn while following it in tau, from quantities local to it and its parent, consistently over the whole interval? | step 30: not needed for the statistics, since worlds interact at equal t (Def IL2). Step 29: not necessarily mean-field, but not one-body (Thm RL3); read in tau a turn needs a density, local only against a pinned sea (Props RL2, RL4, RL5) | FL-SP2; CX3; Drummond–Reid |
| [LT-SP2](lines_that_turn_in_time.md#10-open-items) | With the absorptive realisation for the maxima of t in place of cell cancellation, is every turn a reflection at a parent? | open | Prop LT3; J1, J2 |
| [LT-SP3](lines_that_turn_in_time.md#10-open-items) | An energy ledger per turn: can a reservoir such as step 29's sea of hairpins hold the imbalance v'.Delta P turn by turn, without changing W, so that energy is conserved at every turn? | open | Props LT5–LT7; RL-SP3 |

### Step 29 — [A rate law in τ](rate_law_in_tau.md#9-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [RL-SP1](rate_law_in_tau.md#9-open-items) | With catalysed absorption added at matching mass-action rates, is every piece's hazard in tau local to order 1/s, and how does the sea's departure from its depth scale? | open | Prop RL5; J1, J2 |
| [RL-SP2](rate_law_in_tau.md#9-open-items) | With streaming in x (step 28's model, then the Pöschl–Teller well), does the 1/s law of the mass-action sea survive? | open | Prop RL5 |
| [RL-SP3](rate_law_in_tau.md#9-open-items) | Is the sea of hairpins the ladder's sea of aligned pairs under (S′), and what fixes its depth s? | open (an ontological decision) | Def RL0; Prop V3; Q-SP2 |

### Step 30 — [Interacting lines](interacting_lines.md#10-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [IL-SP1](interacting_lines.md#10-open-items) | Does a joining rule that keeps a cell's first moments (K1), in place of contact recombination, hold the purity at long times (1 per cent at t = 12, 3 per cent at t = 24)? | open; decides whether the rule can serve as a simulation method | Props PC2, PC6, WC10 |
| [IL-SP2](interacting_lines.md#10-open-items) | A rule without cells: pushes between nearest neighbours in momentum, and what replaces the joining after the flight. | open | Def IL4; PC-SP4 |
| [IL-SP3](interacting_lines.md#10-open-items) | Standard results: Eckart transmission, double-well splitting, Pöschl–Teller revivals, two slits, each at two cell sizes. | open | steps 15, 24 |
| [IL-SP4](interacting_lines.md#10-open-items) | Two particles on a line with a pair potential: entanglement against a known case, and the number of worlds needed. | open for step 30's rule; for the rule of step 32 the entanglement of two particles is reproduced (Prop OW10; with single worlds and a Bell test in supplement/worlds_benchmarks.md), the number of worlds is OW-SP5 | M5, V5, LT7; FL-SP4 |
| [IL-SP5](interacting_lines.md#10-open-items) | An action for the ensemble whose extremals are IL2. | open | CA-SP2; FL14 |
| [IL-SP6](interacting_lines.md#10-open-items) | Can the push strength be derived from a relation between worlds, such as their clocks, instead of being read from V? | open; in step 32 the flow depends on the angle between clocks, and its strength is still read from V (Prop OW7) | CA3; steps 20 to 23 |
| [IL-SP7](interacting_lines.md#10-open-items) | Is the sign of a world a parity (Royer 1977), and a push an exchange of signs in a phase space filled at density 2/h? No births and no turns; the background returns. | developed and simulated in step 31 ([`leaning_worlds.md`](leaning_worlds.md)), a proposal, not adopted; it would replace both premises of IL0. Step 32 ([`opposite_worlds.md`](opposite_worlds.md)) answers differently: the parity belongs to pairs of opposite worlds | Def IL0; Prop FL10; step 16 §2 (W as a mean parity) |

### Step 34 — [The quantum residual in a Husimi ensemble](quantum_residual.md#10-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [QR-SP1](quantum_residual.md#10-open-items) | Is there a best stiffness for a given state and a finite population, and is it the one that makes the exchange smallest? | open; kappa matched to the bond does better than 4 (Part E) | HW-SP1 |
| [QR-SP2](quantum_residual.md#10-open-items) | Which assumptions of QR2 can be weakened: Galilean invariance for the free part, a packet that changes with time, a law for the density alone? | open | Props QR2, HW2; OW17 |
| [QR-SP3](quantum_residual.md#10-open-items) | A bond that breaks: bound and separated worlds in one state. | open | HW-SP5 |
| [QR-SP4](quantum_residual.md#10-open-items) | A real molecule: three dimensions, rotation, free centre of mass, exchange of the protons. | open | WC-SP7; step 32 §10.4 |
| [QR-SP5](quantum_residual.md#10-open-items) | The higher conditions M_3, M_4, ... on Husimi's function: their meaning for mixed states as several populations of worlds, and a law for n alone that preserves M_2[n] = 0. | open | Prop QR8; QR-SP2 |

### Step 33 — [Husimi worlds](husimi_worlds.md#11-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [HW-SP1](husimi_worlds.md#11-open-items) | What fixes the stiffness kappa of the partner: a constant, the environment, or a convention? | open by the owner's decision (31 December 2026), to be fixed later by analysis or by a physical assumption; free motion argues for kappa > 0 (§9) | OW-SP2; Props HW6, HW7 |
| [HW-SP2](husimi_worlds.md#11-open-items) | When does the result of a single world converge? Criterion: the integral of dt/G is finite. | open; an estimate and two runs | Prop HW7; Prop OW18 |
| [HW-SP3](husimi_worlds.md#11-open-items) | What does the odd part of the exchange do to a Husimi ensemble and to the parity of pairs? | answered in step 34: it maintains the ensemble (QR2, QR3), and its direct share in the residual is small or zero (QR4, QR5) | Props OW1, OW7; HL1 |
| [HW-SP4](husimi_worlds.md#11-open-items) | A Bell test by relative frequencies of worlds after two amplifiers with late settings. | open | Prop HW8; supplement/worlds_benchmarks.md §3 |
| [HW-SP5](husimi_worlds.md#11-open-items) | A model of a permanent record, in which worlds with different results stop interacting. | open | OW-SP6; OW-SP8 |

### Step 32 — [Opposite worlds](opposite_worlds.md#13-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [OW-SP1](opposite_worlds.md#13-open-items) | Who owns the clock: each world, with a law by which worlds at one place come into step, or the place? | answered in step 32 §16: with pushes each world, and no such law is needed (Props OW12, OW13); with jumps a newcomer has to take over the reading of its company | Defs OW3, OW11; Prop OW7 |
| [OW-SP2](opposite_worlds.md#13-open-items) | What is the partner, and is one choice of kappa or of the packet singled out? | answered in part in step 33, §9: relative frequencies after a time of flight need kappa > 0; no value is singled out. The packet also says who is in a world's company (§16.5), and for a Gaussian the density of worlds is Husimi's function and fixes the clocks (§17) | Defs OW3, OW11; Props OW9, OW15, OW17 |
| [OW-SP3](opposite_worlds.md#13-open-items) | Is there a reason, or an action, for the sine law of exchange? | open | Prop OW7; IL-SP5; IL-SP6 |
| [OW-SP4](opposite_worlds.md#13-open-items) | Does carrying the remainder remove the bias that rounding makes with whole worlds? | open | Prop LW5 |
| [OW-SP5](opposite_worlds.md#13-open-items) | Whole numbers of worlds for more than one particle: how many are needed? | answered in part: at least about 2^d for d degrees of freedom, times 1/error (WB2, supplement/worlds_benchmarks.md), and run for up to four particles; open for spreading states | Prop OW10; LW-SP5; WB2 |
| [OW-SP6](opposite_worlds.md#13-open-items) | Royer's experiment with opposite worlds: what happens in one run? | open | Cor OW5; LW-SP8 |
| [OW-SP7](opposite_worlds.md#13-open-items) | Pushes in more than one dimension: is there a natural flow? | answered in part: a natural one for forces between pairs (WB1, supplement/worlds_benchmarks.md); ownership of the clocks does not depend on it | Props OW9, OW12; WB1 |
| [OW-SP8](opposite_worlds.md#13-open-items) | Why does probability come from the square of the amplitude? | open; for the reading of a pointer, counting worlds is enough (§17.4) | Prop OW18; step 31 §10 |
| [OW-SP9](opposite_worlds.md#13-open-items) | How long do own clocks last: do the errors of worlds that share nothing vanish with many worlds and small steps, and in what order? | open | Props OW12, OW13 |

### Step 31 — [Leaning worlds](leaning_worlds.md#11-open-items)

| ID | Question | Status | Related |
|---|---|---|---|
| [LW-SP1](leaning_worlds.md#11-open-items) | Several worlds of a word lean the new way: what decides which of them changes, and how the flow is rounded? | open; now a pseudo-random choice | Defs LW3, LW6 |
| [LW-SP2](leaning_worlds.md#11-open-items) | What is a leaning: a position in a potential, a degree of certainty, or a count? Ladder, or trade in the word? | open (an ontological decision); a rule with relaxation would test the first | Def LW6; Prop LW7 |
| [LW-SP3](leaning_worlds.md#11-open-items) | Does the noise on the ladder level off at long times, and why does it fail if any world may step? | open | Prop LW7 |
| [LW-SP4](leaning_worlds.md#11-open-items) | How much of phase space has to be filled? | open | Def LW1; step 24 |
| [LW-SP5](leaning_worlds.md#11-open-items) | More particles: the background has density (2/h)^n and there is one sign per configuration. | open | WC8; IL-SP4 |
| [LW-SP6](leaning_worlds.md#11-open-items) | Harder tests of both readings: two slits, more wells, step 30's rule at equal cost. | open | IL-SP3 |
| [LW-SP7](leaning_worlds.md#11-open-items) | Permanent answers: a restoring force for the filling at depth 1, the reason for a depth, the counted force on fine cells, an action. | open | Prop LW11; IL-SP5 |
| [LW-SP8](leaning_worlds.md#11-open-items) | How does one yes or no in the laboratory relate to the worlds at that point (Royer's experiment)? | open | supplement signs_as_parities §2.5 |

## 8. Defects found in demos

Defects in code or specifications, found in the course of the analysis, whose effect on quoted numbers matters.

| Where | Defect | Status | Recorded |
|---|---|---|---|
| demo_sea_population_equilibrium.py | stream() advected in x only, so postulate (S) was never exercised; the residual kernel applied the horizon after subtracting 2yV′, returning the horizon's own first moment (3.6 × 10⁻⁵ against 2 × 10⁻¹⁵). | repaired; figures in step 16 predate the repair; S7, S2, S4 unaffected, S8 improved | step 16 §0 |
| demo_emission_and_absorption.py (Ledger.channels) | The population clamp breaks E: Σ E falls from 1 to 0.8402 in 250 steps (22.0 per cent field error against 3.5 per cent without) and biases f from about 0.64 to 0.52. | open item Y-SP6; proposal J-SP2 (clip caps, repair ringing at transport) | step 20 §8 |
| Algorithm spec §2.2 (indexed partners) | Under permanent partnership the sea is a consumable with no source, short by about 770 times for the cosine-well parameters. | arithmetic confirmed in step 7; the inference retracted | step 6 §8 |
| demo_sea_lock.py (Part B) | The dephasing pair sum was correlated with K_res without the −B dp/ℏ of Theorem L1, so the printed correlation had the wrong sign. | repaired; Part B prints the signed value | step 22 §7 |
| demo_contact_kernel.py (channels_k) | The species of each deposit was chosen by a mask read at the destination row p ± q rather than the parent's row; harmless for kernels whose sign depends on x only, wrong for the sea-weighted kernel of L2(a), and the cause of L-SP8. | repaired | step 23 §10 |
| demo_dark_sea_and_identity.py (Part E) | Tags were not conserved: an ionisation beyond the local sea released more tag than the pairs held and end-of-step clipping created tag (total up to 2.25 times); spectral transport's negative ripple, once exposed, was pumped into the free tags. | repaired: tags moved only, ripple removed conservatively and reported | step 23 §10 |
| demo_sea_lock_particles.py (the box) | Rows are locked to exp(ipx/ℏ) on a periodic box on which that wave is not periodic (dp L/ℏ = 12), so every unpaired world crossing the boundary carries a lock defect of pL/ℏ mod 2π; on the force-blind row-centred sea left alone it costs about 0.04 in the reading (0.739 against 0.778). | flag --wrap-phase keeps θ − px/ℏ continuous; default off, so published outputs are unchanged; step 22's particle tables were measured without it | step 23 §10 |
| demo_sea_lock_particles.py (event rate) | Events and dark catalysis were drawn at gamma_tot = Σ_{q≠0}abs(K_q), which counts legs; the event (q, −q) has two, so the jump generator's per-parent rate is half (rate 1 × abs(K_q) reproduces it to 3.7 × 10⁻¹⁶, 2 × misses by 1.00). | repaired by default (--rate-convention qle; legacy reproduces the published runs); step 22's particle tables ran at twice the rates | step 23 §10 |
| Algorithm spec §4.3 (world ensemble) | Same doubled rule: event time from R = Σ_{q≠0}abs(K_q) rather than R/2. | erratum in the specification | step 23 §11 |
| demo_sea_population_equilibrium.py (Ledger.channels) | Negative partner caps from transport ringing make the absorptive allocation negative, an event run backwards that books two unpaired worlds and a sea debit; in a harmonic trap with no events a cat's unpaired-world count rises from 1.65 to 3.66 in one period and the sea's worst cell falls to 0.58 B; on S8's row over a quarter of the sea's debits. | open (S-SP7, V-SP5); step 24's minimal ledger, which transports only E, avoids it | step 24 §8 |
| demo_sea_depletion.py (MinimalLedger event step) | The event term is one explicit (forward Euler) step, which amplifies the event symbol's fastest oscillation at the rate ω²Δt/2; ω grows with the reach (well: 1.0, 4.0, 10.0, 20.2 at π to 8π). In the well at 4π the debt is 3.55, 0.99, 0.67 at Δt = 0.01, 0.005, 0.0025 and λ* runs away at 0.02; the summit's 4π figures carry about 5 per cent. | open (V-SP11); tables of §§4 to 6.1 stand at the stated Δt | step 24 §8.1 |
| demo_sea_depletion.py, demo_fourd_sea.py (collisions on cells in debt) | Mass action applied to a negative sea density (an unfloored cell in debt) drives a runaway flux; collision runs at 4π diverged. | repaired: collisions use max(s, 0) with substeps for the current largest rate; Part G's values unchanged (0.251, 0.468) | step 24 §8.1 |
| Splitting note §4 (TV table) | Total-variation figures are functions of the rung grid, not absolute: under a hard horizon the event rate diverges logarithmically and the momentum churn linearly. | erratum in the note; see algorithm spec §4.4 | step 14 §4 |

## 9. Cited from outside this folder

Labels that analysis notes cite but that are defined in [`../supplement/`](../supplement/README.md) or [`../algorithm/`](../algorithm/README.md). Results first.

| Label | Where | Says | Relation |
|---|---|---|---|
| J1, J2 | supplement/emission_and_absorption.md §5 | P = S + N/2 is conserved exactly by the event channel, but only globally (cell by cell it is violated). | N1 strengthens J1 to pathwise |
| F3 | supplement/four_action_foundations.md | Endpoint locality selects the symmetric member of the FR family: the four-action model. | cited in step 10 (A1) |
| T3 | supplement/takabayasi_1954_stochastic_picture.md | No one-body Markov reading: a generator with a signed off-diagonal kernel is not a Markov jump generator. | reappears unweakened in the residual channel (splitting §2.2) |
| X5 | supplement/poisson_kicks_and_pair_branching.md | Measured: with curved trajectories, cell annihilation in an event-driven pair-branching run leaves a bias that does not fall with N0, set by the momentum width of the cell. | cited in step 28 §8 (the run's excess over the sampling floor) |
| X7 | supplement/poisson_kicks_and_pair_branching.md §7.1 | Measured: integrate-and-fire clocks with random initial phases only are unbiased for pair branching on the cosine-plus-harmonic problem and about 11 per cent quieter than thinning; the noise is the signed population's counting noise. | cited in step 23 §9.3 (Prop Q11) |
| CX3, CX5, CX6 | supplement/world_crossings.md §§4, 6, 7 | Exact chance crossings of worlds have probability zero unless n = d(N − 1) = 1 with momenta on a lattice; worlds that share a vertex in their past carry an exact record of it (error = delay only), but by S6 only paired kin absorption is admissible and it is exactly an undo, under one event in a hundred; a harmonic flow refocuses kin exactly after half a period, [problem G](world_clocks.md#test-problems-the-moshinsky-harmonic-model-q-and-the-smoothed-contact-interaction-g) only roughly. Crossings do not replace the sink; K1 resampling (PC6) does. | cited in step 26 (PC-SP4); cited in step 28 (LT-SP1) |
| J-SP3 | supplement/emission_and_absorption.md | The sea depth is an initial condition, not a theorem. | cited in step 23 §9.4(g): depth is also no remedy for the closed loop |

Open items. Those marked `=` are the same question as an analysis-note item under another ID.

| ID | Where | Item | Status | See |
|---|---|---|---|---|
| CLA1 | algorithm spec | What sets the horizon profile, not just its width | open; load-bearing there | = CLS4 |
| CLA1b | algorithm spec | Restate Def (H) as a rung occupancy if CLA1 resolves for a profile | open | Def (H), O4, C7 |
| CLA2 | algorithm spec | World-form validation against the mesh at fixed variance | open | = S-SP5 |
| CLA3 | algorithm spec | Annihilation load | resolved: absorption is the pair-removal channel (S9); the constant is unfixed | S-SP1, N5 |
| CLA4 | algorithm spec | Time-dependent potential: does the active set still pay | open | — |
| CLA5 | algorithm spec | Sub-Δp acceleration; strictly lattice-resident version | partly answered | = CLS3, C9 |
| CLA6 | algorithm spec | Multi-dimensional symbol construction | open | — |
| CLA7 | algorithm spec | The reach is over-determined (K1 ceiling, ledger wants about 4πa, K1.1) | open | K-LS2, Z4 |
| CLA8 | algorithm spec | The box: sea versus unpaired population | open | = K-LS8 |
| CLA9 | algorithm spec | Deprecated M± hop channel: a record, not a question | record | (S) |
| CLA10 | algorithm spec | Does the census mean anything | open | = G-SP1 |
| J-SP1 | supplement/emission_and_absorption.md | Conjunction cost measured, explanation not | open | N-SP5 |
| J-SP2 | supplement/emission_and_absorption.md | Change to the allocation loop (clip caps) | confirmed independently in step 16 Part J | Y-SP6 |
| J-SP3 | supplement/emission_and_absorption.md | Sea depth is an initial condition | open | N-SP2 |
| J-SP4 | supplement/emission_and_absorption.md | Two vertices are both called absorption | answered in part, step 20 | Y1, Y3 |
| R-SP1 | supplement/what_the_reach_is.md | Two ceilings; effect on K1.1 and Z4 | open; not applied by decision | CLA7 |
| R-SP2 | supplement/what_the_reach_is.md | Is the diagonal contamination the same phenomenon as the period criterion | open | — |
| R-SP3 | supplement/what_the_reach_is.md | Does the fold reach the state or only the potential | open | — |
| R-SP4 | supplement/what_the_reach_is.md | Profile with a q^−4 tail | open | = item 2 of step 11b |
| R-SP5 | supplement/what_the_reach_is.md | reach_energy_coupling.md is not in the ladder | resolved: step 11b | — |
| R-SP6 | supplement/what_the_reach_is.md | Vocabulary collisions (particle, pair) | open; nothing renamed | Y-SP8 |
| R-SP7 | supplement/what_the_reach_is.md | Sea side of N6 is untested | open | N6 |
| R-SP8 | supplement/what_the_reach_is.md | The two pictures do not share an inventory | open | step 13 item 1 |
| H-SP1, H-SP2, H-SP3 | supplement/holland_two_fluid_correspondence.md | The σ → 0 limit versus S5's throttle; uniqueness of the reservoir; free Gaussian as a test of H7 | open | — |
| W-SP1, W-SP2 | supplement/limkumnerd_weighted_paths.md | Relation of A_sign to f; the χ_Q(t) residual diagnostic | open | — |

## 10. Maintaining this index

This file is updated in the same patch as the note it indexes, in parallel with that note's ladder entry in the [README](README.md) and the blockquote under its title. The check is:

```bash
PYTHONPATH=src python3 -m wpmwlib.check_index docs/analysis
PYTHONPATH=src python3 -m wpmwlib.check_index docs/analysis --suggest
```

It finds every labelled result and every labelled open item in the notes and fails if one has no row here, if any relative link in this file points at a missing file or heading, and warns about a row that matches nothing. `--suggest` prints skeleton rows, with section number and anchor filled in, for anything missing. It does not read the *Says* or *Standing* columns; those are written by hand and are the content.

What a patch does to this file:

- **New result or open item in a note:** add its row (§3 for a postulate or definition, §4 for the rest, §7 for an open item), starting from `--suggest`.
- **A note corrects, restricts or retracts an earlier result:** add the correction to §6 and record it in the earlier row's *Standing*.
- **An open item is closed, answered or superseded:** change its status in §7, and in §9 if it has an equivalent there.
- **A new note:** add it to the ladder (README and title blockquote), to the registry in §2 if it introduces a prefix, and give it its headings in §3, §4 and §7.
- **A defect in a demo or specification:** add it to §8.

Sections 2, 5, 6, 8 and 9 are hand-maintained. Their links are checked; their content is not.
