# Bibliography

Working bibliography for the WPMW project. Add entries as links to the canonical
source (DOI, arXiv, publisher page). Do **not** commit PDFs to this repository.

## Wigner equation, signed-particle Monte Carlo

- Nedjalkov, M.; Kosina, H.; Selberherr, S.; Ringhofer, C.; Ferry, D. K. —
  "Unified particle approach to Wigner–Boltzmann transport in small
  semiconductor devices." *Phys. Rev. B* **70**, 115319 (2004). The
  signed-particle method with same-cell annihilation.
  https://doi.org/10.1103/PhysRevB.70.115319
- Querlioz, D.; Dollfus, P. — *The Wigner Monte Carlo Method for Nanoelectronic
  Devices.* Wiley, 2010. ISBN 978-1-84821-150-6.
- Sellier, J. M.; Nedjalkov, M.; Dimov, I. — "An introduction to applied
  quantum mechanics in the Wigner Monte Carlo formalism." *Phys. Rep.* **577**,
  1–34 (2015). The review of record for the signed-particle method.
  https://doi.org/10.1016/j.physrep.2015.03.001
- Sellier, J. M. — "A signed particle formulation of non-relativistic quantum
  mechanics." *J. Comput. Phys.* **297**, 254 (2015). See the dedicated
  section below; this is the closest published relative of the ontology of
  `docs/analysis/compensated_ontology.md`.
  https://doi.org/10.1016/j.jcp.2015.05.036 (arXiv:1509.06708)
- Sellier, J. M.; Dimov, I. — "The many-body Wigner Monte Carlo method for
  time-dependent ab-initio quantum simulations." *J. Comput. Phys.* **273**,
  589–597 (2014). The signed-particle method extended to two distinguishable
  particles without spin: two free Gaussian packets, a potential barrier, and
  a pair of entangled (correlated) particles. The published baseline any
  N-body world-particle specification here has to be compared against;
  see the erratum in `docs/algorithm/multi_body_extension.md` §0.
  https://doi.org/10.1016/j.jcp.2014.05.039
- Shao, S.; Xiong, Y. — "Branching random walk solutions to the Wigner
  equation." *SIAM J. Numer. Anal.* **58**, 2589 (2020). The branching-process
  reading of the signed kernel, with the positive/negative parts as birth
  rates. https://doi.org/10.1137/19M1272408 (arXiv:1907.01897)

## Phase-space kinetic theory

- Wiedemann, H. — *Particle Accelerator Physics.* Springer.
  Sections 12.88–12.98 are the basis for the Fokker–Planck derivation extended
  in this work. *(TODO: link.)*
- Kerr, W. C.; Graham, A. J. — "Generalized phase space version of Langevin
  equations and associated Fokker–Planck equations." *(TODO: link.)*

## Stochastic / time-symmetric particle models of quantum mechanics

- McKeon, D. G. C.; Ord, G. N. — "Time Reversal in Stochastic Processes and the
  Dirac Equation." *Phys. Rev. Lett.* **69**, 3 (1992).
- Ord, G. N. — "Random walks, continuum limits and the Schrödinger equation."
  *Phys. Rev. A* **54**, 3772.
- Ord, G. N. — "Entwined Paths, Difference Equations and the Dirac Equation."
  *(TODO: link.)*
- Ord, G. N. — "Can Minkowski Spacetime Resolve Quantum Superposition?" (2017).
- Rajput, B. S. — "Quantum equations from Brownian motion." *Can. J. Phys.*,
  Jan 2011. https://doi.org/10.1139/P10-111

## Quantum hydrodynamics and the moment closure of the Wigner equation

Background for the claim (Cyganski, August 2026) that Bohm's quantum potential
is an artifact of projecting phase space onto its position and momentum
marginals; see `docs/supplement/four_action_foundations.md` §2.

- Takabayasi, T. — "On the Formulation of Quantum Mechanics associated with
  Classical Pictures." *Prog. Theor. Phys.* **8**, 143 (1952).
  https://doi.org/10.1143/ptp/8.2.143
- Takabayasi, T. — "Remarks on the Formulation of Quantum Mechanics with
  Classical Pictures and on Relations between Linear Scalar Fields and
  Hydrodynamical Fields." *Prog. Theor. Phys.* **9**, 187 (1953).
  https://doi.org/10.1143/ptp/9.3.187
- Takabayasi, T. — "The Formulation of Quantum Mechanics in terms of Ensemble
  in Phase Space." *Prog. Theor. Phys.* **11**, 341–373 (1954).
  https://doi.org/10.1143/PTP.11.341 — **the primary citation** for §2: its
  stated aim is to exhibit the correspondence between the phase-space
  formulation and the earlier quantum-potential formulation. The 1952 and 1953
  papers above are the hydrodynamic precursors. §3 of the same paper is the
  earliest statement of the four-action model's target generator as a
  stochastic momentum-jump process, and of the objection to reading it as one;
  see `docs/supplement/takabayasi_1954_stochastic_picture.md`.
- Wyatt, R. E. — *Quantum Dynamics with Trajectories: Introduction to Quantum
  Hydrodynamics.* Springer (2005). Ch. 15 treats the Wigner-moment route to
  the quantum stress tensor.

### Trajectory ensembles that sample rho(x) rather than W(x, p)

The many-interacting-worlds and Holland–Poirier models are the test case for
the moment-closure reading; see `docs/supplement/four_action_foundations.md`
§2.1. Both discretise or parametrise the *streamlines*, so density derivatives
survive as inter-trajectory differences rather than disappearing.

- Hall, M. J. W.; Deckert, D.-A.; Wiseman, H. M. — "Quantum Phenomena Modeled
  by Interactions between Many Classical Worlds." *Phys. Rev. X* **4**, 041013
  (2014). https://doi.org/10.1103/PhysRevX.4.041013 (arXiv:1402.6144). Eq. (23)
  gives the interworld potential; Eq. (20) identifies its gradient with
  Nelson's osmotic momentum; Eq. (38) defines the nonclassical momentum;
  App. A shows convergence to the Bohmian force; App. C gives the exact
  oscillator ground-state recurrence used in Part G of
  `src/demo_four_action_foundations.py`. §I A anticipates the gas-versus-worlds
  objection directly.
- Hackebill, A.; Poirier, B. — "On Hydrodynamic Formulations of Quantum
  Mechanics and the Problem of Sparse Ontology." arXiv:2602.21106 (2026).
  Argues that branching under decoherence repeatedly partitions a discrete
  hydrodynamic ensemble until it is too sparse to sustain quantum dynamics, and
  concludes that hydrodynamic completions plausibly need a continuous ontology.
  Answered in `docs/supplement/representation_cost_and_annihilation.md` §9: the
  mechanism requires a dynamics nonlinear in the ensemble density, which the
  Wigner/kinetic formulation does not have.
  https://arxiv.org/abs/2602.21106
- Poirier, B. — "Bohmian Mechanics without Pilot Waves." *Chem. Phys.* **370**,
  4–14 (2010). https://doi.org/10.1016/j.chemphys.2009.12.024
- Schiff, J.; Poirier, B. — "Communication: Quantum Mechanics without
  Wavefunctions." *J. Chem. Phys.* **136**, 031102 (2012).
  https://doi.org/10.1063/1.3680558
- Holland, P. — "Computing the Wavefunction from Trajectories: Particle and
  Wave Pictures in Quantum Mechanics and Their Relation." *Ann. Phys.* **315**,
  505–531 (2005). https://doi.org/10.1016/j.aop.2004.09.008
- Sebens, C. T. — "Quantum Mechanics as Classical Physics." *Philos. Sci.*
  **82**, 266–291 (2015). https://doi.org/10.1086/680190 (arXiv:1403.0014). An
  independent proposal of the same kind, without an explicit model.

## de Broglie: phase harmony, phase waves, double solution

- de Broglie, L. — *Recherches sur la théorie des quanta.* PhD thesis,
  Paris, 1924; *Ann. de Phys.* (10) **3**, 22 (1925). The **theorem of
  phase harmony** is Chapter 1 §1.1, together with the disk-of-oscillators
  mechanical model showing that a phase wave transports phase but not
  energy. Both are the historical antecedent of the winding law P1 and of
  the misalignment variable of
  `docs/analysis/phase_alignment_microdynamics.md`.
  English translation by A. F. Kracklauer, *On the Theory of Quanta*,
  Fondation Louis de Broglie (2004):
  https://fondationlouisdebroglie.org/LDB-oeuvres/De_Broglie_Kracklauer.pdf
  Original thesis (HAL): https://theses.hal.science/tel-00006807
- Haslett, J. W. — "Phase waves of Louis de Broglie." *Am. J. Phys.*
  **40**, 1315 (1972). Translation of the thesis's first chapter only —
  which is the chapter containing the phase-harmony theorem.
  https://doi.org/10.1119/1.1986827
- de Broglie, L. — "La mécanique ondulatoire et la structure atomique de
  la matière et du rayonnement." *J. Phys. Radium* **8**, 225 (1927). The
  **double solution** paper. *(Note: this is not the source of the
  phase-harmony theorem, contrary to a citation error corrected in
  `docs/analysis/phase_alignment_microdynamics.md` §0.)*
  https://doi.org/10.1051/jphysrad:0192700805022500
- Drezet, A. — "The guidance theorem of de Broglie." (2020). Reviews the
  1923–24 postulate of a local clock attached to every quantum particle
  and the synchronized phase wave accompanying its motion.
  https://arxiv.org/abs/2006.01913
- Shanahan, D. — "The de Broglie wave as evidence of a deeper wave
  structure." (2015). §4 reads phase harmony as the requirement that
  relatively moving observers agree on the phase at each spacetime point.
  https://arxiv.org/abs/1503.02534
- Lochak, G. — "The evolution of the ideas of Louis de Broglie on the
  interpretation of quantum mechanics." *Found. Phys.* **12**, 931 (1982).
  https://doi.org/10.1007/BF01889274

## Diffraction and coupled-wave theory (the vertex)

- Kapitza, P. L.; Dirac, P. A. M. — "The reflection of electrons from
  standing light waves." *Proc. Camb. Phil. Soc.* **29**, 297 (1933). The
  scattering process realised at the contact vertex.
  https://doi.org/10.1017/S0305004100011105
- Batterman, B. W.; Cole, H. — "Dynamical diffraction of X rays by perfect
  crystals." *Rev. Mod. Phys.* **36**, 681 (1964). Two-beam dynamical
  theory: one Hermitian coupling, sine-squared transfer, Pendellösung —
  the classical parent of the vertex rule.
  https://doi.org/10.1103/RevModPhys.36.681

## Direct interparticle action (fields eliminated in favour of worldlines)

- Wheeler, J. A.; Feynman, R. P. — "Interaction with the absorber as the
  mechanism of radiation." *Rev. Mod. Phys.* **17**, 157 (1945).
  Structural precedent for a transported phase with no field degrees of
  freedom.
  https://doi.org/10.1103/RevModPhys.17.157

## Foundational and comparison references

- Andrew, M. — "The evolution of oscillator wave functions." (2015). Closed
  form for a displaced Gaussian in a harmonic potential; the analytic
  solution Cyganski's 2020 notebook planned to compare with
  (`docs/supplement/sinspawn_v1_review.md`).
  https://arxiv.org/abs/1509.05968
- Wigner, E. — "On the quantum correction for thermodynamic equilibrium."
  *Phys. Rev.* **40**, 749 (1932).
  https://doi.org/10.1103/PhysRev.40.749
- Nelson, E. — "Derivation of the Schrödinger equation from Newtonian
  mechanics." *Phys. Rev.* **150**, 1079 (1966). Source of the "no noise,
  no force" reading of the bare exchange traffic.
  https://doi.org/10.1103/PhysRev.150.1079
- Bohm, D. — "A suggested interpretation of the quantum theory in terms of
  'hidden' variables, I and II." *Phys. Rev.* **85**, 166 and 180 (1952).
  https://doi.org/10.1103/PhysRev.85.166
- Stockburger, J. T.; Grabert, H. — "Exact c-number representation of
  non-Markovian quantum dissipation." *Phys. Rev. Lett.* **88**, 170407
  (2002). Signed/complex-weight trajectory unraveling; the closest
  counterpart to `docs/algorithm/density_matrix_microdynamics_algorithm.md`.
  https://doi.org/10.1103/PhysRevLett.88.170407
- Couder, Y.; Fort, E. — "Single-particle diffraction and interference at a
  macroscopic scale." *Phys. Rev. Lett.* **97**, 154101 (2006).
  https://doi.org/10.1103/PhysRevLett.97.154101
- Bush, J. W. M. — "Pilot-wave hydrodynamics." *Annu. Rev. Fluid Mech.*
  **47**, 269 (2015). Useful as a laboratory analogue of a particle
  interacting through the phase of a medium — but note the disanalogy: the
  Faraday field stores energy and exerts a force, whereas the transported
  phase of the WPMW sea does neither.
  https://doi.org/10.1146/annurev-fluid-010814-014506
- Berry, M. V. — "Semi-classical mechanics in phase space: a study of
  Wigner's function." *Phil. Trans. R. Soc. Lond. A* **287**, 237–271
  (1977). The semiclassical Wigner function's phase is the area between a
  chord and the Lagrangian curve; `docs/analysis/sea_phase_reference.md` §7
  finds that area as the misalignment of two locked sea clocks read in their
  own frames. https://doi.org/10.1098/rsta.1977.0145
- Davis, P. J.; Rabinowitz, P. — *Methods of Numerical Integration*, 2nd ed.
  Academic Press, 1984. Chapter 2: the midpoint and trapezoid rules and the
  ratio −2 of their leading errors, which step 22 §7 identifies with the
  compensated kernel and the dephasing of a sea read in its members' frames.

## Semi-discrete Wigner transport and signed-particle Monte Carlo

Background for `docs/analysis/open_position_space.md`: the standard route to
a discrete momentum space is a finite *coherence length* bounding the ket–bra
separation, which is the same slot the ring circumference occupies in this
project.

- Jacoboni, C.; Bordone, P. — "Wigner transport equation with finite
  coherence length." *J. Comput. Electron.* **13**, 257 (2014). The
  finite-coherence-length transport equation.
  https://doi.org/10.1007/s10825-013-0510-7
- Ellinghaus, P.; Nedjalkov, M.; Selberherr, S. — "Implications of the
  coherence length on the discrete Wigner potential." *SISPAD* (2014).
  https://doi.org/10.1109/SISPAD.2014.6931614
- Sellier, J. M.; Nedjalkov, M.; Dimov, I.; Selberherr, S. — "A benchmark
  study of the Wigner Monte Carlo method." *Monte Carlo Methods Appl.*
  **20**, 43 (2014). The semi-discrete phase space with continuous x and
  discrete k = n Δk, Δk = π/L_C.
  https://doi.org/10.1515/mcma-2013-0018
- Sellier, J. M.; Dimov, I. — "A sensitivity study of the Wigner Monte Carlo
  method." *J. Comput. Appl. Math.* **277**, 87 (2015). Variance-based
  sensitivity of the results to the coherence length.
  https://doi.org/10.1016/j.cam.2014.09.008

## The compensated split, and creation/annihilation read as an ontology

Background for [`../docs/analysis/compensated_ontology.md`](../docs/analysis/compensated_ontology.md).
Three claims have to be kept apart when reading this literature: (i) the
*split* of the Wigner generator into a classical-force part and a signed
residual; (ii) the reading of the signed residual as literal creation and
annihilation of particles; and (iii) the further claim that the resulting
particle ensemble is the ontology rather than a sampling scheme. (i) has been
published at least three times as numerics and never as physics; (ii) and (iii)
have been published once, by Sellier, but *without* (i) — his particles are
field-less, so the whole classical force is delivered by pair creation.

### The split, as numerics

- Bordone, P.; Bertoni, A.; Brunetti, R.; Jacoboni, C. — "Infinite barriers
  and classical force in the Wigner-function approach to quantum electron
  transport." *Physica B* **314**, 123–127 (2002). The earliest separation
  found of the classical force from the quantum corrections in a general
  potential profile, with the observation that the integral term reduces to
  the classical-force term for potentials up to quadratic — the transport
  literature's version of Theorem I4.
  https://doi.org/10.1016/S0921-4526(01)01355-2
- Van de Put, M. L.; Sorée, B.; Magnus, W. — "Efficient solution of the
  Wigner–Liouville equation using a spectral decomposition of the force
  field." *J. Comput. Phys.* **350**, 314–325 (2017). The closest published
  relative of the compensated split: the Wigner–Liouville equation
  reformulated around the classical *force* rather than the potential, and
  read explicitly as two processes — classical evolution under the averaged
  driving field, plus a probability-preserving generation-and-annihilation
  term whose non-locality in momentum has only a limited range. That limited
  range is the reach of Definition (R), arrived at independently and treated
  as a numerical convenience rather than as a regulator.
  https://doi.org/10.1016/j.jcp.2017.08.059
- Benam, M.; Nedjalkov, M.; Selberherr, S. — "A Wigner potential decomposition
  in the signed-particle Monte Carlo approach." *Lect. Notes Comput. Sci.*
  **11189**, 263–272 (2019). Splits the Wigner potential so that the
  signed particles experience a force through the classical component;
  motivated by numerical complexity and by self-consistent Wigner–Poisson
  coupling. https://doi.org/10.1007/978-3-030-10692-8_29

### The split plus the branching reading, as foundations

- Limkumnerd, S.; Phanthaphanitkul, P. — "Weighted phase-space paths for exact
  Wigner dynamics." arXiv:2605.05764 (2026). Takes classical Hamiltonian flow
  as the carrier — with the full `V'`, not a quadratic fit — and splits the
  Wigner generator into the classical Liouville part and the Moyal residual.
  This is term-by-term the compensated split of
  [`compensated_liouville_splitting.md`](../docs/analysis/compensated_liouville_splitting.md)
  §2, reached independently and for the same stated reasons: a transparent
  classical limit, and the quantum content confined to one channel. The
  residual is then represented by signed weights on positive carrier paths,
  `F_W = E[W_t delta(z - z_t)]`; branching is mentioned as an alternative and
  not constructed. Independently states the harmonic-oscillator null case —
  nonclassicality carried by the initial Wigner function rather than by any
  correction to the flow.

  Their quartic benchmark is, to the parameter, Part E of
  [`compensated_ontology.md`](../docs/analysis/compensated_ontology.md):
  `V = q^2/2 + lambda q^4` with `lambda = 0.02, 0.05`, initial state
  `(|0> + |2>)/sqrt(2)`, `t_f = pi/2`. Their published classical-carrier
  errors are reproduced here to three figures by
  `src/demo_limkumnerd_weighted_paths.py`, and their momentum step
  `dp = pi/48` is the reach `y_max = 12`.

  Where it stops. The residual is kept in differential (Moyal-series) form;
  the transfer kernel is written once, schematically, and never constructed.
  So the total-variation obstruction of Theorem E7 is not confronted and no
  reach appears — though one is instantiated by the grid, at a value that
  costs eight times the event budget of a run already converged (Theorem E8,
  confirmed on their potential). Their Hahn–Jordan decomposition is applied
  to the residual *field* on phase space, whose positive/negative split
  always exists and is always finite, not to the transfer kernel, whose split
  is what a particle representation needs and which for a polynomial `V` does
  not exist at all. It is therefore **not** a reference scale for `Gamma`;
  an earlier revision of this entry said otherwise and was wrong.

  The aim is a representation theorem plus a forward–reverse signed-path
  relation `dmu_F/dmu_R = A_sign exp(A_mag)`, not an ontology; that relation
  has no counterpart here and is the one part of the paper this project could
  import. Full treatment in
  [`limkumnerd_weighted_paths.md`](../docs/supplement/limkumnerd_weighted_paths.md).
  https://arxiv.org/abs/2605.05764

### Creation and annihilation as a literal particle ontology

- Sellier, J. M. — "A signed particle formulation of non-relativistic quantum
  mechanics." *J. Comput. Phys.* **297**, 254 (2015). Three postulates:
  signed Newtonian particles; a **field-less** classical point-particle that
  during `dt` creates a pair at `p ± p'` with probability `gamma(x) dt`,
  `gamma` being the momentum integral of the positive part of the Wigner
  kernel; and same-cell annihilation. The published statement of the thesis
  that quantum mechanics adds only creation and annihilation. Two points of
  difference from `compensated_ontology.md`: the particles feel no force, so
  `gamma` is large for a harmonic oscillator where the compensated rate is
  exactly zero (§3 there); and admissibility is handled by asserting that the
  uncertainty principle is "embedded in terms of unknown initial conditions"
  rather than as a constraint on the ensemble.
  https://doi.org/10.1016/j.jcp.2015.05.036 (arXiv:1509.06708)
- Sellier, J. M.; Kapanova, K. G. — "A study of the hydrogen atom by means of
  the signed particle formulation." arXiv:1704.06113 (2017).
  https://arxiv.org/abs/1704.06113
- Attar, M.; Selim, B.; Sellier, J. M. — "Efficient approximation of the Wigner
  kernel in phase-space quantum mechanics." arXiv:2606.28269 (2026). The
  signed-particle programme is current. https://arxiv.org/abs/2606.28269

### Deterministic motion punctuated by stochastic creation/annihilation

The same architecture as postulates (S) and (D), in configuration space and
with positive rates only.

- Bell, J. S. — "Beables for quantum field theory." *Phys. Rep.* **137**,
  49–54 (1986).
- Dürr, D.; Goldstein, S.; Tumulka, R.; Zanghì, N. — "Trajectories and
  particle creation and annihilation in quantum field theory." *J. Phys. A*
  **36**, 4143–4149 (2003). https://arxiv.org/abs/quant-ph/0208072
- Dürr, D.; Goldstein, S.; Tumulka, R.; Zanghì, N. — "Bell-type quantum field
  theories." *J. Phys. A* **38**, R1–R43 (2005). The **minimal jump rate**
  construction — the closest existing analogue of `Gamma`, and of the question
  of what fixes it. https://arxiv.org/abs/quant-ph/0407116
- Georgii, H.-O.; Tumulka, R. — "Some jump processes in quantum field theory."
  In *Interacting Stochastic Systems*, Springer (2004), 55–73. Non-explosion
  of the jump process; the counterpart of the supply condition K9.
  https://arxiv.org/abs/math/0312326
- Colin, S.; Struyve, W. — "A Dirac sea pilot-wave model for quantum field
  theory." *J. Phys. A* **40**, 7309–7341 (2007). Creation read as promotion
  out of a filled sea, so particle number is conserved and identity persists.
  The nearest published cousin of Proposition K8's ionisation reading.
  https://doi.org/10.1088/1751-8113/40/26/015
- Deckert, D.-A.; Esfeld, M.; Oldofredi, A. — "A persistent particle ontology
  for QFT in terms of the Dirac sea." *Brit. J. Phil. Sci.* **70**, 747–770
  (2019). The philosophical case for the same move.
  https://doi.org/10.1093/bjps/axx018

### Admissibility: which signed ensembles are quantum states

Postulate (A) of `compensated_ontology.md` is a constraint on ensembles, not
on their motion, and it has its own literature — cited but not used by the
signed-particle formulation.

- Dias, N. C.; Prata, J. N. — "Admissible states in quantum phase space."
  *Ann. Phys.* **313**, 110–146 (2004). The characterisation of the Wigner
  functions of density operators.
  https://doi.org/10.1016/j.aop.2004.04.003
- Narcowich, F. J. — "Conditions for the convolution of two Wigner
  distributions to be itself a Wigner distribution." *J. Math. Phys.* **29**,
  2036 (1988). The `hbar`-positive-definiteness (Kastler–Loupias–Miracle-Sole)
  form of the constraint. https://doi.org/10.1063/1.527860
- Hudson, R. L. — see the entry under interworld couplings below.

### Negative probability as a foundational stance

- Feynman, R. P. — "Negative probability." In *Quantum Implications: Essays in
  Honour of David Bohm*, ed. Hiley & Peat, Routledge (1987), 235–248.
- Mückenheim, W. — "A review of extended probabilities." *Phys. Rep.* **133**,
  337–401 (1986). https://doi.org/10.1016/0370-1573(86)90110-9
- Scully, M. O.; Walther, H.; Schleich, W. — "Feynman's approach to negative
  probability in quantum mechanics." *Phys. Rev. A* **49**, 1562 (1994).
  https://doi.org/10.1103/PhysRevA.49.1562
- Cini, M. — "Quantum mechanics without waves: a generalization of classical
  statistical mechanics." *Ann. Phys.* **273**, 99–113 (1999).
  https://arxiv.org/abs/quant-ph/9807001
- Bell, J. S. — "EPR correlations and EPW distributions." In *New Techniques
  and Ideas in Quantum Measurement Theory*, *Ann. N. Y. Acad. Sci.* **480**,
  263 (1986); reprinted as ch. 21 of *Speakable and Unspeakable in Quantum
  Mechanics*. The original EPR state has an everywhere-positive Wigner
  function, hence a local hidden-variable model for position and momentum
  measurements. Entanglement alone does not make a phase-space ensemble
  signed.
- Banaszek, K.; Wódkiewicz, K. — "Nonlocality of the Einstein-Podolsky-Rosen
  state in the Wigner representation." *Phys. Rev. A* **58**, 4345 (1998).
  The same positive-W state violates a Bell inequality once the measured
  observable is displaced parity, whose Weyl symbol is a delta function rather
  than a bounded response function. Nonlocality in phase space is a joint property of state and
  measurement. https://doi.org/10.1103/PhysRevA.58.4345
  (arXiv:quant-ph/9806069)
- Al-Safi, S. W.; Short, A. J. — "Simulating all nonsignaling correlations
  via classical or quantum theory with negative probabilities." *Phys. Rev.
  Lett.* **111**, 170403 (2013). Any non-signalling correlation follows from a
  local classical model once the shared distribution may be negative. A local
  signed ensemble therefore reproduces Bell violations without saying why
  quantum correlations stop at the Tsirelson bound: in this project the
  candidate for that work is admissibility, postulate (A).
  https://doi.org/10.1103/PhysRevLett.111.170403 (arXiv:1301.2170)

## Forward–backward / objective QFT

- Reid, M. D.; Drummond, P. D. — *Objective QFT* programme; parametric
  amplification as canonical measurement basis. *(TODO: add specific
  references.)*

## Interworld couplings and mechanical readings of the four rules

Background for `docs/analysis/interworld_coupling.md`.  The first two are the
existing published attempts to derive quantum behaviour from an interaction
among ensemble members; the third is the closest existing signed-particle
ontology; the last two are the classical kinetic and nonlinear-optical
structures the four-wave-mixing analogy appeals to.

- Hall, M. J. W.; Deckert, D.-A.; Wiseman, H. M. — see the
  many-interacting-worlds entry above.  Note the contrast established in
  `interworld_coupling.md` §1: their interworld potential is present for a
  free particle and is what produces wavepacket spreading, whereas the
  coupling `V(x₁) − V(x₂)` vanishes identically at `V = 0` and free spreading
  is exact classical shearing of `W`.
- Spencer, J. S.; Blunt, N. S.; Foulkes, W. M. C. — "The sign problem and
  population dynamics in the full configuration interaction quantum Monte Carlo
  method." *J. Chem. Phys.* **136**, 054110 (2012).  The plateau: a critical
  walker number below which same-determinant annihilation cannot stabilise the
  sign structure, and above which it can.  The closest existing analogue of a
  density threshold in a signed particle method, and the model for the
  measurement proposed as item N2 of
  `docs/supplement/representation_cost_and_annihilation.md`.
  https://doi.org/10.1063/1.3681396
- Hudson, R. L. — "When is the Wigner quasi-probability density
  non-negative?" *Rep. Math. Phys.* **6**, 249 (1974).  The pure states with
  a non-negative Wigner function are exactly the Gaussians.  Why arbitrary
  Gaussian entanglement costs a world-particle ensemble nothing at all, and
  why non-Gaussianity rather than entanglement is the driver of representation
  cost.
  https://doi.org/10.1016/0034-4877(74)90007-X
- Mari, A.; Eisert, J. — "Positive Wigner functions render classical
  simulation of quantum computation efficient." *Phys. Rev. Lett.* **109**,
  230503 (2012).  Together with Veitch *et al.*, *New J. Phys.* **14**, 113011
  (2012), the statement that negativity in the state or in the measurement is
  the resource separating a phase-space model from efficient classical
  simulation.  The upper bound on how cheap a world-particle ontology can be.
  https://doi.org/10.1103/PhysRevLett.109.230503
- Ferrie, C.; Emerson, J. — "Frame representations of quantum mechanics and
  the necessity of negativity in quasi-probability representations."
  *J. Phys. A* **41**, 352001 (2008).  No quasi-probability representation of
  quantum mechanics is non-negative for both states and measurements.  The
  representation-theoretic sibling of Theorem T5 of the Takabayasi note.
  https://doi.org/10.1088/1751-8113/41/35/352001
- Sellier, J. M. — "A signed particle formulation of non-relativistic quantum
  mechanics." *J. Comput. Phys.* **297**, 254 (2015).  Ensembles of
  field-less Newtonian particles carrying a sign, interacting with an external
  potential only through creation and annihilation events.  The closest
  published relative of the positon/negaton ontology, and the source of the
  same-cell annihilation technique this project does not yet use.
  https://doi.org/10.1016/j.jcp.2015.05.036
- Nedjalkov, M.; Kosina, H.; Selberherr, S.; Ringhofer, C.; Ferry, D. K. —
  "Unified particle approach to Wigner–Boltzmann transport in small
  semiconductor devices." *Phys. Rev. B* **70**, 115319 (2004).  Carries a
  positive Boltzmann collision kernel and the signed Wigner potential term in
  the same equation — the template for what it costs to keep both.
  https://doi.org/10.1103/PhysRevB.70.115319
- Landau, L. D. — "Die kinetische Gleichung für den Fall Coulombscher
  Wechselwirkung." *Phys. Z. Sowjetunion* **10**, 154 (1936).  The classical
  kinetic theory built on a smooth momentum-space pair coupling rather than
  discrete collisions: quadratic in `f`, second order in `p`, positive
  semidefinite.  The structural contrast with the four-action term (linear in
  `W`, odd finite difference, signed) is the subject of §5.
- Deng, L.; Hagley, E. W.; Wen, J.; Trippenbach, M.; Band, Y.; Julienne,
  P. S.; Simsarian, J. E.; Helmerson, K.; Rolston, S. L.; Phillips, W. D. —
  "Four-wave mixing with matter waves." *Nature* **398**, 218 (1999).  Real
  matter-wave four-wave mixing, where the nonlinearity is the genuine
  interatomic scattering length.  The contrast case: the four rules need no
  such nonlinearity.
  https://doi.org/10.1038/18395

## Density-dependent Markov jump processes and their diffusion limits

The formal setting of [`../docs/analysis/stochastic_ledger.md`](../docs/analysis/stochastic_ledger.md).
The ledger is a population process, not a diffusion, so the literature that
applies to it is the birth–death literature and not the stochastic-mechanics
literature listed above.  Nelson's diffusion puts the noise in `dx`; postulate
(S) forbids that, and what is left fluctuating is *how many worlds there are*.

**The dictionary, stated once, since every entry below uses it.**  A
density-dependent family in Kurtz's sense is a jump process whose transition
rates take the form `Omega beta(z, l)` for a jump `l/Omega`, with `beta`
depending on the state only through the intensive densities `z`.  In the
ledger the identification is

| Kurtz | the ledger |
|---|---|
| system size `Omega` | `M`, the number of momentum cells |
| intensive density `z` | `lam = Lambda / 2M`, unpaired worlds per species per cell |
| jump `l` | `+-2` unpaired worlds, or `+-1` per species per cell touched |
| rate `Omega beta` | `gamma M Q` for events, `nu Lambda` for hops, `kappa sum n+ n-` for recombination |

Each of the three channels is of that form: the event rate is `M` times a
constant, the hop rate is `M` times `2 nu lam`, and the recombination rate is
`M` times `kappa` times a quadratic in the densities.  The scaling is
therefore `M -> infinity` at fixed occupancy per cell — **not** the continuum
limit the mesh demo takes, which refines `Delta p` at fixed physical reach and
so changes the cell rather than adding cells.  The two limits are different
and open item N-SP2 is exactly the question of whether they can be identified.
Citing Kurtz licenses the first reading and says nothing about the second.

- Kurtz, T. G. — "Solutions of ordinary differential equations as limits of
  pure jump Markov processes." *J. Appl. Prob.* **7**, 49 (1970).  The law of
  large numbers for this class: as `Omega -> infinity` the density process
  converges, uniformly on compact time intervals and in probability, to the
  solution of the deterministic rate equation `dz/dt = F(z)` with
  `F(z) = sum_l l beta(z, l)`.  *How it applies.*  It is what licenses reading
  the mean-field mesh ledger of `sea_population_equilibrium.md` §4 as the
  large-system limit of the counting process at all — the two-field split
  written there is `F(z)` for this generator.  It also underwrites the drift
  used in Theorem N3: the sum rule is `F(z) = 0` in the unpaired-world coordinate,
  which is why N3 needs no closure and no assumption about the potential.
  What the theorem does *not* give is uniformity in time, so it says nothing
  about the stationary state directly; §5's `lam*` is the fixed point of
  `F`, and its attractivity is a separate (and here elementary) argument.
  https://doi.org/10.2307/3212147
- Kurtz, T. G. — "Limit theorems for sequences of jump Markov processes
  approximating ordinary differential processes." *J. Appl. Prob.* **8**, 344
  (1971).  The central-limit companion: the rescaled deviation
  `sqrt(Omega) (z_Omega - z)` converges to a Gaussian process solving the
  linearised equation driven by white noise with covariance
  `G(z) = sum_l l l^T beta(z, l)`.  *How it applies.*  This is what makes the
  Ornstein–Uhlenbeck law of §6.1 a theorem rather than a fit, and with it the
  two quantitative predictions of Theorem N5 — `Var(Lambda) = M / f'(lam*)`,
  hence linear in `M` and, because `Gamma_tot` cancels between the drift
  slope and the diffusion coefficient, *independent of the event rate and so
  of the coherence reach*; and the Fano factor `1 / (2 f' lam*) = 0.983028`,
  slightly sub-Poissonian.  The `1/sqrt(Omega)` scaling is also the honest
  reason the measured Fano factor in §8 cannot yet resolve the 1.7 per cent
  by which the prediction differs from unity: that is open item N-SP3.
  https://doi.org/10.2307/3211904
- Ethier, S. N.; Kurtz, T. G. — *Markov Processes: Characterization and
  Convergence.*  Wiley (1986), ch. 11.  The modern textbook statement of both
  theorems above, with the hypotheses in usable form.  *How it applies.*  The
  hypothesis to check in this project is the local Lipschitz condition on
  `beta`, and it is where the availability rule bites: the absorptive branch
  fires on the indicator `n >= 1`, which is not a smooth function of the
  density, so `beta` is only Lipschitz once the indicator is replaced by its
  expectation under the occupancy distribution — which is exactly the
  independent-occupancy closure `f(lam) = (1 - e^-lam)^2` of §5.1.  The
  closure is therefore not a convenience bolted on for arithmetic; it is the
  step that puts the generator inside the class the theorems apply to, and
  the 0.3 to 2 per cent by which the measurement sits above it (open item
  N-SP5, and J-SP1 from the other side) is the size of the error that step
  introduces.
- van Kampen, N. G. — *Stochastic Processes in Physics and Chemistry*, 3rd ed.
  North-Holland (2007), ch. X.  The system-size (`Omega`) expansion, reaching
  the same Fokker–Planck equation by expanding the master equation in powers
  of `Omega^(-1/2)`.  *How it applies.*  Two things Kurtz's formulation does
  not make as visible.  First, the expansion makes explicit *why* the
  Kramers–Moyal series truncates at second order here — the jump sizes are
  bounded (`+-2`) and the rates extensive, so third and higher moments come
  with `Omega^(-1/2)` and vanish in the limit; the truncation is a theorem
  about this generator and not the usual uncontrolled approximation.  Second,
  the expansion separates macroscopic drift from fluctuation at the start,
  which is the natural place to state Theorem N2: the Bernoulli(`f`) choice
  between realisations contributes to the fluctuation term and has zero
  projection onto `E`, so the observable inherits event-timing noise only.
  Chapter XI's treatment of a critical (null-recurrent) birth–death walk is
  also the standard account of the mechanism behind Theorem N6, where the
  per-cell occupancy at `f = 1/2` has equal birth and death rates and no
  stationary distribution until transport or a sink intervenes.
- Gillespie, D. T. — "Exact stochastic simulation of coupled chemical
  reactions." *J. Phys. Chem.* **81**, 2340 (1977).  *How it applies.*  The
  algorithm `src/demo_stochastic_ledger.py` runs.  It samples the master
  equation exactly — the waiting time from the total rate, the channel from
  the rate ratios — so unlike the tau-leap used on the mesh it introduces no
  time-step error at all.  That matters for Theorem N1 in particular, which
  claims an *exact integer* invariant: a result of that form would be
  meaningless if the integrator were approximate.  It also means the
  discrepancies reported in §8 against the closure are closure error and
  sampling noise only, with no third term to disentangle.
  https://doi.org/10.1021/j100540a008
- Gardiner, C. W. — *Handbook of Stochastic Methods for Physics, Chemistry and
  the Natural Sciences*, 4th ed. Springer (2009), ch. 4 and ch. 11.
  *How it applies.*  The standard results for the linear (Ornstein–Uhlenbeck)
  Fokker–Planck equation that §6.1 quotes without proof: stationary variance
  `B / 2k` for drift `-k x` and diffusion `B`, and the exponential decay of
  the autocorrelation at rate `k`.  Used to get `Var(Lambda) = 4 Gamma_tot /
  2k = M / f'` and the relaxation rate `k = 2 gamma Q f'(lam*)`, the latter
  being the formal counterpart of the observation in
  `../docs/supplement/emission_and_absorption.md` §7 that four regimes
  differing nineteenfold in wall-clock time collapse onto one curve when
  clocked against cumulative events.

## Relaxation of the dark sea: pair collisions

Cited by the second addendum to step 24
([`../docs/analysis/sea_depletion.md`](../docs/analysis/sea_depletion.md)
§§4.1 to 4.3), which gives aligned pairs Focus/Defocus collisions
(Definition (C)) so that sea deficits relax.

- Boltzmann, L. — "Weitere Studien über das Wärmegleichgewicht unter
  Gasmolekülen." *Sitzungsber. Kais. Akad. Wiss. Wien, Math.-Naturwiss. Cl.*
  **66**, 275–370 (1872). The H-theorem; Proposition V10(b) is its form for
  a lattice of momentum rows.
- Horn, F.; Jackson, R. — "General mass action kinetics." *Arch. Rational
  Mech. Anal.* **47**, 81–116 (1972). Detailed-balanced mass-action systems
  have a free energy that never increases; Definition (C) is such a system.
  https://doi.org/10.1007/BF00251225
- Kac, M.; van Moerbeke, P. — "On an explicitly soluble system of nonlinear
  differential equations related to certain Toda lattices." *Adv. Math.*
  **16**, 160–169 (1975). The Volterra (Kac–van Moerbeke) lattice and its
  conserved quantities; Proposition V9 uses two of them to show that a
  Volterra sea cannot repair depletion.
  https://doi.org/10.1016/0001-8708(75)90148-6
- Pawula, R. F. — "Approximation of the linear Boltzmann equation by the
  Fokker–Planck equation." *Phys. Rev.* **162**, 186–188 (1967). A positive
  jump process truncated beyond second order is inconsistent; why the
  observable's kernel must be signed, and why the sea's need not be.
  https://doi.org/10.1103/PhysRev.162.186

## Soft-core Coulomb as a model atom

Background for [`../docs/analysis/soft_core_coulomb.md`](../docs/analysis/soft_core_coulomb.md).
The one-dimensional potential `-Z/sqrt(x^2 + eps^2)` is standard in
strong-field physics, where the softening is a numerical convenience; the
project's interest in it is that the softening length is simultaneously the
reach ceiling (Corollary K1.2) and the origin of two of the four emission
lobes (Corollary Z1.1).

- Javanainen, J.; Eberly, J. H.; Su, Q. — "Numerical simulations of
  multiphoton ionization and above-threshold electron spectra." *Phys. Rev. A*
  **38**, 3430 (1988).  The origin of the soft-core model atom and of the
  convention used in the note.
  https://doi.org/10.1103/PhysRevA.38.3430
- Su, Q.; Eberly, J. H. — "Model atom for multiphoton physics." *Phys. Rev. A*
  **44**, 5997 (1991).  Bound-state structure of the same potential, against
  which the eigenvalues of Part D can be checked independently.
  https://doi.org/10.1103/PhysRevA.44.5997
- Eckart, C. — "The penetration of a potential barrier by electrons."
  *Phys. Rev.* **35**, 1303 (1930).  Already the source of the previous
  note's test problem; listed here for the contrast drawn in §4 between a
  barrier, where the packet width is free, and a well, where it is not.
  https://doi.org/10.1103/PhysRev.35.1303

## Interferometry: clocks, baselines and correlators (step 25)

The analogy of `docs/analysis/world_clocks.md` §4: stations that keep their
own clocks, information carried only by pairs (baselines), and an image that
is the Fourier transform of what the pairs record.

- van Cittert, P. H. — "Die wahrscheinliche Schwingungsverteilung in einer
  von einer Lichtquelle direkt oder mittels einer Linse beleuchteten Ebene."
  *Physica* **1**, 201–210 (1934). https://doi.org/10.1016/S0031-8914(34)90026-4
- Zernike, F. — "The concept of degree of coherence and its application to
  optical problems." *Physica* **5**, 785–795 (1938). With van Cittert's, the
  theorem that the visibilities are the Fourier transform of the source's
  brightness. https://doi.org/10.1016/S0031-8914(38)80203-2
- Jennison, R. C. — "A phase sensitive interferometer technique for the
  measurement of the Fourier transforms of spatial brightness distributions
  of small angular extent." *Mon. Not. R. Astron. Soc.* **118**, 276 (1958).
  Closure phase: station clock errors cancel round a triangle of baselines.
- Thompson, A. R.; Moran, J. M.; Swenson, G. W. — *Interferometry and
  Synthesis in Radio Astronomy*, 3rd ed. Springer (2017), open access. VLBI,
  correlators, delay and fringe-rate models, closure relations.
  https://doi.org/10.1007/978-3-319-44431-4

## Few-body benchmarks and signed-particle population control (step 25 §8.2)

The test problems and comparators of `docs/analysis/world_clocks.md` §8.2:
an exactly solvable entangling model, the regularised contact interaction of
few-boson studies, the standard many-body wave-function method, and the
signed-particle Wigner methods whose annihilation step faces the same
resolution limit as the contact sink.

- Moshinsky, M. — "How good is the Hartree–Fock approximation." *Am. J.
  Phys.* **36**, 52 (1968). Harmonically coupled particles in a harmonic
  trap; problem Q. https://doi.org/10.1119/1.1974410
- Bouvrie, P. A.; Majtey, A. P.; Plastino, A. R.; Sánchez-Moreno, P.;
  Dehesa, J. S. — "Quantum entanglement in exactly soluble atomic models:
  the Moshinsky model with three electrons, and with two electrons in a
  uniform magnetic field." *Eur. Phys. J. D* **66**, 15 (2012).
  https://epjd.epj.org/articles/epjd/abs/2012/01/d110417/d110417.html
- Zöllner, S.; Meyer, H.-D.; Schmelcher, P. — "Ultracold few-boson systems in
  a double-well trap." *Phys. Rev. A* **74**, 053612 (2006).
  https://doi.org/10.1103/PhysRevA.74.053612
- Zöllner, S.; Meyer, H.-D.; Schmelcher, P. — "Few-boson dynamics in double
  wells: from single-atom to correlated pair tunneling." *Phys. Rev. Lett.*
  **100**, 040401 (2008). The contact interaction mollified to a Gaussian of
  width 0.05; [problem G](../docs/analysis/world_clocks.md#test-problems-the-moshinsky-harmonic-model-q-and-the-smoothed-contact-interaction-g) is the same form at width 0.7.
  https://arxiv.org/abs/0709.3163
- Beck, M. H.; Jäckle, A.; Worth, G. A.; Meyer, H.-D. — "The
  multiconfiguration time-dependent Hartree (MCTDH) method." *Phys. Rep.*
  **324**, 1 (2000). https://doi.org/10.1016/S0370-1573(99)00047-2
- Alon, O. E.; Streltsov, A. I.; Cederbaum, L. S. — "Multiconfigurational
  time-dependent Hartree method for bosons." *Phys. Rev. A* **77**, 033613
  (2008). https://doi.org/10.1103/PhysRevA.77.033613
- McGuire, J. B. — "Study of exactly soluble one-dimensional N-body
  problems." *J. Math. Phys.* **5**, 622 (1964). https://doi.org/10.1063/1.1704156
- Calogero, F. — "Ground state of a one-dimensional N-body system." *J. Math.
  Phys.* **10**, 2197 (1969). https://doi.org/10.1063/1.1664821
- Sellier, J. M.; Dimov, I. — "The many-body Wigner Monte Carlo method for
  time-dependent ab-initio quantum simulations." *J. Comput. Phys.* **273**,
  589 (2014). Signed particles for several interacting particles, with
  annihilation on a phase-space grid.
- Shao, S.; Xiong, Y. — "A branching random walk method for many-body Wigner
  quantum dynamics." *Numer. Math. Theor. Meth. Appl.* **12**, 21 (2019).
  arXiv:1603.00159. https://arxiv.org/abs/1603.00159
- Xiong, Y.; Shao, S. — "The Wigner branching random walk: efficient
  implementation and performance evaluation." *Commun. Comput. Phys.* **25**,
  871 (2019). Resampling by annihilation on a uniform histogram: a
  deterministic error bounded by a power of the bin diameter (Theorem 4.1),
  about ten particles per bin needed, a four-dimensional helium-like test
  with 10^8 bins and more than 10^9 particles.
  https://www.global-sci.org/intro/article_detail/cicp/12832.html

## Moment-preserving resampling (step 26)

- Vranic, M.; Grismayer, T.; Martins, J. L.; Fonseca, R. A.; Silva, L. O. —
  "Particle merging algorithm for PIC codes." *Comput. Phys. Commun.*
  **191**, 65 (2015). Merging macroparticles in a phase-space cell while
  conserving charge, momentum and energy; positive weights only.
  arXiv:1411.2248. https://doi.org/10.1016/j.cpc.2015.01.020
- Faghihi, D.; Carey, V.; Michoski, C.; Hager, R.; Janhunen, S.; Chang,
  C. S.; Moser, R. D. — "Moment preserving constrained resampling with
  applications to particle-in-cell methods." *J. Comput. Phys.* **409**,
  109317 (2020). Resampling that keeps chosen moments exactly, by a
  constrained optimisation. arXiv:1702.05198.
  https://doi.org/10.1016/j.jcp.2020.109317

## Positive liftings of signed kernels, and pair chemistry as a sink

Cited by `docs/supplement/jordan_lifting_and_pair_chemistry.md` (Theorems HJ1,
HJ2; Proposition HJ5; §7). Pawula, Horn–Jackson, Hudson, Kac–van Moerbeke
and Spencer–Blunt–Foulkes are listed above.

- Ikeda, N.; Nagasawa, M.; Watanabe, S. — "Branching Markov processes I, II,
  III." *J. Math. Kyoto Univ.* **8**, 233–278 and 365–410 (1968); **9**,
  95–160 (1969). The general theory of processes in which a parent persists
  and emits; the class Theorem HJ1 lives in.
- Wagner, W. — "A random cloud model for the Wigner equation." *Kinet. Relat.
  Models* **9**, 217–235 (2016); WIAS Preprint 2083 (2015). A piecewise
  deterministic Markov process of weighted particles whose functionals solve
  the weak Wigner equation.
  https://oa.tib.eu/renate/items/67423cdb-e80c-46a9-8e0d-63d291056fc2
- Muscato, O.; Wagner, W. — "A class of stochastic algorithms for the Wigner
  equation." *SIAM J. Sci. Comput.* **38**, A1483–A1507 (2016). The family of
  signed-particle algorithms derived from pure jump processes on a general
  state space. https://doi.org/10.1137/16M105798X
- Shao, S.; Xiong, Y. — "A branching random walk method for many-body Wigner
  quantum dynamics." *Numer. Math. Theor. Meth. Appl.* **12**, 21–71 (2019).
  The Hahn–Jordan split of the Wigner kernel into two positive branches; the
  variance grows at the rate set by the positive parts, the sign problem of
  Theorem HJ2.
  https://ojs.global-sci.org/index.php/nmtma/article/view/14223
- Spekkens, R. W. — "Negativity and contextuality are equivalent notions of
  nonclassicality." *Phys. Rev. Lett.* **101**, 020401 (2008). Every
  quasi-probability representation of quantum theory has negativity; with
  Hudson and Theorem T5, why the sign can be relocated but never removed.
  https://doi.org/10.1103/PhysRevLett.101.020401 (arXiv:0710.5549)
- Booth, G. H.; Thom, A. J. W.; Alavi, A. — "Fermion Monte Carlo without fixed
  nodes: a game of life, death, and annihilation in Slater determinant space."
  *J. Chem. Phys.* **131**, 054106 (2009). Signed walkers, annihilation on
  coincidence. https://doi.org/10.1063/1.3193710
- Morse, P. M. — "Diatomic molecules according to the wave mechanics. II.
  Vibrational levels." *Phys. Rev.* **34**, 57–64 (1929). The binding well of
  Cyganski's bound-pair chemistry. https://doi.org/10.1103/PhysRev.34.57
- Sullivan, J. H. — "Mechanism of the 'bimolecular' hydrogen–iodine reaction."
  *J. Chem. Phys.* **46**, 73–78 (1967). The rate follows the iodine-atom
  concentration: H₂ + I₂ ⇌ 2HI, the call's example of pair exchange, is not
  an elementary four-centre reaction.

## The chord action: double path integrals and labelled continua

Cited by `docs/supplement/chord_action.md`. The first three place the chord
action (the difference of two worlds' actions across a chord, split into a part
linear in the chord and the compensated residual) in the double path integral;
the last four separate a label from a coordinate (Definition CA0).

- Feynman, R. P.; Vernon, F. L. — "The theory of a general quantum system
  interacting with a linear dissipative system." *Ann. Phys.* **24**, 118–173
  (1963). https://doi.org/10.1016/0003-4916(63)90068-X. The density matrix as a
  double path integral weighted by the difference of the two paths' actions.
- Marinov, M. S. — "A new type of phase-space path integral." *Phys. Lett. A*
  **153**, 5–11 (1991). The Wigner propagator as a phase-space path integral
  whose exponent is the difference of the Hamiltonian at shifted arguments.
- Polkovnikov, A. — "Phase space representation of quantum dynamics." *Ann.
  Phys.* **325**, 1790–1852 (2010). https://arxiv.org/abs/0905.3384. The
  truncated Wigner approximation keeps the part of the action linear in the
  quantum field; §III.1.3 writes the corrections as stochastic quantum jumps
  with signed weights.
- Kamenev, A. — *Field Theory of Non-Equilibrium Systems.* Cambridge
  University Press (2011). Classical and quantum (Keldysh) coordinates.
- Marsden, J. E.; Hughes, T. J. R. — *Mathematical Foundations of
  Elasticity.* Prentice-Hall (1983). Material (label) and spatial coordinates;
  the deformation gradient.
- Salmon, R. — "Hamiltonian fluid mechanics." *Annu. Rev. Fluid Mech.* **20**,
  225–256 (1988). Particle-relabelling symmetry and circulation.
- Padhye, N.; Morrison, P. J. — "Fluid element relabeling symmetry." *Phys.
  Lett. A* **219**, 287–292 (1996).
- Lanczos, C. — *The Variational Principles of Mechanics.* University of
  Toronto Press (1949). Time as a dependent variable in parametrised mechanics.

## A superposition with an empty gap: diffraction in time, spreading, nodes

Cited by `docs/supplement/zero_gap_superposition.md`.

- Moshinsky, M. — "Diffraction in time." *Phys. Rev.* **88**, 625–631 (1952).
  https://doi.org/10.1103/PhysRev.88.625. The free evolution of a plane wave
  cut off by a shutter, in terms of the complementary error function; the
  exact solution of the supplement is a sum of twelve of these.
- Hegerfeldt, G. C. — "Instantaneous spreading and Einstein causality in
  quantum theory." *Ann. Phys. (Leipzig)* **7**, 716–725 (1998).
  https://arxiv.org/abs/quant-ph/9809030. A state localised in a bounded
  region at one time is not localised at any later time.
- Nye, J. F.; Berry, M. V. — "Dislocations in wave trains." *Proc. R. Soc.
  Lond. A* **336**, 165–190 (1974). https://doi.org/10.1098/rspa.1974.0012.
  Zeros of a complex wave as isolated phase singularities with integer
  winding number.
- Smolin, L. — "A real ensemble interpretation of quantum mechanics."
  *Found. Phys.* **42**, 1239–1261 (2012). https://arxiv.org/abs/1104.2822.
  A positive ensemble of similar systems in one universe, each with a value
  of a chosen observable and a phase, evolving by a copy rule; §VI names the
  "nodes issue" (an unoccupied value can never be copied), which the empty
  gap realises on an interval (Remark ZG8).

## Interacting lines and Stueckelberg's evolution parameter (step 30)

Cited by `docs/analysis/interacting_lines.md`, with Hall, Deckert and Wiseman (2014)
under "Trajectory ensembles that sample rho(x) rather than W(x, p)".

- Donoso, A.; Martens, C. C. — "Quantum tunneling using entangled classical
  trajectories." *Phys. Rev. Lett.* **87**, 223202 (2001). An ensemble moved with the
  Wigner current divided by the density; no pairs are made.
  https://doi.org/10.1103/PhysRevLett.87.223202
- Feynman, R. P. — "The Theory of Positrons." *Phys. Rev.* **76**, 749–759 (1949). Pair
  creation as one line turning in time, with the picture of a bombardier over a road.
  https://doi.org/10.1103/PhysRev.76.749
- Horwitz, L. P.; Piron, C. — "Relativistic dynamics." *Helv. Phys. Acta* **46**,
  316–326 (1973). Makes Stueckelberg's parameter one universal time for many particles.
- Land, M. — "Discrete Symmetries of Off-Shell Electromagnetism" (2006).
  https://arxiv.org/abs/hep-th/0603213. §1.1 reviews Stueckelberg's 1941 model of pair
  creation and redraws his figure.
- Royer, A. — "Wigner function as the expectation value of a parity operator." *Phys.
  Rev. A* **15**, 449–450 (1977). The sign of W at a point as the sign of a mean parity
  about it (open item IL-SP7; summarised in the supplement `signs_as_parities.md` §2).
  https://doi.org/10.1103/PhysRevA.15.449
- Stueckelberg, E. C. G. — "Remarque à propos de la création de paires de particules en
  théorie de relativité." *Helv. Phys. Acta* **14**, 588–594 (1941).

## Signs as parities: the Wigner function as a mean parity, and its measurement

Supplement `docs/supplement/signs_as_parities.md`, and step 31, `docs/analysis/leaning_worlds.md`.
Royer (1977) is listed under step 30,
Banaszek and Wódkiewicz (1998) under negative probability.

- Gottwald, S. — "Many-Valued Logic." *Stanford Encyclopedia of Philosophy*.
  https://plato.stanford.edu/entries/logic-manyvalued/. The evenly spaced truth values of
  Łukasiewicz's systems and the four values of Belnap's, compared with leaning in step 31 §9.
- Grossmann, A. — "Parity operator and quantization of delta-functions." *Commun. Math.
  Phys.* **48**, 191–194 (1976). The same operators from Weyl quantisation; hence
  "Grossmann–Royer operators". https://doi.org/10.1007/BF01617867
- Royer, A. — "Measurement of the Wigner Function." *Phys. Rev. Lett.* **55**, 2745–2748
  (1985). Kick, switch on a symmetric well, read whether the level is even or odd.
  https://doi.org/10.1103/PhysRevLett.55.2745
- Royer, A. — "Measurement of Quantum States and the Wigner Function." *Found. Phys.*
  **19**, 3–32 (1989). The same at length, with a review of earlier proposals; p. 27 has
  2/h + W as a two-slit count. https://doi.org/10.1007/BF00737764
- Chountasis, S.; Vourdas, A. — *Phys. Rev. A* **58**, 848 (1998). Not read; cited for the
  pure-state identity through the next but one.
- Ozorio de Almeida, A. M.; Vallejos, R. O.; Saraceno, M. — "Pure state correlations:
  chords in phase space." *J. Phys. A* **38**, 1473 (2005).
  https://arxiv.org/abs/quant-ph/0410129
- Saraceno, M.; Ozorio de Almeida, A. M. — "Representation of superoperators in double
  phase space" (2015). https://arxiv.org/abs/1509.05286. Its (84): for a pure state, the square of W at a
  point is an integral over pairs of opposite points.
- Winkelmann, F.-R. et al. — "Direct measurement of the Wigner function of atoms in an
  optical trap" (2022). https://arxiv.org/abs/2205.15248. A proposal with simulations.
- Banaszek, K.; Wódkiewicz, K. — "Direct probing of quantum phase space by photon
  counting." *Phys. Rev. Lett.* **76**, 4344–4347 (1996).
- Leibfried, D.; Meekhof, D. M.; King, B. E.; Monroe, C.; Itano, W. M.; Wineland, D. J. —
  "Experimental Determination of the Motional Quantum State of a Trapped Atom." *Phys.
  Rev. Lett.* **77**, 4281 (1996).
- Lutterbach, L. G.; Davidovich, L. — "Method for Direct Measurement of the Wigner Function
  in Cavity QED and Ion Traps." *Phys. Rev. Lett.* **78**, 2547–2550 (1997).
- Leibfried, D.; Pfau, T.; Monroe, C. — "Shadows and Mirrors: Reconstructing Quantum States
  of Atom Motion." *Physics Today*, April 1998, 22–28. Royer's idea for a general reader.
- Ozorio de Almeida, A. M. — "The Weyl representation in classical and quantum mechanics."
  *Phys. Rep.* **295**, 265 (1998); "Entanglement in phase space" (2006),
  https://arxiv.org/abs/quant-ph/0612029. W as a field of probabilities for parity
  decompositions.
- Banaszek, K.; Radzewicz, C.; Wódkiewicz, K.; Krasiński, J. S. — "Direct measurement of the
  Wigner function by photon counting." *Phys. Rev. A* **60**, 674–677 (1999).
  https://arxiv.org/abs/quant-ph/9903027
- Bertet, P. et al. — "Direct Measurement of the Wigner Function of a One-Photon Fock State
  in a Cavity." *Phys. Rev. Lett.* **89**, 200402 (2002).
  https://doi.org/10.1103/PhysRevLett.89.200402
- Mukamel, E.; Banaszek, K.; Walmsley, I. A.; Dorrer, C. — "Direct measurement of the spatial
  Wigner function with area-integrated detection." *Opt. Lett.* **28**, 1317 (2003).
  https://arxiv.org/abs/quant-ph/0302126. A beam interferes with its own turned image.
- Smith, B. J.; Killett, B.; Raymer, M. G.; Walmsley, I. A.; Banaszek, K. — "Measurement of the
  transverse spatial quantum state of light at the single-photon level." *Opt. Lett.* **30**,
  3365 (2005). https://arxiv.org/abs/quant-ph/0507142
- Lvovsky, A. I.; Raymer, M. G. — "Continuous-variable optical quantum-state tomography."
  *Rev. Mod. Phys.* **81**, 299 (2009). https://arxiv.org/abs/quant-ph/0511044
- Wang, C. et al. — "A Schrödinger cat living in two boxes." *Science* **352**, 1087 (2016).
  https://arxiv.org/abs/1601.05505. Joint parity definite, each cavity's parity random.
- Tilma, T.; Everitt, M. J.; Samson, J. H.; Munro, W. J.; Nemoto, K. — "Wigner Functions for
  Arbitrary Quantum Systems." *Phys. Rev. Lett.* **117**, 180401 (2016).
  https://arxiv.org/abs/1601.07772
- Rundle, R. P.; Everitt, M. J. — "Overview of the phase space formulation of quantum
  mechanics with application to quantum technologies" (2021).
  https://arxiv.org/abs/2102.11095
- Booth, R. I.; Chabaud, U.; Emeriau, P.-E. — "Contextuality and Wigner Negativity Are
  Equivalent for Continuous-Variable Quantum Measurements." *Phys. Rev. Lett.* **129**,
  230401 (2022). https://arxiv.org/abs/2111.13218
- Koczor, B.; vom Ende, F.; de Gosson, M.; Glaser, S. J.; Zeier, R. — "Phase Spaces, Parity
  Operators, and the Born–Jordan Distribution." *Ann. Henri Poincaré* (2023).
  https://arxiv.org/abs/1811.05872

## Worlds with clocks: wave functions on phase space (step 32)

Step 32, `docs/analysis/opposite_worlds.md`. Royer (1977) is listed under step 30, Bell (1986)
and Dürr et al. (2003, 2004) under deterministic motion punctuated by stochastic creation.

- Rios, P. P. de M.; Ozorio de Almeida, A. M. — "On the propagation of semiclassical Wigner
  functions." *J. Phys. A* **35**, 2609–2617 (2002). https://arxiv.org/abs/math-ph/0111012.
  The two tips of a chord move by Newton, and not its midpoint; its (21) is Proposition OW8.
- Dittrich, T.; Viviescas, C.; Sandoval, L. — "Semiclassical propagator of the Wigner function."
  *Phys. Rev. Lett.* **96**, 070403 (2006). https://arxiv.org/abs/quant-ph/0508057. The Wigner
  function propagated by pairs of Newton trajectories, read at their midpoints.
- Dittrich, T.; Gómez, E. A.; Pachón, L. A. — "Semiclassical propagation of Wigner functions."
  *J. Chem. Phys.* **132**, issue 21 (2010). https://arxiv.org/abs/0911.3871. The same as a numerical
  method, with all N(N-1)/2 pairs of N trajectories; Morse potential, double well, cat states. The
  phase of a pair in its (11) changes at the rate of Proposition PW2.
- Lieb, E. H. — "Proof of an entropy conjecture of Wehrl." *Commun. Math. Phys.* **62**, 35–41
  (1978). https://doi.org/10.1007/BF01940328. Its Theorem 3 bounds how concentrated the
  density of worlds (the Husimi function) can be; used for Proposition WB2.
- García de Polavieja, G. — "A causal quantum theory in phase space." *Phys. Lett. A* **220**, 303–314
  (1996). https://doi.org/10.1016/0375-9601(96)00523-3. One particle guided by a wave on phase space,
  distributed by Husimi's function; on a line its motion is that of step 32 (OW9(a)). Read in full.
- Huber, J. D.; Kleinmann, M. — "Certain Quantum States Already Require Quantum Time Evolution" (2026).
  https://arxiv.org/abs/2610.32937. Within a class of brackets, some states stay acceptable in an anharmonic
  potential only under Moyal's; related to QR2 of step 34. Extracts read.
- Van Herstraeten, Z.; Chabaud, U. — "Differential hierarchy of the Husimi representation" (2026).
  https://arxiv.org/abs/2609.29388. Conditions at single points for a function to be the Husimi function of a
  state; the second is the condition for clocks (QR8 of step 34).
- Husimi's function as a density of something real, its dynamics and its paths: the list, with how each
  item was read, is in [`husimi_literature.md`](../docs/supplement/husimi_literature.md), §10 (Bopp 1956;
  O'Connell and Wigner 1981; Takahashi 1989; Skodje et al. 1989; García de Polavieja 1996; Appleby 1999;
  Trahan and Wyatt 2003; Veronez and de Aguiar 2013, 2016; Oliva et al. 2018; Zhdanov and Bondar 2020;
  Drummond 2021; Friederich 2021, 2025; DeWitt and Feintzeig 2025; Reid and Drummond 2022, 2023; Gärttner et al. 2023; Friederich
  and Tyagi 2026).
- Husimi, K. — *Proc. Phys. Math. Soc. Jpn.* **22**, 264 (1940). The function that is the density of
  worlds for a Gaussian packet. Not read; cited through Royer (1985).
- Klauder, J. R. — *J. Math. Phys.* **4**, 1055 (1963). The same for a packet of any shape. Not read;
  cited through Royer (1985).
- López, H.; Martens, C. C.; Donoso, A. — "Entangled trajectory dynamics in the Husimi
  representation." *J. Chem. Phys.* **125**, 154111 (2006). https://doi.org/10.1063/1.2222368.
  Interacting trajectories for a positive density. Abstract read.
- Drummond, P. D.; Reid, M. D. — "Retrocausal model of reality for quantum fields." *Phys. Rev.
  Research* **2**, 033266 (2020). https://arxiv.org/abs/1909.01798. The Husimi (Q) function as the
  probability of what is real. Extracts read.
- Auger, F.; Chassande-Mottin, É.; Flandrin, P. — "On Phase-Magnitude Relationships in the
  Short-Time Fourier Transform." *IEEE Signal Process. Lett.* **19**(5), 267–270 (2012).
  https://doi.org/10.1109/LSP.2012.2190279. Proposition OW17 for signals. Abstract read.
- Janssen, A. J. E. M. — "Bilinear phase-plane distribution functions and positivity." *J. Math.
  Phys.* **26**, 1986 (1985). https://doi.org/10.1063/1.526868. States Wigner's theorem (1971) that a
  bilinear density with the right marginals must be negative for some states. Abstract read.
- Grossmann, F. — "Coupled coherent states method for tunneling dynamics: an interpretative
  study" (2024). https://arxiv.org/abs/2402.13847. Tunnelling from paths that go over the barrier.
- Shalashilin, D. V.; Child, M. S. — *J. Chem. Phys.* **113**, 10028 (2000). Coupled coherent
  states. Not read; cited through Grossmann.
- Torres-Vega, G.; Frederick, J. H. — *J. Chem. Phys.* **93**, 8862 (1990); **98**, 3103 (1993).
  Wave functions on phase space. Not read; cited through de Gosson.
- de Gosson, M. A. — "Schrödinger equation in phase space" (2005).
  https://arxiv.org/abs/math-ph/0505073. The packet g in general, and the marginals.
- Spence, C. D. — "Classical and semi-classical limits in phase space" (2023).
  https://arxiv.org/abs/2305.18644. Newton's transport with the action as phase.
- Gay-Balmaz, F.; Tronci, C. — "From quantum hydrodynamics to Koopman wavefunctions I" (2021).
  https://arxiv.org/abs/2104.13185. The Koopman–van Hove equation: classical mechanics as a
  unitary motion on phase space, with a phase that runs at the Lagrangian.
