-- The axioms each cited theorem rests on (skill `lean`, "Recorded results").
-- Run with run_lean(project="wpmw") after a lean_build of the cited commit.
-- Each line must list at most propext, Classical.choice and Quot.sound.
import Wpmw

#print axioms Wpmw.residual_odd
#print axioms Wpmw.residual_quadratic
#print axioms Wpmw.residual_cubic
#print axioms Wpmw.FluxLines.current_unique_1d
#print axioms Wpmw.FluxLines.chord_continuity
#print axioms Wpmw.FluxLines.hasFDerivAt_residual
#print axioms Wpmw.FluxLines.segment_eq_chordMean
#print axioms Wpmw.FluxLines.multiplier_unique
#print axioms Wpmw.FluxLines.chordMean_radial
#print axioms Wpmw.FluxLines.chordMean_symm
#print axioms Wpmw.FluxLines.chordMean_unique
#print axioms Wpmw.DirectedWorlds.net_crossing
#print axioms Wpmw.DirectedWorlds.net_crossing_carrier
#print axioms Wpmw.DirectedWorlds.net_crossing_loop
#print axioms Wpmw.DirectedWorlds.four_readings
#print axioms Wpmw.DirectedWorlds.reflect_involutive
#print axioms Wpmw.DirectedWorlds.reflect_boost
#print axioms Wpmw.DirectedWorlds.fold_smooth_in_parent_frame
#print axioms Wpmw.RateLaw.generator_zero_diag
#print axioms Wpmw.RateLaw.chord_antisymm
#print axioms Wpmw.RateLaw.chord_not_generator
#print axioms Wpmw.RateLaw.closure
#print axioms Wpmw.RateLaw.no_one_body_rule
#print axioms Wpmw.RateLaw.one_body_flux
#print axioms Wpmw.MovingMirror.mirror_elastic
#print axioms Wpmw.MovingMirror.mirror_energy
#print axioms Wpmw.MovingMirror.mirror_energy_mass
#print axioms Wpmw.MovingMirror.mean_energy
#print axioms Wpmw.MovingMirror.pair_force_cancel
#print axioms Wpmw.MovingMirror.rel_velocity_boost
#print axioms Wpmw.MovingMirror.two_body_energy
#print axioms Wpmw.InteractingLines.straddle_step
#print axioms Wpmw.InteractingLines.flux_divergence
#print axioms Wpmw.InteractingLines.straddle_deriv
#print axioms Wpmw.InteractingLines.cross_net
#print axioms Wpmw.InteractingLines.cross_single
#print axioms Wpmw.InteractingLines.cross_minimal
#print axioms Wpmw.InteractingLines.cross_birth
#print axioms Wpmw.InteractingLines.four_actions_flux
