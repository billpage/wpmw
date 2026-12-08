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
