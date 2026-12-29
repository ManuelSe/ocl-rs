# Handedness and torsion sampling

## Design before collection

Use [TwoRotorProbe](../validation/ensembles/TwoRotorProbe.java) for
its five-heavy-atom stream. Here 2-chlorobutane has one rotatable
heavy-atom bond. Request the first three poses with pure random
selection, a limit of 400 sets and no cache or rigid minimization.
Retain early exhaustion and all unfilled slots as a separate state.
Seed 1 was used only to check record layout and orientation.

Pair C[C@H](Cl)CC with CC[C@@H](Cl)C. For the mirror pair exchange
@ and @@. In the order methyl, stereocentre, chlorine, methylene,
terminal methyl, use indices 01234 and 42310 respectively. Check
the element and single bond at every position and all non-edges.
The determinant of the three vectors from the centre to methyl,
chlorine and methylene, in that order, must be positive for the first
two forms and negative for their mirrors. Looking down the first
bond, the remaining neighbours turn anticlockwise for @. The
reversed traversal exchanges methyl and methylene, reversing that
local convention. Reject degenerate or nonfinite coordinates.

Classify chlorine, centre, methylene and terminal methyl by the same
signed sectors as the [two-rotor comparison](two-rotors.md). Reflect
the two gauche labels on the mirrored forms. Reflection leaves anti
and exhaustion unchanged. An achiral environment motivates comparing
the reflected distributions. No single-seed reflection or uniform
torsion probability is required.

Use 8,192 common seed blocks. Take six leading bytes of SHA-256 of
ASCII ocl-handed-v1/i, unsigned big endian for i from 0 to 8191.
Keep both traversals and both enantiomers in one block. Check each
slot and state across traversals at each configuration, then across
configurations at each traversal. These 48 paired differences have
range width two. Require the absolute observed effect plus
sqrt(2 log(96/0.01)/8192) below 0.10 in every case. This coarse
margin screens for shifts of ten percentage points. Require joint
power above 0.99 at zero effect by the two-sided Hoeffding and union
bounds, under the independent pseudorandom block model. Repeat the
capture with three and five workers and require exact bytes.
