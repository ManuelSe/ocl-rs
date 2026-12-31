# Constrained Monte Carlo proposals on a flexible chain

[ConstrainedPoseTest](../validation/java/src/test/java/ConstrainedPoseTest.java)
examines the proposal step used in maximum common substructure (MCS)
docking. [DockingEngineTest](docking-engine.md) exercises the one-rotor
case. The [eight-step study](pose-paths.md) samples unrestricted moves on
pentane. This panel asks whether the requested bonds remain locked when
several rotations can move the same site.

## Inputs and predictions

Use an explicit, synthetic 1-hexanol chain with six carbons labelled 0
through 5, oxygen 6 and all 14 hydrogen atoms. The terminal methyl bond
is always locked. There are five rotors, including the final C–O bond
that can turn just the hydroxyl hydrogen. Cutting after heavy site j
splits the 21 sites into the following groups.

| j | Sites on methyl side | Sites on oxygen side | Moving side |
| ---: | ---: | ---: | --- |
| 1 | 7 | 14 | Methyl |
| 2 | 10 | 11 | Methyl |
| 3 | 13 | 8 | Oxygen |
| 4 | 16 | 5 | Oxygen |
| 5 | 19 | 2 | Oxygen |

The two builds of the same graph use different atom order, bond direction
and bond insertion order. One inserts heavy bonds in chain order. The
other uses cuts 5, 2, 0, 4, 1, 3. The state slots follow ascending bond
index after excluding cut 0. The constraint argument takes original
bond indices. The selection step takes the index in the remaining list
and must recover the correct state slot.

For both graph orders check the original frame and a quarter-turn about
the z axis through the original all-site mean followed by a translation
of (0.75, −1.5, 0.25) Å. Derive initial torsions by projecting the two
outer bonds onto the plane perpendicular to the central bond and using
an oriented angle. A separate Java Random initialized with 12345 predicts
the magnitude, sign and index of each draw. No draws are consumed when
every bond is locked. This uses the Java random number contract and no
OCL torsion, rotation or atom selection routines in the prediction.

Predict each new Cartesian position by Rodrigues' formula using the
current axis from the moving side toward the stationary side. This
incremental construction checks the implementation that instead restores
the input geometry and sets all torsions in bond order. Compare angles
modulo 2π within 10⁻¹⁰ radians and coordinates within 10⁻¹⁰ Å per component.
The bounds allow binary64 rounding through 32 rotations and repeated
projections on non-collinear coordinates of order ten Å. The six rigid
state entries must remain unchanged.

Each trajectory goes through all 32 masks in increasing order, taking 32
steps per mask. Restore the starting geometry between masks and retain
the random stream. Every allowed slot must actually be selected during
its block. A fifth trajectory repeats the reordered, transformed case
with a scripted rejection after every fourth eligible move. Compare the
proposed geometry first, then restore the saved raw state and require
the previous Cartesian positions before continuing on the same random
stream.

## Reproduction and controls

Run the three methods with `python3 scripts/project.py test-java` after
setup. The standalone Java 21 comparison ran each of the following
builds in fresh JVMs with assertions enabled and disabled.

| Build | Frames | Scripted restorations | Failed tests |
| --- | ---: | ---: | ---: |
| Pin 8b796f0e | 5,120 | 248 | 0 |
| Upstream 46b34fc3 | 5,120 | 248 | 0 |
| Combined tree 18becf9a | 5,120 | 248 | 0 |

The largest angular residual was 7.11 × 10⁻¹⁵ radians and the largest
component residual was 1.20 × 10⁻¹⁴ Å. A separate development capture
ran nestedRotors, mixedOrder and rejectedMoves in that order. At the
forecast comparison before each rollback, write the eleven observed
state entries followed by the 63 Cartesian entries using
`DataOutputStream.writeDouble`, without a header. The six captures
had the same SHA-256
`4e54e76a8f0490502cc95cdfe372a46db406ca90b0b58bd5aedb69a743a1795d`.
The digest records Java observations. The assertions use the independent
geometry and move predictions above.

Six isolated temporary edits were detected. Using the draw index as
a state slot, looking up locks by slot and consuming a random draw while
fully locked each changed the expected torsion. Omitting the coordinate
refresh and rotating the larger side each failed Cartesian prediction.
Subtracting an extra turn when restoring a state below −π preserved the
periodic angle but failed raw state restoration.

This is a deterministic proposal and restoration check. It does not
estimate selection probabilities, assess MCS choice or model docking
scores, energy minimization or the acceptance rule.
