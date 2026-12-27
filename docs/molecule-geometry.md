# Molecule geometry

[MoleculeGeometryTest](../validation/java/src/test/java/MoleculeGeometryTest.java)
and [UnbondedLengthTest](../validation/java/src/test/java/UnbondedLengthTest.java)
use constructed point sets and separate geometric identities.

## Length and position

* The centroid is an unweighted average, even for mixed elements and
  isotopes. Empty input returns null. The tests check a subset, centering
  followed by translation, reuse of a bounds rectangle and the difference
  between three-dimensional translation and planar scaling.
* Ordinary bonds take precedence over metal-ligand bonds. Bridge
  queries are excluded. The hydrogen switch excludes plain attached
  hydrogen but keeps deuterium. A separate coordinate array can be
  passed without editing the stored positions.
* geometry-002 concerns documentation only. With no eligible bonds a
  scale of 0.6 times the smallest positive separation is used, or the
  default if none exists. The comments variously describe the minimum
  and mean. The tests use 3–4–5 triangles, four scale factors, duplicates,
  prefix limits and explicit defaults. The mutable global default is
  restored even on failure. The proposed comments produce identical
  Molecule and ExtendedMolecule class files on the parent and patch.

## Orientation and torsion

The bearing is measured from positive y towards positive x. A grid of
120 nonzero vectors is compared with atan2(dx, dy). For 9,409 pairs
between −π and π the wrapped difference preserves sine and cosine.
Both signs of an exact half turn are preserved. The signed torsion
fixture lies along the x axis with one arm on positive y. Rotating
the other arm by θ produces −θ in the OCL convention. The 47 cases
are repeated after translating, reversing the atom order and rotating
the whole system. Absolute tolerances are in radians for angles and
in input coordinate units for points. They allow accumulated rounding
in the trigonometry and the rigid transformations of these small inputs.

The planar editor restores positions relative to its initial snapshot.
Selection and reflection are checked separately. Two stereochemical
inputs check that reflection swaps wedge direction while retaining
identity in a fresh molecule. These cases do not specify arbitrary
three-dimensional mirror operations.

## geometry-001

Molecule.getAngleDif uses a separate repeated-addition loop from
[util.Angle](util-angle.md). At 2⁶⁰ radians the nearest smaller
representable value is 128 radians away. Subtracting one turn rounds
back to the original. The example was bounded externally at two seconds
on each unchanged build. The regular pin test checks nonprogress by
subtraction and characterizes a terminating 128-turn example. With
the proposed expectations the first differing assertion prevents
execution of the large input on the unchanged pin. The correction
reduces differences above one turn and handles subtraction overflow.
Modulo uses the stored double value of a turn. It cannot recover phase
information lost in measuring a large angle. Ordinary OCL bond-angle
callers use the bounded range. No pin change is implied.
