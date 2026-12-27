# Removing explicit hydrogen from mapped stereocentres

## External reactions and independent expectations

`HydrogenAxisRemovalTest` extends the [external allene records](reaction-allenes.md).
The six file atoms have sparse identifiers distinct from their map numbers.
The reactant and product have opposite configurations of F–CH=C=CH–Cl.
These are identity checks and imply no reaction mechanism.

An explicit H at map 29 is attached to the left carbon. A solid wedge to
H implies the opposite projection for F from the solid wedge to F in
the earlier fixtures. Both halogens outrank H. In the OCL convention
used there this gives `cAtomCIPParityRorM`, reversing the wedge gives
`cAtomCIPParitySorP`. Removing ordinary H with 2D stereo handling must
leave the remaining bond orders, hydrogen counts, handedness, map
numbers and molecular identity intact.

* `terminalWedge` takes all 720 permutations of the atom records, paired
  with repeated permutations of all 120 bond orders. Each of the 1,440
  participants is checked on a copy before editing. The actual input
  ranges from unprepared to symmetry helpers, including neighbours,
  rings, parities and CIP. Opposite hands must stay distinct.
* `rxnPaths` checks ordinary H and masses 1, 2 and 3, both wedge
  directions, and equivalent wedges on F. With both V2000 and V3000
  writers, reading the connection tables preserves the explicit H and
  map. The default reader prefers the embedded reaction code. Plain H
  becomes implicit and its number is absent, while isotope maps and
  the central configuration survive. This follows the deliberate
  exclusion of map numbers from `ExtendedMolecule.isSimpleHydrogen`
  and the use of `getAtoms()` in the mapping codec. Callers needing the
  complete explicit graph can read the tables with `ignoreIdCode=true`.
  This comparison makes no change to the codec or catalyst handling.
* `controls` checks isotope retention and that a surviving wedge to F
  is sufficient. `noAssignedHand` includes a missing wedge and a wedge
  pointing from H. Neither initially encodes a valid configuration.
  Passing false to the removal method explicitly skips 2D repair.

## stereobond-004 under review

On 8b796f0e, removing a wedged ordinary H with
`ExtendedMolecule.removeExplicitHydrogens(true)` collapses both valid
hands to one unknown configuration. Validation fails after deletion.
The method records the atom losing the bond and calls
`setStereoBondFromAtomParity` on it. A terminal carbon of an allene
does not own the parity. The central carbon does. The proposed change
uses `findAlleneCenterAtom` to address that carbon and the existing
stereo-bond assignment method to redraw the wedge.

`freeOppositeEnd` checks preservation of a neighbouring tetrahedral
centre whose wedge points **towards** an allene terminus. Its wedge
cannot be used for the axis. A free bond at the other end suffices.
In `noSpareBond` both available bonds belong to such neighbours.
The candidate preserves both neighbouring configurations and the
existing loss of axial information. Repositioning a neighbouring
wedge is outside this change. This limitation is also in the draft.

The change is independent of stereobond-001, which addresses clearing
a wedge before the hydrogen is removed. The internal calls in
`CoordinateInventor`, `SmilesParser` and `Fragmenter3D` pass false.

## Tetrahedral comparison

`HydrogenWedgeGeometryTest` tests CHBrClF with the wedge pointing to
each of Br, Cl, F and H. In Cartesian coordinates, height +1 represents
a solid wedge and −1 a hashed wedge. Other heights are zero. Subtract
the H vector from the three remaining sites, ordered Br, Cl, F. A
negative determinant gives R and a positive determinant gives S. This
is a drawing convention, not a model of tetrahedral bond angles.

The four directions use a 15° grid and a minimum spacing of 30°.
For the three plain bonds every successive angular gap must be below
180°, following the single-wedge geometry in
[IUPAC graphical recommendations ST-1.1.2](https://iupac.qmul.ac.uk/drawing/stereo.html).
Both signs and reflected drawings give 4,416 starts. Every source and
edited molecule agreed with the independent orientation and passed
validation. In a separate unreflected diagnostic outside this angular
criterion, 1,198 of 5,544 starts changed assignment. This is recorded
as a sensitivity to the drawing. No general tetrahedral correction is
proposed for these inputs.

## Checks

The six allene methods ran on the pin, release 2026.12.2, 4a80692d
and the combined review build through wave 201. With the isolated
candidate on each build exactly `terminalWedge` and `freeOppositeEnd`
switched outcomes in both directions against a temporary copy with
`PIN = false`. The Java 8 example printed false before and true after.
The tetrahedral grid passed on the pin, corrected pin, snapshot and
corrected combined build. Offline Maven passed all 50 focused tests.
The 97 adjacent and focused tests passed on both pin paths.

A supplementary pin sweep varied the two ends, wedge directions,
H/D/T, opposite substituents, bond and atom order, absolute and
relative groups, helper preparation, rotations and reflections. It
included 69,120 starts with a free replacement bond, including
retained-wedge controls. All sources passed validation. The pin lost
11,520 configurations. With the change, all 69,120 retained CIP,
group type, validity and IDCode.
