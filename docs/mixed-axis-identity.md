# Relative identity across atom and bond centers

`Molecule.setAtomESR()` and `setBondESR()` explicitly place atoms and
bonds with matching type and number in one relative stereo group.
`Canonizer.canNormalizeGroupParities()` orients the atom centers.
The bond side of a mixed group must follow the same inversion when
ranking, encoding and drawing a canonical copy.

## Independent expectations

`MixedAxisIdentityTest` uses a hindered biaryl bearing four different ortho
halogens and a distinguishable tetrahedral or allene center. An additional
amine-substituted biaryl supplies a second distinguishable axis. For a single
AND group, simultaneous inversion of all members gives the same pair of
enantiomers. With two or three sites this gives two or four classes. For
absolute stereochemistry, all four or eight assignments remain distinct.

The test compares membership of those classes, including negative controls.
It also checks the signs of atom and axis CIP descriptors before and after
decoding or copying. Their joint inversion preserves the equality of the
two signs. No particular absolute sign or literal ID is assumed.

## canonical-007 · provisional upstream discrepancy

On 8b796f0e, inverting just the atom gives the same ID. Inverting all group
members gives a different ID. Merely counting IDs would miss this error.
Two of the four inputs are decoded into the opposite relative configuration
for each of the tetrahedral and allene fixtures. Canonical copies lose the
tetrahedral relationship in two cases. The original allene copy retains its
configuration because the wedge starts at a terminal atom.

The proposal propagates an atom group's inversion to its known single-bond
axes at ranking and encoding. Canonical copies invert the corresponding
wedges at either end of the axis, including allene termini. No change is
made to axis-only group orientation. A trial of post-ranking normalization
for axes alone destabilized IDs for two identical disconnected biaryls with
different ESR assignments and was excluded.

## Checks

- Offline Maven `-Dtest=MixedAxisIdentityTest test` passed six tests.
  Console runs reproduced committed observations twice on pin and once
  on 2026.12.2 and 4a80692d. Setting `PIN = false` enables the independent
  assertions. Four tests failed on each parent and all six passed on
  corrected pin, corrected snapshot and the combined snapshot with
  canonical-002 through canonical-006 and racemate-001. The standalone
  example printed true then false on parents and false then true on fixes.
- The class comparisons cover 108 starts across absolute and relative
  groups, two shuffled orders plus the original and sparse group labels.
  An additional snapshot run checked OR and its distinguish mode after the
  earlier axial flag correction. Adjacent suites passed 85/85 on patched pin.
- An additional 1,024 snapshot checks including identical disconnected
  components retained IDs through canonical copies and decoding. This
  checks idempotence only. General symmetry and group ranking, axes-only
  groups and V2000 conversion of bond centers remain open.
- With racemate-001, 64 starts per build covered 1, 2, 7, 8, 9, 30, 31
  and 32 groups, four configurations, an optional absolute center and three
  successive requests. Mixed membership and group counts survived on pin,
  snapshot and the combined snapshot. When all 32 groups are occupied,
  a further absolute center stays absolute because the setter cannot
  allocate a new group. The IDCode writer emits three group bits, so
  round trips were checked only up to eight groups of the same type.

No reference outputs were regenerated. Independent review remains pending.
