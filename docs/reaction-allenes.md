# Allene stereochemistry in external reaction records

`ReactionAlleneTest` extends the [external reaction checks](reaction-stereo.md). The input connection tables are constructed directly in Java without an embedded reaction code. They describe stereochemical exchange, without assuming a reaction mechanism. The relevant paths are `RXNFileParser`, the two RXN writers, `MolfileParser`, `MolfileCreator`, `MolfileV3Creator` and `StereoMolecule.validateESR`.

## Geometric expectation

In file coordinates the three carbons of F–CH=C=CH–Cl are at (−1, 0), (0, 0) and (1, 0), with maps 34, 13 and 57. F at (−2, 1) has map 63. Cl at (2, −1) has map 26. Both halogens outrank H. Looking down the axis from the left, a solid wedge to F projects to the left while the remote Cl projects down. The turn from left to down is counterclockwise, giving S. Viewed from the right, a solid wedge to Cl projects right while F projects up, again giving S. A dashed wedge reverses the assignment. The central carbon carries the axial configuration even though the drawn wedge starts at an end carbon.

* For each RXN version, all 120 atom orders and all 24 bond orders are combined. The wedged terminus and hand vary, with the opposite hand on the product. Across 5,760 records the map-indexed graph, implicit hydrogen counts, center location, absolute labels and partition into two identities are checked.
* A further 96 input records cover every before/after hand combination. Both writers are read with the embedded-code path enabled and with it bypassed. Unmarked axes, a deliberately incorrect expected hand and relative groups control the interpretation. For singleton relative groups a change of the drawn hand need not change the identity.
* The OCL convention for single-bond “either” is an independent racemic site. Both V2000 code 4 and V3000 CFG=2 are tested in 480 additional records with both wedge ends, changing atom and bond order, and an optional ordinary H placed first. Its presence changes the atom indices during helper generation. Explicit V3000 STEABS, STERAC and STEREL collections are checked separately.

## molfile-003 awaiting review

The Java observations use `PIN = true`. Proposed outcomes were run from a temporary test copy.

1. During reading, `buildBond` puts the “either” group on the terminal atom. The terminal atom is not itself a stereocenter, so the marker is cleared in `validateESR`. The allene is read as a definite hand. The proposed change resolves the owner after all bonds are available, preparing neighbors on a copy to preserve the original hydrogen indices.
2. Group numbers for independent sites can also coincide with later explicit V3000 groups. An ordinary tetrahedral “either” site and a distinct STERAC1 member are joined, while STERAC5 avoids the collision. Assigning the independent groups after reading explicit declarations prevents this collision, including for the corrected allene owner. The tests also exercise STERAC32 and parser reuse.
3. The V2000 writer checks ESR at the wedge origin, so the “either” code is omitted for a separate allene group. The illustrated two axes each belong to a singleton AND group. Inverting either independently preserves identity. If both are forced into one group only simultaneous inversion is equivalent, producing two classes instead of one across four drawings. The tests cover two allene axes or one tetrahedral and one allene center. A deliberately shared group is retained.

These changes leave the choice of the largest AND group to the existing writer policy, including the separate [molfile-002](reaction-stereo.md) proposal. Coverage does not extend to arbitrary multiple relative groups in V2000, query files, multiple conflicting wedges on one axis or more groups than OCL can represent.

## Verification

Maven `-Dtest=ReactionAlleneTest` passed seven tests without skips. JUnit passed twice on 8b796f0e and once each on 2026.12.2 and 4a80692d. With the corrected expectations, all unchanged versions failed `eitherOwner`, `groupRoundTrip` and `explicitGroupNumber`. On the snapshot the reader change alone left the round-trip failure. The writer change alone left all three. The joint correction passed on pin and snapshot.

The Java 8 example was checked on all three unchanged builds and both corrected builds, also with molfile-002 on pin and snapshot. All ten focused tests including the prior largest-group cases passed on both combined builds. Another 52 tests for reaction files, stereo, molfile parity, isotope exchange and related routes passed on both the unmodified pin and the isolated molfile-003 correction.
