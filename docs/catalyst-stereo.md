# Stereochemistry in reaction catalyst channels

Run `python3 scripts/project.py test-java` with the prepared pin.
[CatalystStereoTest](../validation/java/src/test/java/CatalystStereoTest.java)
uses synthetic examples for the [reaction encoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/ReactionEncoder.java).
No catalytic activity or reaction feasibility is assumed.

## Traversal, atom maps and geometry

All 24 permutations of the four ligands of CFClBrI are read with both
tetrahedral markers. Priority decreases from I through Br and Cl to F.
In that order @ gives S, and each odd permutation exchanges the
interpretation of the markers. A separate check starts with the order
of ligand indices in each decoded graph. The
[atom parity convention](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java)
places the last index away from the viewer. Reordering to decreasing
atomic number changes handedness on each swap. This gives a test of
the raw parity even without coordinates.

For each of 48 traversals, add catalyst atom maps 31–35. The five output
fields must be unchanged. The original catalyst retains all five labels.
Carbon and oxygen in the two participants have map numbers 7 and 11.
The combined record includes these only when requested. Catalyst labels
remain outside the participant mapping channel. Excluding catalysts at
decode must give an empty list.

A mixed list of S, E, R, Z and a repeated S tests ordering, multiplicity
and separation of adjacent entries. F/C=C/Cl has the halogens on
opposite sides. Reversing the second slash places them on the same
side. Check the combined string, separate strings and separate byte
fields with and without absolute coordinates and with and without
coordinate invention. Check the byte extractor independently.

## Absolute 3D check

Place the center at (3,−2,1) Å. The ligand offsets in priority order
are (1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1). The determinant of
the first three ligand vectors measured from F is +16 Å³, so the
ordering is anticlockwise with F behind the center. Reflection of
the offsets across the xy plane gives the opposite hand.

Compare each coordinate component to the synthetic position within
0.056 Å. In this fixture the absolute deltas on bonded edges are all
one, so their signed values occupy exact endpoint bins. The 16-bit
logarithmic bond-length encoding gives relative error at most
exp(ln(2000)/(2 × 65535)) − 1, below 0.000059. For absolute shifts
the inverse map in bond units is 2048 k / (32768 − k). For these
origins |k| ≤ 38. A half-bin therefore contributes less than 0.055 Å
at bond length √3 Å. The allowance also covers the scale error on
the shifted positions. No tolerance for arbitrary molecules follows.

## Coordinate-free input

[IDCodeParser(false)](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParser.java)
preserves encoded parities but can omit the coordinates and wedges
needed for a new IDCode. In a local check, immediately re-encoding
such a catalyst merged the two tetrahedral hands. Requesting coordinate
invention preserved their identities. For coordinate-free molecules
the test therefore checks index-relative parity directly. CIP and
re-encoding are checked with geometry. The byte extractor requests a
2D rendition, including when the original catalyst was 3D.

The three methods passed twice on 8b796f0e and once on 8172df5a.
In a temporary copy, suppressing all stereo information in the catalyst
writer caused all three to fail. A separate [participant coordinate
issue](reaction-3d.md) concerns field boundaries earlier in the record.
