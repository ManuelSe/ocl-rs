# Bridgehead nitrogen and relative configurations

[Protocol](nitrogen-cage-design.md) · [CCD receipt](../reports/ccd-bridge.json)

## What is being checked

The three paths in a bicyclic graph have lengths a, b and c in edges,
in increasing order with ties allowed. The shortest ring through the
junction has a+b edges. In the OCL heuristic the bridge has c−1
internal atoms and the nearest junction on that ring is a edges
away. NitrogenCageTest expresses the source thresholds as a table of
maximum c by the two shorter paths and opposite junction type.
This is a compatibility test of a heuristic. The ring size and
stereochemical transformation laws have separate graph and geometric
justifications.

There are 156 path triples and four partner types. The 29,952 checks
cover six path permutations, reversed numbering, reversed insertion
and both ring and CIP helpers. Removing any of the six methylene
bridges of a subdivided tetrahedron disables the cage exception
with four N junctions. Controls cover a flat nitrogen query, simple
rings and a tertiary amine. Changing the six-internal-atom limit to
five fails the path table at lengths 3, 3, 7.

With three distinct paths of two to nine edges and an exocyclic
methylene at the far junction, the only possible local stereo label
is at nitrogen. The drawings are artificial 3D frames. Of 56 triples,
only 2, 4, 5 distinguishes the mirrors by default. All 56 do with
ASSIGN_PARITIES_TO_TETRAHEDRAL_N. Across 5,376 frames the ID of a
given orientation is invariant under the ordering changes.

## Independent geometry on CCD development graphs

Of 41,857 records, 25,253 passed the composition, coordinate, order
and valence filters. Removing the nitrogen leaves all three neighbours
connected at 1,782 sites. Breadth-first distances between those
neighbours plus two give the minimum cycle length. All 7,128 frames
agree on shortest cycle size and the three incident ring bonds.
The 1,593 flat calls, 30 bridge calls and 159 other calls have
overlapping distances to the neighbour plane. Coordinates alone
cannot establish inversion rates.

Three details mattered in the comparison.

* The first reader passed order 3 directly as a bond type. Five
  ring counts were wrong, including KHL atom 31 (zero based).
  Molecule.bondOrderToType maps a triple bond to type 4. The
  corrected reader reproduces all three ring bonds.
* On reflection, 14 of 30 assigned sites retain the same raw
  Canonizer.getTHParity. That value uses priority order. The parity
  stored by setParities uses atom indices. All 30 index-based
  parities reverse under reflection and under reversing the order
  of the three neighbours.
* The first signed-volume comparison treated every site as absolute.
  In 13 cases the nitrogen belongs to a two-centre pseudo group.
  Canonizer.canFindPseudoParities can invert a group together. Both
  members must agree on the inversion. The checker takes a decimal
  determinant of three neighbour vectors, using the fourth neighbour
  as origin for four-coordinate partners. It checks all 68 absolute
  and 52 relative frames. All 52 relative frames require a shared
  inversion. An isolated flip fails, and flipping both members
  preserves the relation. Eight damaged inputs are rejected.

These were comparison errors. No upstream patch was needed.
The signed-volume check is conditional on assignment. It cannot
establish whether a missing assignment is physically warranted.

## Replay

Prepare the development reference with scripts/ccd.py. In the comparison
environment run the following with the pinned, upstream and combined
jars respectively. The original comparison used 8b796f0e, 46b34fc3
and the combined tree 0db83626. The receipt binds the jar bytes.
No reserved geometries are read.

```sh
python scripts/ccd_bridge.py "$reference" validation/differential/CcdBridge.java \
  "$pin" "$master" "$combined"
```

The six captures with assertions enabled and disabled agree exactly.
Two independent executions returned the same receipt.
