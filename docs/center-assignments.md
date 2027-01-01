# Reaction centre assignment classes

[CenterAssignmentTest](../validation/java/src/test/java/CenterAssignmentTest.java)
covers the [reaction centre mapper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/mapping/ReactionCenterMapper.java)
after the initial mapping. The [package helper](../validation/java/src/test/java/com/actelion/research/chem/reaction/mapping/CenterClassAccess.java)
calls all ten public methods of the package-visible class
`UnmappedCenterAtoms`. It adds no production API. See the
[public scoring and mapping controls](reaction-mapping.md) for the
separate issue of the reported count after permutation.

## Independent enumeration

Use the four carbons of a C–N–C–N–C–N–C path, with three paired
nitrogens. Supply different orders of carbon indices on each side.
Keep the molecule and seeded labels intact. Vary the number of carbon
indices from one to four, skipping the obvious one-to-one case.
An unequal subset tests the internal assignment helper only. The
documented public use assumes stoichiometry.

For each of 15 sizes, select subsets of the possible atom pairs.
A valid subset has size equal to the smaller side and repeats no
endpoint. These sets give 134 assignments. Compare the declared count,
the generated count and each emitted pair set. Require exactly one
occurrence of each set. Verify independent offsets and guard values on
the two output lists. Reuse a partially populated mapping to expose
stale assignments and check that unrelated entries survive. For every
assignment, prohibit one edge at a time with all other matrix rows
null. The edge belongs to the assignment exactly when the veto applies.
These 1,344 checks include both orientations of unequal groups.

## Scored paths

N–C–C–N has two possible assignments per element. Only the identity
and simultaneous reversal preserve both C–N bonds. Prohibiting one
same-element pair removes exactly one of those two solutions. For all
eight such vetoes require the remaining zero-penalty mapping with four
distinct positive labels. If the first nitrogen is forbidden from
mapping to either nitrogen, record the Java rejection value −10¹⁰ and
require both output arrays to remain zero. This sentinel is an
observation of the API's failure path. It has no chemical units.

The four tests passed with assertions on and off on the pin 8b796f0e,
parent 4a80692d, upstream 46b34fc3, the isolated [ion repair](ion-paths.md)
and the prior combined build e5554acad. Temporarily ignoring the
permutation veto made the sentinel assertion fail. Run
`python3 scripts/project.py test-java` after integration.
These examples leave general score optimality and actual atom origin
unresolved.
