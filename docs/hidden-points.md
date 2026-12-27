# Visible pharmacophore points

Run `python3 scripts/project.py test-java`.
[HiddenPointTest](../validation/java/src/test/java/HiddenPointTest.java)
covers [hidden points](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistVizHiddenPPPoints.java)
and compact descriptor helpers. No other production users of this
subclass were found in the pin. Changes to public behavior are proposals.

Enumerate all 32 subsets of five points, with mandatory marks at even
indices. Hide each requested point twice. Enumerate visible indices in
ascending absolute order and check their object identity and mandatory
status. Encode pair (a,b), a < b, by putting all 100 counts in bin
6a+b. Require that bin from both orders and both accessors, and a
relative maximum of (6a+b)/80. Also exercise a hidden point made mandatory,
the explicit unhide operation, independent copies and full reset.

| Proposal | Reproduction and scope |
|---|---|
| hidden-001 | A compact descriptor lacks a molecule. Finalizing null throws. Deleting a leading disconnected sodium shifts original atom indices. Pass the molecule through the existing nullable copy constructor, retaining isolated atoms. |
| hidden-002 | Clearing the returned set can expose duplicate indices. Return a snapshot. Callers modifying the set directly would need to use the named methods. |
| hidden-003 | Swap a hidden point with a visible point, then canonicalize. The visibility mark should move with the point, just as a weight does. The separate mandatory-point proposal is [moldisthist-004](histogram-graphs.md). |
| hidden-004 | After hiding the first point the old final position still returns a node. Hiding a nonexistent index reduces the visible count. Reject out-of-range reads and hide requests before changing state. |
| hidden-005 | A custom weight on a point following a hidden one is reset to 1 in a deep copy. Transfer the weights after sorting using the new node indices. |

For assembly, preserve both diagonal blocks and use one count per bin
between fragments. Check order independence for canonical node-only
assembly, the empty sentinel, comparisons and normalization at and beyond
the margin. The tests use distinct node types. No claim is made about
canonical tie breaking in symmetric descriptors.

All 11 tests ran in both expectation modes on the three parents, five
individual fixes and the combined build. Each isolated change affected
only its named regression. Java 8 examples reproduced on the pin, tag and
snapshot, then passed on the isolated and combined changes.
