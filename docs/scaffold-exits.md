# Scaffold exit vectors and ring groups

## Attachment positions

[ScaffoldExitTest](../validation/java/src/test/java/ScaffoldExitTest.java) distinguishes query-indexed and bridge-indexed exit vectors. In the F–C(Cl)–Br query only carbon has free valence. Its single position has no topicity. The four distinct elements supply an independent atom map even when the input order is reversed. For the iodinated molecule the external atom must be iodine. The unsubstituted molecule gives −1. Two equivalent iodinated inputs give a constant connector–iodine fragment, zero R-groups and the intact molecular identity on the scaffold. Separate copies are used because the analyzer marks matched atoms in place. A detached group exercises public scaffold registration without altering an active analysis.

[ScaffoldLimitTest](../validation/java/src/test/java/ScaffoldLimitTest.java) compares a direct F–C–Cl query with a bridge spanning one or two atoms between F and Cl. The single bridging carbon has two positions. Replacing both hydrogens by Br and I makes both positions variable regardless of row order. The checks cover local indices, topicity slots, observed bond orders, R-group numbers and displayed atom labels.

**sar-002** Starting at R16 with two sites, the pin returns true and displays R16 and R1 despite assigning 17 to the second vector. Starting at R1 with 17 sites throws during ring closure correction after rows are cleared. The latter case uses an F- and Cl-terminated carbon chain compared with one bromine per carbon. The documented limit concerns the highest assigned number. The proposed change returns false, skips affected scaffolds and retains a valid second scaffold in the mixed bridge example. Starting at R15 with two sites, R16 with one and R1 with 16 all succeed. [Earlier core partition checks](scaffold-partition.md) cover the independent exocyclic π-bond issue.

## Ring groups

[SmallRingGroupTest](../validation/java/src/test/java/SmallRingGroupTest.java) checks exact atom sets in both input orders after CIP helper preparation. Norbornane has rings sharing three atoms and gives a merged group. Decalin shares one edge and retains two groups. Cycloheptane exceeds the six-membered small-ring cutoff. Cyclohexanone includes its terminal oxygen in the ring group and also gives a separate carbonyl group. Deuterium is excluded from the ring. Heptane gives two terminal pairs and acetamide gives one group. Group order is unconstrained and duplicate groups fail.

**subgraph-004** The aliphatic filter compares an integer quotient with 0.5. The pin admits toluene, p-xylene and hexamethylbenzene with aromatic counts of 6/7, 6/8 and 6/12 respectively. The strict less-than-half test should exclude all three. Comparing twice the aromatic count with the total retains the five-membered ring in indane (2/5) and the ethyl chain in ethylbenzene. General extraction retains the full substituted benzene groups. This finding is confined to the public aliphatic helper. No internal caller of that helper was identified. [Earlier group checks](subgraphs.md) cover index set behavior.

## Focused verification

JUnit Console ran the seven methods twice on 8b796f0e and once on each of 2026.12.2, parent 4a80692d and union18. All passed, including the recorded pin discrepancies. Each of seven deliberately changed expectations failed. The adjacent scaffold partition, atom-list valence and subgraph suites passed 25 tests on the pin.

Both corrected tests failed in their designated method on the pin, parent and union18. Isolated fixes passed their respective classes. The seven corrected checks passed together on the parent and union18, also with the separate subgraph-005 helper preparation change. The joint build passed 16 earlier corrected scaffold partition and subgraph tests. Both Java 8 PR snippets reproduced the observations on the pin, parent and union18 and the expected results on the isolated and combined fixes. These are local checks pending review.
