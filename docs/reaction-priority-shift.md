# Distinguishing inversion from a change of ligand priority in RXN files

These generated cases test how a mapped structure is represented. They do
not predict whether a reaction occurs. No external molecules or held-out
examples enter the panel.

## Chemical expectations

The reference drawings use HOCH₂–CH(F)–CH₂OMe or HOCH₂–C(=C(F)Cl)–CH₂OMe.
The O,H,H lists of the two methylene ligands tie. The next comparison is
C on the ether oxygen versus H on the alcohol oxygen, so CH₂OMe takes
precedence. Replacing CH₂OH by CHO puts O,O,H ahead of O,H,H because
of the duplicate oxygen for the carbonyl. No bond directly incident to
the tetrahedral center or either alkene carbon changes order.

In the alcohol drawing, F toward the viewer, methoxymethyl at lower
right and hydroxymethyl at lower left give clockwise order with H away,
hence R. In the alkene, Cl outranks F, and Cl and the methoxymethyl arm
are on opposite sides, hence E. Reversing the F wedge or exchanging
the F and Cl positions changes geometry. Oxidizing the alcohol changes
the descriptor even when the local geometry stays fixed. Doing both
preserves the descriptor.

| Priority order changed | Mapped geometry inverted | Descriptor changed | Input records per family |
| --- | --- | --- | ---: |
| No | No | No | 64 |
| No | Yes | Yes | 64 |
| Yes | No | Yes | 64 |
| Yes | Yes | No | 64 |

A detector based only on a change of R/S or E/Z would misclassify 256
of the 512 input records. These cases include reduction as well as
oxidation and controls with equal oxidation state. No reaction-center
classification API is used.

## Paths and checks

Each of the two JUnit methods in `ReactionPriorityShiftTest.java` crosses
V2000 and V3000 with two map assignments (n and 1000−n) and eight states
per side. Each side varies oxidation, geometry, and a row permutation
that swaps the competing carbon rows and reverses the sequence of bond rows.
The input tables are built directly. Both exported files are read via
forced tables, default parsing, and explicit decoding of each embedded
reaction code. Counting the original reaction before and after export
gives eight checkpoints per input. Default parsing can use the embedded
code, so these checkpoints are not independent implementations.

Assertions cover participant counts, bijective maps, elements, implicit
hydrogens, formal charge, isotope, all mapped bond orders, index-dependent
parity, tetrahedral absolute status, the expected descriptor and absence
of additional descriptors. The parity expectation uses permutation signs
of the actual atom indices and the fixed drawing, independent of priority.

## Local reproduction

Run `python3 scripts/project.py test-java` after project setup. The separate
development comparison captured the synthetic inputs and both exports.

The unchanged pin 8b796f0e and union67 5ed037f8 both passed with Java
assertions enabled and disabled. For each build, RDKit 2025.09.3 strictly
parsed 1,536 records (512 inputs and both corresponding exports), yielding
3,072 participants. The audit saved the map correspondence, cleared map
numbers and existing labels, and reassigned CIP. Each descriptor occurred
768 times. Mapped tetrahedral neighbor permutations and alkene half-plane
signs separately verified the geometry.

Both Canonizer mutations in `scripts/mutations.py` were caught by the project witness runner at
the designated descriptor assertions. Skipping the extra oxygen at
Canonizer.java line 4284 changed the first failing tetrahedral S to R.
Reversing the unequal child list comparison at line 4578 changed the
first failing alkene E to Z.
