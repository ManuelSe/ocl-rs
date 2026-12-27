# Interaction types in labelled acids and similarity profiles

[InteractionIsotopesTest](../validation/java/src/test/java/InteractionIsotopesTest.java)
covers a carboxyl and ester typing discrepancy, pharmacophore metadata
and a single docking contact. [InteractionProfilesTest](../validation/java/src/test/java/InteractionProfilesTest.java)
checks how the fitted potentials are summarized and compared. The
[earlier interaction checks](interaction-statistics.md) separately cover
the underlying count table, fallback order and ordinary O–H substitution
on phosphorus and sulfur.

## interaction-008 · Carboxyl and ester assignments

In [InteractionAtomTypeCalculator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/interactions/statistics/InteractionAtomTypeCalculator.java#L112-L129)
the two oxygens of a C(=O)O group are classified using three different
counts. OCL includes labelled hydrogen in `getConnAtoms` and all explicit
hydrogen in `getAllConnAtoms`. `getNonHydrogenNeighbourCount` excludes
hydrogen by atomic number. Thus the same connectivity can yield different
answers depending on which oxygen is being classified.

For the simple acids both oxygens have one non-hydrogen neighbour. In a
methyl ester the single-bonded oxygen additionally binds a second carbon.
Changing the hydrogen mass or making an existing proton explicit preserves
these facts. Expected group codes 3 (COO) and 2 (COOR) are checked with
the sp² or sp³ field and the stabilization bit, scalar and bulk typing
and the receptor type array. Ring, CIP and simple symmetry helpers and
reversed input traversals give the same discrepancy.

| Structure | Pin groups in carbonyl, other oxygen order | Proposed groups |
|---|---|---|
| Acetic acid, ordinary H implicit or explicit | COO, COO | COO, COO |
| Acetic acid, hydroxyl H mass 1, 2 or 3 | COO, COOR | COO, COO |
| Methyl acetate, ordinary or methyl-labelled | COOR, COOR | COOR, COOR |
| Carbonyl-protonated methyl acetate, implicit H | COOR, COOR | COOR, COOR |
| Same proton explicit | COOR, absent | COOR, COOR |
| Same proton mass 1, 2 or 3 | absent, absent | COOR, COOR |

The proposal uses non-hydrogen counts for both sites only in this branch.
No isotope, charge, helper policy or statistics file is changed.
Interaction-004 concerns a different O–H path and retains its original
scope. No element-wide isotope invariance is assumed.

For a second comparison, all ordinary hydrogens are added to 20 structures.
Each H in turn is labelled with mass 1, 2 or 3 in a fresh copy.
The 318 variants provide 1,812 heavy-atom comparisons against the initial
implicit representation. The pin differs in 60 assignments, including
changes caused by adding the other explicit hydrogens in a protonated
ester. The isolated proposal removes all 60 differences. Acetate,
carbon-13, oxygen-18, carbon-bound deuterium, anhydride, lactone,
carbamate, amide and ketone cases help distinguish substitution from mass.

### Propagation into shape and docking

For hydroxyl-labelled acetic acid the pinned donor class in MolecularVolume
is 139656, compared with 205192 for ordinary hydrogen. Both codes survive
encoding and decoding. The donor remains centered at the same assigned
hydrogen position, with unit direction (0, −0.6, 0.8) for the chosen
0.97 Å bond. The correction changes the metadata. No change in a
complete shape alignment is inferred.

The methane carbon type 390 selects different fitted functions for the
two oxygen classes. The corresponding counts are 44,866 (ester) and
1,039,765 (acid). At 3.9 Å the IdoScore pair term changes from −0.135044
to −0.624547 for the labelled acid. These are model evaluations. The
correction can therefore affect scores for existing labelled inputs.
No experimental isotope effect or change in pose ranking is asserted.

All 48 signed permutations of (3, −4, 12)/13 are applied to each contact,
including reflections. Both whole conformers are placed in the translated
frame. At fixed radius the energy is invariant and the Cartesian gradient
must be the radial slope times the transformed unit vector. A centered
1e−5 Å difference of the selected fitted function supplies the slope.
Energy and gradient tolerances are 1e−12 and 1e−7 respectively for
coordinate subtraction, radial reconstruction and differencing. Unrelated
gradient components, including a prefilled sentinel, are checked.

An exploratory methane pair at 0.5 Å gave the explicit short-range
gradient −10 and a spline slope of about −4.543. At 1.5 Å both were
about −4.639. At exact coincidence the energy was finite and all three
gradient components were NaN. A unique radial direction is undefined
there. No direction or replacement short-range model is proposed.

## Similarity profiles

[InteractionSimilarityTable](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/interactions/statistics/InteractionSimilarityTable.java)
reduces each potential to a radius, depth and observation count.
A quadratic with a minimum at 2.4 Å and depth −1.25 rises by more
than 0.5 before a deeper second well. Only the first well is selected.
Missing observations contribute zero weight of their own and have
comparison coordinates (4.5, 0). Descriptor text follows the local
number format.

For all 80 masked keys the test samples the supplied splines directly
on integer ticks 32 through 90 divided by 20. OCL's repeated floating
point increments include the nominal 4.50 Å sample. The receptor is
held in the first argument during lookup because directional fallback
can select different functions. For each pair of ligand columns, the
absolute radius difference divided by 5.8 and the absolute depth
difference capped at 2 and divided by 4 are weighted by the sum of
counts. The weighted mean gives the direct distance. A second mean
over absolute differences of entire distance rows gives dissimilarity.
Independent accumulation checks all 6,400 entries of each matrix to
2e−12 and 3e−12 for grid and summation roundoff. Four unordered pairs
of distinct keys have zero dissimilarity on the pin.

Equivalent types use a strict upper bound on dissimilarity. The
flexophore InteractionTypeMap uses an inclusive lower bound on one
minus direct distance. It filters the 107 raw types and returns the
matches in descending similarity order. Three thresholds are checked for
every query, including adjacent representable values. Repeated calls
reuse a list which the test leaves untouched.

## Verification

JUnit Console with assertions enabled and both test classes selected
passed 9/9 on 8b796f0e, 2026.12.2, 4a80692d and the merged165 comparison
build using the matching original and corrected expectations. Corrected
assertions against each unchanged build failed only labelledAcids,
protonatedEsters, substitutionPanel, donorMetadata and radialContact.
The Java 8 draft example was executed on all four builds before and
after the change. The proposal awaits review.

A larger pin replay passed 128/128 interaction, docking, shape and related
checks on the original, interaction-008 alone, interaction-004 plus
005, and all three changes combined. Three independent mutations
replaced observation weights with a constant, included an exact
dissimilarity boundary, or excluded an exact similarity boundary.
Each failed the corresponding profile test alone. Replays with German
and Arabic formatting passed all three profile tests.
