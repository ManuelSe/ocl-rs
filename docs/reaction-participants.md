# Reaction participant selection and editing

[ReactionParticipantTest](../validation/java/src/test/java/ReactionParticipantTest.java)
uses small synthetic, manually mapped reactions. Run
`python3 scripts/project.py test-java` after registration. For a focused rerun,
compile that file with JUnit and the chosen OCL JAR and select the class.
The three pin characterizations are kept separate from the three controls.
The corrected expectations use the same inputs with `PIN = false`.

## DatabaseReaction and registry numbers

The participant index is the position in the concatenation of reactants
and products. Catalysts are separate. Use independently assigned IDs
421 for methanol and 837 for formaldehyde. The fixed-list control checks
both numbers, reassignment of one, the reaction number and yields −1
(unavailable), 0, 73 and 100. No yield is inferred from the structure.

**dbreaction-001.** If a number is set before the product is appended,
the first allocation is one slot long. Setting the new product's number
then throws on index 1. A second case assigns both original participants
before inserting methyl fluoride at position zero on both sides.
Methanol moves to index 1 and formaldehyde to index 3. Their numbers
should still be 421 and 837 respectively. The pin returns 837 and −1.
After clearing and adding a different reactant, index 0 still returns
421. A fresh reaction with an unassigned registry returns −1.

The proposal inserts a slot at the changed participant position after
each successful addition and drops the table on clear. This costs an
array copy for additions after the first assignment. It does not repair
historical records already out of sync. The classifier reads yield
and reaction number for database indexing. No internal caller assigning
individual registry numbers was identified.

## ReactionEncoder and product coordinates

The methanol oxidation is drawn with reactants on the left of the
origin, products on the right, and each heteroatom to the right of its
carbon. Optional methyl fluoride has map numbers 3 and 4. Methanol and
formaldehyde use 1 and 2. Check bond orders, placement and mapping by
element so canonical atom reordering is allowed. For a field decoded
twice from the same bytes, the decoded positions must be identical.
There is no claim that encoding is lossless for the input coordinates.

**rxncodec-001.** Requesting products alone from embedded reaction bytes
must give the product suffix of the full read. On the pin, zero of five
positions across three records agree for both atoms. The byte overload
locates the coordinate field but starts counting reactant separators at
byte zero, where the structure and map fields also contain spaces.
The proposed scan starts at the coordinate offset. Separate coordinate
arrays still start at zero.

The control tests all four orders of two participants on each side,
three side selections and two mapping settings. In all 24 cases, split
byte fields and the corresponding string read agree. Missing sides and
null inputs are rejected. The byte test with embedded coordinates
supplies no separate mapping and therefore expects unmapped atoms.
ReactionSearch uses the split byte route for data rows. Callers passing
the complete encoded bytes can encounter this issue.

## RSSSearcher and mapped participants

**rss-001.** A fully mapped methylamine component cannot match a target
without nitrogen. Pair the oxidation with unchanged methylamine in the
query and unchanged methyl fluoride in the target. When the oxidation
comes first, a failed second comparison leaves the first comparison's
map numbers eligible on each side. Reversing the query removes the hit.

For the positive test, methyl fluoride, chloride and bromide are
unchanged and distinguishable. Their presence alongside the oxidation
provides four products, so all 4! = 24 orders describe the same reaction.
The adjacent swaps in the pin repeat after 12 distinct orders. Exactly
12 matches are returned. In a separate case, two methanols are possible
matches for the reactant, but only the second is oxidised. Discarding a
tied assignment too early loses this match.

The proposal explores assignments to distinct target positions, drops a
branch when a required comparison fails, and compares completed map
sets, retaining tied alternatives. The key filter is checked separately
on all 256 combinations of two count vectors of length two with entries
0–3, plus null and mismatched-length controls. Further controls exercise
subqueries, surplus query components, both orders and an absent element.

This is the legacy RSSSearcher API. No internal production caller was
identified. The tests do not establish general correctness for partially
mapped queries or the separate ReactionSearch and SRSearcher classes.
Repeated participants may require combinatorial work and extra memory.
The underlying comparison of sorted target map numbers remains a limit
on what is established by a hit.

## Focused evidence

All six pin methods passed twice on 8b796f0e and passed on 4a80692d.
On the pin, the six corrected expectations produced the three named
failures and all three controls passed. Each proposed patch passed its
own regression and control against 4a80692d. The Java examples were
compiled for Java 8 and run with JDK 21 on the pin, parent and isolated
changes. All three patches applied to the combined source at acaefef8.
Compiling the three resulting classes against that build and placing
them first on the classpath gave six passes, zero skipped. These tests
are development evidence pending independent review.
