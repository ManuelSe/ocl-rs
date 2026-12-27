# Detecting positive atom lists in SMARTS

[SmartsGuessTest](../validation/java/src/test/java/SmartsGuessTest.java)
checks detection, query semantics, reactions, parser reuse and
enumeration. Run `python3 scripts/project.py test-java` after setup.

## Independent expectations

In `[C,N][NH2]` the N bearing two hydrogens must have a carbon or
nitrogen neighbour. Methylamine and ethylamine meet that condition.
Dimethylamine has one hydrogen on nitrogen and trimethylamine has
none. Methanol has no nitrogen. Reversing the query preserves the
predicate. These examples use ordinary neutral amines with no
explicit hydrogen atoms. A fragment flag on its own does not
establish that the nitrogen constraint was retained.

The comma between two element symbols distinguishes a SMARTS atom
list from a SMILES atom. The parser documents that `isSmarts()`
reports a feature even when the mode was already forced to SMARTS.
The list check compares both orders of 45 element pairs with their
atomic numbers, in each of the two query-capable modes. Atom-number
lists, exclusions and bond conditions provide positive controls.
The same parser then reads ordinary SMILES, including isotopes,
aromatic rings and charged nitrogen. Strict SMILES rejects the list.

A comma after an atom condition has a separate enumeration path.
The expected six ordered alternatives are constructed from two
independent choices at the first site and three at the second. A
following simple list stays intact. The rightmost site is expanded
first so the left site varies fastest. Enumeration changes the
parser mode and uses a dedicated instance here.

## smiles-010

On 8b796f0e, fca222ea and 4a80692d, `SmilesAtomParser` saves the
positive list and sets query properties without setting the feature
flag. The caller uses that flag when interpreting bracket hydrogen
counts in guess mode. The atom list can thus produce a fragment
while `isSmarts()` reports false. The reaction parser relies on the
same flag to reparse the entire input as a query, including an
earlier part that appeared to be an ordinary molecule.

The isolated proposal sets the feature flag in the atom-list
branch. An exclusion already sets it. On the three unchanged
builds the corrected assertions fail in `amine`, `symbolLists` and
`reaction`. On the isolated proposal and combined build f237cd5f
all five pass. The inverse check with the pin assertions fails at
the same three methods on both corrected builds. The pin and the
same JAR with the patched atom parser first on the class path both
pass 38 tests across SmilesAuditTest, ReactionSmilesTest,
SmartsClosureTest and AromaticSmilesTest.

## Differential census

Run the [census](../validation/differential/AtomListCensus.java)
directly against each built JAR.

```sh
java -ea -cp "$jar" validation/differential/AtomListCensus.java
```

For each of 90 ordered pairs of different element symbols, place
the list on either side of the amino group and search 16 targets.
All 180 queries lacked the detection flag on each unchanged build.
All 180 had different IDCodes between automatic and explicit modes.
Of 2,880 searches, 72 were positive only in automatic mode. None
were positive only in forced mode. All three differences disappeared
on the isolated and combined proposals. These comparisons measure
mode consistency. The amine cases above establish chemical direction.
Recursive alternatives, mixed atom predicates and arbitrary valence
states remain outside this census. Review is pending.

## Explicit hydrogen caveat

**Hold the isolated list proposal for further review.** An expanded
check found that a list resolving to one atomic number, followed by
a separate hydrogen atom, can expose an earlier guess-mode problem.
With `[O,O][H]` the isolated change restores the methanol match
and also admits dimethyl ether. Explicit SMARTS correctly rejects
the ether. This input is outside the census above. The separate
hydrogen case must be checked before relying on the combined change.

The [hydrogen proposal](smarts-hydrogen.md) must merge first. With
both fixes the [paired control](../validation/java/src/test/java/SmartsListHydrogenTest.java)
matches water, methanol and carbonic acid for the oxygen case, and
methylamine and dimethylamine for nitrogen. Dimethyl ether, formaldehyde
and oxygen gas fail the oxygen query. Trimethylamine and acetonitrile
fail the nitrogen query. Both atom orders were checked.
