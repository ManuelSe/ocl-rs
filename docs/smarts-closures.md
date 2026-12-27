# SMARTS closure predicates

`SmartsClosureTest` covers smiles-009, a parser discrepancy under
review. The earlier smiles-002 finding concerns writer options.
Here the source text is supplied directly to `SmilesParser` in
`SMARTS_MODE_IS_SMARTS`, the query mode also used in the upstream
structure views. The expected predicates are checked before any export.

## Chemistry and controls

A closure creates a single edge in the query graph. Specifying its
bond predicate at either end should give the same graph. The closure
number identifies the edge and places no restriction on the target.

* `closingBond` uses a carbon triangle with two single bonds and
  either an any-bond operator or a single/double alternative. Both
  should accept cyclopropane and cyclopropene. A carbon chain and
  oxirane lack the required carbon triangle. On the pin, moving the
  predicate to the second digit suppresses the cyclopropene match.
* `ringMembership` separates two carbons with a dot, then joins them
  by the labelled edge. This allows both ring and chain targets to
  be tested. The direct `C@C` and `C!@C` controls distinguish
  cyclopropane and ethane. On the pin, both digit placements lose
  the restriction and accept both molecules.
* `combined` verifies carbon map numbers 7 and 9, a double bond and
  ring membership together. The intended query accepts cyclopropene
  and rejects cyclopropane, ethene and ethane. Only the bond order
  survives at the second digit. Neither property survives at the first.
* `reusedDigits` checks that an alternative belongs only to the first
  of two successive triangles. `controls` checks ordinary SMILES
  double bonds at either digit, direct predicates and a working
  first-digit query. Labels cover 0, 1, 9, %10, %16 and %99.

## Cause and scope

In `SmilesParser.parse`, the first digit stores the bond type and flags
only when the preceding symbol is recognised. The check omits the final
`@` of a ring predicate even though it is parsed as a bond symbol.
At the second digit, the parser resolves the flags from the two ends but
passes only the stored first flags to `setBondQueryFeature`. Ordinary
non-closure edges use the resolved flags directly. The proposed change
recognises the final `@` and applies the resolved flags in both paths.
The existing preference for an explicit first predicate is retained.
Contradictory expressions at both ends are outside this check.

## Evidence

The pin, 2026.12.2, 4a80692d and the combined build through wave 198
reproduced the four affected checks. With the isolated change on each,
the temporary corrected copy with `PIN = false` passed all five checks.
The merged source includes the earlier allene and bracket-H parser
changes. The Java 8 example printed true then false before, and true
twice afterwards. The offline Maven check passed 57 tests. On the pin
and the isolated candidate 94 adjacent and focused tests passed each.

A supplementary pin sweep compared 16 direct bond expressions with
both placements at all 100 labels. It checked bond order, flags and
query IDCode. Of 3,200 comparisons, 1,900 disagreed before correction
and none afterwards. RDKit 2025.09.3 independently confirmed the
triangle and ring double-bond match controls. General equivalence of
SMARTS implementations is outside scope, particularly when no bond
order accompanies a ring predicate.
