# Multicomponent synthon libraries

[LibraryRoleTest](../validation/java/src/test/java/LibraryRoleTest.java)
extends the [two-role checks](chemical-space.md) through
`ChemicalSpaceCreator.create()`, the RXN and DataWarrior files it writes,
and `SynthonReactor.react()`. The fixtures specify formal graph edits.
They make no claims about practical synthesis.

## Expected products

| Fixture | Three roles | Four roles |
| --- | --- | --- |
| Methyl contribution | CNC(=O)C | CNC(=O)CS |
| Ethyl contribution | CCNC(=O)C | CCNC(=O)CS |

The oxygen has a double bond to the carbonyl carbon. Its two other
branches are a carbon and a nitrogen. The carbon is terminal in the
three-role product and bears sulfur in the four-role product. Nitrogen
carries the methyl or ethyl branch. A traversal from oxygen compares
each neutral atom and bond order against this hand-written tree, sorting
siblings to ignore numbering. Revisited atoms or unvisited components
fail the check. No product IDCode is used as the graph oracle.

## Controls and scope

- Propane matches no role. Aminoethyl bromide matches two different
  roles and must be excluded. Each role table is checked as an
  unordered set of unique source rows with two metadata values.
  The ethyl bromide record includes disconnected sodium and chloride.
  The original IDCode must be preserved in the source column while
  the ions must be absent from the synthons and final product.
- Read the RXN molfile blocks without using embedded reaction codes.
  Both sides must preserve the role's mapped elements. Map 1 belongs
  to the alkyl carbon, 2 to nitrogen, 3–5 to C, C, O and 6 to sulfur.
  Each connector label must occur on exactly two roles linked by the
  specified edit. The connector must be terminal and singly bonded.
- Run each template in forward and reverse role order. With two
  alkyl choices and one partner in every other role the library size
  is two. The observed higher-arity preview has a Product header and
  no sampled rows. Reassemble the actual saved synthons in all orders,
  giving 24 three-role and 96 four-role checks per build. Verify that
  input synthon IDs remain unchanged after reassembly.
- Each generator runs in its own temporary working directory because
  the preview and RXN files are written relative to that directory.
  The child JVM is limited to two visible processors, 192 MiB heap
  and a 30-second wait. The [project coverage run](child-coverage.md)
  includes this child JVM. No large library, stereocenter, incomplete metadata
  map or stochastic two-role preview is exercised by these new tests.

## Focused verification

Compile both test classes with JUnit standalone and the OCL JAR. Run
`java -ea -jar junit.jar execute -cp classes:ocl.jar -c LibraryRoleTest -c ChemicalSpaceTest`.
For the combined build, use a temporary copy of ChemicalSpaceTest with
`PIN = false` for the two earlier proposals. LibraryRoleTest is identical
in all three runs.

| Build | New cases | Earlier cases | Skipped |
| --- | --- | --- | --- |
| Reference 8b796f0e | 2/2 | 6/6 | 0 |
| Comparison 4a80692d | 2/2 | 6/6 | 0 |
| Combined 9056324c | 2/2 | 6/6 | 0 |

No additional discrepancy was observed in this matrix.
