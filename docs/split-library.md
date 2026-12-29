# Labelled ester through the public library generator

[SplitLibraryTest](../validation/java/src/test/java/SplitLibraryTest.java)
takes the [syncreator-001 review](review-reactions.md) through
`ChemicalSpaceCreator.create()`. The control and challenge each have
one building block per role. No random choice can change the answer.
The chemistry is specified by formal mapped edits. These tests make no
claims about the feasibility of the reactions.

## Two routes to the same graph

- `acylChloride` removes chloride from labelled acetyl chloride and joins
  the acyl carbon to the oxygen of ethanol. Each reactant contributes a
  connected fragment. Each synthon carries a single U connector.
- `oxygenInsertion` inserts water's oxygen at the carbonyl–ethyl bond
  of labelled butan-2-one. The ketone supplies two pieces. The labelled
  acetyl part carries U and the ethyl part carries Np. Oxygen must have
  both connectors. U and Np denote dummy atoms 92 and 93.

The oxygen query forbids extra neighbours to distinguish the free
oxygen or alcohol from the ketone, product and other inputs. Methanol
and propane are negative controls. Explicitly set the reactions, building
blocks, metadata and output directory after constructing an empty
generator. Reverse both role and source order and check each output
against the hand-written expectations. Each role table must have just
one row. The original building block, source label and synthon must
correspond to that role in the two tables and preview.

The graph oracle compares undirected edges using element, mass and
degree as unique vertex labels. It also checks neutrality and excludes
isolated atoms. For example, `13C1-C3` is the bond between the labelled
methyl and the carbonyl carbon. The expected product in both routes is
`[13CH3]C(=O)OCC`. Only the split route loses the acetyl piece on the
pin. Its preview contains `CCO[U]` and its ketone role only `CC[Np]`.
Every preview still reports one product.
Counts alone cannot detect this loss.

## Reproduction and scope

Compile with JDK 21, JUnit console standalone and the chosen OCL JAR.
Run `java -ea -jar junit.jar execute -cp classes:ocl.jar -c SplitLibraryTest`.
For corrected expectations compile a temporary copy with `PIN = false`.
The isolated run prepends the compiled SynthonCreator class to the
parent JAR. Repeated classpath entries in the child put the base JAR
last so it cannot mask that override. A separate test with the patched
class packed into a copy of the parent JAR agreed.

| Build | Assertions | Result |
| --- | --- | --- |
| Pin 8b796f0e | Characterization | 2/2 twice |
| Parent 4a80692d | Characterization | 2/2 |
| Parent 4a80692d | Corrected | 1/2, oxygenInsertion fails |
| Isolated 6a433805 | Corrected | 2/2 |
| Integration 2f7778c5 | Corrected | 2/2 |

Generation runs in a private child directory because the preview and
RXN files are written relative to the current directory. The child
is limited to 192 MiB, two visible processors and a 15-second wait.
The original focused check ran without coverage. The
[project coverage run](child-coverage.md) now includes the generator
and the [role tests](library-roles.md). No new issue or conflict appeared. Keep
syncreator-001 at S3-A pending independent scientific review.

The focused three-class run also included ChemicalSpaceTest and
LibraryRoleTest. All 10 tests passed on the pin and all 10 passed
on the integration build with corrected expectations. None were skipped.
