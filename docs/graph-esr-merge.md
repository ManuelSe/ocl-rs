# Enhanced stereo groups in addMolecule

**Proposed API change, pending review.** The candidate for
`graphedit-004` throws `IllegalArgumentException` before mutation if
the selected input and destination together require more than 32
independent AND groups or more than 32 independent OR groups.
This failure mode is a proposal. The pinned Java implementation can
silently merge groups in this case.

**Integration dependency.** Apply [pdb-020](pdb-residue-stereo.md)
first. The overflow check alone breaks protein assembly on both
3PTB formats. After correcting inherited groups on the residue copy,
the protein assembles without relaxing the overflow check.

## Reproduction with two groups

[GraphEsrMergeTest](../validation/java/src/test/java/GraphEsrMergeTest.java)
uses [SmilesParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java)
to construct `F[C@H](Cl)Br` and `Brc1cccc(Cl)c1-c1c(F)cccc1I`.
The test checks that atom 1 is a stereocenter and that bond 8 qualifies
as a biaryl axis. Group 0 is assigned to the center and group 31 to
the axis through the public setters. The graphs are independently
labeled inputs. Appending the second graph should preserve two groups
and the original background highlight state. No physical barrier or
resolved axial configuration is assumed.

In [Molecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java),
`addMolecule` first renumbers destination groups. An offset of 1 added
to 31 yields 32. The five-bit bond group field spans bits 10 to 14.
The shifted value sets bit 15, the background highlight. Both sites
then read group 0, even when only these two groups exist. The atom
copy method clamps high offsets at 31 instead. This can split an
incoming group shared between atoms and bonds.

The candidate checks the actual incoming ranges and exclude-group
policy before renumbering the destination. If a label would overflow,
the selected labels of that type are ranked in ascending order starting
at the destination group count. A shared atom and bond label gets the
same rank. A self-append must account for renumbering of its own source.
In-range labels and separate AND and OR namespaces keep existing
semantics. This adds linear scans for the preflight. No performance
claim is made. Low-level `copyAtom`, `copyBond` and their caller-supplied
offsets are outside the proposed change.

## Controls and callers

The test separates real molecular examples from synthetic metadata
layouts. Isolated atoms or chains with explicit flag assignments exercise
the storage boundary without asking the toolkit to perceive stereo.
Both types are checked with 1 through 31 destination groups, mixed
sites, originally highlighted and unhighlighted axes, partial ranges,
exclude groups, full and partial self-append, and 32 groups of the
opposite type. A 31-plus-2 challenge checks unchanged atom and bond
counts, capacity, group numbers, name, fragment flag and helper status
on rejection. The source labels and helper status are checked as well.

The source scan found 31 calls in 17 Java files, excluding three calls
to an unrelated collection model. These callers were reviewed for the
impact of a new exception. Their full workflows were not executed.

| Callers | Potential impact of the proposed rejection |
| --- | --- |
| `StructureSearch`, `ReactionSearch`, `SRSearcher`, `ReactionIndexer`, `Reaction`, `SimilarityGraphBasedReactionMapper` | Repeated query copies or merging reaction sides can exceed capacity. The mapper uses the overload that can omit exclude groups. |
| `GenericEditorArea`, `ChemistryCellRenderer`, `Sketch`, `SmilesParser` | Pasting or combining structures, rendering grouped structures and parsing recursive query groups could propagate an exception. |
| `MarkushStructure`, `MMPReader`, `SynthonReactor`, `PharmTreeSynthonReactionHelper`, `SynthonPharmTreeGenerator` | Enumeration and assembly may stop when inputs collectively exceed the encoding. |
| `StructureAssembler`, `ProteinSynthesizer` | Repeated additions may encounter the limit for structures carrying enhanced stereo groups. |

## Verification

Run `python3 scripts/project.py test-java` in a configured checkout.
The local checks ran `javac -proc:none` and
`java -ea -jar <junit-console> execute` with six selectors covering
`GraphEsrMergeTest`, the four graph editing classes and
`GraphOverloadTest`. All 18 methods passed twice on pin `8b796f0e`,
on release 2026.12.2 and on `4a80692d`. The candidate expectation
failed only in `sparseGroups` on unchanged builds. All 18 passed with
the isolated change and matching expectation. The Java 8 draft
snippet printed `0 0 true` before and `0 1 false` after on each build.

A supplemental scratch check on the patched pin used Java
`Random(907012)` to vary labels, input sizes through 60, prefix length
and self-append. The independent check grouped sites by input identity,
ESR type and original group. All 9,060 representable layouts preserved
group equivalence and highlight bits. The remaining 940 were rejected
without changes to destination atom count or atom labels. The committed
test retains smaller deterministic boundary cases.
