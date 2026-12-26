# MOL query fields and fragment containment

[MolQueryAuditTest](../validation/java/src/test/java/MolQueryAuditTest.java)
uses original one-atom V2000 and V3000 text with map 41. Run
`python3 scripts/project.py test-java` after setup. The tests distinguish
query semantics from observed Java behavior. The [1999 CTfile specification
for V2000](https://mdli.com/downloads/literature/ctfile.pdf#page=19)
defines the ring count fields. The [V3000 atom block](https://mdli.com/downloads/literature/ctfile.pdf#page=80)
describes atom lists and the associated [query properties](https://mdli.com/downloads/literature/ctfile.pdf#page=82).
Files contain no OCL shortcut. The unqualified carbon case is explicitly
enabled for fragment matching even if no feature bit was set.

## io-004 · A count of three selects chain atoms

For every labelled simple graph on five carbon atoms, cut each edge.
An edge belongs to a cycle exactly when the endpoints are still connected.
Reachability is computed from bit sets built directly from the graph
number. Count such edges at every atom. Compare the exact atom set and
its size with rigorous single-atom matches in each of 1,024 graphs.
Highly strained graphs are included to test topology only.

| Input | Expected atom sites | Current reader |
|---|---|---|
| −1 | No incident cycle edges | Same |
| 0 | Unrestricted | Same |
| 1 | At least one incident cycle edge, an OCL convention | Same |
| 2 | Two such edges | Same |
| 3 | Three such edges | No such edges |
| 4 | Four or more, up to four in this panel | Same |

Both [V2000](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/MolfileParser.java#L406-L452)
and [V3000](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/MolfileParser.java#L803-L839)
read 3 as the same mask as −1. The direct mask for three rejects chain,
two and four. Both writers emit 3 for it. The isolated correction restores
that mask in each reader. Ethane goes from two matching atoms to none,
and norbornane from none to its two bridgeheads. Existence checks use
seven helper settings. For input 1 the V2000 writer preserves OCL's
any-ring convention. The V3000 writer explicitly approximates it by 2.
This documented approximation is tested separately and remains unchanged.
As-drawn and counts above the supported mask range are outside this panel.

## io-005 · Permuting an atom list changes the search

Use all subsets of C, N, O, F and Cl with at least two members for
inclusions and at least one for exclusions. A target fragment matches
when every allowed target element is allowed by the query. Bitwise
complement retains elements outside the sample alphabet. Each format has
57 sorted cases, hence 6,498 ordered pairs over both formats. Compare
concrete element membership as well, then write and read each sorted
query through both writers. Independently permute every list of length
two through five for both inclusion and exclusion, 1,280 inputs over
both formats. Compare IDCodes within the same format and check atom maps.

For example, [C,N] must match a target [N,C], and NOT[O,C] must reject
a target [C,N]. Both decisions are reversed on the pin. Ordinary nitrogen
still matches [N,C] because
[SSSearcher](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/SSSearcher.java#L1388-L1435)
scans for individual elements, while containment and overlap assume sorted
lists. The [getter](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/Molecule.java#L2273-L2281)
promises sorted unique atomic numbers. The
[three-argument setter](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/Molecule.java#L3270-L3318)
requires pre-sorted input. The two-argument overload sorts its input.
The three-argument calls in MoleculeShredder and the other atom-label
branches already supply singleton exclusions.

Sort the two parser-owned arrays before invoking the three-argument
setter. This leaves the setter contract and caller-owned arrays alone.
For unsorted input, the displayed list, rewritten file and IDCode can
now differ from prior output. The IDCode now agrees with sorted input.
Duplicates, invalid symbols and singleton inclusions are outside the
tested domain. The [earlier truncation case](io-audit.md) is independent.

## Correction and mutation trials

The four observation tests passed twice on 8b796f0e and once on 4a80692d.
In a scratch copy set `PIN` to false. Compile the isolated MolfileParser
with `javac --release 8` and load its classes ahead of the corresponding
jar. On each revision two corrected witnesses failed before patching,
each isolated change passed both relevant tests, and all four passed
with both changes. The six earlier IoAuditTest cases also passed with
the combined changes using the pin observations and the corresponding
previously merged fixes on 4a80692d. Both draft examples reproduced on
both jars and yielded the expected results with their isolated corrections.

Temporary mutations of the corrected pin were detected. Treating V3000
count 2 as 4 failed ringControls alone. Discarding the V2000 exclusion
flag failed both list tests. Neither discrepancy is independently accepted
by these experiments.
