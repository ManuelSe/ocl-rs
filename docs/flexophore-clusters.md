# Flexophore clusters and bin edges

[FlexophoreClusterTest](../validation/java/src/test/java/FlexophoreClusterTest.java)
checks separate neighbour sets and the selection among tied memberships.

## flexophore-002

[DistHist.getClusterCenter](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/DistHist.java#L148-L194)
groups each point with all neighbours at or below the inclusive bin
cutoff. Ignore isolated points. [ClusterNode](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/ClusterNode.java)
compares the membership including the centre. Among identical sets the
least sum of squared minimum bin indices wins. The field called RMSD
holds this integer sum without division or square root.

Put three points in a line. Put all 100 counts at bin 4 for pairs 01
and 12 and at bin 8 for 02. At cutoff 4 the closed neighbourhoods
are {0,1}, {0,1,2} and {1,2}. The third is missing on the pin. When
point 2 is the middle point, the set of all three is missing instead.
The outer loop skips its last entry even if earlier passes have removed
all equivalent entries. Visiting it requires no further comparison.

At cutoff 3 no cluster is expected. At 8 the three sets coincide
and the middle point has score 32 against 80 for either end. Both
controls pass unchanged. Two disjoint pairs also give two centres.
[MolDistHistViz.summarizeAlkaneCluster](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistViz.java#L1276)
can see the extra group. This may affect carbon member removal and
interaction aggregation. No other in-tree caller of this summarizer
was found. Chemical equivalence of summaries is outside this check.

### Exhaustive graph comparison

Run the [independent graph check](../validation/regression/FlexophoreGraphs.java)
on Java 21. Supply the isolated or combined corrected JAR separately.

```sh
java -cp .cache/source/target/openchemlib-2026.12.1.jar validation/regression/FlexophoreGraphs.java pin > reports/local/centres-pin.txt
java -cp "$FIXED_JAR" validation/regression/FlexophoreGraphs.java corrected > reports/local/centres-fixed.txt
```

Enumerate all labelled simple graphs on two through six vertices.
Edge bins range from 1 to 4. Nonedges occupy bin 6. Group vertices
by closed neighbourhood bitmask and minimize the sum independently.
These are synthetic distance bins and need not embed in three dimensions.

| Builds | Graphs | Returned centres | Graphs missing a group |
|---|---:|---:|---:|
| Pin, 2026.12.2 and 4a80692d | 33,866 each | 148,425 | 32,278 |
| Isolated and combined changes | 33,866 each | 180,703 | 0 |

The output lines were identical within each row. For each graph the
original sequence of centres was a prefix of the corrected sequence.
Exactly one centre was appended for 32,278 graphs. The remaining 1,588
were unchanged. This frequency describes the enumeration only.

## flexophore-003

The [generator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/generator/ConstantsFlexophoreGenerator.java)
uses 80 bins for 40 Å. The lower edge of bin k is k/2 Å. The
fraction of the range is k/80, reaching 0.9875 for bin 79. The method
comment gives 1 for the last bin. Retain the calculation and correct
only the comment. The compiled class remained byte-identical.

Check all 3,240 ordered bounds with 0 ≤ low ≤ high ≤ 79. Put equal
weights at the endpoints or all counts in one bin. Check the minimum,
maximum, pair fraction and overall maximum fraction. Empty bin arrays
carry no physical expectation here. A separate control distinguishes
direct backing storage from copied pair slices.

## flexophore-004 and the combined proposal

[NodeStorageTest](../validation/java/src/test/java/NodeStorageTest.java)
exercises a second failure in the summarizer. [PPNode.realize](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/PPNode.java#L219)
trims the backing array to its used length. Subsequent appends of a new
interaction type write past the end before the usual capacity check.
The summarizer calls add on previously finalized nodes. This also
happens for previously skipped groups if only the loop is fixed.

The proposal for flexophore-002 includes a capacity check before writing
into a full node. This is one review unit because merging only the loop
change would expose failures in previously successful summaries. The
two failures remain separate entries on the pin. Check starting sizes
0 through 9 by comparing final bytes to one uninterrupted insertion
sequence. A repeated type increments the count in the same storage.

### Downstream comparison

Run the [summary probe](../validation/regression/FlexophoreSummaries.java)
in a fresh Java 21 process for each build. Retain stack frames so only
the identified append failure can be counted as an expected exception.

```sh
java -XX:-OmitStackTraceInFastThrow -cp .cache/source/target/openchemlib-2026.12.1.jar validation/regression/FlexophoreSummaries.java pin > reports/local/summary-pin.txt
java -XX:-OmitStackTraceInFastThrow -cp "$FIXED_JAR" validation/regression/FlexophoreSummaries.java corrected > reports/local/summary-fixed.txt
```

Enumerate labelled graphs of two to four points. Assign bin 4 to
edges and 8 to nonedges. For every graph assign each point one type
from 6, 7 or 8. Finalize the descriptor before summarizing. The probe
records sorted interaction types before and after the call and in the
returned descriptor. It preserves duplicates within the list of nodes.

| Version | Inputs | Failed appends |
|---|---:|---:|
| Pin, release and 4a80692d | 5,418 each | 1,502 |
| Loop change alone | 5,418 | 2,998 |
| Storage change alone | 5,418 | 0 |
| Both changes and combined candidate | 5,418 each | 0 |

The three original outputs matched byte for byte. The storage change
alone preserved every successful output. Adding the loop change alters
the returned type lists in 2,487 cases, all with added neighbourhoods.
The updated review branch and combined build produced identical files.
This exercise does not check all descriptor fields, validate real
molecular geometries or endorse the choice of cluster definition.

## Reversed expectations

Both standalone probes rejected the original JAR in corrected mode
and the combined JAR in pin mode. The graph probe detected missing
membership and the changed centre count. The downstream probe exposed
the append exception in corrected mode and rejected the absence of
those exceptions in pin mode. These four checks used the same compiled
probe classes with only the JAR and mode switched.
