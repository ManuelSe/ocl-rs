# Substitution and independent axial configurations

[QueryAxis](../validation/differential/QueryAxis.java) checks the combined
effect of the two MolfileParser revisions on one connection table. The
[hold against PR 280](review-groups.md) remains in force. A successful
test on a local integration does not clear the hold.

## Design

F–CH=C=CH–Cl has one stereogenic axis. The marker on the bond to F
applies to the middle carbon. The either marker should retain an
independent AND assignment under the existing OCL import convention.
The ordinary wedge is an absolute control. A substitution query is
optional on the carbon adjacent to F. Its two drawn heavy neighbors
are F and the central carbon. A count of two therefore disallows
another neighbor. A count of three requires one. The terminal carbon
has room for one additional single bond.

For each marker and count (two, three or omitted), exercise V2000
and V3000 with five cyclic shifts and two traversal directions at
three helper levels. These are 360 checks on 120 source records.
Compare fresh parser instances with a single parser switching
versions between calls. Check the five atom maps and the location of
the query bits. Then use the fragment to search four targets with
a methyl substituent at neither end, either end or both. Only the
substituent at the F end should affect acceptance. There are 2,880
search calls per build. This checks the import and matching path.
Absolute handedness and RXN serialization have [separate
controls](reaction-allenes.md).

## Results

| Build | Pass | Axis alone failed | Query alone failed | Both failed |
| --- | ---: | ---: | ---: | ---: |
| Pin 8b796f0e and parent 4a80692d, each | 120 | 120 | 60 | 60 |
| PR 280 at 8fc5655b | 180 | 180 | 0 | 0 |
| molfile-003 at 01612e1c | 240 | 0 | 120 | 0 |
| Pair, tree 4d0d84ff | 360 | 0 | 0 | 0 |
| All 479 proposals, tree 4712f532 | 360 | 0 | 0 | 0 |

Compile with JDK 21 against the parent JAR and run with each classpath
in turn. The merged parser and creator from the pair were compiled
with Java 8 compatibility and placed before the parent JAR. Only
the two integrated builds should exit successfully.

```sh
javac -cp "$parent" -d "$out" validation/differential/QueryAxis.java
java -ea -cp "$out:$build" QueryAxis
```

The two isolated failures have separate causes. All flagged queries
were corrected by PR 280 and all missing AND assignments by the
allene change. This result leaves mixed group collections, ambiguous
wedge ownership and future upstream revisions open.
