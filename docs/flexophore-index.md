# Flexophore distance histogram indexing

[FlexophoreIndexTest](../validation/java/src/test/java/FlexophoreIndexTest.java)
checks complete graphs with 2 through 50 pharmacophore points.
Run `python3 scripts/project.py test-java` after setup. The pilot pin
is unchanged. A separate JVM uses [corrected expectations](correction-checks.md).

## Pair order and histogram storage

[MolDistHistViz](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistViz.java#L389-L401)
obtains bond endpoints and incident edges from the shared
[MDHIndexTables](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MDHIndexTables.java).
The suite reads those arrays without modifying them.

For distinct points a < b in a complete graph on n points, let T(n)
be n(n−1)/2. Exactly T(n)−T(n−a) edges precede the row beginning at a.
Add b−a−1 for the offset within the row. For incident edges the rank of
a neighbour is its label minus one if the omitted vertex precedes it.
These counts check both endpoints, both orientations, incident indices
and the packed offset across 20,825 unordered pairs. No node pair exists
at sizes zero and one. Both tables return null there. Indices −1 and 51
are out of bounds.

Each pair has 80 bins. Mark only the first and last with distinct
endpoint labels, write in reverse orientation, change the input and
wait until every pair has been stored before reading back. Check all
bins through both the allocating and caller-buffer getters. These labels
test storage and copying only. Physical distances, normalization,
single-instance concurrency and the effects of changing the returned
shared tables remain outside the test.

## flexophore-001

Both a default object and one with zero nodes have a valid empty array.
A copy into an initialized empty object succeeds. The
[copy constructor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/DistHist.java#L71-L85)
instead starts with a null destination. Equal node counts suppress
allocation. Even with zero bytes, arraycopy rejects the null array.

```java
import com.actelion.research.chem.descriptor.flexophore.DistHist;

public class CopyEmpty {
    public static void main(String[] args) {
        DistHist copy = new DistHist(new DistHist());
        System.out.println(copy.getDistHists().length);
    }
}
```

The pin, release 2026.12.2 and 4a80692d all threw NullPointerException.
The isolated change and the combined candidate printed 0. The proposed
condition also allocates when storage is null. Existing same-size
destinations keep their arrays. The control covers identifier retention,
independent storage, self-copy and transitions between 0, 1, 2 and 5
points. One point is a useful contrast because it too requires zero
bytes, but the node count changes.

Four separate temporary changes to the corrected build were detected.
Removing the null check failed emptyCopy. Always allocating failed
copyStorage. Dropping the identifier failed both. Giving an edge two
identical endpoints failed completeGraphs. These probes are separate
from the integrated mutation report.
