# Reuse of the exhaustive substructure tree walker

[WalkerSequences](../validation/differential/WalkerSequences.java) extends
[TreeWalkTest](../validation/java/src/test/java/TreeWalkTest.java).
Run with JDK 21 and a checked JAR in CP. Pass `observe` on historical
builds to count disagreements. Omit it to require the proposed behavior.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/WalkerSequences.java
java -ea -Xmx192m -cp "$out:$CP" WalkerSequences observe
```

The nine operations cover an empty fragment, a disconnected fragment,
two distinct size prechecks, a seven-carbon chain searched for pairs,
a one-atom hit, 64 and 65 isolated edges and 256 isolated atoms.
Run every ordered triple on a fresh walker, alternating setter order
starting with either setter and preparing ring or CIP helpers. This
gives 2,916 sequences and 8,748 calls. Earlier results must remain
unchanged and distinct from the latest result. Check every returned
edge and the uniqueness of target atoms across retained matches.
The odd chain admits three disjoint pairs in the end-first traversal.
Exactly 64 pairs fit. The 65th must set the overflow indicator.

On 8b796f0e, 2026.12.2 and 4a80692d the same diagnostics were observed.
Each size precheck left 812 incorrect row counts and 160 incorrect
capacity indicators. The odd chain returned overlapping rows on
all 972 visits. Empty and disconnected queries each encountered
972 bounds exceptions. Counts across diagnostics are not additive.

The state and occupancy change 231469a8 fixed the size and odd-chain
cases. The guard change 0a8d5df7 fixed only the empty and disconnected
paths. Both orders produced the same source. The pooled candidate
and the complete review tree 78811c5e passed the full panel.
The four changes are reviewed together because all affect the state
observed after the same operation. The empty and disconnected query
policies have weaker evidence than the occupied-atom and stale-state
corrections. Requiring a connected query is consistent with the walk
algorithm but the specific exception is a proposal. This is a bounded
greedy search, with no claim of maximum set packing on general graphs.
