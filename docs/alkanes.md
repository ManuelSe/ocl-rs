# Carbon skeletons through C18

Run `python3 scripts/project.py build-java` and then
`python3 scripts/alkanes.py --carbons 18 --trials 10`. The scheduled run uses
this panel. The shorter CI run stops at C14 with four builds per structure.
The [aggregate](../reports/alkanes.json) binds the scripts, pin, JAR, input and
observations. Raw parent lists and TSV streams stay under reports/local.

## Independent construction

Each acyclic saturated carbon skeleton is a tree of maximum degree four.
Removing a centroid leaves components of at most half the size of the tree.
For a single centroid each component is strictly smaller than half. Enumerate
unordered multisets of up to four such branches. Inside each branch only
three child positions remain because one bond connects to the parent.
When there are two centroids, join an unordered pair of equally sized rooted
branches along the unique central edge. The two cases are disjoint.

The generator checks the count at every size against
[Trinajstić et al., Table 1](https://www.degruyterbrill.com/document/doi/10.1351/pac198855020379/pdf#page=6).
See also the [earlier enumeration tables](https://ntrs.nasa.gov/api/citations/19660004786/downloads/19660004786.pdf#page=35).
A separate Java check roots each graph at every carbon, recursively sorts
its child strings and takes the minimum over all possible roots. Equality
of two rooted strings implies isomorphic rooted trees by induction on the
children. This detects duplicate skeletons independently of centroid choice.

## Observations and limits

Both JVMs returned the same 103,447 records, including 60,523 C18 trees.
No two trees shared an IDCode. Decoding preserved connectivity, single
bonds, neutral carbon states, valence and the formula CₙH₂ₙ₊₂.
The coordinate-free decode uses a fresh Canonizer for re-encoding. During
development a cached StereoMolecule IDCode was null for decoded ethane
with valid parities. That probe assumption was removed.

For each tree the first build used the source order. Nine further builds
shuffled atom and bond order and sampled bond direction with SplittableRandom
seeded by 20261220 plus the zero-based record ordinal. All agreed, giving
1,034,470 builds per replay. Orders can repeat, especially on small trees.
The checks distinguish both C4 connectivities and reject a changed isotope,
charge or bond order. This panel concerns constitutional isomers only.
It establishes neither stereoisomer coverage nor physical feasibility.
