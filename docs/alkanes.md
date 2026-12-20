# Carbon skeletons through C21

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

## Extension through C21

Run the longer study manually on the same pinned build.

```sh
python3 scripts/alkanes.py --carbons 21 --trials 3
python3 scripts/labellings.py reports/local/alkanes-21-3
```

The [enumeration table](https://ntrs.nasa.gov/api/citations/19660004786/downloads/19660004786.pdf#page=35)
and [OEIS A000602](https://oeis.org/A000602) give 148,284, 366,319 and
910,726 isomers for C19, C20 and C21. Including the smaller sizes gives
1,528,776 structures. Two fresh JVMs generated identical TSV streams
without a collision. Each replay included the original and two shuffled
builds per skeleton, 4,586,328 builds in total. The [aggregate](../reports/alkanes-21.json)
records both input and observation hashes. End-to-end time was 23 minutes
27 seconds on this shared host, including input generation and both runs.
Keep this larger study opt-in. The scheduled C18 run uses more permutations.

### Counting by degree

Each tree with n vertices has n! / |Aut| distinct labellings.
For each rooted branch, multiply the children's symmetry counts and
the factorials of the multiplicities of indistinguishable children.
At a two-centroid edge multiply by two if the rooted halves coincide.

Independently, a vertex of degree i occurs i−1 times in a Prüfer word of
length n−2. If dᵢ vertices have degree i, assigning the vertex labels to
degree classes contributes n! / ∏dᵢ! possibilities. Arranging the word
contributes (n−2)! / ∏((i−1)!)^dᵢ. Enumerate the profiles with degree at
most four using d₁ = 2 + d₃ + 2d₄. Count methane separately. This
calculation uses integer arithmetic throughout.

The [labelled totals](../reports/labellings.json) agreed for all 315
size and degree profiles. On the C1–C7 subset, replacing a C4 tree with
a duplicate of the other, omitting a C7 tree, making a node its own
parent and choosing a terminal root on a four-carbon chain all failed
after the input digest was recomputed. Profile totals alone cannot rule
out offsetting errors within a degree class. Retain the distinct tree
codes and the independent size counts.

### Independent toolkit spot check

A local diagnostic used RDKit 2025.09.3 on 9,466 distinct structures.
Start Python's random.Random at seed 20261220. For each carbon count
in ascending order, sample without replacement up to 1,000 global row
ordinals from that size's range. Include the smaller sizes in the random
draws even when every record is selected. Use the parent lists directly
to construct neutral carbon atoms and single bonds in an RDKit RWMol
and sanitize. In a second path, decode each Java IDCode without coordinate
invention and use IsomericSmilesCreator to export SMILES. Parse that text
with RDKit. Canonical RDKit SMILES and CalcMolFormula matched on both
paths for all sampled inputs. This diagnostic used development data.
It is outside the regular CI and release evidence.

In a second direction, export each RDKit graph as canonical SMILES and
then reverse the atom indices with RenumberAtoms and export with
canonical=False. Reparse both texts with the pinned SmilesParser.
All 18,932 returned IDCodes matched their original parent-list identities.
