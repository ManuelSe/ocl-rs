# StructureCalculator geometry and paths

[StructureGeometryTest](../validation/java/src/test/java/StructureGeometryTest.java) and
[StructurePathsTest](../validation/java/src/test/java/StructurePathsTest.java) exercise the
[Flexophore calculator on the Java pin](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java).
All indices are zero-based. The molecular graph and coordinates are synthetic. Unless the
test specifically exercises helper initialization, neighbour arrays are prepared before
reading connectivity and rebuilt after graph edits. All five proposals below await review.

## Geometry and hydrogen conventions

- Centers use arithmetic means in Å. The all-atom center includes hydrogens. The ligand
  center excludes them while ligand bounds include them. An empty selection gives null
  bounds and center. Rotation about positive z by π/2 sends the relative point (1,0,0)
  to (0,−1,0) in this API. Its inverse and translation by (1,−2,3) give ligand RMSDs
  of 0 and √14 Å. A stationary receptor and an explicit ligand hydrogen distinguish
  selection for movement from selection for RMSD. Zero-radius vibration is an identity.
  At positive radius only the displacement bound is asserted, with no sampled coordinates
  accepted as references.
- `getLigandRMSD` seeks the nearest matching heavy atom for each source atom by element
  and a two-shell integer hash. It does not enforce a bijection. Missing matches yield
  −1, while zero selected heavy atoms give NaN. A permutation of methanol tests both
  hashes and keeps the RMSD at zero even when the receptor and hydrogen are moved.
  Cross-molecule distances are checked by Pythagoras and transposition. Overlap counts
  select a nearest heavy atom for each atom in the second molecule. The same atom can
  serve twice. The mismatch penalty is 0.3 Å and the strict thresholds are 0.75 and 1.4 Å.
- The valence panel separates implicit and explicit hydrogens, heavy-atom bond-order
  sums, sulfur and phosphorus maximum free valence, and the calculator's terminal
  phosphate oxygen convention. Its donor/acceptor counts include every O and N as an
  acceptor, including amide nitrogen. The standalone `isAcceptor` method is a false
  stub. These observations do not establish general pharmacophore chemistry.
- Methanol gets three hydrogens on C and one on O. They are placed at the parent
  coordinates without optimization and retain ligand status but lose PREOPTIMIZED.
  The optional rigid-atom filter uses the ligand bounding box expanded by 11 Å on
  each axis. An atom at (11,11,11) can qualify even though its radial distance exceeds
  11 Å. Hydrogen deletion restores the heavy graph.

## structurecalc-001 · Hydrogen contact indices

The model uses a distance within 0.5 Å of the sum of van der Waals radii, together with
a heavy-neighbour vector angle within 18° of 60° or 120°. This describes an approximate
contact search. The strict windows were checked at 12 angles and seven distances,
including exact radial boundaries. The source adds nitrogen and oxygen radii as floats
(1.66f + 1.50f) before promotion to double.

For methylamine and formaldehyde at 3.2 Å and 120°, receptor atoms first, the first call
returns no contact and the second finds one after helpers are prepared again.
`getNMovables` can sort the molecule after the type arrays and spatial grid are built.
The proposal scans every atom for LIGAND without RIGID. This keeps the input order and
returns the same mapped contact at indices 2 and 0 both times. Consumers that rely on
the old sorting side effect would need to request sorting separately. No active call to
this method was found elsewhere in OCL.

An extra sweep permuted the four atom indices in all 24 orders at 3.2 and 4 Å using
neighbour, ring and CIP helpers. The parent missed 54 of 72 positive controls and
reordered 120 of 144 inputs. Neither occurred with the correction. All 72 negatives
remained negative. The unit test also checks parity helpers.

## structurecalc-002 · Endpoints and small rings

The seed takes one queue entry in addition to entries reached by traversing bonds.
On propane the original search consumes its two visits before reaching the last carbon.
`MolDistHistViz.getMoleculeRemovedUnrelatedAtoms` then removes the middle atom between
two selected terminal nodes, leaving two isolated carbons. The proposed change lets the
first search finish. A visited atom is expanded at most once. Further paths retain the
old visit and timeout limits. For distinct endpoints in a common ring smaller than six
atoms, the additional members are taken from `getRingSetSimple`. This can initialize
ring helpers. A simple increase in the visit limit had also changed an adjacent
six-ring result depending on insertion order, so that broader change was rejected.

Additional checks used isolated cycles of sizes 3–9 and the same cycles with one
terminal carbon attached to each vertex. Both bond insertion orders and all ordered
pairs of distinct ring vertices were checked. For sizes 3–5 there were 109 incomplete
results among 152 pairs before correction, then zero. For sizes 6–9 all 800 results
were identical across builds. The method still does not enumerate all simple paths.

## structurecalc-003 · Example distance matrix

The public example passes a newly copied molecule to `getNumberOfAtomsBetweenBonds`
without preparing neighbours. It throws at `getConnAtoms` before printing the header.
Preparing helpers on that copy yields the nine bond labels and all 81 entries. The
independent oracle constructs a line graph from pairs of bonds sharing an endpoint,
then computes shortest distances by Floyd–Warshall. Chains, branches, cycles and
disconnected components are checked with a reused matrix and decreasing inclusive
limits. The current distance method uses `getConnAtoms`, so a plain hydrogen bond has
a matrix slot but no adjacency to the other bonds. The proposal changes only the
example. Ring membership tests distinguish the seven-atom cutoff of `getRingsFast`
from the small-molecule dispatch to `getRingsAccurate`.

## structurecalc-004 · Repeated atoms in a chain

Tracking the two directions of an edge separately permits walking back into the same
chain. The propane chain from atom zero is [0,1,2,1] and the backbone is [1,2,1].
The proposal skips an extension already present on that path. The corresponding lists
become [0,1,2] and [2,1,0]. Both structure-center overloads then select carbon 1.
Backbone flags can change. The extra membership check is linear in the current path
length, as is the existing copy on extension. This preserves a bounded directed-edge
heuristic. It cannot guarantee a globally longest simple path in a polycyclic graph.

An extra sweep built each labelled tree on 2–6 vertices with maximum degree four by
enumerating Prüfer words in increasing base-n order and removing the smallest
available leaf at each step. Edges were inserted in decoding order and then in reverse
order with endpoints swapped. This gives 2,870 graphs and 16,880 rooted walks. Distances
were computed independently from the input edges by Floyd–Warshall. Each longest chain
must reach the root's eccentricity without a repeat. The backbone spans the diameter
and a center must minimize eccentricity. The parent failed all 16,880 chain and
backbone checks and 16,876 center checks. All passed after correction. In the same
graphs, vertices on the path from i to j satisfy d(i,k) + d(k,j) = d(i,j).
There were 16,880 missing results among 99,704 ordered path checks, all restored by
structurecalc-002. In the separate cycle sweep 124 of 168 walks repeated an atom
before structurecalc-004 and none did after it.

## structurecalc-005 · Removing explicit water

For propane followed by O,H,H, the neighbour count of oxygen 3 is two. Using that
count as its index deletes carbon 2 and leaves oxygen behind. Deleting while scanning
can also invalidate the remaining neighbour indices. The correction keeps the
existing lone-pair cleanup, prepares neighbours, records isolated oxygens or explicit
O,H,H triples in a deletion mask, and deletes the selected atoms together. It preserves
the IMPORTANT flag policy. The selection rule remains a heuristic based on connectivity.

The unit test checks a carbon-13 label, mapped indices, names, ligand flags, coordinates
and both carbon bonds. A separate sweep permuted two carbons and two water oxygens
in 24 orders with four hydrogens appended, one oxygen marked IMPORTANT, both values
of the removal option and either H or D at one site. All 96 corrected cases retained
the expected atoms and metadata. A subsequent default removal left the two carbons
and one bond. Isolated water, a hydroxyl oxygen, salt filtering and ligand removal
have separate controls.

## Verification

The focused Maven selector is `-Dtest=StructureGeometryTest,StructurePathsTest` in
`validation/java`. For isolated checks, compile the tests with `javac -proc:none` and
run JUnit Console with assertions enabled. A separate copy changes only `PIN` to false.
The source of StructureCalculator is identical on pin `8b796f0e`, release 2026.12.2
and snapshot `4a80692d`. Each proposed class and each draft snippet was compiled with
`javac --release 8`. The results were the same on all three builds.

| Test selection | Passed | Expected discrepancies |
| --- | ---: | ---: |
| Original observations on each parent, pin twice | 15/15 | 0 |
| Corrected assertions on each parent | 10/15 | 5 |
| Corrected assertions with each isolated proposal | 11/15 | 4 unrelated |
| Corrected assertions with all five proposals | 15/15 | 0 |

All five snippets distinguished their parent and isolated correction. Their outputs
on the combined corrections were identical to those on the isolated corrections.
The pin, the five proposals together and the combination with the six
[Molecule3D proposals](molecule3d.md) each passed 41 checks, including the existing
Flexophore, fragment and Molecule3D controls with their respective expectations.
The tree, contact and water sweeps also agreed with those six proposals enabled.
