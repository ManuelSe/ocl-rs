# Shape docking and reflected conformer sets

## Independent docking checks

`ShapeDockingTest` exercises the live `getPhesaSetting()` object and
`dock(StereoMolecule, ThreadMaster)`. The default Tversky settings have a
pharmacophore weight of 0.5, directionality off, triangle matching on and
20 principal-axis and 100 triangle optimizations. The test disables triangle
matching and gives the single donor marker zero weight. A marker keeps the
empty-reference behavior in shape-001 out of this experiment.

The asymmetric synthetic reference has four carbon centers in Å. For each
pair of carbons with separation d below 3.2 Å, the integrated product of
equal-width Gaussians contributes a common prefactor times
`exp(−2.41798793102 d² / (2 r²))`. The model parameters come from
`MolecularVolume.alpha_pref`, `Gaussian3D.DISTANCE_CUTOFF` and the
`VDWRadii` carbon entry, 1.77 stored as a float. The prefactor cancels in
`overlap(fit,ref) / (0.95 overlap(fit,fit) + 0.05 overlap(ref,ref))`.
The test sums the exponentials directly and checks descending order,
allowing the optimizer to pick different coordinates on different builds.
Pin scores computed this way were 0.9890, 0.9868 and 0.9730. These are
observations for this image, with no claim of binding affinity.

- The three staggered butane rotamers are identified by the normals of
  the two planes sharing the central bond and a signed triple product.
  The two gauche poses have shorter terminal distances than the anti pose.
  Single bonds, coordination, C–H and C–C distances, input ID and original
  coordinates are checked separately.
- The generator uses the likely-random strategy, seed 12345 and no force
  field. Compare the canonical input to `ConformerSetGenerator(false)`
  with the docked set, matching by signed rotamer before checking all
  91 pair distances per pose to 1e−8 Å. Both the default limit of 200 and
  the docking limit of 500 exceed this small ensemble. Using canonical
  input isolates [conformerset-002](conformer-index.md).
- Rotate by a quarter turn around z, then translate by (11, −8, 3).
  Each output atom including hydrogen must follow (11 − y, x − 8, z + 3)
  within 1e−8 Å. In `C[C@H](F)Cl` the SMILES neighbor order gives a
  negative Cl · (F × methyl) about the central carbon. Switching to
  `@@` reverses this sign. The proper rigid motion preserves the signed
  volume within 1e−8 Å³.
- Cancellation at the first alignment poll returns no poses. Reusing the
  same engine recovers all three. No cancellation guarantee is assumed
  during descriptor construction. Setting the marker weight to one leaves
  butane with zero similarity and no output.

Two isolated mutations on the pin provided negative controls. Removing
the final frame transformation failed `rankedRotamers` and `handedness`.
Reversing the pose ranking failed `rankedRotamers` alone.

## conformerset-003

`ConformerSubsetTest` uses the no-helper list contract. A prefix is a shallow
copy of the first n poses. An ordinary pair A and B followed by their
z reflections A′ and B′ is valid compact input. Writing the first three
and reading them back adds B′. Swapping the two reflections or translating
A′ along any axis also loses the edit. The writer treats a marked pose
after the first as permission to reconstruct *every* reflection.

A synthetic tetrahedral carbon with F, Cl, Br and I makes each atom
identifiable after canonicalization. Its F · (Cl × Br) about carbon is
+4 Å³ and becomes −4 Å³ under reflection. Translation moves carbon from
x = 0 to 3 Å. Together these independently identify all four poses.
For this coordinate scale the tests allow 0.08 Å for the coarser absolute
origin, 0.001 Å for each relative vector and 0.003 Å³ for the triple
product. These test tolerances do not specify general codec precision.

| All non-empty ordered selections | Unchanged | Proposed |
| --- | ---: | ---: |
| Sequence recovered | 18 | 64 |
| Too many poses | 28 | 0 |
| Too few poses | 4 | 0 |
| Same count, different sequence | 14 | 0 |

The candidate reserves the suffix for exact ordered, flagged z reflections
of the entire unflagged first half. Otherwise each pose is stored explicitly.
Ordinary subsets and complete paired blocks retained identical encodings
in all eight controls. The explicit fallback with marked poses uses a
detached molecule so the final reflection is not left on the shared graph.
The old writer could change that graph's coordinates during serialization.

The current format has one IDCode and one optional suffix per set.
Explicit records take more space and have no per-pose reflection flag.
The decoded geometry retains its handedness while `isEnantiomer()` is
false on explicit records. No consumer of that flag outside the writer
was found in the pinned Java source. External callers may rely on it.
The proposal leaves the format, reader and optional torsion deduplication
policy unchanged. Maintainer review is pending.

## Verification and backports

Offline Maven with the pinned JAR and
`-Dtest=ConformerSubsetTest,ShapeDockingTest test` passed nine tests with
none skipped. Direct JUnit runs with assertions enabled passed all nine on
8b796f0e, 2026.12.2, 4a80692d and local cumulative 66e4b665, both with
the original expectations and with the isolated patch and corrected
expectations. On the unchanged builds the corrected `reflectedPrefix`,
`interleavedPairs`, `orderAndEdits` and `orderedSubsets` failed as intended.
The Java 8 example printed 3 then 4 before and 3 twice after. On the pin
143 adjacent tests passed before and after. On each later build the eight
earlier conformer reader and index tests passed with that build's existing
expectations before and after.

The byte and string readers agreed on all 64 selections in the release,
snapshot and cumulative builds. A backport to the old pin needs both
[conformerset-001](conformer-set.md) for the byte reader and
[idcoords-001](coordinate-decoding.md) for coordinates. These merged
reader fixes are included in 2026.12.2.

To reproduce the separate backport control, take the first conformer from
`ConformerSetGenerator(false)` using SMILES parser seed 123. Build an
ordered triple of that pose, a copy translated by (1, 2, 0) and the first
pose's reflection. Compare the first and third decoded positions atom by
atom after reversing z on the third. With only the proposed writer on the
pin, the maximum discrepancy for `C[C@H](F)Cl` was 0.746 Å. It was zero
for this input and for `N[C@H](C)C(=O)O`, `C[C@H](F)[2H]`,
`[13CH3][C@H](F)Cl` and `C[C@H](F)[NH3+]` with both reader fixes,
as well as on the three later builds. All 17 new and earlier conformer
checks passed together on that backport.
