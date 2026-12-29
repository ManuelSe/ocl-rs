# Receptor occupancy and docking preparation

Run `python3 scripts/project.py test-java` after registration. The
[image checks](../validation/java/src/test/java/ReceptorGridTest.java)
and [preparation checks](../validation/java/src/test/java/DockPreparationTest.java)
complement [the existing shape controls](shape.md).

## docking-016 · proposed S2 · A

NegativeReceptorImage samples rays and fills a bump mask in the ligand
grid frame. The mask dimensions come from a separate receptor grid.
Commit 52edcc7a limited the fill loops to the smaller dimension on each
axis to avoid overruns for cropped receptors. This also truncates valid
cells at the positive end. Reads outside the mask are silently skipped.

For one ligand carbon at zero the default 5 Å extension and 0.4 Å spacing
give 26 cells on each axis. A receptor with carbons at every combination
of −3, 0 and 3 Å except the origin has a 6 Å span, giving a mask only
16 cells wide. Its last sampled x is +1 Å. The atom at (3, 0, 0) Å can
occupy cells with x > 1 Å, and all those cells are missed.

### Independent calculation

Use integer tenths of an Å for grid coordinates and shell radius R.
For index i the absolute coordinate is a = |4i − 50|. The squared
distance to the nearest of the 27 lattice sites is the sum over axes
of min(a, |a − R|)². If the origin would be nearest, replace one axis
by its next nearest site. This adds R(R − 2 max(a)) when positive.
A cell is occupied when the resulting squared distance is below 400.
No receptor grid or distance query is used for this calculation.

For each query, sample 120 rays in index space with Java Random seed
12345. Reject samples outside the unit ball. Preserve the existing
unnormalized step lengths, truncating index conversion and 20 steps.
More than 48 hits qualify. This tests the grid coverage under the
existing policy. It does not establish the policy as a physical model.
At (14, 14, 14) the location is (0.6, 0.6, 0.6) Å. The nearest receptor
distance is √6.48 Å, above the 2.5 Å clash cutoff. For R = 30, 119 rays
intersect an occupied cell. The pin reports exposed.

Each shell is probed at all 125 combinations of indices 10 through 14.
Adding an atom at (15, 15, 15) Å changes mask dimensions alone in this
panel. It is well beyond each grid cell's 2 Å occupancy radius.

| Shell half-width (Å) | Compact mismatches, pin | With remote carbon | Compact mismatches, proposed |
|---|---:|---:|---:|
| 2.6 | 37 | 0 | 0 |
| 3.0 | 4 | 0 | 0 |
| 3.4 | 0 | 0 | 0 |
| 4.0 | 0 | 0 | 0 |
| 5.5 | 0 | 0 | 0 |

At 3 Å the complete shape changes from 5 to 8 sites with the remote
carbon. With the proposed change both encodings agree at 8 sites.
A separate four-carbon chain with a 4 Å shell exercises the creator's
alignment and 4 Å extension. In the parent replay its site count changes
from 61 to 78. Both images agree at 78 after correction. A translated
single-carbon control checks the returned inverse frame, distance
preservation and intact input coordinates without assuming unique axes.

DockingEngine passes the creator result to ShapeDocking. The proposed
change allocates and fills the mask over the ligand grid and removes
the unused receptor grid. Cropped receptors can require more cells to be
visited. Different shape sites may affect initial poses. The carbon
shells are synthetic and omit hydrogens. These are direct image tests,
not a full docking run or a measure of binding accuracy. Repeated use
after mutating receptor coordinates was not assessed.

## Utility contracts and limits

* Repairing a neutral four-coordinate nitrogen and an uncharged terminal
  oxygen in a tetramethylammonium acetate fixture gives charges +1 and
  −1, five methyl groups and 15 hydrogens. The second pass is stable.
  The private carboxylate heuristic also changes heavy-only methanol to
  methoxide. Adding hydrogens first preserves neutral methanol. This is
  a pinned observation. No caller or public input contract establishes
  whether singly bound oxygens with missing hydrogen should be treated
  as anions in repairMolecule3D. No additional defect is proposed.
* Methanol gives six rigid parameters, one torsion and 18 Cartesian
  components. IdoScore.updateState on the pin fails as in docking-001.
  The comparison builds accept the update. The pose and its score
  without contacts remain unchanged. Methanol avoids the separate
  methane assembly discrepancy hassembly-001.
* A fresh statistics instance is constructed reflectively in test setup
  to keep the public singleton untouched. Two input orders give one
  histogram. Offsets ±0.09 Å around centers spaced by 0.2 Å exercise
  all 30 bins, excluding a negative input at zero. The 5.92 Å sample
  rounds out of range, and 6 Å meets the cutoff. Two resource reads
  preserve the added row. This tests accumulation and export only.
* AtomClassifier is abstract. An anonymous subclass flags oxygen
  matches in acetate's neutral acid and rejects a nitrogen control.
  The four stateless utility constructors are availability checks.
  Functional controls cover probe cutoff, atom type, water distance,
  image creation, the four probe names and the checked exception message.

## Verification

JUnit Console with assertions enabled passed 7/7 twice on pin 8b796f0e
and 7/7 on release 2026.12.2, parent 4a80692d and combined d5e7f2ef.
For the latter three, a separate copy sets OLD_STATE to false for
docking-001. All four utility checks also passed without assertions
on the pin. The separate PIN=false image suite failed only remoteAtom
on each unpatched build. With the single patched class compiled for
Java 8, 3/3 passed on each build. The small PR example was compiled
with javac --release 8 and run both ways on all four. The candidate
also passed 102 existing tests on the pin using the following filter.

```text
--include-classname='(Dock.*|Shape.*|Ido.*|Metal.*|LigandStrain.*|Interaction.*)Test'
```
