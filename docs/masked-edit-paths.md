# Masked copies and ligand edits in use

[MaskedEditPaths](../validation/differential/MaskedEditPaths.java) follows
the [graph-copy](graph-edits.md) and [Molecule3D](molecule3d.md) proposals
through bond selection, ligand insertion, connected-component extraction
and fragment search. It checks chemical identity separately from
implementation-specific atom numbering. All inputs are local.

## Stereo and selected endpoints

Ten stereoisomer drawings of alanine, threonine and its diastereomers,
phenylalanine and lactic acid are parsed with explicit H, each at eight
layout seeds. The paired SMILES replaces an explicit first branch H with
a bracket H. Moving this ligand across two other branches is an even
permutation, preserving configuration. Agreement of the two starting
structures is required before any extraction. For a heavy-only selection
the ordinary H becomes implicit. This must preserve absolute configuration
and identity. IDCodes are compared after clearing the fragment flag.
The test also selects each coordination link of N→Cu²⁺←N separately
and both together through BondVector2IdCode, checking both endpoints,
the copper charge and the coordination bond type.

| Version on 4a80692d | Coordination | Four direct copy routes / 320 | Bond vector after CIP / 80 | Bond vector after rings / 80 |
| --- | --- | ---: | ---: | ---: |
| Unchanged | index exception | 224 | 0 | 0 |
| graphedit-001 | passes | 224 | 0 | 0 |
| graphedit-003 | index exception | 320 | 0 | 0 |
| graphedit-group-001 | passes | 320 | 0 | 0 |
| bondvector-002 alone | index exception | 224 | 56 | 56 |
| Graph group plus larger mask only | passes | 320 | 80 | 56 |
| Graph group plus bondvector-002 | passes | 320 | 80 | 80 |
| Both groups plus bondvector-001 and 002 | passes | 320 | 80 | 80 |

The four direct routes are atom and bond masks with delocalization
recognition on and off. Exactly 24 drawings differ per route before
stereo rescue. The 56 originally matching drawings remain correct.
The direct routes use CIP-prepared sources. No general result follows
for direct calls with stale parity or a genuinely ambiguous center.
The panel extends the [hydrogen index checks](graph-hydrogen-maps.md)
without settling other forms of hydrogen conversion.

## bondvector-002 and its dependency

[BondSelectionHydrogenTest](../validation/java/src/test/java/BondSelectionHydrogenTest.java)
uses ethanol with its hydroxyl H drawn explicitly. The C–C and C–O
bonds belong to the selectable range. The mask passed to the underlying
copy routine also needs a false entry for O–H. RunBondVector2IdCode
prepares CIP on its own copy. Both index exceptions are caught, both
inputs are consumed and neither result is added. The isolated patch
restores both outputs. The draft example reproduced counts 0 and 2
on all four builds. Partial selections, wildcards, carbon skeletons,
four helper levels and D/T controls check the boundary.

The converter now requests parities if ordinary H bonds will be skipped.
Even then, the isolated converter patch exposes an existing stereo error.
For example the seed-42 threonine drawing can change configuration
instead of throwing. **The converter correction needs graphedit-003
in the same review or already applied.** Only three of four corrected
checks pass in isolation. With the graph group all four pass. With
[bondvector-001](bond-selections.md) also applied, all eight tests in
the two classes pass. Applying the two converter diffs in either order
produced identical source.

## Molecule3D and cache effects

The ligand is protonated 4-aminobutanol with nitrogen-15. Its six sites
have distinct map numbers, names, partial charges, PPP arrays and known
nonplanar coordinates with a zero centroid. A rigid oxygen at x = 14
must stay fixed. Without recentering or at a target distance of five,
each site must retain its coordinates. At distance eight the same
translation is required for every site. Extracting the six-site
component also checks isotope, charge, connectivity, ligand flags and
independent PPP ownership.

- Original insertion collapses all sites to a point. molecule3d-003 alone
  passes all three insertion controls. This is a silent loss of geometry.
- Original extraction exhausts the stack on clear. With molecule3d-001
  alone an index exception follows during append. The full group passes.
- A one-atom oxygen search finds a new site with a cold movable count.
  With a cached count the appended site is missed, with or without an
  intervening rigid site. Deleting a previously counted oxygen permits
  a wildcard match on its old index. molecule3d-005 fixes these examples.
- A two-atom search exposes a separate dependency. Sorting movable atoms
  in the recursive matcher invalidates the neighbor table. After an
  append to a counted ligand the refreshed count can now trigger that
  sort, causing a new false hit. This requires the linked
  structureselection-001 review before releasing the group.

The graph group (89c3b8214) and Molecule3D group (c3d81c23c) behaved
the same in isolation and together in their respective controls. The
graph group's S3 rating is supported by stereo inversions and the
Molecule3D group's by lost coordinates. Retain B for review of the
groups. The evidence does not establish every wedge layout, arbitrary
ESR group translation, mutation during all downstream searches, or
general ownership of constructor metadata. The directly reproduced
worker omission is assessed separately as S2-A for the linked fix.

## Verification

Use Java 21. Put replacement classes compiled against the selected parent
before its jar on the classpath. The stack overflow control is isolated in
the standalone JVM. Run the four reference checks on the unmodified build
and set PIN to false only in a challenge copy.

```sh
java -ea -Xss1m -cp "$CLASSPATH" validation/differential/MaskedEditPaths.java
```

After ten individual checks, the probe prints one row per drawing with
its zero-based case, seed, four direct results and two bond-vector results.
The unchanged pin 8b796f0e and release fca222ea matched the parent.
Union42 on d7b712ed4 matched the paired groups. Union42 with
bondvector-002 passed the full standalone panel and eight corrected
bond-selection checks. The four reference checks passed twice on the
pin and once on each comparison build. The panel does not estimate
real-world prevalence.
