# CCD development stress test for shape-009

The [shape record proposal](shape-handler.md#shape-009--s3-a--matching-coordinates-to-atoms)
was replayed on 512 neutral ligands in five arrangements. No previously
passing check failed on any of the 2,560 paired cases. All 512 canonical
controls retained identical encoded bytes. This is development evidence.
It does not establish the frequency of this defect in deployed workflows.

## Reproduction

Use Java 21, Python 3.12, the two existing [CCD development files](ccd.md)
and an unchanged 4a80692d JAR. The second class path may be a patched JAR
or the root of a directory containing the two replacement classes. For
this replay only the shape-009 proposal with SHA-256
`c5826b3c22ed204b059f0d712b89a2b9d63646e3ac3e2e75d0434fd9c03835d7`
was applied to a separate copy of 4a80692d. Compile both changed files
from that copy. Run from the project root with PARENT and PATCHED set
to the JAR and the patched source tree respectively.

```sh
mkdir -p .cache/shape-009-classes
javac --release 8 -proc:none -cp "$PARENT" -d .cache/shape-009-classes \
  "$PATCHED"/src/main/java/com/actelion/research/chem/phesa/DescriptorHandlerShape.java \
  "$PATCHED"/src/main/java/com/actelion/research/chem/phesa/MolecularVolume.java
python3 scripts/ccd_shape.py reports/local/ccd-merged208 "$PARENT" \
  .cache/shape-009-classes reports/local/ccd-shape-run
diff -u reports/ccd-shape.json reports/local/ccd-shape-run/summary.json
```

Use a fresh output directory on each run. Two independent runs gave
byte-identical captures and summaries. The [aggregate report](../reports/ccd-shape.json)
records hashes of the development projections, sample, classes, sources
and captures. Different compiler flags can affect class hashes.
Raw inputs and per-record observations remain local.

The [selector](../scripts/ccd_shape.py) verifies both input hashes against
reports/ccd.json before reading any structures. It independently checks
the CCD heavy-element composition partition on all 15,509 eligible rows.
No reserved structures or external inputs enter the test. Each row is a
connected graph with 4–22 nonhydrogen atoms, carbon, explicit hydrogen,
only H/C/N/O/F/P/S/Cl/Br, zero formal charges, no isotope labels, ordinary
single through triple bonds and finite, distinct positions with varying z.
Take the 512 smallest SHA-256 values of `ocl-shape-009/` followed by the
component ID, then process in input order.

During exploration a missing-coordinate record (88X) produced two different
coordinate encodings in fresh JVMs with the same unpatched build and the
same two encodings with the patch. Its SDF positions are all zero.
Requiring supplied coordinates before sampling avoids relying on invented
layouts. The final sample and reported counts use this requirement.

## Paired checks

The [Java probe](../validation/differential/CcdShape.java) exercises a direct
`new MolecularVolume(mol)` with no manual center refresh, a ConformerSet
through createDescriptor, a canonical molecule, the same control after
swapping the first and last hydrogen, and two volumes with a known
translation of (0.75, −1.25, 0.5) Å. Atom correspondence comes from
matching element and position in the uncompressed canonical molecule.
The canonical control must retain identity ordering after volume creation.

| Input | Gaussian element errors | Reconstructed ID differences | Feature member errors | Exceeding coordinate bin bound |
|---|---:|---:|---:|---:|
| Direct volume | 495 | 155 | 509 | 510 |
| Supplied conformer | 495 | 156 | 509 | 510 |
| Canonical | 0 | 0 | 0 | 0 |
| Swapped hydrogen order | 0 | 12 | 324 | 512 |
| Two volumes | 495 | 156 | 509 | 510 |

Each entry counts affected input records before correction. **All four
columns were zero after correction.** In the supplied-conformer panel
there were 4,290 features, 1,200 donor positions, 6,790 explicit H atoms
and 457 stereo centers. The number of structures with a broken donor
attachment fell from 388 to zero. Signed volumes were compared for 2,122
four-neighbor arrangements with absolute scalar triple product above
0.05 Å³. These include equivalent substituents. A reversal is an order or
geometry warning, not necessarily a change of chemical stereochemistry.

## Precision and limitations

The 13-bit coordinate codec allows one bin per component. For a block
with range R, bound Euclidean displacement by √3 × (1.000002 R / 8192
+ 1e−10) Å. The full volume stores separate heavy-atom triples and a
single hydrogen block. Later volumes group all heavy coordinates.
The largest observed ratio to this bound was 0.997686. A separate strict
0.005 Å diagnostic for positions and 0.01 Å for pair distances is retained.
Two direct-volume cases exceed the absolute position diagnostic, one
also exceeds the pair diagnostic, and their canonical controls show
the same effects. No supplied-conformer case exceeded either after
correction. The maximum pair deviation there was 0.003222 Å.

The first volume's pharmacophore positions are reconstructed from the
separately quantized IDCode coordinates. The absolute feature diagnostic
still flags 509 of 512 supplied-conformer cases. The largest displacement
there was 0.060242 Å. After subtracting the decoded first atom's translation
error it was 0.000918 Å. Both diagnostics are retained. No claim of
sub-milliångström absolute feature precision follows from the ordering fix.
The panel tests consistency with the input coordinates, not the physical
quality of the poses or the independent validity of the canonicalizer.
It excludes isotopes, which have separate synthetic controls.

The input gate rejected a fabricated projection with a wrong digest.
Injected regressions for canonical identity, bin bounds, feature membership
and hydrogen placement each failed the comparison as intended.
