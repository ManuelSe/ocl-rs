# Shape descriptor generation, storage and alignment

Run `python3 scripts/project.py test-java` after registration.
[ShapeHandlerTest](../validation/java/src/test/java/ShapeHandlerTest.java)
covers generator settings, handler state and alignment controls.
[ShapeRecordTest](../validation/java/src/test/java/ShapeRecordTest.java)
checks reconstruction by atom identity. The findings use separate
PIN switches in separate source files. The observations are retained
until upstream review and a pin update.

## shape-008 · S2-A · generation settings

DescriptorHandlerShape constructs its ConformerSetGenerator with the
initial limit and a null thread master. Later calls to setMaxConfs
update a field and reset previousAlignment. Calls to setThreadMaster
also update only the handler field. Neither reaches the generator.
Existing in-tree construction, for example ShapeDocking with a fixed
constructor limit, does not by itself trigger the problem.

Seeded hexane generation gives distinct ensembles at limits 1, 2
and 4. Reconfiguring one handler from four to one still returns four
volumes and four preprocessing transformations. An always-cancel
callback is never consulted. The direct generator control polls the
callback and yields at most one conformer. The proposal rebuilds the
generator on each limit change and forwards the callback on replacement
or clearing. Repeated changes, cancellation before and after resizing,
and resumption after clearing were checked. Cancellation can still
leave a partial result. No change to the generator's cancellation
policy or propagation into another thread's handler copy is proposed.

### Alignment controls

* At zero separation two equal Gaussians of height 2√2 and width α
  have integral 8(π/(2α))^(3/2) Å³. For carbon use α = 2.41798793102
  divided by the squared binary32 radius 1.77 Å. Two sites 6 Å apart
  are outside the 3.2 Å cutoff, so the fit self-overlap doubles.
  The reference has one nondirectional donor, the fit has none.
  Their pharmacophore self-overlaps are one integral and zero. The
  absolute 1e−9 tolerance covers rounding of the height constant.
* An axial half turn fixes its axis and negates the other two components.
  Repetition restores all coordinates. The initial transform rows contain
  three exponential-map components followed by zero translation, despite
  an older quaternion comment. The two-decimal seeds approximate half
  turns, quarter turns and turns of 2π/3 about body diagonals. The
  tests allow 0.002 radians on the rotation magnitudes and do not
  claim that this seed set covers all orientations.
* A direct atomic Gaussian encoding check uses a 0.002 Å allowance
  for three 13-bit coordinates spanning at most 7 Å. The handler exposes
  its last alignment and result arrays by reference. Calling init resets
  the alignment alone. This is a state observation.

## shape-009 · S3-A · matching coordinates to atoms

[PR 361](https://github.com/Actelion/openchemlib/pull/361) was opened on December 31.

A supplied ConformerSet must contain conformers of the same molecule.
It has no canonical atom-order requirement. DescriptorHandlerShape.encode
writes a canonical molecule, but its volumes retain the input indices.
Two conformers of formaldehyde in C,O,H,H order give four incorrect
Gaussian-to-element associations across the two restored volumes.
The O,C,H,H control gives none. The same problem can affect carbon-only
chains, where an element comparison alone would miss incorrect bonds.

The proposal follows the canonizer's graph order and then the attached
explicit hydrogen order. It maps the Gaussian and point references and
orders hydrogen coordinates on temporary copies if needed. Both the full
first volume and subsequent coordinate-only volumes are covered.
Re-encoding the same input must be deterministic. The source full volume
is compared before and after encoding.

A second ordering discrepancy arises before serialization. The volume
constructor and PheSAMolecule reconstruction traverse every atom with
atomic number 1. Both MolecularVolume update overloads instead traverse
only the tail of ordinary hydrogens. For deuterium followed by protium,
new z positions of 2 and 3 Å become 3 and 0. The proposal traverses all
hydrogens for both updates. Tritium and a second displacement are checked.
For two formaldehyde poses, independent C–O and C–H distances follow
directly from the given coordinates. The second pose changes one transverse
hydrogen offset from 0.9 to 1.0 Å and the other to 0.8 Å.

A second panel uses a single seed of 12345 with CO, CCO, CNC, CCOCCN,
CCCCCC and both C[C@H](O)F configurations. Generated coordinates serve
only as transformation inputs. The corrected checks compare the source
and reconstructed canonical identities against the original SMILES, the
sorted bond lengths by element pair and the donor endpoints against
connectivity. A 0.003 Å allowance covers 13-bit quantization on these
small fixtures. This is not a bound for arbitrary molecules.

### Saved records and compatibility

On 4a80692d a separate cross-reader replay used OC, OCC, CO, CCO,
CCCCCC and the two fluoroethanol enantiomers. The unchanged decoder
read all seven corrected records with matching atom types and IDs.
OC and OCC remained byte-identical. The corrected reader still read
all seven old records, including the wrong element associations in
four cases. The two reconstructed chiral IDs disagreed with their inputs
for the old records. The wire format and decoder are unchanged.
**Regenerate affected records from their original structures.** A missing
input permutation cannot generally be inferred from the saved data.

The proposed change adds copying for reordered volumes. Tests use
fully explicit hydrogens. Partially hydrogenated molecules, arbitrary
custom volume lists and the performance cost of large ensembles remain
unverified. No stereochemical exception is being accepted here.

## Verification

JUnit Console with assertions enabled passed 7/7 twice on 8b796f0e and
once on release 2026.12.2, 4a80692d and combined c76ab9e9. The corrected
copies failed only generatorSettings and orderAndIsotopes respectively
on each unchanged build. The isolated changes passed 5/5 and 2/2 on
each build. Both together passed 7/7 on each. Applying the proposals
in opposite orders gave identical edited Java sources. Each draft
example was compiled with javac --release 8 and run against each
unchanged build and its isolated correction. The combined pin also
passed 126 existing checks with this filter.

```text
--include-classname='(Dock.*|Shape.*|PheSA.*|Pharmacophore.*|RigidOverlap.*|Flexible.*|Volume.*|ConformerSet.*|PointContract.*)Test'
```
