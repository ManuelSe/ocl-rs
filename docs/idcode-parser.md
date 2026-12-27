# IDCode headers, fields and parser options

[IDCodeParserAuditTest](../validation/java/src/test/java/IDCodeParserAuditTest.java)
exercises all 30 public callables including the default constructor of
[IDCodeParserWithoutCoordinateInvention](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParserWithoutCoordinateInvention.java)
on OpenChemLib 2026.12.1.
[IDCodeParser(false)](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParser.java)
inherits this behavior. No 2D geometry is invented in these tests.
[StereoMolecule.getIDCode](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L376-L389)
documents a null result for missing coordinates with valid parities.
[ReactionEncoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/ReactionEncoder.java#L434-L440)
uses the opt-out with explicit coordinate and mapping offsets.

## Independent records

The short fixtures are hand-packed from the field layout. Each integer
is written low bit first. Read the resulting stream in groups of six
bits, first bit highest, padding on the right with zero bits. Add 64
to each group. For coordinates and mapping a group of 63 is represented
by a question mark.

* Ethane has two carbons, one single bond and no exceptions or stereo
  sites. The [current header](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L2697-L2739)
  contains version 9 and width 2. The six counts are 2, 1, 0, 0, 0, 0.
  The parent-delta width and delta are both 1, and bond order is 1.
  The remaining counts and flags are zero. This gives `eF@Hp@`.
  For version 8 the initial nibbles instead hold widths 2 and 1 for
  atom and bond counts. Set the legacy chiral flag between the two zero
  stereo counts. The result is `RF@Qb@`. Empty molecule `d@` and empty
  query `dH` differ in the fragment bit.
* The tetrahedral records have five atoms and four bonds. Carbon is
  followed by F, Cl, Br and I. All four atoms connect directly to
  carbon. With three-bit indices and one stereo site at index zero,
  the legacy two-bit parity values 1 and 2 specify opposite arrangements.
  Value 3 encodes a mixture, translated to parity 1 in AND group 0.
  Current three-bit values 1 and 2 are absolute, 4 and 5 specify AND,
  and 6 and 7 specify OR. Both grouped pairs use group number 3.
  These records test graph order and parity decoding independently of
  canonical ranking.
* Mapping records `JsP`, `IsP` and `Ksh` have width 4 and map numbers
  3 and 11. They respectively set automatic, manual and mixed flags.
  The mixed case stores an extra bit after each number. Only the first
  site is automated. Reparse before switching buffers.
* In the current coordinate format the first two bits encode dimension
  and absolute positioning. The following four encode half the
  resolution. At eight bits a zero delta is 127. A displacement of
  127 on one axis uses 254 on that axis. The relative length of a
  single bond is 1.5. Absolute scale bin zero gives 0.1 with all shifts
  zero. Check x and z separately within 1e−12. A hash prefix adds the
  implicit hydrogen of HF to the full graph while the IDCode header
  still counts just F. Separate coordinate decoding is tested here for
  graph preservation. [idcoords-001](coordinate-decoding.md) covers its
  numeric discrepancy on the pin.

Independent graph counts also cover 16 carbon paths through 256 atoms
and 14 corresponding rings. The writer supplies inputs. Path edge
counts are n − 1 and cycle edge counts are n. Null and empty records,
clearing an existing target, output buffer reuse and offset bounds
are exercised separately.

## idparser-001 · record selection

At offset 5 in `fH@@ eF@Hp@` ethane follows methane. Full parsing and
the atom-only method find two atoms. The count pair is 1 and 0 because
its decoder starts at zero. The proposal starts at the supplied offset
and treats the end of the array as an empty input. Test four prefixes,
both ethane versions and the reverse case with an empty fragment.

## idparser-002 · inline coordinates

With suppression enabled, a trailing space and `!B_?x` should leave the
second carbon at the origin. String parsing and both single-argument
compact overloads return x = 1.5 because they split the suffix off
early. The fix checks the flag at both splits. Exercise default and
repeated suppressed calls on both parser classes. Separately supplied
coordinates remain effective.

## idparser-003 · legacy fields

In a relative legacy field S represents zero and x represents 37.
Thus `SSx` places the second carbon at (0, 0, 1.5) after 3D scaling.
With prefix ABCD at offset four, the pin uses A and B as planar
deltas −18 and −17. The total buffer length is used for dimension.
Check relative and absolute 2D and 3D records. The apostrophe marks
absolute data and each pair of opening parentheses gives bin zero.

The proposal isolates a legacy field before reading its coordinates.
The dimension and scale checks stop at the field boundary. If a legacy
suffix is discovered only after the graph was read, the explicit-field
route is invoked once to recover the spanning-tree deltas. This costs
one extra parse in that case and a temporary byte array for sliced
legacy fields. Modern fields keep their single pass.

## idparser-004 · diagnostic coordinates

The diagnostic subtracts 128 at eight bits and prints x in the z
column. For a z displacement of 127 the printed triple is (−1, −1, −1).
The full parser gives the expected relative position (0, 0, 1.5).
Use the same midpoint as full parsing for atom and hydrogen deltas
and print the z component. JUnit isolation and a finally block protect
stdout. Exercise both major axes, absolute and relative headers, and
the hydrogen payload.

## Verification

Run `python3 scripts/project.py test-java` after integration. Ten targeted
Maven tests passed without skips. Standalone pinned JaCoCo reached
647/1231 lines, 454/820 branches and 37/38 instrumented methods.
The protected invention hook is unused. Many optional query features
and diagnostic branches remain outside this test.

The observations passed twice on the pin and once each on 2026.12.2
and 4a80692d. With PIN set to false, just the four named cases failed
on each original build. Each isolated fix resolved its case. All ten
tests passed after combining the four changes independently on the pin
and snapshot. Each Java 8 example was compiled and run on the original
builds, its isolated change and the combined snapshot.

The adjacent CanonicalAuditTest, CanonicalOrbitTest, ReactionAuditTest,
Reaction3dAuditTest, StereoIdentityTest and CoordinateDecodeAuditTest
passed all 22 tests on both the original and combined pin. An initial
standalone launch omitted Gson. The rerun used the same Gson 2.11.0
as the Maven suite.
