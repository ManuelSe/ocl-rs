# A biaryl axis and a tetrahedral site in external V3000 tables

[MixedAxisFileTest](../validation/java/src/test/java/MixedAxisFileTest.java)
builds MOL and RXN records directly from synthetic coordinates, connectivity,
map numbers and group declarations. The input tables are independent of
the writers. In these tests the bond entries in `STEABS`, `STERAC` and
`STEREL` use the [OCL extension](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolfileV3Creator.java#L43-L51).
No support for those entries by other V3000 implementations is assumed.

## Independent geometry

The biaryl axis points along +x in file coordinates. At the left end
the ortho path bearing Br outranks the one bearing Cl. At the right end
the path bearing I outranks the one bearing F. Look along +x with +y up
and +z right. The nearer Br path points up and the farther I path points
right. This clockwise turn gives P under [IUPAC P-92.1.2.2](https://iupac.qmul.ac.uk/BlueBook/P9.html).
Reflecting the right ring in z gives M. Independently interchange the
halogens at either end. One interchange reverses the descriptor, two
restore it. As in the [axis controls](axial.md), recognition by OCL
establishes no actual barrier to rotation.

On the para carbon of the left ring, a tetrahedral substituent carries
I, Br and F. With the aryl attachment as origin, the three ligand vectors
in priority order are (−2.5, 1, 1), (−2.5, −1, 1) and (−2.5, 0, −1) Å.
Their determinant is −10 Å³, giving R. Negating their z coordinates
gives S. The reader's reversal of both y and z is a proper rotation.
All four combinations must remain distinct in the absolute case.

In the 2D tables the ring bond bearing the wedge is selected as a single
bond in an alternating Kekulé form. The narrow end starts at the axis.
A solid wedge to the upper I path on the right moves it toward the
viewer, giving P. Moving to the lower path or switching to the left
end reverses the required wedge. At the tetrahedral site a solid wedge
to F puts it above the plane and gives S. The two markers are independent.
Removing one or both leaves three possibilities per site, giving nine
identities with the unspecified states included.

## Coverage and boundaries

- Eight layouts combine ordinary or sparse file identifiers, order
  reversals and an optional explicit ordinary ring H. The sparse layouts
  rotate both record blocks and continue the bond collection on a second
  line. Reversal exchanges the bond endpoints, record order, collection
  order and relative group names 1 and 32. Reuse one parser across
  layouts. Atom maps identify sites independently of table indices.
- Read 88 tables before any helper request, covering every pair of
  ABS, AND and OR types. Matching non-absolute types are tested both
  with shared and with independent group numbers. Check the absence of
  stray markers on every other atom and bond. After helper preparation
  only membership matters because the group numbers can be compacted.
- Check 32 absolute geometries and 16 halogen assignments. Check 224
  3D MOL round trips for labels and group membership and inspect the
  two output declarations directly. Compare 48 2D wedge drawings with
  the corresponding spatial records, both directly and after export.
  The 16 missing-wedge controls check each remaining label separately.
- Read 112 RXN files covering all 16 reactant and product configurations
  for seven group patterns. Use sparse reversed input on the reactant
  side and standard numbering on the product side. Read the written
  tables with the embedded reaction code bypassed, so the code cannot
  conceal a lost collection. No reaction mechanism is implied.
- The checks concern the configuration drawn and the partition into
  groups. [Inverting whole groups](mixed-axis-identity.md) and
  [enumerating their members](stereo-enumeration.md) are separate
  questions. This panel makes no claim about those operations.

## Verification

The seven methods passed twice on 8b796f0e and once each on 2026.12.2,
4a80692d and the combined review build through wave 183.

[axial-001](axial.md) affects OR on the bond when ring helpers are built
on the pin. The seven portable round-trip patterns therefore include OR
on atoms only. For a separate comparison, extend `GROUPS` with ABS/OR,
AND/OR and both possible OR/OR partitions. This adds 128 MOL and 64 RXN
inputs. The two extended methods fail on the pin. Both pass with only
the helper mask change from [PR 195](https://github.com/Actelion/openchemlib/pull/195)
and on all three comparison builds.

In temporary copies of the pin, forcing every AND bond into group 0
failed four tests. Reversing only y during coordinate import failed
five. Writing an AND bond as OR failed all three round-trip tests.
The offline Maven run with AxialTest, MixedAxisIdentityTest,
BondAxisIdentityTest, ReactionAlleneTest and ReactionStereoAuditTest
passed 37 methods without skips.
