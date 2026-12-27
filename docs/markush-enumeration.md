# Markush enumeration

[MarkushEnumerationTest](../validation/java/src/test/java/MarkushEnumerationTest.java)
covers the public constructors and methods of
[MarkushStructure](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MarkushStructure.java).
The editor partitions its fragments into cores followed by R-group definitions
in [GenericEditorArea](../upstream/openchemlib/src/main/java/com/actelion/research/gui/editor/GenericEditorArea.java#L3082-L3124).
Enumeration itself is exercised directly, using only synthetic structures.

## Data and lifecycle

The array constructor takes the core count and keeps the supplied molecule
references. An absent array initializes empty lists. The incremental API
adds one core or one R-group definition per call. Each disconnected
component of a group is a separate choice with a single zero-numbered
attachment atom. R1 through R3 use atomic numbers 142–144, and R4 through
R16 use 129–141. A distinct atom map on each of sixteen fluorine choices
checks the correspondence across this numbering boundary. Group access
uses zero-based indices.

Validation must precede enumeration. The focused negative controls cover
missing cores, undefined direct and nested references, incorrect attachment
counts and degree, cycles and the depth limit. Five levels succeed and six
are rejected. A defined but unused group can produce a warning. A second
validation restarts enumeration and picks up edits made to the supplied
definitions. Enumerated products are independent. A partially consumed
library resumes at the next choice after Java serialization.

R1 advances first. Repeated occurrences of R1 in a core use the same
choice. On the pin, the counters span all groups reachable from any core
or variation. Two cores using separate two-choice groups produce eight
records, with four distinct compositions. A conditional second group can
also yield repeated products. The API makes no uniqueness promise. The
test preserves the observed order and multiplicity.

## Chemical expectations

- A carbon bearing R1 and a terminal hydrogen choice yields methane.
  Removal of a plain explicit hydrogen during layout must preserve a total
  of four. D and T remain labeled atoms.
- In a four-atom product the labeled carbon-13 and nitrogen-15 atoms must
  share a single bond. Map numbers, automatic mapping state, positive
  charge, two hydrogen atoms at nitrogen and core marking are checked for
  both atom and bond orders at neighbor and CIP helper levels.
- Query choices carry an allowed atom list, an atom restriction and a bond
  restriction. All three should survive whether the core is already a
  fragment or is an ordinary molecule. A nested group tests propagation.
- For a tetrahedral carbon bearing Br, Cl, F and methyl, the CIP priority is
  Br above Cl above F above methyl. With the test projection, an up wedge
  to methyl gives S. Mirroring the projection or reversing the wedge gives
  R. A direct four-ligand drawing supplies a separate consistency check.
  The test checks absolute product assignments rather than comparing
  the CIP letters before and after replacing a pseudoatom.
- In the incoming tetrahedral group, the attachment atom follows all three
  other neighbors. Its replacement by an earlier core atom is an odd
  permutation. The same group is attached twice and the enumeration
  restarted. The source parity is checked for changes. The incoming and
  core drawings are validated on copies before testing cold and warm
  helpers. A replacement that duplicates fluorine must remove the center.
- For a disubstituted alkene, the non-hydrogen substituents on the same
  side imply Z, and on opposite sides E. The example is run in both
  the core and the attached group. Changing helper preparation alone
  should have no effect on the resulting configuration.

## Findings awaiting review

All four were reproduced on the 2026.12.1 pin at 8b796f0e, the
2026.12.2 release and the 2026.12.3 snapshot at 4a80692d.
The test constant PIN selects unchanged observations.

| Finding and test | Unchanged observation | Candidate correction |
| --- | --- | --- |
| markush-001, emptyGroup | A referenced group with no variations passes validation and enumeration throws ArrayIndexOutOfBoundsException. | Check for empty lists after following the reachable references. Leave unused groups on the warning path. |
| markush-002, hydrogenChoice | The attachment to H is rejected as having multiple neighbors. An attachment to both H and C is accepted. | Count ordinary hydrogen in the attachment degree using getAllConnAtoms. |
| markush-003, queryChoice | The list and restrictions disappear when the core is an ordinary molecule. | Mark the destination as a fragment before copying a selected query substituent. |
| markush-004, stereo | A wedge to R1 disappears. Incoming centers can invert. An alkene with only neighbor helpers loses its geometry. | Translate source parities through attachment, placeholder deletion and hydrogen reordering before generating coordinates. Check the resulting stereochemistry again to remove redundant wedges. |

The stereo proposal passes separate copies to substituent assembly and
parity perception. The original addSubstituent code may change a supplied
parity when neighbor order changes. The proposal uses bond connectivity to
find the attachment because cached neighbor arrays are absent immediately
after deserialization. Additional copying and perception costs have not
been benchmarked. Broad enhanced stereo group interactions, axial chirality,
parity-only records without drawings, arbitrary metal coordination and
attachment definitions made entirely of placeholders remain outside this
evidence. The coordinate inventor chooses its own random seed. The suite
checks chemistry and coordinate finiteness without prescribing exact layouts.

## Verification

The Maven selector is `-Dtest=MarkushEnumerationTest`. All 11 tests passed
on the pin twice, on release and snapshot, and on pin and snapshot with
the combined proposals. The independent expectations failed in precisely
the four named tests on each original. Each isolated change resolved only
its assigned failure on the snapshot. All four standalone Java 8 examples
were checked on the originals, isolated snapshot corrections and combined
pin and snapshot. StereoEditTest, StereoEnumerationTest, StereoIdentityTest
and DepictorViewTest passed 39 adjacent checks on the pin and combined
candidate. No tests were skipped.

Supplementary local sweeps compared the proposed stereo change against
directly constructed product drawings and separately specified product
SMILES. The latter check uses the same library for identity comparison and
supplements the absolute configuration tests.

| Local check | Starts | Unchanged differences | Isolated stereo candidate differences |
| --- | ---: | ---: | ---: |
| Wedge placement, mirror, rotation and permutation | 2,688 | 384 missing centers and 672 inversions | 0 |
| Combined core and substituent SMILES, including adjacent centers and substituted alkenes | 960 | 240 | 0 |
| Alkene placement, helper preparation and reordering | 48 | 32 | 0 |

The wedge sweep covers three and four explicit neighbors, every possible
wedge position, both wedge directions and eight rotations. The mixed set
uses SMILES seed 42. In the combined candidate, 36 nested H, D and T
choices matched direct replacements. Eight additional single-center AND
and OR checks retained group type and index on the isolated candidate.
These checks do not certify general enhanced stereo handling.
