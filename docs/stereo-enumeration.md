# Stereo isomer enumeration

[StereoEnumerationTest](../validation/java/src/test/java/StereoEnumerationTest.java)
covers all five public callables of
[StereoIsomerEnumerator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoIsomerEnumerator.java)
on OpenChemLib 2026.12.1. The
[ConformerGenerator guidance](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/gen/ConformerGenerator.java#L61-L68)
recommends separating configurations before generating conformers.
Run `python3 scripts/project.py test-java` after setup and inventory
integration. The comparisons are exact. No conformer geometry or
kinetic stability is inferred here.

## Configuration and identity checks

The constructor prepares parities on the input. Keep it unchanged during
enumeration. Products are expected to be separate molecules. Request
indices in descending order and twice each. Check the original identity,
uniqueness of each product in the selected asymmetric cases and all
product-versus-index matches, including off-diagonal rejections.
All comparisons assume unchanged atom and bond numbering.

For Cl–(CHF)₄–Br every centre has different carbon paths or a halogen
end. No end exchange is possible. Enumerate all 81 partial assignments
using two SMILES markers and an unspecified state. The four ligands at
each marked centre are encountered as preceding atom, F, next atom and
implicit H. The heavy atoms occur in increasing index order. With this
order @ gives atom parity 2 and @@ gives 1. Filter the 16 sign words
by the supplied configurations. Across the 81 inputs this requires
256 products with both enantiomers included. With skipping enabled
the sole fully unspecified input is halved, giving 248. Complement
all four signs to recover the missing half.

For two unknown tetrahedral sites and two unknown alkene configurations,
reflection inverts the former and preserves the latter. Require 16
states, or 8 plus their mirrors. An unknown alkene alone retains two
states. Also exercise an allene and a biaryl axis without any tetrahedral
choice. The relative sites in 1,4-dimethylcyclohexane carry pseudo
parities and are excluded from independent permutations. These cases
make no claim of duplicate removal in arbitrary symmetric structures.

## enumeration-001 · shared atom and axis

[Molecule.setBondESR](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3806-L3813)
specifies a common group for stereo atoms and axial bonds with matching
type and number. Fix a relative configuration of a tetrahedral centre
and one biaryl axis. Inverting both preserves it. Inverting only one
does not. The expected count is two, or one if mirrors are skipped.
The pin uses [separate maps](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoIsomerEnumerator.java#L104)
and returns four and two. Both relative configurations are present.

Set the axial parity on a 2D drawing, place its wedge, invalidate helper
arrays and reconstruct the parity before setting the group. Exercise
both orientations of each site, parities, CIP and simple symmetry.
Check two axes and two centres in one group. An unspecified alkene
adds an independent choice. Keep differing group numbers or types
separate. Equal numerical atom and bond indices must remain independent
when the configurations are unknown.

The comparison gives a shared bond group the corresponding atom group's
choice during both generation and validation. Separate groups keep their
old order. The integrated case uses AND because
[axial-001](axial.md) loses OR membership on the pin. An additional
OR version of the shared-group test failed on 4a80692d and passed
with the isolated and combined proposals.

## enumeration-002 · counts beyond the int range

For Cl–(CHF)ₙ–Br the unlike ends rule out end exchange. Each of the
n distinct sites gives two choices. No products need to be materialized
to test this count. Repeated doubling checks every representable power
from 1 through 2³⁰, including a 31-site case with skipping. Beyond
that limit the signed shift returns a negative count at 31 choices,
one at 32, two at 33 and repeats the first two errors at 63 and 64.
The proposal throws ArithmeticException in the count accessor for
unrepresentable results. This changes overflow handling. It neither
adds arbitrary-size indexing nor changes generation at valid widths.

## enumeration-003 · fixed configurations

The [isomer check](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoIsomerEnumerator.java#L249-L307)
documents checking atom and bond parities, including configurations
that might change during conformer generation. The pin compares
only sites varied in enumeration. Even a fully specified molecule's
mirror passes. Flip one fixed tetrahedral centre, E/Z geometry or
biaryl axis while preserving indices. Also check a fixed site alongside
a varying one. The isolated change retains assigned non-pseudo parities
and checks those as well. This adds per-molecule storage and a scan
of fixed parity arrays. It does not establish a correspondence for
reordered inputs.

## Verification

The targeted Maven run passed eight tests with no skips. A standalone
JaCoCo run on the pin reached 139/139 lines, 121/124 branches and
5/5 methods. Remaining branches concern pseudo bond parities and OR
bond membership. Two standalone pinned runs, release 2026.12.2 and
snapshot 4a80692d passed the observation checks. Switching the test's
PIN constant to false exposed exactly the three named failures on each
unchanged version. Each isolated fix removed its own failure. The
combined changes passed all eight tests on the pin and snapshot.
