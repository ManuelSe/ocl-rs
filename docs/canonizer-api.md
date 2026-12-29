# Canonizer ordering, state and stereo

[CanonizerApiTest](../validation/java/src/test/java/CanonizerApiTest.java)
covers 28 of 31 public constructors and methods of
[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java)
on OpenChemLib 2026.12.1. The three pseudo group accessors are exercised in
[CipAuditTest](../validation/java/src/test/java/CipAuditTest.java).
The seed for SMILES coordinate invention is 42. These tests preserve
the pinned observations. A separate run with `PIN = false` checks
candidate corrections.

## Ordering and ownership

Propane's equivalent ends share a symmetry rank and have distinct final
ranks. Without CREATE_SYMMETRY_RANK the observed array is null and the
scalar accessor returns -1. Graph atoms map new to old indexes. Graph
indexes are the inverse. The final ranks, enabled symmetry ranks and
graph arrays are returned by reference. They are treated as borrowed.
Mixed manual and automatic atom maps numbered from 128 are checked by
element and original position after decoding. Width checks bracket
every positive power of two representable by a signed Java int.

## canonical-002 · copying without stereo ranking

The no-argument copy omits ordinary explicit H. The boolean overload
optionally restores it. Atomic number, isotope mass, charge and independent
coordinate storage are checked on five structures. With
NEGLECT_ANY_STEREO_INFORMATION every tested copy throws because the ESR
arrays have never been allocated. The candidate leaves copied properties
in place when the overrides and meso flags are unavailable. Both overloads
are exercised with each mode.

## canonical-003 · converting one unknown centre

The racemic conversion signals success but the updated molecule and
Canonizer may disagree. On FC=C=CCl the narrow end of the wedge is on
the substituent. On `c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1` the AND assignment
lands on atom 4 instead of bond 4. On CC(F)Cl a cached ID survives a
successful conversion. The proposed change uses existing allene wedge
placement, assigns ESR to the axis and clears the cached ID on success.
Three helper levels were checked with and without a prior ID lookup.
Known centres, multiple unknowns, a reversed wedge and no stereo serve
as controls. Marking unknown tetrahedral and alkene stereo explicitly
also checks the source configuration flag and crossed double bond.

## canonical-004 · encoding coordinates

A first relative encoding masks a subsequent absolute request and vice
versa. Changing resolution or editing an external array can also yield
the first encoding. Fresh encoders provide consistency checks alongside
the independent expectations for absolute and 3D flags. The proposed
cache is keyed by resolution and position flag for molecule coordinates.
External arrays are encoded afresh. In-place edits to the molecule still
require invalidateCoordinates. The default is relative at 8 bits for 2D
and absolute at 16 bits for 3D in these fixtures.

## canonical-005 · absolute enantiomers

Call normalizeEnantiomer before getIDCode, as documented.
[RigidFragmentProvider](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/gen/RigidFragmentProvider.java#L245-L280)
also needs graph indexes matching the selected orientation. For a chain
of n CHF units, bit i selects `[C@@H](F)` instead of `[C@H](F)`, starting
at the leftmost Cl. With Br at the other end only simultaneous inversion
is allowed when comparing normalized configurations. With Cl at both
ends, reversed traversal also complements every bit. For even n the four
operations are identity, complement, reversal and reversed complement.
They fix 2^n, 0, 2^(n/2) and 2^(n/2) assignments respectively. Dividing
their sum by four gives 2, 6 and 20 classes for n = 2, 4 and 6.

The pin gives 2, 8 and 32 classes with identical ends. There are 0, 8
and 48 directed mirror mismatches. On the four-unit chain masks 1 and
14 both remain unchanged. A parity flip without updating ranks can
also produce an ID belonging to neither orientation. The candidate
ranks a reflected copy and compares parity counts rank by rank, breaking
ties by ID. The chosen ranks and parities stay together. This costs an
extra ranking when absolute parities are present and may change cache
keys. Checks include repeated calls, source identity, graph indexes
and mixed AND or OR groups. In a separate review of 7,650 comparisons
the outstanding mirror differences were confined to pre-existing
all-relative groups. Absolute normalization does not address those.

## canonical-006 · relative configurations

Ordinary IDCodes should agree after all members of a single AND group
are inverted, since both drawings specify the same two configurations
together. In default mode the corresponding OR pair also denotes the
same alternatives. The opt-in DISTINGUISH_RACEMIC_OR_GROUPS mode is
outside this expectation. No call to normalizeEnantiomer is made.
With all centres in one group the same even-chain counting argument
applies. Each type gives the same 0, 8 and 48 directed failures on
the pin. The candidate retains the unique-rank preference. If no rank
is unique, a tied rank with unanimous known parity can orient the group
once all members have assigned parities.

An exploratory sweep enumerated n = 2 through 6, both terminal choices,
all stereo masks, both group types and every nonempty membership mask
for a single group. Membership bit i selects centre i in group 0.
The remaining centres stay absolute. Compare ordinary IDs for stereo
mask s and s XOR membership. Of 21,328 starts, 752 failed before the
change and 448 afterward. There were no newly failing starts.
Independent review included two atom and bond permutations per input
and found no lost equivalences among 20,664 previously equivalent pairs.
The 304 additional pairs were explained by group inversion with or
without end reversal.

All residual cases have two Cl ends. The table lists every affected
membership mask in decimal for each group type. A reproducer for every
entry uses stereo mask 0 except for membership 31, which uses 1.
For example, for n = 4 and membership 6 assign atoms 3 and 5 to the
same AND group and compare masks 0 and 6.

| n | Membership masks | Directed residuals per type |
|---|---|---:|
| 3 | 2, 5 | 8 |
| 4 | 6, 9 | 8 |
| 5 | 4, 10, 14, 17, 21, 23, 27, 29, 31 | 112 |
| 6 | 12, 18, 30, 33, 45, 51 | 96 |

These mixed assignments and the five-centre all-relative case remain
open. Broader changes to ranking while parities are still unresolved
were excluded after test variants changed previously passing IDs or
lost reversal equivalence.

## Verification

The targeted Maven run with `-Dtest=CanonizerApiTest` passed all 12 tests
without skips. Standalone pinned JaCoCo reached 1,612/2,388 lines,
1,297/2,220 branches and 89/105 instrumented methods. The observations
passed twice on 8b796f0e and once each on 2026.12.2 and 4a80692d.
The corrected expectations failed exactly the five named cases on
all three original builds. Each isolated snapshot patch corrected its
own case. All 12 passed on the combined pin and snapshot. The five
Java 8 examples were compiled and compared on all original builds,
isolated snapshot fixes and the combined pin. The nine adjacent suites
for canonical orbits, stereo, CIP, coordinates and graph overloads
passed 45/45 on the original and combined pin. Run
`python3 scripts/project.py test-java` for the integrated tests.

## Direct and warmed inversion replay

Run `python3 scripts/relative_chains.py` after setup. The
[generator](../scripts/relative_chains.py) covers the same 21,328
directed comparisons above. The [probe](../validation/regression/RelativeChains.java)
uses independent SMILES parses seeded with 42. Compare immediate
assignment followed by a new Canonizer with a second path preparing
CIP helpers before assignment and again afterwards. Check the
IDCodes directly. No absolute enantiomer normalization is used.

The input center test uses a separate rule. Only the central site of
an odd chain with identical ends can have two equal arms. Read one
side backwards and complement the tags for reversal. If this matches
the other arm, the middle position is redundant. Record the input
center flags before setting relative groups. All flags matched the
rule, even on inputs that tag a redundant position. Keep those inputs
in the enumeration and check the eligibility of the two members of
each failed comparison explicitly.

Both pin captures, 2026.12.2 and 4a80692d were byte-identical.
The canonical-006 overlay and the integrated changes on 46b34fc3
(tree 5cfda861) also agreed. On every build the two preparation
paths returned identical IDCodes for every input. All 752 directed
failures before correction and all 448 after correction had every
position marked as a stereocenter in both drawings. There were no
newly failing pairs. The two group types had identical counts. No
chain with unlike ends failed. Counts are directed, so each pair
is seen twice. They describe one open issue, not 448 separate bugs.

Four damaged records with altered request, site mask, ID or warmed
result were rejected. The command preserves both TSV files and writes
`reports/local/relative-chains.json` before returning nonzero on
unresolved failures. It does not promote either capture to a reference.

| Build | SHA-256 of ordered TSV |
| --- | --- |
| Pin, release and parent | `4ddc3867d060911e920128f2a3564cc430270833dfc26b3fe6ea6aa4a6a5b954` |
| Isolated change and integrated build | `b9db3aca86bf4361598a60a85a67aff3971dd594a5a0cebe01e4591beb098bfd` |
