# StereoMolecule helper and editing transitions

[StereoEditTest](../validation/java/src/test/java/StereoEditTest.java)
exercises all 24 public constructors and methods declared by
[StereoMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java)
on OpenChemLib 2026.12.1. It uses seed 42 for SMILES coordinates.
The ordinary test preserves the observations. A separately compiled
copy with `PIN = false` checks the proposed corrections.

## stereoedit-001 · switching symmetry modes

On FC(F)=CCl the fluorines have identical connectivity. Substitution
of one or the other distinguishes cis from trans relative to chlorine.
Simple ranks must therefore coincide while stereoheterotopic ranks
must differ. After the first switch both mode flags remain valid and
all later calls use the second mode's ranks. The same error occurs
in reverse order. A request for nitrogen parities also remains marked
valid after a calculation without that option replaces the Canonizer.
The proposed change clears the previous stereo bits when the new
calculation completes, then installs only its own results.

Both orders, six requests each and repeated calls cover three alkenes.
Propane is a negative control. The two symmetry modes are used in
[AbstractDepictor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AbstractDepictor.java#L727-L728).
[TorsionDetail](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDetail.java#L331)
also uses the nitrogen bit. A separate container-level policy survives
clear and reuse. A tertiary amine with methyl, ethyl and propyl groups
changes from zero to one counted centre under the policy. A quaternary
ion with four distinct groups counts as one regardless.

## stereoedit-002 · stripping biaryl stereo

For both axial parities and four helper levels, stripping a biaryl
with one AND group leaves bond 4 assigned to group 0. Atom ESR flags
are removed. The corresponding bond flags are omitted from the clearing
loop. The bond ESR getters read stored properties without a helper
prerequisite. A subsequent parity calculation removes the orphan group,
so checking only the rebuilt molecule misses the problem. The candidate
clears bond ESR at the same time as atom ESR.

The independent controls require an unknown tetrahedral configuration,
a crossed alkene and no remaining relative atom group after stripping.
The axis uses AND to isolate the issue from the separate [OR helper
mask defect](axial.md). The atom-only stereo centre count excludes
double bonds.

## stereoedit-003 · reading absolute parities without coordinates

IDCodeParser(false) supplies relative parities and no coordinates.
After ensuring cHelperParities the documented null returns from
getIDCode, getIDCoordinates and getCanonizer are preserved. The two
absolute getters instead dereference the absent Canonizer despite
the documented parity-level prerequisite being satisfied. Their
proposed fallback calculates stereo on a compact copy. Each lookup
in this state incurs a copy and another stereo calculation. No
coordinates or new helper flags are written to the original.

Atom and bond lookups cover ten molecules and both copy constructors
or methods in addition to direct parsing. Comparisons against a decode
with coordinate invention test interoperability. An exploratory sweep
compared 3,941 atom and 3,557 bond lookups on 389 structures, including
all assignments for one through five CHF units with identical or
different ends and ABS, AND or OR stereo. No mismatch was seen.
Separately, all 24 tetrahedral ligand permutations are checked by
counting permutation cycles. Swapping two ligands reverses the
index-based atom parity and leaves its absolute parity unchanged.
E alkene parity is also checked after reordering.

## stereoedit-004 · ESR numbering and chirality text

After placing two centres in independent AND groups 0 and 1, fixing
the first centre leaves one variable centre. These are two epimers.
Automatic numbering assigns the surviving group index 0, but chirality
classification has already run. The first text reads `2 stereo isomers`.
Recalculating without any structural edit returns `two epimers`.
[AbstractDepictor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AbstractDepictor.java#L746)
uses this text. The proposed classification counts membership in the
first group of each type regardless of its numeric label.

Checks include sparse group numbers 1, 7 and 31 on single atoms
and an axis, independent versus common groups and stable IDCodes.
A separate sweep assigned each centre of unequal-ended chains with
one through four CHF units to ABS or one of two AND or two OR groups.
Both uniform orientations gave 1,560 assignments. Labels for group
indexes (2, 7) and (31, 4) were compared with the renumbered (0, 1)
case. The 68 mismatching assignments fell to zero. No IDCode changed
across numbering or recalculation.

## Other controls and verification

The ESR member counts are independently allocated. Invalid ESR on
an unspecified centre produces the pinned overspecification message
during validation. Both fragment overloads preserve component identity,
name, charge and isotopes. Copies have separate coordinates. Copying
molecule properties into an empty destination does not populate it.

Targeted Maven tests passed for StereoEditTest (10) and ProjectionSweepTest
(2) without skips. Standalone JaCoCo measured 198/238 lines, 153/230
branches and 26/28 instrumented methods in StereoMolecule. The two
private serialization hooks remain unexercised.

The ten observations passed twice on 8b796f0e and once each on
2026.12.2 and 4a80692d. The four corrected tests failed on each original
build. Each isolated snapshot fix corrected exactly its named test.
The combined pin and snapshot passed all ten. Combining the five
[Canonizer proposals](canonizer-api.md) with these four also passed
all 22 corrected tests. The Java 8 examples ran on each original
build, the isolated snapshot fixes and the combined pin.

An initial standalone adjacent run missed the relative path for the
axial CIP fixture. From the normal Maven working directory all 83
adjacent tests passed on the pin and the pin with the four changes.
Run `python3 scripts/project.py test-java` for integrated verification.
