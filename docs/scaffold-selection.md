# Scaffold selection and explicit hydrogen

[ScaffoldSelectionTest](../validation/java/src/test/java/ScaffoldSelectionTest.java)
covers the seven public operations of
[ScaffoldHelper](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/ScaffoldHelper.java).
Run `python3 scripts/project.py test-java`.

## Expected graph

For a chain of three equal triangles, the middle triangle has
the smallest mean distance to the other atoms. Mark it by replacing
one carbon with nitrogen. Test direct attachment and one through
five methylene spacers. The Murcko mask includes all three rings
and both spacers. At an exocyclic carbonyl the oxygen belongs to
the scaffold but is outside the central ring. Acyclic inputs have
no matching scaffold. The getter returns null, and in-place creation
clears the molecule. Also check fused, bridged, aromatic and spiro
systems and an input containing two separate ring sizes.

When atoms are omitted, copyMoleculeByAtoms marks the result as a
fragment. Check the flag separately from graph identity, using the
same fragment state on the reference for the IDCode comparison.
Preserve the documented skeleton conversion to carbon and single bonds.
Charged atoms and ties between ring systems require further study.

## Proposed changes

**scaffold-001**. The ring collection enumerates small rings. Its size
can be zero on a molecule that has ring atoms. A single ring with
an amino substituent has exactly n scaffold members at each size
from 8 through 24. All n survive the copy and in-place operations.
Use the any-size membership flags after ring helper preparation.

The original guard remains local to Mutator so this change does not
enable new substitution choices. Testing an earlier version without
that guard exposed a crash on an explicit H attached to a methyl
substituent of cyclooctane. Compare the lists for all 22 ring sizes
from 3 through 24, with six prefixes (empty, C, N, [H]C, [H]C([H])
and CCC) and three suffixes (empty, CC and Cl). All 396 sequences
of mutation types, sites, arguments, atom lists and probabilities
matched the pin, next tag and snapshot after the guard was retained.
The scope of future macrocycle mutations remains open.

**scaffold-002**. Fragment traversal includes bonds to ordinary
explicit H. Allocate the cut mask for all bonds. When extracting in
place, remove ordinary H outside the membership array before any
conversion to carbon. Check both a ring H and one or two hydrogens
on a deleted methyl group. Deuterium is handled as a distinct atom
by OCL. A separate control preserves its existing treatment.

All eight tests ran in both expectation modes on the pin, tag,
snapshot, both isolated candidates and a combined candidate. Each
isolated change affected only the corresponding regression.
