# MOL and SD validation

[FormatTest](../validation/java/src/test/java/FormatTest.java) uses the
[hand-authored table](../validation/formats/formate.json) and two independent
drawings of sodium carbon-13 formate in [V2000](../validation/formats/formate.mol)
and [V3000](../validation/formats/formate.v3.mol). No OCL writer supplied
the input files. Run `python3 scripts/project.py test-java` after setup
and integration of the generated test map.

- Read both line endings, then write both versions with scaling disabled.
  The test compares each decoded atom, map, bond order, name and charge.
  The drawing coordinates are binary fractions exactly representable in
  both formats. Zero tolerance permits either signed zero. Raising the
  isotope mass to 14 must fail the atom oracle and change identity.
  A displaced sodium ion separately tests the file-to-OCL Z sign.
- Round-trip tetrahedral, E/Z and allene pairs through each version.
  Highest-to-lowest ligand order makes the tetrahedral @ case S.
  A second test ties all four directly attached carbons and resolves
  them by Br, Cl, F and H at the next sphere. E/Z follows the positions
  of F and Cl relative to the double bond. Allene coverage checks central
  atom and identity separation without assigning absolute axial handedness.
- Keep enhanced stereo in V3000. Check collection count, AND/OR type,
  joint versus independent grouping and four distinct canonical identities.
  The V2000 comparison excludes these groups.
- The SD stream uses both versions, explicit field order, multiline Unicode
  values and a missing second-row field. At the pin a final record lacking
  the $$$$ delimiter is dropped. Five malformed MOL headers separately
  exercise rejection, clearing and parser reuse.

At pin 8b796f0e, the seven tests passed twice (focused Maven run and full
50-test branch run, zero skips). The first project test run detected a stale
test map as expected before inventory integration. The comparators check
semantic outcomes. Full text preservation, arbitrary precision, query flags,
atropisomeric bonds, malformed CTAB internals and large-file resource limits
remain outside this increment.
