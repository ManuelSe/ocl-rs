# MMFF energy report numbering

[MmffDetailNumberTest](../validation/java/src/test/java/MmffDetailNumberTest.java)
covers `force-010` in
[ForceFieldMMFF94.getTotalEnergy](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/ForceFieldMMFF94.java).
It uses prepared water in O,H,H order to isolate report formatting
from the [constructor ordering issue](mmff-inputs.md). All three table
variants are tested.

For a right angle, one O–H distance of 0.969 Å and one of 1 Å, the
first stretch is at the exact equilibrium value in
[bond.csv](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/bond.csv).
Its squared displacement and energy are zero. A row is still emitted
by [BondStretch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/BondStretch.java).
On the pin, the report counter advances only when the contribution
is nonzero.

| Input | Pinned first column | Proposed numbering |
| --- | --- | --- |
| Water at the two lengths above | 1, 2, 2, 3 | 1, 2, 3, 4 |
| Water with both lengths 1 Å | 1, 2, 3, 4 | 1, 2, 3, 4 |
| Hydrogen terms skipped, two oxygen restraints retained | 1, 1 | 1, 2 |
| Hydrogen terms skipped, no restraints | Header only | Header only |

Two oxygen restraints with force constant 4 and displacements 0 and 1 Å
contribute 0 and 2 kcal/mol. A hydrogen restraint is inserted between
them. With hydrogen filtering, its entry and energy must be omitted.
With all terms included its contribution is 2 × 0.969² kcal/mol.
The tests check the resulting total within 10⁻¹² kcal/mol, both stretch
row contents, and equality of the original and detailed energy calls.

The local candidate advances the number when the supplied builder grows.
The numerical sum and the original counter behavior without a report are
retained. Built-in terms emit at most one entry per invocation. No
numbering convention is imposed on extra lines emitted by custom terms.

Run `python3 scripts/project.py test-java` from a configured checkout.
Local `javac -proc:none` and `java -ea -jar <junit-console> execute`
runs covered both new tests and the 16 methods in the MMFF input
verification. All 18 passed twice on pin `8b796f0e`, on release
2026.12.2 and on `4a80692d`. Only `zeroRows` failed under the
corrected numbering expectation on each unchanged build. All 18
passed with the isolated candidate and again with both force-009 and
force-010 and their respective expectations. The Java 8 draft example
was also run on each parent, isolated candidate and combined candidate.
