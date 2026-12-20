# Formula counts and isotope masses

[FormulaAuditTest](../validation/java/src/test/java/FormulaAuditTest.java)
uses synthetic molecules and exact composition checks. After inventory
integration run `python3 scripts/project.py test-java` for the pinned suite.

## Conventions and controls

[MolecularFormula](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolecularFormula.java#L128)
prepares neighbor helpers, counts explicit atoms including plain H, then
adds implicit hydrogens. The result is a snapshot. Carbon, H, N and O
are printed first if present. Remaining symbols follow alphabetically.
Disconnected components contribute to one formula. Formal charge affects
hydrogen counts but is omitted from the text. No electron mass adjustment
is applied to charged species. For example, ammonium contributes four H
atoms and one N. Ammonium plus hydroxide has the same total composition
as ammonia plus water.

The tests compare ordinary water, ethanol, ammonium and partially
deuterated water before and after explicit H removal. Retained plain H
counts are checked separately from the implicit graph. OCL combines
explicit protium with ordinary H, preserves D and T in the text and
applies other isotope changes as weight increments. Carbon-13 ethanol
therefore shares the text C2H6O with ordinary ethanol. An unsupported
carbon mass of 99 yields CH4 and two NaN weights. A saved formula
survives subsequent isotope edits and atom deletion.

## Independent mass checks

The [NIST Atomic Weights and Isotopic Compositions table](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii2&ele=&isotype=all)
supplies the neutral isotope masses and standard atomic weight intervals
used in the test. Element counts are specified manually. For example,
ethanol contributes two C, six H and one O. The absolute comparison
uses the sum of 12C, 1H, 14N and 16O masses in Da for unlabelled CHNO
examples. It allows half a unit in the sixth decimal place per H, N and O
to account for the stored precision. The mass of 12C is exactly 12.
The dimensionless relative comparison uses the sum of the NIST intervals
expanded for rounding to three decimal places for C, N, O and five for H.
It does not require a single universal natural isotope mixture.

The 13C substitution is checked within 0.00000005 Da of the NIST
increment. Isolated H and T absolute contributions are checked to half
a unit at six and five decimal places respectively. Relative D and T
use four decimal places. For exact additivity under a different order
of double arithmetic the tolerance is 0.000000000001 in the respective
units. This last check measures computational consistency only.

**Reference-data limit.** An initial oxygen-18 comparison failed at
0.0000005 Da. Subtracting the relative weight of H2 from that of
18O-labelled water isolates 17.999160419, the original
[IsotopeHelper entry](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsotopeHelper.java#L121)
from commit 80d65a30. This exceeds the NIST value 17.99915961286 by
0.00000080614. The test preserves the out-of-band observation and checks
its origin. Neither comparison patch updates this historical table.

## Pending discrepancies

**formula-001 · formulaEquality / equalityControl.** The pinned
[equals method](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolecularFormula.java#L360)
compares count arrays up to the length of the first. H2O and H2S
both give counts 2,1 and are reported equal. CH4 equals CH4O but the
reverse throws ArrayIndexOutOfBoundsException. The empty formula has
the same prefix problem. Object's hashCode is inherited.

The comparison checks both element and count arrays with their lengths
and hashes both. Isomers with identical composition remain equal.
D and T are distinct from H, and the existing treatment of carbon-13
as a mass increment is preserved. This comparison uses stored formula
composition as the identity key.

**formula-002 · deuteriumMass / hydrogenMassControl.** D2 gives
4.0280 Da or 2.0140 Da per D. NIST gives 2.01410177812, consistent
with the OCL cross-check through IsotopeHelper returning 2.014101778.
The discrepancy exceeds even one full unit in the fourth decimal place.
The [absolute table entry](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolecularFormula.java#L109)
dates to the initial version 80d65a30. No precision guarantee is documented.
The proposed 2.014102 Da uses the six decimal places of the H entry and
changes absolute weight by +0.000102 Da per D. D2O goes from 20.022915
to 20.023119 Da. HDO and O-deuterated ethanol exercise one substitution.
Relative weights and formula strings remain unchanged. The upstream
[MMP weight calculation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMPPropertyCalculator.java#L65)
uses relative weight. No internal call to getAbsoluteWeight was found.

## Verification

The nine methods passed twice with Maven on pin 8b796f0e. JUnit Platform
reproduced all nine on that pin and on snapshot 24c640de. A separate
copy requiring the corrected equality, hash and D mass results passed
7/9 on each original build, 8/9 with either individual change and 9/9
with both. Only the relevant regression changed in each individual check.
The comparison compiled MolecularFormula with `javac --release 8` and
loaded it ahead of the respective JAR. No tests were skipped. Amino
acid pseudo-atoms, arbitrary isotope mixtures and high-precision ion
mass calculations are outside these checks.
