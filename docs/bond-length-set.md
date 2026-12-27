# Bond length estimates and uncertainties

[BondLengthSet](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/BondLengthSet.java)
supplies reference geometry to BondAngleSet and indexed lengths to
the PDB BondOrderCalculator. Run `python3 scripts/project.py test-java`
from a configured checkout. Three tests exercise the constructor and all
17 public methods, counting overloads separately. The constructor
ensures ring helpers and snapshots values for every bond including
ordinary explicit hydrogen. Prepare ring helpers first for direct
molecular queries. Estimate lengths and standard deviations in Å.

## Classification and physical checks

[BondLengthChemistryTest](../validation/java/src/test/java/BondLengthChemistryTest.java)
assigns element, π count, degree and bond class from the chemical
structures before looking up expected statistics in the raw resource.
The atom code is 32 times the atomic number plus eight times the
classification π count plus the degree. Only B, C, N, O, P and S use
the π count. Order the endpoint codes numerically as two base-4096
digits after the bond class. Precision 2 uses both descriptors,
precision 1 replaces degrees by 7, and precision 0 also replaces
applicable π counts by 3. The exact overload allows only precision 2.
The ordinary path takes the first match from 2 down to 0.

The 26 bonds in 11 structures are checked before and after arbitrary
coordinate changes. These provisional values still require independent
scientific review. The table below shows the direct resource values
used to test classification and fallback.

| Environment | Precision | Row | Length | Standard deviation | Count |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ethane C–C | 2 | 4937 | 1.5229 | 0.021385 | 52 |
| Ethene C=C | 1 | 5971 | 1.3395 | 0.07656 | 66,254 |
| Ethyne C≡C | 2 | 6161 | 1.1759 | 0.026207 | 5 |
| Benzene C–C | 2 | 6184 | 1.3816 | 0.020101 | 801,664 |
| Water O–H | 2 | 4747 | 0.85384 | 0.091431 | 24,666 |
| B–C in CB=N | 0 | 4923 | 1.6163 | 0.065832 | 14,168 |

The carbon series supplies a separate qualitative expectation.
The triple bond should be shorter than the double bond. Benzene
should fall between the double and single bonds. The full panel also
covers hydrogen cyanide, carbon dioxide, singly deuterated water,
acetic acid and pyrrole. Ordinary explicit H is excluded from the
oxygen degree while D is retained. The observed change in the O–H
class follows from this degree convention. It does not quantify an
isotope effect. Pyrrole distinguishes aromatic single and double
classes from benzene's delocalized class. Two additional rings,
cyclopentadienyl anion and tropylium, check the π count of one used
for a charged aromatic carbon whose formal π count is zero.

The B=N bond has no match and uses the [radius sum](radius-keys.md)
0.85 + 0.71. A second panel uses all nine ordered pairs of He, Og
and pseudoatom 143. These synthetic cases probe table boundaries.
For each endpoint use its tabulated covalent radius and uncertainty
0.05, or 1.8 and 0.125 beyond the table. Add uncertainties linearly,
as prescribed by this heuristic. The van der Waals branch has no
eligible positive index with the current table sizes. Replacing
0.125 by 0.05 in a separate build failed only `fallbackAndMutation`
among the three chemistry methods. Changing ethane to ethene also
checks that a previously constructed snapshot stays unchanged.

## Resource and search bounds

[BondLengthTableTest](../validation/java/src/test/java/BondLengthTableTest.java)
parses the [COD table](../upstream/openchemlib/src/main/resources/resources/cod/bondLengthData.txt)
directly. Its SHA-256 is
`1388fe5277e4109491e688b10719484ebc60be188175155b1928f853d86a104f`.
The oracle checks strict ordering, all 6,348 numeric keys in both
endpoint orders, exact and relaxed queries, symbol labels, lengths,
standard deviations and counts. A missing index −1 gives “unknown”,
2.0005, 1 and 0, respectively. This indexed sentinel differs from
the molecular radius fallback. Fifteen rows have count one and
standard deviation −1. Preserve this missing-data marker separately
from the 198 rows reporting zero. Raw resource agreement establishes
lookup fidelity. The underlying crystallographic distributions were
not reconstructed.

For bondlength-001, a fixed search starting at 4096 with successive
increments from 2048 through 1 can reach only indices 1 through 8191.
The first key is 131168, an H–Li metal-ligand connection. Exact lookup
misses it in both orientations. The relaxed lookup selects row 117
with 698 observations, 1.9935 and 0.13164 in place of row 0 with
37 observations, 1.9217 and 0.079447. A one-row custom ethane table
falls back to radii. A 10,100-row synthetic table of ordered keys
exposes both ends of the search window. Empty and two-row controls
check restoration of the default and isolation of prior snapshots.
The candidate uses the standard library binary search over the
complete sorted array and retains −1 on a miss.

## Concurrent initialization

[BondLengthPublicationTest](../validation/java/src/test/java/BondLengthPublicationTest.java)
uses an isolated class loader for each scenario. Two first readers are
queued before the class monitor is released. The pin allows both to
initialize. During the second load the published arrays are replaced
while the completion flag still reads true. The resource stream
pauses on the second block of this second load. An additional
reader then misses ethane before its row has been filled. Serial
reads and reads after both loads return 4937. Waits are bounded.

The bondlength-002 candidate rechecks initialization while holding
the monitor and publishes the arrays through a volatile flag.
The concurrent test then observes one load and three successful
queries. The standalone draft example also exercised two ordinary
readers without a stream wrapper. Ten fresh JVMs per original build
all recorded a miss. None of the 30 patched runs did. This probe
depends on scheduling. Concurrent custom file switching and malformed
files are outside this check.

## Verification

All eight methods passed twice on 8b796f0e and on replays against
2026.12.2 and 4a80692d. The three builds share identical source for
this class. Changing the expected results alone failed exactly
`searchBounds` and `concurrentInitialization` on each original.
Each isolated patch passed all eight methods with its own corrected
expectation. Both patches applied together passed with both
expectations changed. Neither draft alters the reference data.

The first integrated verification rejected two unmapped methods. Reflection
in a private class loader was invisible to the static call mapper. Both
tests now compare the final isolated result with a direct public lookup as
well as the fixed table index. This comparison is made after publication
and does not replace the observation while the second reader is paused.
