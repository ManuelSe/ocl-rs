# Functional groups and atom lists

[AtomFunctionTest](../validation/java/src/test/java/AtomFunctionTest.java)
exercises all public predicates and the neighbour count in
[AtomFunctionAnalyzer](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/AtomFunctionAnalyzer.java).
Run `python3 scripts/project.py test-java` after inventory integration.
Inputs are synthetic. Atom indices are zero based. Prepare ring helpers
or higher and use indices from the prepared molecule. There is no new
contract for invalid indices or unprepared graphs.

## Expectations and controls

- A carbon substituent is necessary for an alkyl amine. Replacing one or
  two N–H hydrogens by D or T preserves the substituent connectivity.
  Carbonyl and sulfonyl examples exercise the amide rule with matched
  thioamide, hydrazine and amine controls. Check whole-molecule counts
  through ExtendedMoleculeFunctions and the MMP calculator as well.
- A neutral OH on a carboxylic, phosphoric or sulfonic acid centre can
  be deprotonated. An ester oxygen already has two heavy neighbours.
  Explicit D/T on an acid oxygen is kept outside the removable-H case.
  MoleculeStandardizer and DockingUtils change formal charge without
  deleting a labelled hydrogen. Extending this rule to explicit D/T
  would need separate checks on those callers.
- The two oxygens of a nitrite ester account for both neighbours of
  nitrogen. In nitromethane there is a direct N–C bond. Check individual
  members as well as group counts. Preserve the broader Java behaviour
  for nitrates and charged nitrogen. The parser normalizes `O=N=O`
  to a charged nitrogen with one single and one double N–O bond.
- Local charge balance uses neighbouring charges. A zwitterion can
  have zero net charge and two locally unbalanced atoms. An adjacent
  countercharge on nitro nitrogen changes the proximity test. Check
  protonated amines at two, three and four bonds and in a separate
  component. The default charge policy must agree with explicit true.
- The aromatic, imine, amide and vinylogous series characterize Java's
  structural heuristics. No experimental pKa or solvent model is implied.
  Likewise `isAmphiphilic` requires both an eligible acid and an eligible
  base somewhere in the graph, even in separate components.
- Negative neighbour count refers to electronegative elements. The
  [atom list](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/Molecule.java)
  contract describes the allowed elements. Five lists on three different
  starting atoms against seven targets give 105 independent membership
  checks with SSSearcher. Every allowed element must have the property
  before the list can be classified. Wildcards and exclusions remain
  conservative.
- A separate metamorphic test records atom maps, mass, charge, element
  and all classifications on eleven inputs. Shuffle atoms and bonds with
  seed 51421, regenerate ring, parity or CIP helpers and compare by map.
  Check canonical identity and whole-graph classification after each shuffle.
  These comparisons test invariance independently of the expected chemistry.

## Upstream discrepancies pending review

The tracked `PIN` branch retains the observed results. Setting it to false
in an isolated test copy selects the proposed expectations.

| ID | Test | Observed | Proposed |
| --- | --- | --- | --- |
| atomfunc-001 | phosphateCharge | The specific predicate accepts phosphate O⁻ by default. | Accept it only when charge is ignored. |
| atomfunc-002 | amineHydrogens | Ammonia passes as alkyl amine and N-labelled amines and amides are missed. | Check non-hydrogen substituents and require carbon for an amine. |
| atomfunc-003 | basicHydrogens | D or T can suppress basic nitrogen detection. | Count non-hydrogen neighbours and preserve charge handling. |
| atomfunc-004 | nitrites | Methyl nitrite is counted as one nitro group. | Exclude neutral nitrogen with fewer than three neighbours. |
| atomfunc-005 | inclusionLists | A homogeneous list can fail an element property because of the original atom. | Use all entries in the nonempty inclusion list alone. |

The five list predicates cover electronegative, electropositive, metal,
transition metal and organic atoms. In 420 additional bonded-list comparisons,
the match results stayed the same. With H attached to a Na/Mg or Fe/Co list
on a C or N placeholder, the proposed metal check keeps H explicit, consistent
with a metal hydride. This can change query IDCodes. The separate aluminium
exception in ExtendedMolecule remains unchanged.

## Checks

The 14 tests were run with assertions enabled against pin `8b796f0e`,
release 2026.12.2 and snapshot `4a80692d`, unchanged, with each isolated
patch and with all five applied. For each build the corrected suite had
five, four and zero differences respectively. The original suite had zero,
one and five. Reversing patch order produced identical sources. Each Java
example was also checked on unchanged, isolated and combined classes.

Focused JaCoCo on the pin covered 342 of 354 lines and 370 of 408 branches.
The aromatic exocyclic-bond branch follows a selection of a non-aromatic
bond. Full branch coverage is unclaimed. The branch-local integrated
`python3 scripts/project.py verify` passed with 568 tests and 119 existing
expected differences before central registration of these five findings.
Rust remains blocked.
