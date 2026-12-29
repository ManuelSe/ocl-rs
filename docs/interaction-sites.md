# Mapped oxygen types in mixed functional groups

[InteractionSites](../validation/differential/InteractionSites.java)
follows the [hydrogen and helper proposals](interaction-statistics.md)
and the [carbonyl proposal](interaction-profiles.md) through typing,
atom assignment and the optional IdoScore engine.

## Site contracts

A simple carboxylic acid or carboxylate has two oxygen sites with one
non-hydrogen neighbour apiece. In an ester one oxygen connects two
non-hydrogen sites. Labelling the acidic hydrogen or adding a proton
explicitly to the carbonyl oxygen does not create a new heavy neighbour.
On sulfur and phosphorus the ordinary O–H bond should not contribute
an O–R substitution. The expected digits follow the functional groups
in the OCL model. In particular 3 means COO, 2 COOR, 5 SO3, 6 PO3, 8
SO2, 9 amide and 0 unassigned. Acyl phosphate and acyl sulfonate
are checked against these local typing rules. They are mixed anhydrides.

Map every input atom, including labelled hydrogen, before adding
ordinary hydrogen. Compare mapped elements, masses, charges and bond
orders through helper preparation. Identify each oxygen by its map
after reordering. Each of 28 graphs is checked before and after
hydrogen addition, under six index orders and both ring and CIP
preparation. Scalar, bulk and receptor arrays must agree. Independently
repeat each scalar call on a copy with invalidated helpers using its
original index. This latter comparison isolates helper preparation from
the chemistry of the assigned type.

## Results

Each build gives 1,920 oxygen assignments over 672 structures. The
columns count differences from the expected group, differences between
the original-index call and prepared type, rejected RMSD assignments
and contacts differing from the group-specific target. Rows use parent
4a80692d unless specified. The two grouped changes apply without fuzz
in either order and produce identical source in the typing class.

| Change | Group | Original index | RMSD | Contacts out of 160 |
| --- | ---: | ---: | ---: | ---: |
| Pin 8b796f0e, release fca222ea or parent | 432 | 354 | 96 | 36 |
| interaction-004 1e8171a48 | 180 | 354 | 36 | 15 |
| interaction-005 b0b7af87f | 432 | 0 | 96 | 36 |
| interaction-008 552cdf254 | 252 | 354 | 84 | 21 |
| interaction-004 and 008 | 0 | 354 | 0 | 0 |
| interaction-005 and 008 | 252 | 0 | 84 | 21 |
| interaction-group-004 190f7c5c4 | 180 | 0 | 36 | 15 |
| Group and 008, either order | 0 | 0 | 0 | 0 |
| Combined proposals ba82b2077 | 0 | 0 | 0 | 0 |

With explicit H the five oxygen classes in `COC(=[OH+])CP(=O)(O)O`
are 02000 on the parent, 02666 with the group, 22000 with 008 and
22666 together. The last matches the implicit representation. The
sulfur analogue exhibits the same interaction. These synthetic
protonated states test representation stability without estimating
equilibrium protonation.

## Consumers and controls

* SymmetryCorrectedRMSDCalculator pairs atoms only within a common
  interaction type. The input and its hydrogenated copy have identical
  counted sites, including any isotopic hydrogen. The minimum RMSD is
  therefore zero. Translating every site by (0.3, −0.4, 1.2) Å gives
  1.3 Å. Any alternative permutation adds a nonnegative sum of squared
  displacements because the cross term sums to zero. The tolerance
  10⁻¹⁰ Å covers roundoff on this small grid. Every completed assignment
  passed both tests. With assertions enabled differing type sets or
  populations fail in getAssignments. For the mixed phosphorus example
  above, the default JVM instead throws ArrayIndexOutOfBoundsException
  in HungarianAlgorithm on the parent and on either isolated proposal.
  The combined build returns zero on a parsed molecule and its copy.
* For each original order and H state, place just the chosen receptor
  site 3.9 Å from the carbon in explicit methane. Pass the receptor
  types from DockingEngine to IdoScore and call LigandPose.getScore.
  Require zero grid penalty. Compare with the spline selected using
  the expected group and the site's actual low bits. This checks
  selection of the existing potential. It does not independently
  calibrate that potential. On the protonated phosphonate example the
  ester oxygen changes from −0.505987 to −0.135044 and a singly bonded
  terminal phosphonate oxygen from −0.505987 to −0.644158. The earlier
  radial gradient checks and default ChemPLP scoring are separate.
  The combined build reproduces the paired corrections to all twelve
  printed decimal places in this panel.

## Limits and recommendation

Pool interaction-008 with interaction-group-004 at S2-B. Combining them
avoids leaving a mixed molecule with inconsistent atom assignment.
Keep the spline proposals separate. The local schemes differ in isotope
handling. The carbon branch counts by element, while the phosphorus
and sulfur path still considers labelled hydrogen a relevant neighbour.
For example, the sulfonic O–D fixture retains 880 and the phosphonic
O–D fixture gives 606 with and without additional plain H in the pool.
Neither is an assertion of general isotope invariance.

Separate permutation controls record 223 and 233 for methyl hydrogen
carbonate `COC(=O)O` on all builds. Its carbonyl carbon has three oxygen
neighbours. The first eligible partner can be either hydroxyl or
methoxy, depending on the order of stored bonds. This ambiguity
predates the changes. Choosing a policy for this case requires review.

## Reproduction

Use JDK 21. For isolated builds prepend the compiled typing class
directory to the parent jar in OCL_JAR. The output gives the input
identifier, hydrogen mode, permutation, helper level, expected and
observed groups, index mismatches, unavailable scalar calls and RMSD
status. Contact rows give site map, actual and expected groups and
the two scores. All unavailable counts were zero.

```sh
tmp=$(mktemp -d)
javac -proc:none -cp "$OCL_JAR" -d "$tmp" validation/differential/InteractionSites.java
java -ea -cp "$tmp:$OCL_JAR" InteractionSites >"$tmp/sites"
awk '$1=="types" {
    for (i=1;i<=length($6);i++) groups+=substr($6,i,1)!=substr($7,i,1)
    indices+=$8; rejected+=$10!="ok"
  }
  $1=="contact" { contacts+=($7-$8)^2>1e-20 }
  END { print groups,indices,rejected,contacts }' "$tmp/sites"
```

All 14 observation tests in InteractionStatisticsTest and
InteractionIsotopesTest passed on the pin, release and parent. Against
all corrected assertions 008 alone passed 12, the group alone passed
9, and both the paired and integrated builds passed 14. No input
molecule, contact table or live review status was changed.
