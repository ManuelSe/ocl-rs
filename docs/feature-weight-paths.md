# Functional groups and flexophore weight paths

[FeatureWeightPaths](../validation/differential/FeatureWeightPaths.java)
runs the public counters and descriptor calls on the same structures.
These are development comparisons. The pin and accepted observations
are unchanged.

## Call paths and scope

[DescriptorWeightsHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorWeightsHelper.java)
obtains groups through
[CreatorMolDistHistViz](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/generator/CreatorMolDistHistViz.java)
and the general `SubGraphExtractor.extract` method. The linker test
affects this path. The separate aliphatic extraction method uses
a fraction of the atoms in a candidate group. Neither calls the
changed [functional group counters](extended-group-functions.md),
[graph predicates](extended-graph-functions.md) or
`ExtendedMolecule.isAmideTypeBond`. No other in-tree production
caller of those changed predicates was found outside their classes.

Keep the seven changes to ExtendedMoleculeFunctions together for
review. The C(=O)O definition includes esters, so the recommendation
for the bundle is S2-B. The independent amide predicate remains S2-A
and the extraction and linker changes remain S2-B. The convention for
overlapping groups is outside the weight comparison.

## Expectations

* Use every subset of six possible methyl attachments, both alternating
  bond assignments and a saturated ring. For benzene derivatives, all
  six ring atoms are aromatic and zero count as aliphatic. The group
  has six aromatic atoms out of six to twelve. It fails the strict
  less-than-half criterion even with six methyls. Saturated controls
  qualify with six aliphatic ring atoms. General weighting gives
  mandatory category 2 throughout in both families.
* Attach two unbranched carbon chains of lengths two through four to a
  saturated six-cycle. Fix one anchor and try all six positions of the
  second. Each chain has one terminal pair with category 2. The neutral
  carbon ring links two distinct groups even when both paths leave
  through the same carbon. Its category and the intervening atoms'
  category are normal, 1. Compare by atom map after helper preparation.
* The five-membered ring in `C1OCC(R)O1` contains a carbon between two
  oxygens and a C–C bond. Test 13 tails before and after weighting.
  Count the nitrile and isocyanide as one site each. Include acid
  and ester in the carboxy motif. The aldehyde and ketone oxygens
  are double bonded, while the hydroxymethyl oxygen is single bonded.
  Count one amide-type bond for the amide and thioamide, both C–N bonds
  of the amidine and none for isolated imine or triple bonds.
  Compare IDCodes as an additional graph preservation check.
* The three panels use forward and reversed atom order with ring and
  CIP preparation. The chains and five-membered rings include both an
  implicit and a drawn ordinary hydrogen. The valence panel instead
  uses neighbour preparation and 68 synthetic graphs with boron or
  nitrogen in every possible central index, neutral or +1. Only neutral
  nitrogen with bond order sum five is expected to trigger the guard.
  No chemical stability is assumed.

## Results

All 31 nonempty subsets of these revisions on 4a80692d compiled with
`javac --release 8`. Applying the patches in either order (table order
and reverse) produced identical edited files for every subset.

| Revision | Pin mismatches among the 4,900 comparisons per build |
| --- | --- |
| extfunc-group-003 · 5ccd228d | 156 skeleton and 20 valence |
| extfunc-group-005 · e40aa27d | 16 cyano and 32 carboxy |
| extfunc-group-007 · 705cedb1 | 32 alcohol, 16 isopropyl and 512 aromatic ring atom counts |
| moledit-003 · fb77a421 | 48 amide |
| subgraph-group-004 · 6cd1f8de | 504 aromatic selections and 72 shared-anchor weights |

The pin 8b796f0e twice, 2026.12.2 and the parent gave the same 1,408
failed comparisons. These are repeated comparisons across input
variants. Every subset removed exactly the failures listed for its
members. Both the five changes together and the combined review tree
84514cff passed all 4,900 checks, including the 360 separate-anchor
controls. The 25 focused JUnit methods from six test classes were also
invoked with both the recorded and corrected expectations across
35 builds. All 1,750 outcomes agreed with the expected method sets.

Run with JDK 21, setting CP to the JAR or the compiled overlay before
its parent JAR. For a full correction, omit `observe` so any mismatch
fails the command. The optional property emits each failing predicate
and one-based occurrence on standard error for exact subset comparison.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/FeatureWeightPaths.java
java -ea -Xmx256m -Dfeature.events=true -cp "$out:$CP" FeatureWeightPaths observe
```
