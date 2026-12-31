# Substituted double bonds in mapped reactions

[Selection protocol](branched-design.md) · [Independent RDKit check](branched-geometry.md) · [Java results](../reports/branched-grants.json)

## Expectations

Take each explicit slash as +1 in traversal order and each backslash
as −1. Reverse the sign when walking the bond in reverse. Express
both marks going outward from the double bond. At either end choose
the larger external atom map, using zero for hydrogen. If only the
other substituent is marked, negate its sign. Where both substituents
are marked require agreement after that change of reference.
Two equal signs then mean that the two selected groups lie on the
same side. These references are independent of atom index and need
not have higher CIP priority.

[The selection](../scripts/branched_grants.py) matched on two full
passes over 1,808,937 grant records. The 755 development reactions
cover 524 product composition groups and 889 sites on each side.
The first exclusions and input hashes are in the report. Exact
strings with direction marks were deduplicated before selection.
The [earlier CH=CH panel](grant-alkenes.md) cannot overlap these
sites. Reactions may overlap.

| External non-H groups | Opposite to opposite | Opposite to same | Same to opposite | Same to same |
|---|---:|---:|---:|---:|
| Three | 294 | 15 | 30 | 499 |
| Four | 22 | 1 | 0 | 28 |

These are written relationships. No mechanism or validity of the
underlying reaction is assumed. Ambiguous substituents, ring double
bonds and incomplete marks remain outside this selection.

## Java results

[BranchedTransit](../validation/differential/BranchedTransit.java)
uses independent parses for the source, mapped SMILES replay and
three native decodes. The latter use all fields, mapping only and
mapping with coordinate invention requested at decode. Both source
directions and their simultaneous complement are tested. At each
stage collect the bond parity and the two outer maps in atom index
order, with implicit H last. When exactly one reference changes,
the expected index parity must change as well.

Every build matched 17,780 times across two sides, two mark choices
and five stages. Assertion modes agreed byte for byte. Pin and
46b34fc3 agreed on the raw output. On the combined tree d3574be8
ten entries from three rows changed during SMILES replay. The two
neighbors at one end exchanged index order and the raw parity changed
from 2 to 1. All ten retained the same mapped geometry. Original
and decoded results and unrelated recorded bonds were unchanged.

The [JUnit control](../validation/java/src/test/java/BranchedAlkeneTest.java)
uses F and Cl at one end and Br and I at the other. The independent
CIP references are always Cl and I. The 256 variants change traversal,
both selected substituents, mark direction, optional branch marks,
mapping and starting geometry. Each product reverses the starting
geometry. Both sides are checked before and after SMILES and two
native round trips. Inverting the writer's comparison of the branch
atom with its parent was caught at the CIP assertion.

## Replay

Use the [grant archive](grant-stereo.md) and keep raw data local.
Use an empty work directory, Java 21, the comparison environment and
a Bash associative array builds for the three JARs.

```bash
python scripts/test_branched_grants.py
python scripts/branched_grants.py "$source" "$work/selection"
python scripts/test_branched_geometry.py
python scripts/branched_geometry.py "$work/selection" "$work/selection/manifest.json" | cmp - reports/branched-geometry.json
probe=validation/differential/BranchedTransit.java
javac -proc:none -cp "${builds[pin]}" -d "$work" "$probe"
for build in pin master combined
do
  for flag in ea da
  do
    java -"$flag" -Xmx512m -XX:ActiveProcessorCount=2 -cp "$work:${builds[$build]}" BranchedTransit <"$work/selection/inputs.tsv" >"$work/$build-$flag.tsv"
  done
done
python scripts/branched_compare.py "$work/selection" "$work" "$probe" | cmp - reports/branched-grants.json
```
