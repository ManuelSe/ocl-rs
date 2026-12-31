# A shared direction changes two double bonds

In a chain such as `F/C=C/C=C/Cl`, switching only the middle slash
to a backslash reverses both alkene geometries. In a longer chain,
a third double bond farther away retains its geometry.
The [design](conjugated-design.md) tests this locality on public grant
records and [synthetic trienes](../validation/java/src/test/java/ConjugatedDirectionTest.java).

Two complete selections from 1,808,937 records agreed. The 96 original
reactions span 59 product composition groups. Single marks were changed
in 116 reactant strings and 116 product strings to give 328 cases
including controls. Each selected role has two to nine eligible double
bonds. The sample overlaps the earlier grant studies.

A shared mark must touch one endpoint on each of two different sites
and be the only marked edge there. If two directions specify the same
end, flipping only one risks contradictory input. Those edges are
excluded. The [selector](../scripts/conjugated.py) records the unchanged
relations from the source and the two affected map pairs. The
[reader](../scripts/conjugated_compare.py) checks the single-character
edit and predicts both reversals without parsing the edited geometry.
It then asks RDKit to read each marked structure separately.

## Results

Each row includes the global direction complement. The Java column
also includes five parsing and serialization stages on each build.

| Relation checked | RDKit | Java per build |
|---|---:|---:|
| Original strings | 1,152 | 5,760 |
| Two affected double bonds | 928 | 4,640 |
| Other sites on the edited side | 888 | 4,440 |
| Unedited reaction role | 1,816 | 9,080 |
| Total | 4,784 | 23,920 |

All comparisons matched. The [report](../reports/conjugated.json)
records identical bytes on 8b796f0e, 46b34fc3 and the combined tree
d3574be8 with assertions enabled and disabled. These are local
geometry comparisons. No reaction mechanism or experimental outcome
is inferred from an edited string.

The JUnit panel uses all 16 sign patterns with each inner direction
individually inverted in the reversed product traversal. It checks
32 reactions across direct parsing, generated SMILES and two mapped
reaction decodes. A temporary parser change cleared the second reference
bond immediately after each double bond and rebuilt ring helpers.
It lost the direction before the next site. The test expected parity
1 and observed 3. Separate reader controls detect a one-site reversal,
edits on the wrong role and a missing result.

## Repeat

Use the source and environment from [grant stereo](grant-stereo.md).
Use [the same Java reader and three JARs](branched-grants.md) with
each new selection. Keep captures outside the repository index.

```sh
python scripts/test_conjugated.py
python scripts/conjugated.py "$grants" "$selection"
javac -proc:none -cp "$pin" -d "$out" validation/differential/BranchedTransit.java
for build in pin master combined
do
  for mode in ea da
  do
    java -"$mode" -XX:ActiveProcessorCount=2 -Xmx512m -cp "$out:${!build}" BranchedTransit < "$selection/inputs.tsv" > "$out/$build-$mode.tsv"
  done
done
python scripts/conjugated_compare.py "$selection" "$out" validation/differential/BranchedTransit.java > "$out/result.json"
cmp "$out/result.json" reports/conjugated.json
```
