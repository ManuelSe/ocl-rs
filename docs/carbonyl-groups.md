# Carbonyl environments and the second centre

[Preselection](carbonyl-design.md) · [Comparison](../reports/carbonyl-groups.json)
· [Group dictionary](functional-hierarchy.md)

## Synthetic controls

CarbonylFamilyTest checks 596 inputs against 100 level-eight dictionary
leaves. Counts come from 294 ordered heteroatom pairs with three
different double-bond partners, 84 singly substituted variants,
108 two-centre structures, 26 aldehydes and 84 ketone representations.
There are 244 labelled inputs. Each two-centre example contributes
two groups, including 18 examples with two occurrences of one ID.
Additional groups outside the selected ranges are permitted. For
the separate descriptor consistency check use every group in the
returned map, including IDs below 512. An initial filter on that
range omitted halogen groups.

Check input identity, the sorted descriptor and encoding round trip.
Substitution of the O,O code for the O,S code at C=O failed the
pair check at the group map. The remaining four controls passed.
These synthetic examples use the conventions of ClassificationData.
They make no claims about stability or experimental occurrence.

## Two independent readings of public records

Apply the [eligibility rules](carbonyl-design.md) in order. Of 359,715
development records, the exclusions were size (13,391), radical (367),
elements (29,679), charge (41,524) and valence (22,164). Retain
252,590 records with explicit hydrogen atoms. The 132,983 positives
contain 217,145 occurrences of 23 leaves. The other 119,607 records
have no groups in the selected range.

The [V2000 graph walk](../scripts/carbonyl_panel.py) and the
[RDKit queries](../scripts/carbonyl_reference.py) initially disagreed
on 739 records. The report keeps both initial versions.

* A walk from the bridging N in C(=O)-N=C can visit the imine carbon,
  then find a double bond back to that same N. The initial walk allowed
  this. Requiring a single bond into the next centre changes 738 records.
  The count moves from 0290 to 0294 at 769 sites and from 0298 to 029C
  at one site. All IDs here are hexadecimal.
* In CID 435345 the nitrogen and both carbonyl carbons form a
  three-membered ring. The initial linear SMARTS required two distinct
  atoms for the carbon substituent and the second centre. Both roles
  are played by the same atom. A recursive neighbour constraint
  restores both occurrences of 0290. The synthetic example
  `O=C1N(C)C1=O` checks this explicitly. Default aromaticity perception
  in RDKit changes the written single bonds in this example. Preserve
  the original orders throughout.

Both revised checks agree exactly. Every reference was regenerated
twice from separately prepared development files. No new record
selection or tolerance was introduced.

## functional-003

For `CC(=O)N=CC` the dictionary specifies 0294, without a second
centre linked by a single bond. On the pin 0290 is returned. The
same helper is used for C=N groups. AnhydrideTest covers 16 double
bond examples and ten controls at six helper levels in both atom
orders. The two centres in `CC(=O)NC(=O)C` both count as 0290.
The proposal requires bond order one to the second centre.

For the 26 carbonyl leaves the pin, review parent, master and
previous combined changes gave identical observations. The 738
affected records match the initial graph walk. The isolated fix
and combined tree 0db836267 gave the same revised counts in both
orders, matching the independent checks. All other records in the
panel stayed unchanged. Both assertion modes agreed. In a separate
156-test comparison all paired outcomes stayed unchanged, including
pre-existing failures against pinned expectations on newer versions.
This is one classifier issue. A stored descriptor or similarity
score may change. The sample does not measure real search impact.

## Reproduction

Use the [development interval](pubchem.md) and the comparison Python
environment. Set INPUT1 and INPUT2 to the two development JSONL
files. Compile validation/differential/CarbonylPanel.java with Gson
2.11.0 and the pinned OCL jar. Set CLASSES to the destination. The
six jar paths in the array are the pin, review parent 4a80692d,
master 46b34fc38, earlier combined tree 64cace66b, isolated correction
29db53385 and revised combined tree. Build identities apply to these
observations only. Keep captures local.

```bash
set -eu
python scripts/test_carbonyl_panel.py
for i in 1 2
do
  var=INPUT$i
  target="$ROOT/complete$i"
  python scripts/carbonyl_panel.py "${!var}" "$target"
  python scripts/carbonyl_reference.py "$target/data.jsonl" "$target"
done
names=(pin current26 master combined fixed union85)
jars=("$PIN" "$PARENT" "$MASTER" "$PREVIOUS" "$FIXED" "$COMBINED")
for i in "${!names[@]}"
do
  for flag in ea da
  do
    java -"$flag" -XX:ActiveProcessorCount=1 -Xmx384m \
      -cp "$CLASSES:${jars[i]}:$GSON" CarbonylPanel \
      <"$ROOT/complete1/data.jsonl" >"$ROOT/${names[i]}-$flag.tsv"
  done
done
python scripts/carbonyl_compare.py "$ROOT" validation/differential/CarbonylPanel.java \
  "${jars[@]}" | cmp - reports/carbonyl-groups.json
```
