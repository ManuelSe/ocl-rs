# Independent reading of substituted alkene directions

The [checker](../scripts/branched_geometry.py) uses RDKit 2025.09.3
to parse each side of each reaction without sanitization. Ring
perception excludes cyclic central bonds. The checker verifies both
endpoint maps, the external neighbours and hydrogen counts, and
the distinction between substituents. A tied pair of carbons must
be neutral and tetravalent with unequal hydrogen counts.

RDKit assigns cis or trans from the written bond directions.
GetStereoAtoms identifies the two reference atoms in the bond's
begin/end order. In 186 assignments the bond starts at the larger
endpoint map. After aligning the endpoints, changing one reference
to the larger external map reverses the relation. Changing both
preserves it. Of 1,778 assignments, 719 needed no reference changes,
1,056 needed one and three needed both.

Both selections gave identical reports for 889 sites in 755 records.
The larger external maps lie on the same side in 1,100 assignments
and on opposite sides in 678. All agreed with the source predictions.
Reversing all direction marks preserved all 1,778 relations.
These counts combine the two reaction sides. They describe mapped
geometry without assigning CIP priority or judging the chemistry.

The [tests](../scripts/test_branched_geometry.py) exercise both bond
orders of traversal, all reference choices, direction changes, tied
substituents and missing or duplicate maps. An altered reactant
prediction fails in both presentations while the product still passes.

Run in the comparison environment after both selections.

```bash
python scripts/test_branched_geometry.py
for n in 1 2
do
  python scripts/branched_geometry.py "$ez/select$n" "$ez/select$n/manifest.json" > "$ez/geometry$n.json"
done
cmp "$ez/geometry1.json" "$ez/geometry2.json"
cmp "$ez/geometry1.json" reports/branched-geometry.json
```
