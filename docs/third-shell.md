# Third-sphere priorities for PubChem carbon centres

Use the same development partition and outward wedge criteria as
the [two-sphere study](pubchem-stereo.md). The first two spheres
leave 46,772 sites tied. [Extend](../scripts/pubchem_third.py) only
the tied arms. Require four-coordinate carbon at each such attachment,
single bonds through the third sphere and no revisits of the centre,
its neighbours or any atom already encountered along these arms.
Allow H, C, N, O and halogens in sphere two on those paths, with explicit
degrees 1, 4, 3, 2 and 1 respectively. At equal atomic number, compare
the descending sequence of attached atomic numbers. For tied parents
compare their lists in descending order. Retain the parent boundaries.

Of the 46,772 sites, 40,912 fall outside this extension and 1,531
remain tied. The 4,329 remaining sites span 3,649 records. Repeating
the selection from the other extraction produced identical requests
and predictions. No held-out records were used.

## Controls

The [Java examples](../validation/java/src/test/java/ThirdSphereTest.java)
compare two arms containing O, C and H. The oxygen of the ether is
attached to carbon. The oxygen of the alcohol is attached to hydrogen.
That difference decides even when the carbon beside the alcohol carries
three iodine atoms. With Cl, F, ether arm and alcohol arm in descending
priority, the @ traversal gives S. Test both markers, swap arms, permute
branches, change halogens and decode the IDCode using the mapped index.
Separate cases tie both oxygen branches or exchange equal carbon parents.
Only the explicitly marked centre is assessed.

A trial that zeroed the parent rank field survived the higher-parent test.
The child's rank still encodes its parent's rank in the upper bits.
Reversing the parent comparison instead changes the label and is caught
by the first explicit S assertion. Only that detected change contributes
to the targeted mutation count.

An [additional reader](../scripts/pubchem_third_audit.py) uses RDKit
connectivity with explicit hydrogens and no descriptor calls. It agrees
on every complete order. Flattening the last sphere into one list
makes 102 orders incomplete and changes 113 others. It leaves 4,114
unchanged. This control compares orders, so a changed sequence need
not imply a changed label.

## Observations

The pin, upstream 46b34fc3 and combined tree 174bdbc5 give identical
Java records with assertions enabled and disabled. All 4,329 angular
predictions match before and after IDCode decoding. The radial model
disagrees on 100. RDKit 2025.09.3 agrees on 4,307 and gives no label
for 22, including 20 within the angular rounding band. Missing labels
remain missing. These development results give no certificate for
deeper ties, isotope rules or general cyclic priorities.

## Replay

Use the [original inputs](pubchem.md), Gemmi 0.7.3, RDKit 2025.09.3
and the jars bound in the [Java manifest](../reports/third-java.json).
Create fresh output directories via the scripts. Keep the large records
local.

```sh
python scripts/test_pubchem_third.py
python scripts/pubchem_third.py "$partition" "$selected"
python scripts/pubchem_third_audit.py "$selected" > "$work/orders.json"
cmp "$work/orders.json" reports/third-orders.json
python scripts/pubchem_stereo.py "$selected" "$results" "$gson" "$pin" "$master" "$combined"
cmp "$results/java.json" reports/third-java.json
cmp "$results/results.json" reports/third-sites.json
python scripts/pubchem_angles.py "$selected" "$repeat"
cmp "$results/sites.jsonl" "$repeat/sites.jsonl"
```
