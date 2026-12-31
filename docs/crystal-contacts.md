# Protein contacts in the 3PTB coordinate frames

Use the two [archive files](crystal-pose.md) with the recorded hashes.
Keep the reader-specific frames. Use all ATOM records, excluding
waters and all other HETATM records from the receptor. Keep the nine
BEN positions as the moving ligand. Use the record serial numbers
from each file separately. This tests spatial searches and an isolated
radial term. No protonation, connectivity or affinity model is assumed.

## Comparisons

For each frame, place the ligand at its recorded position and at twelve
offsets, ±0.375 or ±1.625 Å along each of three axes. Apply all 24 proper
signed axis permutations jointly to the two sets of points. Build the
receptor grid in file order at width 1.1 Å and in reverse order at
width 1.75 Å. For each ligand atom compare the exact 5.5 Å neighbours
to the direct integer sum of squared displacements in thousandths of
an Å. Require inclusion by the candidate search and consistency of the
boolean query. Check the list of serial numbers, including multiplicity.

For the six ring sites only, sum the nonpolar PLP model over all
receptor carbons. This synthetic selection includes carbonyl carbons.
For distance r in Å below 3.4 the energy is 20(1−r/3.4). Above 3.4
multiply −0.4 by the smaller of (r−3.4)/0.2, 1 and 5.5−r, clipped
below at zero. The Python calculation includes an extra 0.001 Å shell
for finite differences. Exclude kinks by checking that all evaluated
pairs lie more than 1e−5 Å from any breakpoint. Check the ligand
gradient by central differences at that step and rotate the result
into the observed frame. Require absolute errors at most 1e−11 for
energy and 1e−7 for each derivative. Seed each gradient entry with
0.125 and check all other atoms for unintended changes.

## Results

The [Java probe](../validation/differential/CrystalContacts.java) and
[comparator](../scripts/crystal_contacts.py) produced the same
[report](../reports/crystal-contacts.json) twice. On the pin, upstream
46b34fc3 and combined tree 45124585, both assertion modes produced
byte-identical captures. Each contained 11,232 queries and 321,024
contact memberships. Before rotation and order repeats, the four
energy segments contained 80, 46, 674 and 1,336 carbon pairs. Maximum
absolute errors were below 2.6e−14 and 3.4e−10 respectively. Eight
corrupted observations tested frame labels, missing and duplicated
neighbours, energy sign, vector length, gradient sign, accumulation
and component order. All were rejected.

Run from the project root with a fresh output directory and the same
jar arguments as the pose study, replacing the combined jar with the
one built from tree 45124585.

```sh
python3 scripts/crystal_contacts.py "$ARCHIVE" "$OUTPUT" "$GSON" "$PIN" "$MASTER" "$COMBINED"
```
