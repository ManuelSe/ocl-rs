# Editing atoms and cached identity

Run `python3 scripts/project.py test-java` on the pin. [AtomEditTest](../validation/java/src/test/java/AtomEditTest.java),
[StripIsotopeTest](../validation/java/src/test/java/StripIsotopeTest.java) and
[AtomPropertyTest](../validation/java/src/test/java/AtomPropertyTest.java)
exercise the public Molecule edits, their inherited behaviour on StereoMolecule
and the resulting identities and searches. All atom indices are zero based.

| Finding | Reproduction | Independent check |
|---|---|---|
| atomedit-001 | Bulk label removal leaves a plain H in the heavy atom and bond ranges | Remove the label individually, compare unlabelled C–H and repeat at neighbour, ring and CIP levels |
| atomedit-002 | Setting C as the custom label on carbon-13 clears mass and abnormal valence even on a false return | The documented equivalent null label leaves element properties alone. Check both cases of the symbol and an existing label |
| atomedit-003 | Insertion of D and T through the editor loses isotope mass | Compare a second click at the same point and direct insertion. Expected masses are 2 and 3 |
| atomedit-004 | An exclusion list survives as an exclusion after replacement with an inclusion | Compare actual searches against set membership and re-encode a fresh copy |
| atomedit-005 | Removing a heavy isotope leaves the old IDCode available | Compare single-atom mass edits, uncached identity and explicit D/T controls, including a stereocentre distinguished by carbon-13 |

## Replacement sweep

Use each C, N, O and F placeholder with 15 nonempty excluded sets or 11
included sets of size two or more. Replace with each of 15 nonempty sets or
null under both flags. Null removes the list and leaves the existing wildcard
policy unchanged. A single allowed element denotes that element. The
two-argument setter sorts and preserves the current policy.

Across 3,328 edits, 13,312 single-element searches yielded 3,624 wrong
answers and 624 edits left stale identities on each unchanged build. Both
counts were zero on the isolated correction. The test also checks individual
examples to guard against compensating errors. Invalid elements, repeated
entries and chemical validity of arbitrary bonded query edits are outside
the sweep.

## Other controls

Check independent selection, marker, colour and foreground/background
flags, automatic versus manual maps, object identity of user data, selected
deletion, picking at atom and bond centres versus a distant miss, and charge
and radical effects. Carbon valence two selects a singlet. The unchanged
edit includes this radical flag. The bond conversion cases cover orders
zero through five, cross and wedge bonds and the delocalized type.
