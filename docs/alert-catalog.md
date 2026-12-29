# Functional group labels and pattern reports

[AlertCatalogTest](../validation/java/src/test/java/AlertCatalogTest.java)
checks six public entries across the two
[pattern detectors](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ugly).
The catalog names come from the source definitions. The expected
positions are derived from a six-cycle and the attachment sites.
These checks address substructure search and reporting only. No
biological prediction is validated.

* The extra polyhalo rule requires more than two attached halogens
  on the same aromatic ring. Enumerate all 64 position masks for
  F, Cl, Br and I on both alternating bond assignments and the
  saturated control. Among 768 rings, 336 must trigger that label.
  Two disconnected aromatic rings with two halogens each must not
  trigger it. Three on each ring give the label twice.
* For two hydroxyl groups, the catechol label requires adjacent
  sites on the aromatic cycle, including the edge from 5 to 0.
  Six of the 15 unordered pairs qualify in each alternating assignment.
  None of the saturated cases qualify. The panel checks membership
  in the catalog output, allowing independent matches.
* Contrast per-ring reporting with one label for a repeated
  catalog pattern. Check a two-label report in catalog order,
  semicolon and space separation, and an empty result after reuse.
  The charge control toggles the central carbon of a three-carbon
  path through +1, 0, −1 and 0 with three helper levels.
* Build the supplied FragFp on a separate molecule copy and compare
  list output with the string form using a freshly computed index.
  Inspect the supplied words after the ring search. No deliberately
  stale fingerprints are used.

Run `python3 scripts/project.py test-java` after setup. The five
methods passed separately on 8b796f0e, 2026.12.2, 4a80692d and
the combined review source 84514cff. Two source mutations were
rejected at their designated assertions. One accepts two halogens
and the other returns a coded fragment in place of its name.
Run `python3 scripts/project.py mutation-java` to replay them.
The remaining catalog entries, initialization failures and general
pattern specificity are outside this panel.
