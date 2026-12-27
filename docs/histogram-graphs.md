# Flexophore graphs, visualization and query state

[HistogramGraphTest](../validation/java/src/test/java/HistogramGraphTest.java)
exercises [MolDistHist](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHist.java)
and [MolDistHistViz](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistViz.java).
Run `python3 scripts/project.py test-java` after central registration.
The 24 pinned tests and separate corrected expectations distinguish
graph observations from proposed changes. Review remains pending.

## Controls and scope

* Generate three distinct sp3 point labels from (3 × 128) plus atomic
  number. Associate the three unordered pairs with unique occupied
  bins. Check all six input permutations and seven nonempty selections.
  Read written and hand-built text, including repeated interactions,
  all-zero histograms, the last bin and malformed short input. Atom
  index rows have different lengths so aliasing and truncation are visible.
* Contrast explicit hard pharmacophore labels with soft element checks.
  In an ethanol geometry the first two atoms are 1.5 Å apart with
  midpoint (0.45, 0.6, 0). The hydroxyl oxygen is a donor and an
  acceptor. Move one carbon and check the new midpoint, separation,
  atom membership, copied molecule and independent name.
* Blur a normalized 100-count peak at each of 80 positions. Each
  available adjacent bin receives 20 counts, including one neighbour
  at a boundary. Test zero through two counts below the trigger.
  Counts of three or four can lose mass under integer truncation.
  There is no established alternative rounding contract here. No
  change to that behavior, similarity scores or canonical sorting
  is proposed. An empty text representation `[()]` is ambiguous
  between zero points and one empty point and is only characterized.
* Full copies and masked projections are separate API paths. Test
  the latter for selected graph contents. No extra transfer of
  weights or mandatory flags is assumed for a masked projection.

## Proposed corrections

| ID | Observation | Expectation and compatibility |
| --- | --- | --- |
| moldisthist-001 | Self-copy empties compact nodes and destroys the visualization list. | Preserve the graph when source and target are identical. |
| moldisthist-002 | A fresh compact copy drops original atom indices. An existing target keeps unrelated indices. | Deep-copy optional rows in order. The descriptor encoder and atom colouring use these indices. |
| moldisthist-003 | Hard acceptors, donors, charges, rings and exit vectors all pass the aliphatic check. | Use the dedicated LIPO label for a hard point. Preserve soft element checks. |
| moldisthist-004 | Histograms and weights move on swap. Mandatory markers and stored conformer matrices stay at old positions. | Track membership and both matrix axes by point. Cluster summarization addresses conformer matrices by current point index. Preserve non-point-sized tables. |
| moldisthist-005 | Display-derived hashes distinguish equal graphs by interaction counts or display metadata. Null comparisons throw. | Compare supported objects as before. Hash ordered IDs and bin values. Numerical hash codes can change. Serialized descriptors are independent of this hash. |
| moldisthist-006 | A deprecated merge reports an array bounds error for a mismatch after the first single-interaction point. | Use the existing node mismatch diagnostic. The documented method has no named replacement or current in-tree caller. |
| moldisthist-007 | Compact conversion clears customized weights on the source visualization. | Keep query weights on conversion while validating and sorting the graph. Public realization and reset still restore unit weights. Compact weights stay at one. |
| moldisthist-008 | A reused visualization retains an unrelated molecule, mode or distance tables. A fresh copy omits tables. | Transfer current mode and independent matrices, clearing absent optional data. This adds storage proportional to copied tables. |
| moldisthist-009 | With Na⁺ before C–O–N, selecting C and O yields O–N. Moving the ion between the first two atoms yields disconnected C and N. | Use original indices until final pruning. The chosen atoms are adjacent so this is independent of endpoint path traversal. |

## Checks

The pin `8b796f0`, release 2026.12.2 `fca222e` and snapshot
2026.12.3 `4a80692` passed the observation suite. Corrected tests
exposed nine differences on each original. Each Java 8 compatible
isolated patch resolved only its named difference. Both patch orders
produced identical source and all corrected tests passed together.
The nine PR examples were each run on all three builds before, after
the isolated change and with all changes. The deprecated merge
example emits a compile-time deprecation note.

All 24 controls and challenges also passed in the corresponding
original and corrected modes with the eight earlier PPNode patches
and structurecalc-002 applied. A supplementary stress run exercised
all 120 five-point permutations, 31 selections per permutation,
and 48 arrangements of the isolated ion case. These passed on each
corrected build alone and with the earlier changes.

Focused pin JaCoCo 0.8.13 covered 41/41 methods, 248/257 lines and
91/100 branches in MolDistHist. MolDistHistViz reached 79/83 methods,
547/643 lines and 270/352 branches. The initial 23-test integration
and the extended 24-test panel both passed
`python3 scripts/project.py verify`. Temporary registration covered
887 tests and 119 previously registered differences on this branch.
The nine candidates were checked separately. Rust stays blocked.
