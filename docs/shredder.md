# Connected atom sets and cuts between cores

[ShredderTest](../validation/java/src/test/java/ShredderTest.java)
covers both classes in `com.actelion.research.chem.shredder` on synthetic
inputs. After registration run `python3 scripts/project.py test-java`.
The classes are in the search domain. No empirical resource, private
structure or additional dependency is needed.

## Two different fragment definitions

`FragmentGenerator` enumerates connected vertex sets in an inclusive
size range. A one-vertex graph is connected. Different atom indices
give different sets even if the resulting molecules are chemically
equivalent. In contrast, `MoleculeShredder` cuts selected bonds, labels
the remaining connected cores and returns proper connected combinations
of those cores. For an uncut connected molecule its result is empty.

The generator prepares CIP helpers in the supplied molecule and keeps
that instance. Indices refer to the prepared molecule. A plain hydrogen
can move to the end of the atom table. Deuterium and tritium are retained
by `getAtoms()`. Ethanol built from opposite ends has the same IDCode but
the first stored atom can be O or C. The constructor stores adjacency at
construction time. Use a fresh generator after editing connectivity.
`getFragments()` exposes the live bit sets. The index arrays, boolean
masks and molecule projections are materialized separately.

## Independent checks

- Five labelled vertices admit ten possible undirected edges and thus
  1,024 simple graphs. For each graph, flood each subset of size 2–5
  from its lowest set bit and accept it exactly when every member is
  reached. Compare all atom sets and reject duplicates. This is a
  topology check and makes no stability claim for densely bonded inputs.
  A chain of 70 carbons has 69 adjacent pairs, including the pair
  straddling indices 63 and 64.
- A disconnected propane and water input has four singletons, two
  pairs and a triple. Repeated enumeration of either numbering of a
  five-carbon chain at sizes 2–3 must give four pairs and three triples.
- Projection checks cover charge, isotope, map numbers and carbonyl
  order in a methyl-substituted zwitterion. A six-membered benzene
  cycle has six connected sets for each size 2–5 and just one full
  cycle. Partial paths retain delocalized bonds. Only the full cycle
  retains aromatic ring membership.
- In the tetrahedral fixture the three highest priorities, I, Br and
  Cl, run counterclockwise from the top through the left to the bottom.
  F points toward the viewer for the up bond, giving R. The down bond
  gives S. The projected full molecule must keep that assignment and
  a two-atom projection must have no assigned configuration.
- All cuts in a chain of five carbons yield five one-atom cores.
  After excluding these cores there are four pairs, three triples
  and two four-atom paths. The one-sphere restriction keeps only the
  pairs and triples. Neopentane has 19 proper connected sets, all of
  which fit within a single sphere. Atom maps label physical sites so
  that reversing the order in storage cannot change the reference sets.
- The ring controls distinguish exocyclic double bonds, ring edges
  and an internal spacer bond. Both ether orientations check the
  distinction between carbon and non-carbon substituents. For instance,
  the retained ethyl end of ethyl methyl ether must match ethanol and
  chloroethane while excluding propane and dimethyl ether. Exact and
  open neighbour counts are exercised independently by substructure
  search. Reused destinations must agree with fresh projections.
- Boundary controls cover 8 versus 9 cores in combination mode and
  64 versus 65 in core-only mode. The highest bit of a 64-bit core
  mask must identify the last mapped atom.

## Discrepancies under review

| Draft and method | Observed Java behaviour | Proposed change |
| --- | --- | --- |
| shredder-001 · `singletonAtoms` | Ethane gives no fragments at size 1. Only sets grown beyond the seed are emitted. | Include the starting set when 1 is in range. Choose a minimum of 2 to keep only multi-atom fragments. |
| shredder-002 · `recomputation` | Construction already enumerates the sets. Each explicit call appends another copy, including when the invocation pattern in the demonstration is followed. | Clear the existing list before the next enumeration. |
| shredder-003 · `oneSphere` | With terminal bonds cut, butane numbered along the path 0–2–1–3 gives eight sets. The consecutive path gives nine. | Keep one entry per pair and allow both ends to act as centres when forming triples. |
| shredder-004 · `inputIndices` | The class documentation claims canonical indices. The source order, subject to helper preparation, is retained. | Documentation only. No behaviour registry change or reindexing. |

A one-sphere set consists of a centre and any subset of its directly
adjacent cores. The numbering defect occurs when the centre of a triple
is stored after both outer atoms. Each pair was expanded from its
first endpoint only. The proposed second pass runs after the original
triple expansions. Larger stars have a unique centre because the cut
bonds are bridges. Existing results retain their relative order.

## Verification and limits

The 12-test panel separates the observed assumptions (`PIN`) from
the corrected expectations for the first three rows. On the pin
8b796f0e, release 2026.12.2 (fca222ea), snapshot 4a80692d and the
cumulative merged201 build, both sets were checked against the parent,
each isolated behavioural patch and the combination. All 40 runs
matched their predicted pass and failure sets. Reverse application
gave identical sources. The four standalone examples compiled with
`--release 8`. All 48 example runs matched. Javadoc was regenerated
for the documentation change and the class files were byte-identical
when compiled without debug information. With all four changes
applied, the new panel and the earlier ExitGeometryTest passed 26/26 on
each build using the matching expectations for prior geometry changes.

Two additional local sweeps were run on every build.

1. For each of the 1,024 graphs, select all 21 intervals with
   1 ≤ minimum ≤ maximum ≤ 6. Across these 21,504 settings, the
   combined generator retained every multi-atom set in order, added
   the required singletons and produced the same list after each of
   two explicit recomputations.
2. Enumerate Prüfer codes for every labelled tree on 2–7 vertices
   and every 127th code starting at zero on eight vertices. Decode
   least-significant digit first and skip degrees above four.
   With every terminal cut enabled, test each nonempty proper subset
   for a member adjacent to all others. Of 20,035 trees, 19,172 had
   missing results on the parent. The change recovered all 51,210
   omitted sets without any duplicate or extraneous sets. The
   relative order of prior results was checked separately.

JaCoCo 0.8.13 on the pin recorded 186/186 lines and 160/160 branches
in MoleculeShredder. FragmentGenerator reached 71/141 lines and
27/48 branches. Its demonstration `main` accounts for all 70
unentered lines and 20 branches. The remaining branch would require
the next size to exceed the maximum immediately after the early
return for a current size at or above that maximum.

Without a colour request the source colours are preserved. With
`cColorFragmentsInMolecule` the selected source atoms become dark red
and the others are cleared. A fragment can inherit a previous selection
because the atoms are copied before recolouring. Whether to preserve
original user colours or current source colours in the returned copy
is unspecified. No colour change is proposed. Contradictory flags,
caller edits to live bit sets and structural changes after construction
are outside these checks.
