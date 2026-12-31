# Five changes at the 3HS4 zinc site

The [interaction plan](zinc-factors-design.md) tests one setting
identified in the [histidine study](histidines.md). In the mmCIF
frame, use linked zinc, anionic acetazolamide and IdoScore. Every
one of the 32 patch combinations gave a top pose with heavy-atom
RMSD at most 2 Å at both search lengths. The Zn–N1 distance came
within 0.5 Å of the native value in 20 combinations with zero
perturbations and all 32 with twelve.

## Contact sensitivity

These are top Zn–N1 distances in Å. Each row covers four settings
of two further changes, docking-018 and interaction-group-006.
Neither changed any of the recorded pose measures in this experiment.
The three columns identify the nitrogen, torsion axis and distance
rule changes. Each row is one deterministic example repeated with
the two additional factors varying. No population rates follow.

| docking-019 | docking-007 | selforganizer-group-004 | Zero | Twelve |
|---|---|---|---:|---:|
| Off | Off | Off | 2.081 | 1.970 |
| On | Off | Off | 1.877 | 1.937 |
| Off | On | Off | 3.959 | 1.971 |
| On | On | Off | 1.878 | 1.929 |
| Off | Off | On | 2.186 | 1.939 |
| On | Off | On | 4.759 | 1.981 |
| Off | On | On | 2.004 | 1.953 |
| On | On | On | 4.667 | 1.928 |

The nitrogen change alone kept the contact. With the distance rule
change, it moved the first ligand nitrogen away from zinc. The
torsion-axis change alone also displaced the nitrogen in this
condition. A different starting pose or local optimum can affect
the outcome. These observations do not establish a defect in any of
the fixes. The three local drafts carry the interaction note.

## Exact reproduction

A clean Maven build of the five changes and a classpath build of
the same six edited source files gave byte-identical captures.
Both assertion modes matched on every subset and the clean build.
The independent graph and distance check used Gemmi and RDKit.
See the [comparison](../reports/zinc-factors.json).

Two of the eight earlier-build comparisons failed. Both occurred
with twelve perturbations. The five changes use bits 1, 2, 4, 8 and
16 in [capture order](../scripts/zinc_factors.py). Mask 30 omits
the nitrogen patch. At ranks two and four, the largest differences
in a single coordinate were 0.657 and 0.539 Å. The corresponding
score differences were +0.792 and −0.0377. With all five changes
(mask 31), coordinates differed by at most 6.54e−13 Å and scores
by less than 9.53e−13. The reader exits 2 for this result. Neither
the byte comparison nor the distance tolerances were relaxed.

## Follow-up after the two failures

A class substitution screen on these results implicated rotation
conversion and ShapeVolume. Test complete patches on the same parent
to avoid drawing conclusions from a partial binary overlay.
For each of masks 30 and 31, cross four additional factors at both
search lengths. The [extended check](../reports/zinc-extension.json)
records all four poses for every cell. There were 128 new JVM
runs across the two assertion modes.

| Extra change | Bit | Effect on exact replay |
|---|---:|---|
| expmap-001 | 32 | Required at twelve perturbations in both models |
| rotationderivatives-001 | 64 | No byte change in these comparisons |
| shape-group-004 | 128 | Also required at twelve perturbations without docking-019 |
| shape-group-006 | 256 | No byte change in these comparisons |

All 32 zero-perturbation results reproduced the previous integration
captures. At twelve perturbations four of sixteen variants without the
nitrogen patch and eight of sixteen with it reproduced every byte.
The model without docking-019 needed both the exponential map and the
ShapeVolume change that handles aromatic points and uninitialized
centers. With that ShapeVolume patch alone the score difference at
rank two fell to about 1.42e−14. The model with docking-019 required
only the exponential map change. These are observations about entire
patches on this site. They do not identify an individual line as a
cause or establish a better docking score. None of these four extra
changes altered the top contact classification.

## Replay

Use the local object store containing the nine draft revisions and
the archived parent and five-change JARs. The latter was built from
the five patches in dictionary order in an empty worktree with Maven
package. The captures bind the original binary hashes. A fresh JAR
with different archive timestamps needs a separate comparison.
Use the archive, Gson and the two [histidine captures](histidines.md)
from the earlier run. The named folders in this example must be new
for capture. All reports are diagnostic.

```sh
python scripts/zinc_factors.py "$repo" "$archive" "$pair" first "$parent" "$whole" "$gson"
python scripts/zinc_factors.py "$repo" "$archive" "$pair" extended "$parent" "$whole" "$gson" extended
status=0
python scripts/zinc_factor_compare.py "$archive" first "$original" "$pair" > first.json || status=$?
test "$status" = 2
cmp first.json reports/zinc-factors.json
python scripts/zinc_factor_extension.py "$archive" first "$original" "$pair" extended > extended.json
cmp extended.json reports/zinc-extension.json
python scripts/test_zinc_factor_extension.py "$archive" first "$original" "$pair" extended
```
