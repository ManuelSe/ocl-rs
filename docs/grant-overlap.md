# Which reserved compositions have appeared during development?

[Audit](../reports/grant-overlap.json) · [Source selection](grant-stereo.md)
· [Earlier CCD overlap](ccd.md#composition-overlap-with-other-development-data)

Count reserved rows by the presence of their heavy-element composition
in three earlier development panels (NCI, CNO chains and alkane
skeletons) and in selected grant reactions. Assign each row to exactly
one stratum. No reserved structure was parsed, scored or removed.

| Composition present in | CCD families | CCD rows | PubChem families | PubChem rows |
|---|---:|---:|---:|---:|
| Earlier panels alone | 58 | 173 | 193 | 6,322 |
| Earlier panels and grants | 224 | 2,931 | 260 | 73,817 |
| Grants alone | 925 | 3,449 | 1,966 | 136,642 |
| Neither set | 2,635 | 4,016 | 24,214 | 134,031 |

The element counts ignore H, isotopes, charge, bonds and stereo.
For example, propane and cyclopropane share this key. A shared family
can flag prior exposure without identifying identical compounds.
The final row describes only these panels. It cannot establish global
novelty. Keep all four strata in any future evaluation, including
parse failures, and report them separately.

## Role of reactants and agents

Match the transit, graph, alkene, four-ligand, branched and conjugated
panels by original source row. Retain each row once. Exclude synthetic
direction edits in the last panel, which reuse the same compositions.
Require the same unedited text across studies and against the original
grant file. The union comprises 37,939 different strings. The earlier
methine and ring studies feed the transit panel. The hydrogen study
uses the graph inputs.

The lexical scanner and unsanitized RDKit read agreed on all element
sequences. None of the 37,939 products had a reserved key, as expected
from the selection. Of 98,168 reactant and 29,118 agent fragments,
13,009 and 3,667 respectively shared reserved CCD compositions. The
1,149 matching families include 22 observed in both roles. Across
reactions, 10,302 matched only in reactants, 2,556 only in agents
and 1,015 in both. All counts refer to components separated by dots.

## Reproduction

Prepare the three development panels from the earlier audit. Supply
the CCD split file and the original grant TSV followed by the six
selection directories in the order above. Supply the seven PubChem
manifest files in increasing CID interval order, starting with the
[initial interval](pubchem.md). The checker verifies input digests
against the study reports. The two manifest preparations gave the
same results. Use the comparison environment.

```bash
python scripts/test_grant_overlap.py
python scripts/grant_overlap.py "$CCD_SPLIT" "$GRANTS" \
  "$TRANSIT" "$GRAPHS" "$ALKENES" "$FOUR" "$BRANCHED" "$CONJUGATED" \
  "$INITIAL" "$M25" "$M50" "$M75" "$M100" "$M125" "$M150" | cmp - reports/grant-overlap.json
```
