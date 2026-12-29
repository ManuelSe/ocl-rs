# Recursive SMARTS detection and hydrogen counts

**Review hold.** The proposed bond and hydrogen changes work together on the neutral panel. In a separate charged panel they also enable a false positive for a disconnected ammonium salt when exactly three hydrogens were requested. Keep the proposals together for review and resolve the upper-count policy before submission.

## smiles-013 · Query context in a recursive group

[RecursiveHydrogenTest](../validation/java/src/test/java/RecursiveHydrogenTest.java) exercises a group whose contents could be mistaken for a molecule. In `[$([NH]1CC1)]` the ring nitrogen must bear one H. Aziridine qualifies and N-methylaziridine has none. Guess mode accepts both on the pin. In `[$([NH2])]` the two-H predicate is treated as a radical, missing methylamine. Conversely `[$(C[NH2])]` admits dimethylamine and trimethylamine. Forced SMARTS gives the expected results.

SmilesAtomParser parses the contents with a fresh parser in the caller's mode. Detection starts over inside the group. Setting the fragment flag afterwards cannot restore restrictions. The trial passes the recursive context to the inner read. In guess mode with ordinary hydrogen handling it recognizes the query before interpreting provisional hydrogen counts. Exact counts of three or more disable this extra inference for the whole inner group. The guard checks the parsed count and excludes the provisional zero marker. It leaves previously recognized SMARTS features alone. The trial is assessed S2-B pending review. The automatic mode is used by JStructureView and clipboard import. No UI or system clipboard was exercised.

The SmilesParser constructor documents fragment treatment when query features are detected. The `isSmarts()` documentation concerns recognition even in forced mode. Neither explicitly promises identical graphs across modes. For the unambiguous queries below, match expectations follow from the element, connectivity and normal valence constraints independently of parser agreement.

## Neutral panel

[ReviewSmartsModes](../validation/differential/ReviewSmartsModes.java) pairs 37 queries with 31 neutral targets. For each of two modes a fresh copy is searched with each of SSSearcher and SSSearcherWithIndex, giving 4,588 decisions per build. The expected hit sets are supplied in the probe. Highlights include the following checks.

* An explicit H attached to N or O imposes a minimum of one. An exact bracket count imposes equality. For example water satisfies the attached-H oxygen query and fails the one-H oxygen query. A tertiary amine or ether has no corresponding H.
* Two single edges and an any-bond closure permit a carbon triangle with a single or double closure. The incoming N or O must be adjacent to the ring atom at the recursive root. A disconnected amine and a remote amine are negatives. Test both digit placements, 1 and %12, both traversal directions, list order and the nonrecursive controls.
* A single-H ring carbon excludes the saturated carbon with an extra methyl substituent. A negative recursive query needs a carbon without an adjacent NH2. Methylamine fails this test whereas dimethylamine qualifies. No requirement for overlapping inner and outer matches is inferred.

RDKit 2025.09.3 with hydrogen vertices materialized on each target independently agreed with all 1,147 query and target pairs. All direct and indexed OCL decisions agreed with each other, including incorrect decisions. Detection failures and chemical mismatches can occur on the same row.

| Build | Guess hit sets differing / 37 | Forced hit sets differing / 37 | Detection or fragment failures / 74 | Any difference / 74 |
| --- | ---: | ---: | ---: | ---: |
| Pin 8b796f0e or parent 4a80692d | 35 | 18 | 62 | 68 |
| B, smiles-group-009 a2098918 | 25 | 0 | 2 | 26 |
| H, smiles-group-010 25561543 | 30 | 18 | 44 | 61 |
| B and H in either order, or combined tree ba82b207 | 13 | 0 | 0 | 13 |
| Guarded smiles-013 alone on parent | 26 | 18 | 62 | 67 |
| B and H with guarded smiles-013, or combined tree plus guard | 0 | 0 | 0 | 0 |

B alone newly accepts N,N-dimethylcyclopropylamine for eight variants of `[H][N][$(C1CC~1)]`. H repairs the attached-H requirement. No newly wrong pair relative to the parent was found for B and H **together** within this neutral panel. Their remaining 13 mismatches concern inner expressions. Deploying the new recursive change independently can also admit disconnected hits when the incoming bond is still lost, or drop an attached-H minimum without H. See the [closure](smarts-closures.md), [list](smarts-guess.md) and [attached hydrogen](smarts-hydrogen.md) evidence.

## Separate upper-count and explicit-H observations

The four hydrogen mask categories in SSSearcher distinguish zero, one, two and at least three. The following are characterization results, including unresolved differences. They are printed separately and never counted as passing neutral examples.

| Guess query | Pin and parent | B and H | B, H and guarded smiles-013 |
| --- | --- | --- | --- |
| `[$([NH3+])]` | No hits | No hits | No hits |
| `[$(C)].[NH3+]` | No hits | Methylammonium, ethylammonium and ammonium acetate | Same |
| `[C,N].[NH3+]` | No hits | Methylammonium, ethylammonium and ammonium acetate | Same |
| `[$(C)][NH3+]` | Also accepts dimethylammonium | Only methylammonium and ethylammonium | Same |

The first three should accept methylammonium and ethylammonium in this panel. Ammonium acetate supplies carbon and a separate four-H nitrogen. Its acceptance by the disconnected queries is a regression against the parent. B triggers it for the recursive expression and H for the list. Forced mode already admits this salt. For the connected control, the necessary carbon–nitrogen edge excludes the salt. An unguarded inner change additionally lets `[$([NH3+])]` accept ammonium and the salt and `[$([13CH3])]` accept carbon-13 methane. The guarded option retains the prior misses rather than introducing those extra hits. It cannot address newly detected restrictions in the outer expression.

The option `MODE_CREATE_SMARTS_WARNING` is documented through `getSmartsWarning()` for unresolved features. The control `[Cv15]` produces a warning. No warning is returned for these H3 or H4 examples. The H reader has no corresponding warning call. Absence of a warning does not establish representability.

Forcing the child parser into SMARTS mode would also make the four-attached-H query reject methane. Guess mode instead admits methane and ethane. The explicit-H option on `[$([NH2])]` gives three vertices and radical state 32 in automatic mode, versus one vertex and mask 384 in forced mode. Both previous observations are retained. A broader compatibility trial restored the old empty results for both disconnected cases by retaining molecular interpretation for newly detected isolated high-count atoms. It also kept the chemically wrong misses and was rejected. A decision on approximation, warnings or a richer representation is still needed.

## Reproduce

With JDK 21, supply the checked JAR or a classpath with the locally compiled parser variants ahead of their base JAR. The probe exits nonzero when any neutral case differs. Standard error retains the boundary panel, the target list and totals.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/ReviewSmartsModes.java
java -ea -Xmx192m -XX:ActiveProcessorCount=2 -cp "$out:$CP" ReviewSmartsModes \
  > "$out/results.tsv" 2> "$out/boundaries.txt"
```

For a separate optional check of the hand-supplied sets use the following command.

```sh
python - "$out" <<'PY'
import csv, pathlib, sys
from rdkit import Chem
out = pathlib.Path(sys.argv[1])
targets = (out / "boundaries.txt").read_text().splitlines()[0].split()[1:]
rows = list(csv.DictReader((out / "results.tsv").open(), delimiter="\t"))
assert len(rows) == 74 and len(targets) == 31
for row in rows[::2]:
    q = Chem.MolFromSmarts(row["query"])
    hits = {t for t in targets if Chem.AddHs(Chem.MolFromSmiles(t)).HasSubstructMatch(q)}
    assert hits == set(row["expected"].split()), row["query"]
PY
```

The three linked observations passed on pin and parent. With corrected expectations, ringAmine and nestedCounts failed on B plus H and the prior combined tree. All three passed on the guarded pin, parent, original smiles-010, H, B plus H and combined builds. The 19 neighboring corrected checks passed before and after the supplement on both B plus H and the combined tree. The three observations are distinct from the optional standalone matrix. No change to reference acceptance or scientific sign-off follows from this review.
