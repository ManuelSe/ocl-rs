# Mapped 2D reactions between RDKit and OCL

The [3D CCD panel](ccd-rxn.md) starts from constructed tables with explicit hydrogen vertices. The [synthetic wedge tests](reaction-stereo.md) use hand-drawn halogenated structures. This challenge starts with actual RDKit RXN writer output for neutral amino acids, without hydrogen vertices, then has RDKit read both OCL exports. A changed hand can be detected even if the OCL reader recognizes its own embedded comment.

## Panel and chemical expectations

Only the same 13 public [CCD development components](ccd.md) are read after checking the two development file digests. The wwPDB components are CC0. The reactions, atom correspondence and epimer products are synthetic. No reaction mechanism or yield is implied.

* RDKit imports each SDF structure with its hydrogen atoms, removes hydrogen vertices, optionally reverses atom order and generates a fresh 2D depiction. The source chiral flag is retained across renumbering. RDKit warned on all 13 source records that nonzero Z coordinates warranted 3D treatment despite the header. The probe verifies a 3D source conformer, followed by a 2D reaction drawing.
* Start from either hand in ALA/DAL, SER/DSN, VAL/DVA, LEU/DLE, PRO/DPR and ILE/DIL. Add glycine on both sides. Invert no centers or only alpha carbon. For ILE and DIL also invert beta alone or both centers. The single-center changes distinguish two possible epimers of the same starting isoleucine.
* Use both RXN versions, exchange which side has reversed atom and participant order, and use either the [original sparse mapping](ccd-rxn.md) or its complement under n → 1000 − n. This exchanges map 999 and map 1 without changing chemical priority. The result is 224 reactions, 112 in each version. Of these, 96 retain the original configuration and 128 change at least one center.
* Expected hands come from the mmCIF coordinates, the fixed chemical priorities and a signed volume from the [CCD reference calculation](../scripts/ccd_rxn.py). Check mirror-pair equivalence first. Flip only the specified product signs. These references are independent of the reaction writers and parsers.
* For RDKit reads, convert the tetrahedral tag in neighbor order to priority order by counting permutation swaps, with the single non-vertex H last. Require absolute stereo through the chiral flag or absolute group and reject relative groups. For Java reads compare CIP hand and absolute group. Wedge locations, direction codes, component order and atom indices can change.
* On both sides check participant membership, map uniqueness, element, charge, mass, mapped edges and bond orders. Every hydrogen count is derived from the reference graph. OCL must report that count as implicit with zero explicit hydrogen neighbors. RDKit can store a hydrogen as a count on the atom. The probe checks the total and rejects hydrogen vertices.

## Evidence

[The comparator](../scripts/rdkit_rxn.py) invokes [CcdRxn](../validation/differential/CcdRxn.java) and [a separate exporter](../validation/differential/RdkitRxn.java). The latter parses the original anew for each writer, avoiding any dependence on helper preparation in the first driver. RDKit uses strict parsing, sanitization and no removal of hydrogen vertices on readback.

| Paths checked independently | Matched per build and run |
| --- | ---: |
| RDKit input self-read | 224 / 224 |
| OCL input and source after export | 448 / 448 |
| OCL forced table reads of V2000 and V3000 | 448 / 448 |
| OCL default reads of V2000 and V3000 | 448 / 448 |
| OCL direct decoding of both embedded codes | 448 / 448 |
| RDKit reading the actual OCL V2000 and V3000 outputs | 448 / 448 |

Each path includes 576 assigned centers across the two sides. All 128 changed products were rejected against the retention hypothesis on every path for the stereo reason. Seven separate product mutations challenge a missing map, H count, absent hand, inverted hand, adjacency, charge and stereo group.

Pin 8b796f0e, comparison 4a80692d and local combined tree 6aa99d18 had zero differences in two fresh runs. The 2D tests pass on the pin even though its [3D comment path](ccd-rxn.md) fails. This panel covers neutral amino acids with absolute configurations, ordinary H and selected priority orders. Isotopic hydrogen, ambiguous centers, salts and general reaction stereochemistry remain outside its scope. No new upstream correction is proposed.

## Reproduce locally

Use JDK 21, Python 3.12.3, RDKit 2025.09.3 and Gson 2.11.0. Supply the checked development folder, the exact pinned JAR recorded in reports/ccd.json and local comparison builds. Each output directory must be new.

```sh
for run in first second
do
  python scripts/rdkit_rxn.py "$CCD_DEVELOPMENT" "$OUT/$run" "$GSON" "$PIN" \
    --candidate parent="$COMPARISON" --candidate union="$COMBINED"
done
diff -rq "$OUT/first" "$OUT/second"
```

Generated records and captures stay local. The comparator records every case in per-build audit files and exits nonzero on differences. This standalone review does not add to instrumented suite counts.

| Local artifact | SHA-256 |
| --- | --- |
| Generated inputs | `974c6c77d958c56a4e71accffbfdd390bef1cda28c47e5c5ededfdd278cc7046` |
| OCL observations | `e11ca518827444a19db51646f84c36a5a95e57da63a00ff45be97ffac9b95689` |
| OCL export captures | `cedbd134fc8316c02d5eb29c2b3031998994278e5496496ee4b1286dd86d285a` |
