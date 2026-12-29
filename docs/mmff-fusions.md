# Fused-ring MMFF94 challenge for mmffparam-004

**The joint trial recovered all reference types and charges when
localized bonds were held fixed.** Its six-ring assignments can depend
on the Kekulé form. Full RDKit sanitization can select different bond
orders and leaves discrepancies. These comparisons are separate from
[CCD observations](ccd-mmff.md), upstream acceptance and scientific
approval.

## Selection and oracle

[The generator](../scripts/mmff_fusions.py) uses a perimeter numbered
0 through n−1 and adds the edge (3,n−1). This places a
five-ring beside a 5-, 7- or 9-ring, with n equal to 8, 10 or 12.
Keep the base graph. Also fuse a six-ring across every unshared
perimeter edge whose endpoints both have degree two. Optionally add a
second six-ring on a disjoint such edge or any of the three internal
edges of the new four-atom path. Each perfect matching supplies double
bonds. Keep carbon throughout or substitute one nitrogen at any remaining
degree-two site among 0, 1 and 2. Add one explicit H to every degree-two
carbon. No atoms carry a formal charge.

There are 248, 476 and 776 presentations respectively, including
480 all-carbon controls. The total is 1,500 presentations and 44,724
atoms, including 27,144 heavy atoms. Symmetric and alternate bond assignments are intentionally
retained. This is a valence-controlled topology exercise without a claim
that every member is stable or that these frequencies represent use.

All assigned formal and partial charges, including H, should separately
sum to zero within 1e−10 elementary charge. Java uses the existing
`CcdMMFF` driver and MMFF94 tables. Four presentations per input cross
forward and reverse atom insertion with forward and reversed bond
insertion and endpoint order. After mapping back, no atom types or charges
varied across those four orders at 1e−12 charge tolerance. No assignment failed or raised a
circular ring dependency exception.

RDKit 2025.09.3 receives the same explicit atoms and bond orders, with
implicit H disabled. The fixed comparison uses `SANITIZE_ALL` with
`SANITIZE_KEKULIZE` and `SANITIZE_SETAROMATICITY` removed, then verifies
all orders immediately before calling `MMFFGetMoleculeProperties`.
The standard comparison uses full sanitization, which can select
another localized bond pattern. MMFF applies its own aromaticity rules.
Its types provide a second implementation for comparison.

## Comparison of candidate rules

The atom filter bypasses five-ring typing if no atom contributed a
lone pair. The five-only trial instead rejects such rings in the cached
MMFF aromaticity decision. The joint trial also rejects ring sizes
above six. The Javadoc of `MMFFMolecule.ringIsMMFFAromatic` says it was
designed for five- and six-rings. Before the extra guard, an aromatic
seven-ring could pass through to true without any size-specific test
and influence adjacent six-rings.

| Java build | Bad net graphs | Fixed types | Fixed partial charges | Standard types |
| --- | ---: | ---: | ---: | ---: |
| Parent | 300 | 3,136 / 432 | 4,136 / 432 | 4,222 / 476 |
| Narrow atom filter | 0 | 1,072 / 176 | 2,644 / 430 | 2,530 / 354 |
| Five only | 0 | 800 / 136 | 1,956 / 390 | 2,258 / 314 |
| Joint | 0 | 0 / 0 | 0 / 0 | 2,258 / 259 |

Pairs count mismatching atoms / graphs. The fixed comparison uses
1e−12 elementary charge tolerance per atom. The parent also differed in
300 formal charges. All alternatives restored those charges. The maximum
absolute fixed partial residual was zero on the joint trial. Its output
on the draft parent matched the separately compiled pin trial byte for byte.

The narrow and five-only versions differed on 48 graphs. The 800 further
assignments changed by the joint guard were all type 37 to 2 in the 5+7
family. All 800 agree with the fixed comparison. Against full sanitization,
400 newly agree on 68 presentations and 400 earlier agreements are lost
on 68 others. Examples are `7-0-4/2/None` and `7-0-5/0/None` respectively.
Preserve these residuals when assessing compatibility.

## Why both phases matter

For `7-0/0/None` and `7-0/1/None` the extra path is 0–10–11–12–13–1.
Both have 10=11 and 12=13. In the first phase 0=1, 2=3, 4=5, 6=7 and
8=9. The joint trial and fixed comparison assign the six-ring type 37 throughout.
In the second phase 0=9, 1=2, 3=4, 5=6 and 7=8. The two junctions
now have external double bonds. The existing six-ring rule consults
the five-ring, which both ring-level trials reject because no atom contributed a
lone pair. All 14 atoms receive type 2 in the joint trial and fixed comparison.
The narrower filter keeps type 37 on the six-ring in both phases.
Standard RDKit gives type 2 throughout in both. A claim of invariance
under arbitrary bond relocalization would therefore be unwarranted.

## Reproduction

Use Bash, Java 21 and Python with RDKit 2025.09.3. Set OCL to a local
checkout containing both revisions and BASE to the parent JAR. Only
the indicated source is compiled into each temporary overlay. The
narrow alternative leaves the cached ring decision unchanged and
checks its donor condition when querying membership.

```bash
d=$(mktemp -d)
src=src/main/java/com/actelion/research/chem/forcefield/mmff/type/Atom.java
mkdir "$d/trial" "$d/narrow" "$d/joint"
git -C "$OCL" show "574649f843827482bd6091fa385a6ad9d4a42c8c:$src" > "$d/trial/Atom.java"
git -C "$OCL" show "4a80692d978b4b6fa38967e702209d8f57c986aa:$src" > "$d/narrow/Atom.java"
python3 - "$d/narrow/Atom.java" <<'PY'
from pathlib import Path
import sys
path = Path(sys.argv[1])
source = path.read_text()
at = source.index("                //if (ringIsMMFFAromatic")
path.write_text(source[:at] + """                if (size == 5) {
                    boolean donor = false;
                    for (int a : rings.getRingAtoms(r))
                        if (mol.getOccupiedValence(a) == mol.getAllConnAtoms(a)) {
                            donor = true;
                            break;
                        }
                    if (!donor)
                        continue;
                }
""" + source[at:])
PY
sed 's/if (!rings.isAromatic(r))/if (!rings.isAromatic(r) || rings.getRingSize(r) > 6)/' \
  "$d/trial/Atom.java" > "$d/joint/Atom.java"
for v in trial narrow joint; do
  javac --release 8 -proc:none -cp "$BASE" -d "$d/$v" "$d/$v/Atom.java"
done
python3 scripts/mmff_fusions.py "$BASE" "$d/trial" "$d/narrow" "$d/joint" "$d/run"
```

The command writes input, four raw captures, paired results and a
summary in a fresh directory. It exits 1 after reporting residuals.
The panel SHA-256 is
`3f159c0fd6b6f902afb0c73fdaee6df1ca0bc244cc210da9850ea72c6dc305ee`.
Repeated `paired.jsonl` captures matched at
`d9655f1dcdbd60ead5d7e433a4aae26b555f5a18566595d24bc78da475a5d176`.
