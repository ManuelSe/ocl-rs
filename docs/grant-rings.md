# Ring endpoints in mapped grant reactions

[Source and restrictions](grant-stereo.md) · [Selection and outcomes](../reports/grant-rings.json)
· [Order audit](../reports/grant-ring-order.json)

Use the [development protocol](grant-ring-design.md). A second lexical
pass places each ring neighbour at the position of its digit. The
[selector](../scripts/grant_rings.py) uses the ordinary local tests
after sorting the neighbours and accounting for the virtual H.

Across 1,808,937 source rows the new selection has 17,333 reactions in
8,107 product composition groups. There are 5,640 rows also used in
the methine study, giving 32,542 distinct rows. A site in the earlier
study has no ring label on either side. A site in this study has one
on at least one side. The two selections therefore share rows but
no targets.

Of the 22,856 new sites, 16,734 carry a ring label on both sides and
453 are at the start of a component on at least one side. Among the
sites with two ring digits there are 951 reactant and 943 product
instances. The report key patterns gives six digits in order. They
count openings, closures and the initial-atom flag, first on the
reactant and then on the product.

| Distinct adjacent elements on the less diverse side | Same map-relative orientation | Opposite |
| --- | ---: | ---: |
| 1 | 3,948 | 172 |
| 2 | 15,762 | 767 |
| 3 | 2,196 | 11 |

RDKit 2025.09.3 agreed on all 1,082,608 mapped elements and 45,712
local configurations. There are 8,026 rows with a reactant or agent
composition also occurring in the reserved partition, including
3,448 with a checked reactant of such a composition. These are
development data. The assignment of a map by a text-mining system
does not establish a chemical mechanism.

## Java and order changes

Use the unchanged [Java probe](../validation/differential/GrantStereo.java)
and [comparator](../scripts/grant_compare.py) with the new cohort.
Each of the 137,136 role and stage comparisons passed per run.
Observations matched across assertion modes. The pin 8b796f0e and
master 46b34fc3 also matched one another byte for byte.

On combined tree 098ae4f9, all raw differences involved the order
of neighbours after writing and rereading 12,371 reactions. The
[order check](../scripts/grant_ring_order.py) counted 68,209 changes
with parity zero, 137 unknown, 193 even permutations at marked sites
and 1,985 odd permutations with the corresponding inversion.
The original observations cover more atoms than the target set.

Two other marked sites had more than one unmapped neighbour. The
ordinary order audit correctly refused to assign an orientation to
repeated zero map values. For row 114330 at map 20 and row 710014
at map 23, [additional Java observations](../validation/differential/GrantNeighbors.java)
use the element and sorted elements of its heavy neighbours as well
as the original map. These signatures are distinct at each site.
Check them against unsanitized RDKit on the original text. Use
temporary negative indices only for comparison at that site, retaining
all assigned maps. Require agreement with the actual raw neighbour
order, H and parity. Both signatures and signs were recovered across
all six runs. These two auxiliary checks do not enlarge the cohort.

## Reproduction

Use the comparison environment and the bound grants file from the
[first study](grant-stereo.md). The three jar digests are recorded
in [grant-ring-builds.json](../reports/grant-ring-builds.json). Keep
all work files local. Use fresh folders for each run.

```bash
python scripts/test_grant_rings.py
for split in data repeat
do
  python scripts/grant_rings.py "$work/grants.tsv" "$r/$split"
done
python scripts/ring_capture.py "$r" "$r/out" "$pin" "$master" "$combined"
cmp "$r/out/summary.json" reports/grant-rings.json
javac -proc:none -cp "$pin" -d "$r" validation/differential/GrantNeighbors.java
awk -F'\t' '$1==114330||$1==710014 {print $1"\t"($1==114330?20:23)"\t"$2}' \
  "$r/data/inputs.tsv" >"$r/shell-inputs"
for build in pin master combined
do
  for flag in ea da
  do
    java -"$flag" -cp "$r:${!build}" GrantNeighbors \
      <"$r/shell-inputs" >"$r/$build-$flag.txt"
  done
done
python scripts/grant_ring_order.py "$r" | cmp - reports/grant-ring-order.json
```
