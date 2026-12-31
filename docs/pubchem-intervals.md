# Six further PubChem Compound intervals

After the [first exploratory interval](pubchem.md), fix the [plan](pubchem-protocol.txt)
before looking at further Java outcomes. Use the same analyzers, graph
fields, composition split, eligibility rules, radial and angular signs
and atom-field comparison. The local plan digest before download was
`16ca523faf8da66c77fd411858c2688fadfea27b4867f255808eb9cdefd2ae08`.
Do not count the exploratory interval in the following totals.

## Development and reserved records

For a base of b million, include all available CIDs from b million plus
one through b million plus 500,000. Do not replace a sparse file. Fetch
from the [PubChem Compound SDF directory](https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF/)
and verify each publisher checksum. The rotating files were retrieved
on 2026-12-31. Use the compressed SHA-256 values in the
[interval report](../reports/pubchem-intervals.json) for an exact rerun.
Keep inputs, manifests, raw captures and site-level files local.

| Base in millions | Development | Reserved | Eligible molecules | Eligible sites |
|---:|---:|---:|---:|---:|
| 25 | 286,739 | 71,988 | 106,821 | 278,210 |
| 50 | 49 | 8 | 0 | 0 |
| 75 | 151,550 | 36,191 | 7,145 | 12,500 |
| 100 | 372,643 | 91,952 | 272,305 | 345,076 |
| 125 | 206,493 | 52,262 | 158,487 | 257,815 |
| 150 | 54,122 | 13,297 | 5,756 | 9,383 |
| Total | 1,071,596 | 265,698 | 550,514 | 902,984 |

Recompute both partition manifests and transformed development inputs.
Count every composition present in more than one shard on the same
side. Across the initial and six new intervals there were 107,027
development and 26,633 reserved composition keys. The report counts
overlap with the union of earlier intervals in increasing base order.
This protects the split by heavy element counts. It does not guarantee
scaffold separation or lack of correlation. Reserved records contribute
to split checks only.

## Graph comparisons

The 1,071,596 development records contained 60,005,372 atoms and
62,295,583 bonds. All but two records agreed on all compared fields.
CID 25021825 and CID 25041364 each specified three double bonds with
single-bond wedge codes. Use the [single-field controls](pubchem.md)
on both records. On each of the three builds and with both assertion
settings, clearing the wedges restored the written double orders.
Changing order to single agreed with the original Java output. Reversing
the wedges preserved the discrepancy. RDKit retained the written orders.
The contradictory annotations cannot justify an intended configuration.

## Stereo comparisons

Use the [existing carbon rules](pubchem-stereo.md). Of 1,157,311 marked
carbons, 82,933 failed the record restrictions, 185 failed coordination
or wedge checks and 171,209 had unresolved priority ties. The first
shell resolved 4,109 and the second 898,875.

| Base | Radial disagreement | Angular tie | RDKit missing | Atom parity disagreement |
|---:|---:|---:|---:|---:|
| 25 | 1,185 | 14 | 851 | 650 |
| 50 | 0 | 0 | 0 | 0 |
| 75 | 7 | 0 | 9 | 7 |
| 100 | 45 | 10 | 50 | 44 |
| 125 | 239 | 9 | 251 | 119 |
| 150 | 11 | 0 | 14 | 8 |
| Total | 1,487 | 33 | 1,175 | 828 |

The radial check agreed at 901,497 sites. The angular check agreed at
902,951. It had no sign at 33 coincidences. Preserve these cases.
RDKit agreed at all 901,809 assigned positions and left 1,175 without
a label. The atom parity field agreed at 902,156. The columns overlap
and cannot be summed. These comparisons test a limited local rule and
reader behavior. They give no basis for changing accepted outputs.

## Verification and reproduction

Use the initial interval's [Java and Python setup](pubchem.md) with
the extra dependencies from the [stereo run](pubchem-stereo.md).
Use the initial split directory as `initial` and a clean directory as
`work`. The downloader is separate. Stage all six checked compressed
files under `archives`. The following shell loop takes the archive
hashes from the tracked report.

```bash
python3 scripts/test_intervals.py
for n in 25 50 75 100 125 150
do
  f=$(printf "Compound_%09d_%09d.sdf.gz" "$((n*1000000+1))" "$((n*1000000+500000))")
  digest=$(python3 -c 'import json,sys; print(json.load(open("reports/pubchem-intervals.json"))["shards"][sys.argv[1]]["split"]["source"])' "$n")
  python3 scripts/pubchem_intervals.py "$n" "$archives/$f" "$work/$n" "$digest"
  split=$(sha256sum "$work/$n/data/interval.json" | cut -d' ' -f1)
  python3 scripts/pubchem_trial.py "$work/$n" "$work/$n/final" "$gson" "$pin" "$master" "$combined" "$split"
done
python3 scripts/interval_summary.py "$initial" "$work" "$gson" "$pin" "$master" "$combined" >"$work/summary.json"
cmp "$work/summary.json" reports/pubchem-intervals.json
```

Each trial checks the six captures before sharing comparisons between
byte-identical streams. The first attempt at the 50-million interval
failed after graph comparison because an empty selector omitted the
molecule count. Initialize that counter at zero and test the empty
case. Retain all 49 graph comparisons. Eleven graph controls are
required per interval. Repeat the trial in another directory to compare
capture hashes, graph reports, selections, sites and atom comparisons.
No independent scientific sign-off or release-corpus status is implied.
