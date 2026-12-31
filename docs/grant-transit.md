# Local stereochemistry through native reaction codes

[Protocol](transit-design.md) · [Counts and digests](../reports/grant-transit.json)

The two development selections share 5,640 grant rows. Their selected
methines are disjoint. Matching by source row before encoding gives
32,542 distinct reactions with 49,270 sites on each side. The expected
configurations come from the mapped source syntax. The reactant and
product expectations are separate, so a real inversion in the reaction
does not count as a decoding error.

The eight comparisons per side cover a fresh parse, three source
snapshots taken immediately after encoding, and four decoded reactions.
The source checks can detect mutations even when a decoded copy looks
correct. The last decode requests coordinates from a mapping-only code.
Only mapped elements and the selected local environments are checked.
Neither coordinate accuracy nor the chemical correctness of the
original reactions is established by this experiment.

All 788,320 comparisons per build passed on the pin, upstream master
and combined tree 098ae4f9. Each stage had 49,270 matches per role.
All six captures were byte-identical and the two independent reads
of those files produced identical reports. These are repeated
observations of the same grant rows.

## Replay

Use the comparison environment, the ordinary selection folder
from [grant stereo](grant-stereo.md) as `ordinary`, the additional
[ring selection](grant-rings.md) folder as `rings` and the three jars
specified in [the build record](../reports/grant-ring-builds.json).
Use a fresh local directory `t`. Raw reaction strings stay local.

```bash
python scripts/test_grant_transit.py
for part in data repeat
do
  python scripts/grant_union.py "$ordinary" "$rings" "$t/$part"
done
mkdir "$t/out"
javac -proc:none -cp "$pin" -d "$t" validation/differential/GrantTransit.java
for build in pin master combined
do
  for flag in ea da
  do
    java -Xmx512m -XX:ActiveProcessorCount=2 -"$flag" -cp "$t:${!build}" GrantTransit \
      <"$t/data/inputs.tsv" >"$t/out/$build-$flag.tsv"
  done
done
for run in one two
do
  python scripts/grant_transit.py "$t" "$t/$run" "$pin" "$master" "$combined" >"$t/$run.json"
  cmp "$t/$run.json" reports/grant-transit.json
done
```
