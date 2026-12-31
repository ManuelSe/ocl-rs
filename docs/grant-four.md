# Tetrahedral carbon with four explicit neighbours

[Design](four-ligand-design.md) · [Whole records](../reports/grant-four.json)
· [Fragment follow-up](../reports/four-fragments.json)

Two complete passes over 1,808,937 grant rows selected the same 5,461
development reactions in 3,144 product groups. Of 7,837 mapped sites,
5,923 had ring digits on at least one side and 18 were initial atoms.
With respect to the same four mapped ligands, 7,584 configurations were
preserved and 253 reversed. This comparison concerns the written
structures. It cannot establish a reaction mechanism or validate maps.

All 125,392 comparisons per build matched at the eight stages across
both roles. Output bytes matched across assertion modes and across
the pin, master 46b34fc38 and combined tree 64cace66b. The raw RDKit
parse also agreed for all 15,674 observations. Two full runs returned
status 2. RDKit sanitation failed for four reactant strings, leaving
nine unverified site observations in that comparison. All product
strings and the remaining 7,828 reactant observations passed.

## What failed sanitation

A second experiment scanned every component for chemistry problems
and sanitized each target-bearing fragment separately. All 15,674
site observations passed twice. The four valence exceptions involved
chlorine with written bond-order sum five or seven, twice each. None
of those components contained a target. This follow-up leaves the
whole-record results unchanged. No upstream defect is inferred.

## Controls

FourLigandTest pairs opposite configurations using every order of
four halogens, both initial and internal carbon and both markers.
It also checks a ring written from three starting atoms with one-
and two-digit labels. Replacing the parser's written-position
comparison with false preserved the acyclic controls and failed the
ring parity assertion. The [reader tests](../scripts/test_grant_four.py)
cover repeated maps, indistinguishable ligands, implicit H, a
swapped role, loss of parity and changed labels.

## Reproduction

Use the [grant source](grant-stereo.md) and comparison environment.
Compile validation/differential/GrantFour.java against the pin into
CLASSES. Supply PIN, MASTER and COMBINED as individual jar paths.
Keep the data directories local.

```bash
set -eu
for i in 1 2
do
  python scripts/grant_four.py "$GRANTS" "$ROOT/data$i"
done
diff -qr "$ROOT/data1" "$ROOT/data2"
for b in pin master combined
do
  name=${b^^}
  for flag in ea da
  do
    java -"$flag" -Xmx768m -XX:ActiveProcessorCount=2 \
      -cp "$CLASSES:${!name}" GrantFour <"$ROOT/data1/inputs.tsv" >"$ROOT/$b-$flag.tsv"
  done
done
python scripts/test_grant_four.py
status=0
python scripts/four_check.py "$ROOT" --probe validation/differential/GrantFour.java \
  --jars "$PIN" "$MASTER" "$COMBINED" >"$ROOT/full.json" || status=$?
test "$status" = 2
cmp "$ROOT/full.json" reports/grant-four.json
python scripts/four_check.py "$ROOT" --fragments >"$ROOT/local.json"
cmp "$ROOT/local.json" reports/four-fragments.json
```
