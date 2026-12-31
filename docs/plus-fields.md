# MMFF94s+ torsion field differences

[Design](plus-fields-design.md) · [Initial comparison](../reports/plus-fields.json)
· [Scale diagnosis](../reports/plus-scale.json)

## Changes selected by the molecules

Thirteen graphs cover all eleven changes from MMFF94s to MMFF94s+
on 35 paths. Nine additional paths at the targeted bonds are
unchanged. In particular, the exact S–aryl entry for thioanisole
takes precedence over a changed wildcard. All retained static
parameters at these bonds agree with RDKit 2025.09.3 in both
directions. Plus parameters are read from the OCL data contract.
This is a transfer check and makes no claim about their accuracy.

The generator rejected 137 draws according to the preselected
geometry conditions. For each of 208 accepted Cartesian frames,
the public force field was evaluated in both insertion orders with
only torsions enabled. Removing any one of the eleven changes was
detected in the energy comparison. A separate control changes two
energies by the same amount. The difference still matches, while the
absolute calculation detects both changes.

## Results and failed prediction

Each build contributed 832 fields. All 416 energy differences agreed.
The pin missed 30 of 20,352 derivative differences. On master
46b34fc3 and the combined build d3debd07d all differences agreed,
but the assumption of a uniform 0.1 scale failed four times.
The initial report retains both failures.

All four cases came from zero-based frame 2 of phenylthiophene,
both orders and both parameter sets. The [second calculation](../scripts/plus_scale.py)
includes unchanged paths. It independently computes the physical
gradient and applies the [two-pass rule](scale-gradient-audit.md).
The largest positive components were 120.371 and 122.073 kcal/(mol Å).
Both require a net scale of 0.01. For that frame, centered differences
of the energy from plane normals at 1e−12 and 5e−13 Å with 64 decimal
digits agreed within 1.0e−21. Maximum absolute disagreement with
the projected derivatives was below 4.09e−14 kcal/(mol Å).

All 40,704 scaled components and all absolute energies matched on
each build. Recovering physical gradients using the reported factor
failed on 228 components of the pin. The four incorrect factors are
a further witness for force-003, fixed by [PR 246](https://github.com/Actelion/openchemlib/pull/246).
Master and the combined build passed the absolute calculation.
No bound or previously recorded result was changed.

## Reproduction

Use the [comparison environment](chains.md). Compile
[PlusFields](../validation/differential/PlusFields.java) against the
pin in OUT and provide a JAR for each build. Repeat for LABEL pin,
master and union.

```sh
python scripts/plus_fields.py >"$OUT/input"
for mode in ea da
do
  java -"$mode" -cp "$OUT:$JAR" PlusFields <"$OUT/input" >"$OUT/$LABEL-$mode.tsv"
done
cmp "$OUT/$LABEL-ea.tsv" "$OUT/$LABEL-da.tsv"
```

After capture, each checker must report the complete observed
differences. Any other error or changed result fails verification.

```sh
python scripts/test_plus_fields.py "$OUT/master-ea.tsv"
for mode in ea da
do
  for part in fields scale
  do
    status=0
    python "scripts/plus_$part.py" "$OUT"/{pin,master,union}-"$mode".tsv >"$OUT/$part-$mode.json" || status=$?
    test "$status" = 1
    cmp "$OUT/$part-$mode.json" "reports/plus-$part.json"
  done
done
```
