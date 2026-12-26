# Radius lookups and integer keys

[RadiusKeyAuditTest](../validation/java/src/test/java/RadiusKeyAuditTest.java)
covers two prerequisite-free groups used in structure assembly. The
[integer comparator](../upstream/openchemlib/src/main/java/com/actelion/research/util/IntArrayComparator.java)
orders bond endpoints in StructureAssembler and PDBFileParser and
fragment combinations in Fragmenter3D. Enumerate every length zero
through three over signed integer extrema, −1, 0 and 1. Preorder on
the prefix tree puts each prefix before its extensions. Append null
last. Compare all 24,649 ordered pairs, including cloned equal arrays,
then insert these 157 entries into a tree in reverse order.

## Independent radius check

The [radius table](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/VDWRadii.java)
uses ångströms. The test fixes 11 pairs of independent reference values,
checks both upper bounds and preserves the exception for −1. Each getter
uses carbon for atomic numbers beyond its own table. This convention
does not extend to all call sites. BondLengthSet and BondsCalculator
also access the published arrays directly.

A separate comparison read two pinned wheels without installing them.
After building the pinned JAR, run the [comparison](../scripts/radii.py)
from the repository root with Python 3.12. This optional development
check needs network access only to fetch the wheels.

```sh
python3 -m pip download --only-binary=:all: --no-deps -d .cache/radius-wheels ase==3.26.0 mendeleev==1.1.0
python3 scripts/radii.py .cache/radius-wheels
```

The script verifies both SHA-256 values before parsing the ASE literals
and opening the element database in memory. It runs the [Java probe](../validation/regression/ElementRadii.java)
twice and requires identical output. The wheels stay outside the repository.

| Package | Wheel SHA-256 |
|---|---|
| [ASE 3.26.0](https://pypi.org/project/ase/3.26.0/) | `77fd0e609bd3868006d4bb3bb95cdc4081d9e292ac84f6c9fb564b5751d2689e` |
| [mendeleev 1.1.0](https://pypi.org/project/mendeleev/1.1.0/) | `be3f3468d444ba30d0db6eff3b0660a76637b6f34177a7c18860592fcb718a47` |

Read `ase/data/vdw_alvarez.py` in atomic-number order, skipping missing
values. All 93 assigned [Alvarez](https://doi.org/10.1039/C3DT50599E)
values through Es match the Java getter. Pm, Po, At, Rn, Fr and Ra
lack ASE entries here. No scientific expectation is assigned to their
estimates. The mendeleev van der Waals column differs for Ar, Kr and Xe
and lists Rn. Keep those data sources distinct.

For covalent radii extract `mendeleev/elements.db` and query the
[Pyykkö columns](https://mendeleev.readthedocs.io/en/stable/data.html).

```sql
SELECT atomic_number, symbol, covalent_radius_pyykko,
       covalent_radius_pyykko_double, covalent_radius_pyykko_triple
FROM elements ORDER BY atomic_number
```

Round each non-null column to the nearest picometre. For each atomic
number 1–118, compare the maximum to 100 times the decimal string from
the Java getter. All 118 match. The single-bond column differs for Ne,
Na, Ar, Cu, Zn, Kr, Ag, Cd, In, Xe, Hg, Tl, Rn and Cn. For example,
the [independent table](https://chem.libretexts.org/Ancillary_Materials/Reference/Reference_Tables/Atomic_and_Molecular_Properties/A3%3A_Covalent_Radii)
lists 67 pm and 96 pm for Ne single and double, and 112 pm and 120 pm
for Cu single and triple. The maximum rule was inferred by comparison.
It does not prescribe how to choose a scientific radius for a new model.

The original description entered in cc4c0a47 calls these single-bond
radii. The radii-001 proposal changes the description only. The
compiled VDWRadii class was byte-identical before and after the edit on
4a80692d. All three tests passed on the pin, snapshot and proposal.

## Negative controls

In separate temporary compilations, change null ordering, replace the
fallback carbon by nitrogen or reduce the Cu van der Waals radius by
0.01 Å. Each change failed exactly one intended method, respectively
orderAndPrefixes, radiusBoundaries and radiusPairs. These checks are
outside the automated mutation total. The integrated run entered all
lines and all 20 branches of the two classes. That evidence does not
resolve scientific acceptance of estimated values.

The standalone comparator rejected six temporary changes in separate
runs. Append one byte to either wheel, remove the last observation,
duplicate the second atomic number in the first row, raise the first
van der Waals value by 0.01 Å or lower the first covalent value by 0.01 Å.
