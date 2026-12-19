# MMFF94 parameter and charge checks

[ParameterTest](../validation/java/src/test/java/ParameterTest.java) adds six
tests to [MechanicsTest](../validation/java/src/test/java/MechanicsTest.java)
on OpenChemLib 2026.12.1. Run `python3 scripts/project.py test-java` after
setup and inventory. The [charge examples](../validation/force/types.json)
use SMILES parsed without stack traces and explicit H addition. Heavy
atoms follow input order and appended H within each example are equivalent.
No conformation search or fitted reference energies enter these six tests.

## Independent constraints and model inputs

The MMFF94 typing labels and numbers are model conventions. Expected charges
are hand calculations in elementary charge units from the pinned CSV
parameters, separate from forcing conservation of the input net charge.

- Water has one OH2 (70) and two HOH (31). A transfer of 0.43 to each H
  gives oxygen −0.86. Test both bond lengths (0.969 Å) and force constants
  (7.880 mdyn/Å) under MMFF94, MMFF94s and MMFF94s+.
- Benzene has six equivalent aromatic carbons (37) with −0.15 each and
  hydrogens (5) with +0.15. The aromatic C–C parameters are 1.374 Å
  and 5.573 mdyn/Å. Cyclohexane is the nonaromatic control.
- Both acetate oxygens (32) share the formal −1 charge. Each contributes
  −0.25 after formal adjustment and −0.65 from its bond. The central
  carbon (41) receives −0.5 + 1.3 + 0.106 = 0.906. Methyl carbon (1)
  balances the 0.106 transfer. Reversing the input changes atom indices
  while preserving resonance equivalence.
- Disconnected Na+ (93) and Cl− (90) retain their integral charges.
  Implicit H in methane and unsupported helium exercise distinct failures.

## Lookup audit

Read [bci.csv](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/bci.csv)
and [pbci.csv](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/pbci.csv)
directly into dictionaries. For both possible outputs of type.Bond.getType
(0 and 1), check each unordered pair of 99 indices in both directions.
Of 9,900 keys, 495 have explicit rows. Others use the difference between
the atom parameters. Comparison is exact up to the sign of zero.
This checks lookup mechanics even for pairs with no chemical realization.

The first exhaustive check expected 498 reachable rows. Inspection found
three rows with bond code 4 for types 36, 37 and 57 paired with 58.
They are absent from the typing path. A direct query with code 4 uses the
fallback, different from the stored increment. Check all three separately.
Their intended provenance and applicability need review before inferring
any scientific correction.

## Electrostatics

Exclude one- and two-bond pairs in water. A salt pair at (0,0,0) and
(3,4,0) Å is excluded at 5 Å and included at the next representable
larger cutoff. Synthetic pair terms independently vary charge sign,
dielectric model and 1–4 scaling. These injected inputs test the kernel
without asserting that disconnected ions have a 1–4 relation.

Use E = 332.0716 q₁q₂ s / [2 (r + 0.05)ⁿ] kcal/mol at dielectric 2,
with s = 0.75 or 1 and n = 1 or 2. The radial derivative is −nE/(r+0.05).
Check opposite Cartesian gradients before and after a translated quarter
turn. Absolute 1e-12 in each quantity's units covers binary64 roundoff
in short sums and products at this scale. Also apply MechanicsTest's
central differences at 1e-5 and 1e-6 Å. Coincident centers, full parameter
provenance and experimental force-field accuracy remain outside these checks.
