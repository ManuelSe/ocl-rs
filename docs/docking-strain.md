# Reporting strain before and after scoring

[DockingStrainTest](../validation/java/src/test/java/DockingStrainTest.java)
isolates **docking-013** on the pinned ChemPLP implementation. Run
`python3 scripts/project.py test-java`. Reporting uses the backing
molecule. Scoring calls `Conformer.toMolecule()`, copying the pose
back to that molecule. The same report can therefore change after
scoring with no change to the state. The candidate uses
`toMolecule(null)` for a separate copy in the report only.

## Independent energy

For Cl–Cl the [bond panel](mmff-defaults.md) gives a reference length
of 2.02 Å and force constant 3.1994717960125834. With no receptor,
no other internal term, zero reference energy and extension d in Å,
the stretch term in kcal/mol is

```text
0.5 × 143.9325 × k × (d² − 2d³ + 7d⁴/3).
```

The contribution above the 10 kcal/mol cutoff is 11.1219657536 at
d = 0.40. The pin gives zero until scoring, then the computed excess.
The report must leave both molecules where they were. Scoring itself
keeps the established subtraction of the full energy difference.
The score-first control covers compression, equilibrium, short and
long extensions and a return to equilibrium.

## Torsion and state changes

Rotate explicit butane using the public state setter and compare a fresh
MMFF94S+ field set to the current Cartesian vector, dielectric constant
80, with the reported strain. Repeat with an explicit methane receptor.
An eclipsed pose activates the penalty. Returning to anti removes it.
The pin retains the previously scored contribution. A sweep through
25 angles checks both scoring formulas and the Cartesian vector.
This second energy path shares the Java force field and checks state
consistency. The chlorine calculation supplies the independent control.

Use a cache-free generator for the initial pose. Shared cache history
changed the starting geometry in a preliminary repeated-construction
test. The fixed seed, generator mode and use of the docking reference
energy are explicit. No cached observations have been promoted.

The four methods with each set of expectations ran on three unchanged
builds, the isolated patch and the combined candidate. All ten runs
matched the expected outcomes. The two score-first controls passed
throughout. The chlorine example printed 0.000 then 11.122 on all
three parents, and 11.122 twice with the change.
