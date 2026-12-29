# Cartesian derivatives in docking

[DockCartesianTest](../validation/java/src/test/java/DockCartesianTest.java)
characterizes the pin. Run `python3 scripts/project.py test-java`.
In a separate copy, setting `PIN = false` requires the full derivative
in the one regression, `strainDerivative`. The analytical energy,
numerical derivatives and three control tests stay the same.

## docking-015 · S2 · A proposed

Above their strict strain cutoffs, ChemPLP (10 kcal/mol) and IdoScore
(20 kcal/mol) add the full MMFF energy difference from the supplied
reference. Both then call `addGradient`, which uses the scaling in
`ForceFieldMMFF94.updateGradient`. A factor of 0.1 is applied even at
modest gradients. For larger gradients the factor is reduced further.
The returned scale was corrected in #246. Docking never consumes it.
LigandPose projects the resulting sum for L-BFGS and the line search.
No inverse scaling is applied, and scaling the sum would also change
the unrelated contact terms.

For the isolated Cl–Cl [bond](mmff-defaults.md), let x be the extension
from 2.02 Å and K = 143.9325 × 3.1994717960125834 / 2. With zero reference
energy the single stretch term and its derivative are

```text
E(x) = K x² (1 − 2x + 7x²/3)       kcal/mol
E′(x) = K x (2 − 6x + 28x²/3)      kcal/mol/Å
```

Both atom derivatives are checked with steps of 0.00001 and 0.000001 Å,
including equal and opposite increments on a nonzero accumulator.
At extensions 0.32, 0.45, 0.50, −0.30 and 0.97 Å the MMFF scale factors
are respectively 0.1, 0.01, 0.01, 0.01 and 0.005. At 0.32 only ChemPLP
includes strain. At 0.50 both return 1.535027 for the second chlorine's
x component while the derivative is 153.502658. Four near-equilibrium
controls per scorer stay below both cutoffs.

A methane carbon at −1.94 Å and chlorines at 0 and 1.72 Å give a
ChemPLP contact slope of −20/3.4 on the first chlorine. The second
contact lies on the flat segment. The total x derivative on the first
chlorine is +314.631197 in score units per Å. The pin returns −2.677217.
This deliberately severe compression demonstrates a sign reversal.

A separate reachability check generates butane with seed 12345 and
uses DockingEngine.calculateMinConformerEnergy as the reference.
Eleven torsion states from −0.38 to +0.38 radians activate ChemPLP
strain without manually stretching bonds. The Cartesian derivative
is projected onto the central difference of the coordinates to isolate
it from the independent axis normalization issue in docking-007.
The projection is one tenth of the score difference quotient.
On 4a80692d at 0.11 rad the projection was −0.636953 and the numerical
derivative −6.369533 kcal/mol/rad. With docking-015 both give −6.369533.
On a combined build including docking-007, LigandPose itself at 0.11 rad
gives −0.626763 against −6.267634 kcal/mol/rad. With docking-015 both
give −6.267634. These states remain below IdoScore's cutoff.

## Controls and compatibility

ChemPLP state reuse checks reference replacement, clearing constraints,
candidate identity and score reporting. REPTerm is checked at 20 positions
against the two lines joining (0, 20), (3.2, 0.05), (5, 0) and zero beyond.
Finite differences exclude knots. At each knot the implementation's
one-sided convention is recorded. No derivative is assumed at a jump.

The proposed public MMFF method exposes additive raw derivatives across
the package boundary. The existing scaled methods and standalone
minimization are retained. Fixed-state scores and thresholds are unchanged.
Optimization trajectories, convergence and rankings can change for
active strain. No improvement in binding prediction is inferred.

JUnit Console with assertions enabled passed 4/4 characterization tests
twice on 8b796f0e and once each on 2026.12.2, 4a80692d and the combined
build f0508a6e. The full-derivative copy failed only strainDerivative on
all four. With the three edited classes compiled using javac --release 8,
4/4 passed on the pin, 4a80692d and the combined build. On the pin with
the candidate, 106 existing tests matching the following filter passed.

```text
--include-classname='(Dock.*|Mmff.*|ForceField.*|Ido.*|Metal.*|LigandStrain.*)Test'
```

The upstream finding is pending external review. This is separate from
the stale reporting coordinates in [docking-013](docking-strain.md).
