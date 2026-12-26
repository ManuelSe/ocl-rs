# MMFF angle and out-of-plane checks

[Angle tests](../validation/java/src/test/java/MmffAngleAuditTest.java)
and [plane tests](../validation/java/src/test/java/PlaneParameterAuditTest.java)
extend [parameter row validation](mmff-panel.md) and the
[fallback checks](mmff-defaults.md). Run `python3 scripts/project.py test-java`
from the project root after setup. All inputs are synthetic. Explicit H
atoms and CIP helpers precede MMFF typing. The small rings and displaced
geometries exercise the parameter rules and derivatives without asserting
stability, fit quality or minimizer convergence.

## Angle assignment

The oracle reads the raw [MMFF94 source CSVs](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94)
for angle, bond, def and covrad. Expected neutral valences and atom types
are specified before constructing the molecular probes. C, N, O, Si, P
and S serve as centers and termini. Acyclic ends also include F, Cl, Br
and I. In four-membered rings a saturated carbon closes the opposite
side. Expect carbon types 1, 22 and 20 for acyclic, triangle and square
respectively. Check ring count and membership for every atom, including H.

Each case is evaluated in both terminal orders. Match unordered end
types in a dictionary, keeping the center fixed. Apply the same level
of equivalence to both ends. The independent row counts below refer to
one ordering per case.

| Topology | Exact | Substituted | Wildcard | Missing | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Chain | 71 | 7 | 252 | 0 | 330 |
| Triangle | 6 | 0 | 57 | 63 | 126 |
| Square | 10 | 1 | 115 | 0 | 126 |

The 63 missing entries use 60 degrees. Compare the table index and
equilibrium angle exactly. For zero or missing force constants, obtain
the two bond lengths r and s from ordinary bond rows or the covalent
radii sum less 0.085 times the absolute electronegativity difference
raised to 1.4. With angle θ in radians, the empirical constant is

`1.75 f Z₁ C₂ Z₃ exp(−2((r−s)/(r+s))²) / ((r+s) θ²)`.

The ring multiplier f is 0.05 for triangles, 0.85 for squares and 1
otherwise. The element coefficients are fixed model inputs. The
12-ulp allowance covers reassociated products, division and exponential
evaluation. A separate set of 24 carbon skeletons adds terminal
methylene double bonds at every subset of the three sites. The number
of single bonds between unsaturated sites determines all nine angle
classes. Check the associated stretch-bend classes in both directions.

For acetylene (linear) and methane (nonlinear) check 30 angles each
from 30 through 175 degrees. For the linear case use twice the squared
cosine of the half-angle. For methane expand the cubic in radians around
108.836 degrees. Multiply the angular derivative by the two unit
tangents with opposite signs divided by their respective radii. The
central gradient cancels their sum. Absolute tolerances of 5e−13 kcal/mol
and 2e−12 kcal/(mol Å) allow rounding in angular recovery, especially
within five degrees of linearity.

## Out-of-plane terms

For ten sites compare the six neighbor orders with hand-selected
outofplane rows for each of MMFF94, MMFF94s and MMFF94s+. The last two
use the same 94s coefficients. Examples include the change from −0.019
to +0.015 for the formamide nitrogen, two fluorinated wildcard cases
and a zero coefficient for ammonia. Check all 625 index tuples over
five atoms against ordered and unordered term comparisons. For eight
molecules require exactly one term per choice of displaced neighbor
at each three-coordinate site, including zero-coefficient sites. The
default overload uses the initialized MMFF94 registry.

For the gradient oracle, take perpendicular plane axes with lengths
2s and 3s. The third vector of length 4s has azimuthal direction
(u,v) = (3/5,4/5) and signed elevation χ. Energy in kcal/mol is
`143.9325 k χ²/2` with χ in radians. The first two axis endpoints
change χ only along the plane normal, by −u/(2s) and −v/(3s) per Å.
The third endpoint contributes the meridian tangent
`(−u sin χ, −v sin χ, cos χ)/(4s)`. Apply the chain rule and subtract
all three contributions at the center. Use a nonzero initial gradient
and translate the origin. Check that energy and gradient evaluation
preserve the coordinate array and that skipping hydrogen suppresses
the relevant energy detail.

The 11,340 frames span three variants, ten sites, six permutations,
three scale factors, three cyclic axis choices and seven elevations
between −60 and 60 degrees. The cosine stays at least 0.5. Absolute
bounds of 5e−14 kcal/mol and 8e−14 kcal/(mol Å) allow binary64 error
from normalization, angular conversion and accumulation on this
bounded set. Near-singular cases are tracked in [vector geometry](vector-geometry.md).

## Local evidence

With assertions enabled all eight methods passed twice on `8b796f0e`
and once on `4a80692d`. The six source CSVs match between the builds.
A pin-only JaCoCo 0.8.13 run of these tests entered 72/72 lines and
64/66 branches of OutOfPlane, 76/92 lines and 29/48 branches of
table.Angle and 39/40 lines and 36/45 branches of type.Angle. No new
discrepancy was observed. Four isolated temporary pin mutations each
failed exactly one method.

| Mutation | Rejection |
| --- | --- |
| Triangle multiplier 0.05 → 0.50 | smallRings |
| Force stretch-bend class 9 in angle class 7 | conjugatedAngles |
| Negate the first plane endpoint gradient | tiltedSites |
| Duplicate the first term in place of the third | threeTermsPerSite |
