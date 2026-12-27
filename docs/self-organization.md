# Self-organizer geometry and diagnostics

`SelfOrganizationTest` checks the rule list, conformer generation and strain
accounting. Each input is a short public SMILES or a constructed geometry.
The repository records the observed behavior with `PIN=true`. Three
separate proposals were checked against the pin `8b796f0e`, 2026.12.2
and comparison snapshot `4a80692d`. All await review.

## Independent controls

- A seeded in-place run must write the same coordinates as out-of-place
  generation on a fresh molecule. Recalculation on a fresh conformer
  checks total strain, the sum by rule type and the likelihood. A past
  deadline and an immediate stop both leave the input unchanged. The
  constructor with `keepHydrogen=false` removes ordinary explicit H in place.
- The plane and torsion rules on ethylbenzene can be switched independently.
  Unspecified axial chirality does not generate an axial restraint.
  Alternating heights of ±0.1 Å around a regular hexagon leave the best
  fit plane horizontal. The plane rule contributes 20 × 0.1² per atom.
  Halving the offsets reduces 1.2 to 0.3.
- With an explicit target of 1.5 Å, a 1% contraction at direct-bond
  priority 10 contributes 10⁴ × 0.01² = 1, split equally between the
  endpoints. Likelihood is 10 raised to −strain/1.36. A full step
  restores the target. Copies retain the old strains independently.
  Both range constructors are tested in their unstrained interval.
  `printStrainDetails` uses the organizer's own bond target. Its printed
  text is diagnostic only. The debug file start and end methods are
  excluded because they use a fixed personal filesystem path.
- When coordinates or the rule list are edited directly, the caller
  invalidates strain before recalculation. No new general cache contract
  is inferred from getters before an initial calculation or during
  invalidation.

## selforganizer-001 · Inverted axial penalty

For `FC=[C@@]=CCl`, the generated rule requests negative torsion.
Its own correction changes +90° to −90°, yet its penalty increases
from zero to one. The score tests for a negative torsion regardless
of which sign was requested. The proposed inequality checks the sign
requested by the rule, preserving a zero penalty for zero and NaN.
The four participating atoms each receive one quarter of a mismatch.
The central allene carbon receives none.

Both configurations are checked using automatic rule assignment and
the public constructor. The two terminal substituent vectors projected
normal to x are (1, 0) and (cos θ, −sin θ). The OCL torsion convention
then gives θ. Cases at zero and ±30°, ±90° and ±145° exercise accepted
and corrected poses on both sides of a right angle. Correctness is
measured against the requested sign, independently of conformer ranking.

## selforganizer-002 · Strain after a collision adjustment

In butane the terminal carbons are moved to a separation of √0.03 Å.
After caller invalidation, `disableCollidingTorsionRules` calculates
strain, disables the rule and perturbs the terminal coordinates.
`calculateStrain` still uses the values from before the perturbation.
On the pin with seed 123 the total remains about 1.1973 × 10¹⁶ while
the same enabled rules and final coordinates give about 1.5309 × 10⁹
after invalidation. These extreme values are a cache diagnostic,
not a physical energy estimate.

The proposal invalidates and immediately recalculates strain after
a collision, keeping the getters consistent before another explicit
calculation. This costs one extra evaluation on that path. No change
is made to the initial collision decision. A manually constructed
conformer can also reach the displacement step before any generation
method has set the random generator. The parent throws after disabling
the rule. A missing generator is now created only on that path.
The unseeded test checks the displacement bound and a fresh score
without requiring particular random coordinates. Central atoms and
a low-strain butane control remain fixed.

There are no internal callers of this public method in the inspected
tree. The six rule scoring methods do not consume the organizer's
random sequence. On the pin, the coordinate traces matched exactly
for seeds 1–30, three consecutive calls per seed with the torsion
rule re-enabled and the terminal collision restored each time.

## selforganizer-003 · Direction-dependent straight-line strain

The four carbons in `CC#CC` are arranged in order along z. Their
perpendicular displacements have signs +, −, −, + with magnitude
0.25 Å. The mean and first moment of these displacements vanish,
so the least-squares line is known analytically. At azimuth θ the
parent penalty per atom is (1 + 9 cos² θ)/16. Total strain is 2.5
at 0° and 0.25 at 90° despite a rigid rotation.

Rotational invariance determines equality of the weights. The
proposed common factor of 10 preserves the existing x coefficient.
It is a model choice, not an independently fitted parameter.
The two public ways to obtain the rule are checked at six azimuths
and after a further quarter turn about x. A half step leaves one
quarter of the original penalty. A full projection gives zero.

## Effect on generation

A local sweep on the pin used seeds 1–40 per molecule and separate
single-conformer runs. Each line below counts changes in a coordinate
checksum across 40 seeds. This is a sensitivity check. It cannot rule
out all coordinate differences. Each run also required finite coordinates
and agreement with a fresh strain calculation to 1e−12.

| Input | Axial patch | Line patch | Both |
| --- | ---: | ---: | ---: |
| `FC=[C@]=CCl` | 0 | 5 | 5 |
| `FC=[C@@]=CCl` | 18 | 0 | 18 |
| `CC#CC` | 0 | 4 | 4 |
| `CCCC` | 0 | 0 | 0 |
| `F[C@@](Cl)(Br)I` | 0 | 0 | 0 |
| `c1ccccc1` | 0 | 0 | 0 |

Both allene signs were retained throughout. The axial correction
changed the score on all 40 negative-torsion allene runs. The line
correction can affect allenes as well as alkynes since both generate
straight-line rules. Replaying old seeds may yield different selected
coordinates when a score changes.

## Verification

Compiled the tests with `javac -proc:none` and the three isolated
patches and examples with `javac --release 8`. Running
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class SelfOrganizationTest`
passed eight observations twice on the pin and once each on the
release and comparison snapshot. Corrected expectations failed
in three methods on each parent and only the two unrelated methods
on each isolated patch. All eight passed with the three patches.
The standalone examples changed from 0 then 1 to 1 then 0, from
false to true, and from 2.5 then 0.25 to 2.5 twice on each build.
On the pin, all 32 generator, fragment, geometry, ensemble and population
controls passed with each isolated patch, all three together, and
with the existing generator and fragment proposals also applied.
