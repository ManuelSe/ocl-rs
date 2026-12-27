# Distance rules and conformer scores

`DistanceRulesTest` exercises the distance rule and accumulated conformer
scores independently of a successful geometry search. The repository
keeps the pin observations with `PIN=true`. Three local proposals for
`DistanceRule` were checked on `8b796f0e`, 2026.12.2 and `4a80692d`.
All await review. The companion [self-organizer checks](self-organization.md)
cover generation, cancellation, strain copying and other rule types.

## Geometry and score controls

The tests construct the actual rules with ring, parity and CIP helpers
available. The diagnostic atom list identifies each unordered pair,
so no private reflection or incidental rule-list index is needed.
The direct constructors also allow fixed targets and bounded intervals,
with optional neighbours excluded from movement. The no-argument
constructor produces an internal placeholder which is skipped during
rule collection. It has no valid endpoints for evaluation.

The geometry checks use the following zero-based rows of the pinned
`bondLengthData.txt`. The [bond table checks](bond-length-set.md) describe
the code for each environment. These lengths are provisional reference
parameters, not independent experimental measurements.

| Environment | Row | Length in Å |
| --- | ---: | ---: |
| Ethane | 4937 | 1.5229 |
| End to internal saturated carbon | 4938 | 1.5076 |
| Internal saturated pair | 4977 | 1.5199 |
| Methyl to alkene carbon | 4941 | 1.4936 |
| Methyl to alkyne carbon | 4943 | 1.4493 |
| Butene double bond | 5941 | 1.3291 |
| Substituted allene double bond | 5943 | 1.3021 |
| Butyne triple bond | 6166 | 1.1979 |

The model's 109.47° and 120° angles are converted with float arithmetic.
The independent distances are evaluated in double precision. For equal
legs of length L, the two-bond chord is 2L sin(θ/2). The projected
terminal offsets for cis and trans alkenes cancel or add respectively.
For allenes the offsets are perpendicular. A straight alkyne gives the
sum of its three bond lengths. The butane interval uses the documented
gauche and anti geometry, retaining the code's rounded sine 0.866.
The long-chain upper bound uses the first chord plus the remaining
bond lengths. Partial and full steps from both sides of the target
are checked within 1e−12 Å. Central atoms remain fixed, and side
groups follow their moving attachment.

A separate three-carbon fixture contracts two 1 Å targets and their
2 Å span by 1%. At priorities 10 and 5 the quadratic weights are
10,000 and 8,000. This gives 1 + 1 + 0.8, split over atoms as
0.9, 1 and 0.9. Disabling the span and then all rules gives 2 and 0.
The caller invalidates before recalculation. The used flag, a stored
torsion, score by rule, atom contributions and 10 raised to −strain/1.36
are checked across copying and independent edits. For a bounded pair,
2.5 Å against a maximum of 2 gives 4,000 × 0.2² = 160. The diagnostic
`printStrain` call is exercised without treating formatting as a
scientific contract.

## selforganizer-004 · Repulsion and atom order

For `C.O` and `O.C` at 3 Å, only the order of the atoms changes.
The parent gives 2.823175 and 2.733734. The radius expression is
1.02r₁ + r₂. Reversing the order changes which radius is scaled.
For an effective contact distance R, the independent score is
max(0, 2q(q − 1)), with q = (R/d)⁶. The input radii from the
pinned `VDWRadii` are C 1.77, O 1.50, F 1.46 and Cl 1.82 Å.

Symmetry alone does not fix the scale. The proposal uses 1.02(r₁ + r₂),
matching the existing cutoff multiplier on the radius sum for
disconnected atoms and the stated intention to increase the radii.
Both orders then give 3.356903. The change also increases some
equal-element penalties. Controls include C/C, O/O, both Cl/F orders
and distances bracketing the cutoff. The geometric lower bound for
movement and custom distance intervals remain unchanged.

## selforganizer-005 · First bond on a path

Hexane is numbered 0–1–2–3–5–4. The selected pair 5 and 0 is four
bonds apart. The first step towards 0 is through 3. If the bond to 4
is added first, the search queue starts with 4 and the parent excludes
4 from movement. The whole branch through 3, including 0, moves with
5. The intended movement of 0 is cancelled. A full step from 2 Å
towards 3.54 Å then reaches 2.77 Å, and the side bond to 4 is distorted.

The proposal stores the first step for each vertex along the path
chosen by the existing breadth-first search. That costs one temporary
integer per atom during the search. It does not change path selection,
bounds or the handling of equal-length alternative paths in rings.
Both insertion orders, lower and upper bounds, and half and full
steps check every displacement, including the unchanged components.

## selforganizer-006 · Coincident coordinates

At exactly zero separation, the two problems can be isolated.
The correction divides by zero and reports success despite writing
nonfinite coordinates. The van der Waals score subtracts infinity
from infinity, yielding NaN. That value is skipped when positive
strain is distributed to atoms. For unbonded carbon the total then
appears to be zero with a likelihood of one.

| Guards enabled | Total strain | Likelihood | Displacement reported | Coordinates finite |
| --- | ---: | ---: | --- | --- |
| Neither | 0 | 1 | yes | no |
| Movement only | 0 | 1 | no | yes |
| Scoring only | +∞ | 0 | yes | no |
| Both | +∞ | 0 | no | yes |

When the measured distance is zero, including squared-length
underflow, the proposal leaves the coordinates alone and returns
false. No direction is invented. An infinite inverse sixth power
returns positive infinity, consistent with the existing overflow
at 1e−30 Å. The normal finite scoring expression is retained.
A fixed bond still has its finite penalty of 10,000 at zero distance.
The controls also include the smallest positive double and 1e−80 Å.

In separate JVMs with `KEEP_INITIAL_COORDINATES=true`, seed 123 and
all coordinates set to zero after constructing the organizer, the
parent returned NaN coordinates with zero strain for `CC`, `C.C`,
`C.O` and `CCC`. With this patch alone the existing escape step
separated the disconnected pairs. The bonded examples remained
overlapped with finite coordinates and strains 10,000 and 28,000.
This is a limitation of declining a directionless displacement.
With the default initial randomization the same four controls were
unchanged by this patch.

## Sensitivity of seeded generation

On the pin, 20 seeds each were used with `CC`, `CCC`, `CCCC`, `CCCCC`,
`CCCCCC`, `CC(C)CCCO`, `CCOC(=O)NCC`, `CC#CC`, `c1ccccc1`,
`C1CCCCC1`, `F[C@@](Cl)(Br)I` and `C.O`. A second panel swapped
atom 1 with the last atom before generation in the C₅ through C₈
linear alkanes, `CC(C)CCCO` and `CCOC(=O)NCC`. This puts internal
atoms later in the ordering. Comparisons use the same input order
and seed on both sides. Every run required finite coordinates and
agreement with a fresh strain calculation within 1e−12.

| Patch | Changed scores of 240 | Changed poses of 240 | Changed scores of 120 reordered | Changed poses of 120 reordered |
| --- | ---: | ---: | ---: | ---: |
| 004 | 61 | 12 | 49 | 10 |
| 005 | 0 | 0 | 81 | 84 |
| 004 and 005 | 61 | 12 | 88 | 87 |

A pose change means that at least one coordinate changed in round-trip
double text. These counts show sensitivity of the search. They make
no claim about which sampled pose is physically preferred.

## Verification

Tests were compiled with `javac -proc:none`, patches and examples with
`javac --release 8`. Running
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class DistanceRulesTest`
passed seven observations twice on the pin and once on each comparison
build. The separate corrected suite failed in three methods on every
parent, the two remaining methods on each isolated patch and none
with all three applied. The three Java examples were run on each parent,
its isolated fix and all three fixes. The 40 previous self-organization,
fragment, generator, ensemble and population tests passed on each
isolated pin patch and all three together.
All 47 passed with these three changes, the three earlier organizer
proposals and the existing fragment and generator proposals together.
