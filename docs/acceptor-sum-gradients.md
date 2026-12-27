# Direction derivatives of acceptors with multiple neighbors

## phesamath-006

[AcceptorSumGradientTest](../validation/java/src/test/java/AcceptorSumGradientTest.java)
uses dimethyl ether and trimethylamine. Both points are selected by
`PharmacophoreCalculator`. In
[AcceptorPoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/AcceptorPoint.java)
the relevant branches have two neighbors with ID 0, or three neighbors.
[Carbonyl lone pairs](acceptor-gradient.md) with a nonzero ID and
[terminal acceptors](terminal-acceptor-gradients.md) have separate formulas.

### Independent geometry

Place the ether oxygen at the origin and the carbons 1 Å along
negative x and negative y. The unit bisector is (1,1,0)/√2.
For a reference along x the similarity is (2 + 1/√2)/3.
Moving the first carbon along x leaves the angle fixed. Moving it
along y by h turns the bisector by −atan(h)/2, so the derivatives
at the first carbon are 0 and 1/(6√2) per Å. The pin gives −1/3 and 0.

The test uses scale 3 and lengths 1 and 2 Å, adding a third arm at 3 Å
along negative z for the amine. These deliberately unequal lengths
test the geometry independently of equilibrium bond lengths.
For three arms, the x component of the direction at right angles
is 1/√3. Moving the first carbon by h along y changes this to
1/√(3 − 2h) to first order. The slope is 1/(3√3). Moving the second
carbon along x changes the numerator to 1 − h/2 and the denominator
to √(3 − h) to first order. The slope is −1/(3√3). Axis permutations,
arm lengths and translation invariance determine the remaining entries.
All 21 analytic components are checked against centered differences
at 1e−5 Å within 2e−10 per Å. The direct analytic tolerance is 2e−14.

### Cartesian calculation

Let uᵢ point from neighbor i to the acceptor along a bond of length Lᵢ.
The sum S of these unit vectors is itself normalized to n = S/|S|.
The method comment calls the comparison a cross product, but its
equation gives the dot product. For fixed d and weight s, differentiate
s(d·n)/3. This gives the derivative of the weighted
[PPGaussian](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/PPGaussian.java)
similarity where d·n is positive. The tests of that public score stay
on this branch. No derivative convention is inferred at the clipping
boundary or on the negative side.

The pin adds s d/3 to the acceptor and subtracts it from the neighbor
for each arm. That corresponds to a sum of unnormalized displacements.
The proposal applies the derivative of normalization twice.

1. Compute G = s[d − n(d·n)]/(3|S|).
2. For each arm, compute qᵢ = [G − uᵢ(G·uᵢ)]/Lᵢ.
3. Add qᵢ at the acceptor and subtract qᵢ at the neighbor.

This requires the input Cartesian array to contain the acceptor
and all its neighbors. Previously these branches ignored that array.
The forward direction and score are unchanged. No active calls to
this derivative were found on the pin or snapshot. The former
`EvaluableFlexibleOverlap` calls were removed in 148e9614.

### Cancellation and conditioning

If any computed length or the sum's length is zero, the proposed
derivative leaves the destination untouched. A unit direction has
no derivative there. The arbitrary x axis returned by
`Coordinates.unit()` at zero does not remedy this singularity.
Five coincident endpoints and two exactly balanced sums exercise
this choice, including three equal-length vectors with integer
components whose normalized vectors still cancel in binary64.

There is no small-length cutoff in the score. Even mathematically
balanced bonds can yield a tiny nonzero sum after rounding, so very
large or poorly conditioned derivatives remain possible. The tests
do not certify extreme magnitudes or underflow behavior.

For outward arms (1,0,0) and (−1,e,0) the derivative at the first
neighbor along z is −0.2/|S| for d = (0,0.6,0.8) and s = 0.75.
The normal direction is perpendicular to both arms and to their sum.
For e equal to 2 raised to −8, −16, −24 and −34, a displacement of
1e−5 × |S| Å keeps the angular perturbation small. Multiplication by
|S| allows comparison to −0.2 without a large absolute tolerance.
At the smallest e the unscaled derivative is about −3.44 × 10⁹ per Å.

### Reproduction and controls

- Java `Random(225)` generates 96 skew geometries for each arm count.
  With weights 0.75 and 1, each unweighted similarity exceeds 0.79.
  Centered displacements at 1e−5 and 5e−6 Å give 5,184 comparisons.
  Each is also checked at half its step. Every geometry on the pin
  has at least one component error above 1e−3. Every proposed
  derivative agrees within 2e−9 per Å, allowing for differencing
  roundoff and truncation. Controls include a spectator, prefilled
  gradient entries, coordinate preservation, zero net translation
  derivative and inverse scaling under a translated twofold dilation.
- A separate local replay selected 12 sites from `CO`, `COC`, `O1CC1`,
  `c1ccncc1`, `c1ccoc1`, `CCN(CC)CC`, `C1CCN(C)CC1`, `C1COCCN1`,
  `COC(=O)C`, `CN(C)C` and `NC` with expanded hydrogens. For each
  site, eight synthetic local frames placed successive neighbors
  1.3 Å along positive coordinate axes with independent uniform
  offsets of ±0.1 Å per component from `Random(225)`. With d =
  (−0.6,−0.8,0), s = 0.75 and both steps above, 6,960 differences
  gave a maximum error of 0.54007 per Å before and 1.71 × 10⁻¹¹
  after on all four builds.
- Offline Maven passed 18/18 tests on the pin across
  `AcceptorSumGradientTest`, `AcceptorGradientTest`,
  `TerminalAcceptorGradientTest` and `BondDirectionGradientTest`.
  JUnit Console with assertions enabled passed the five new tests
  with the corresponding observations on 8b796f0e, 2026.12.2,
  4a80692d and cumulative 3eb442f4 before and after the isolated
  change. Corrected expectations on unchanged builds failed all
  except `forwardControl`. The Java 8 ether example above printed
  the same pair of values across builds for each variant.
- Four deliberate changes to the proposed code were detected.
  Dropping the bond length divisor failed two tests, dropping the
  resultant length divisor failed three, assigning the acceptor x
  component failed two and a 1e−7 cutoff failed `almostOpposite`.

### Interaction with earlier proposals

The earlier `AcceptorGradientTest.otherBranches` records raw values.
A separate candidate expectation uses its existing signed dot-product
difference for both multi-neighbor cases. That synthetic test does
not evaluate a clipped similarity. The one-neighbor expectation
remains separate. All six application orders of phesamath-003,
phesamath-005 and phesamath-006 produce identical source.

All eight subsets of the three proposals passed 13/13 tests with
matching observations on the pin. With all corrected expectations,
omitting only the carbonyl fix failed two methods, omitting only
the terminal fix failed four, and omitting only this fix failed five.
The latter two include `otherBranches` at lines 81 and 78 respectively.
A broader pin replay passed 133/133 tests before and after this fix,
both in isolation and alongside the earlier changes. The cumulative
replay with the remaining proposals passed 46/46. The proposed change
awaits independent review.
