# Globularity and topological surface estimates

## Geometry and sampling

`GlobularityGeometryTest` extends the [prediction controls](prediction-audit.md).
The earlier point and line discrepancy was handled in PR 215. The tests here
do not depend on the sign or orientation of an individual SVD axis.

- The four corners (±2, ±1.5, ±h) with the third sign given by the product
  of the first two signs, plus a central atom, give orthogonal centered
  columns. The unscaled scatter eigenvalues are 16, 9 and 4h². The expected
  span ratio is h/2. The test uses four heights and three scales after an
  exact rational rotation and translation. It checks pair distances,
  centering, a second assessment, and a separate cyclic Jacobi calculation
  on the coordinate columns. The synthetic coordinates serve as algebraic
  fixtures, without a bond length or energy interpretation.
- The ensemble is an arithmetic mean over the supplied poses, including
  duplicate entries in a set without a descriptor helper. Ratios 0, 1/8,
  1/8 and 1/2 average to 3/16 in both orders despite unequal assigned
  energies. The conformers are centered and rotated in place.
- A second cloud has eight corners (±2, ±1.5, ±0.5) and two axial points
  (0, 0, ±2.5). Scatter eigenvalues are 32, 18 and 14.5. The corresponding
  spans are 4, 3 and 5. **The ratio is 1.25.** Ordering axes by variance
  need not order their spans. Clamping this value or reordering the spans
  would redefine the model. No change is proposed.
- The public molecule overload uses likely-random generation without
  minimization and seed zero. That seed requests a fresh random stream.
  The zero cap gives NaN. Nitrogen, carbon dioxide and water have at most
  three coordinates after adding H, so their centered cloud has rank at most
  two. The salt control uses the largest fragment. A generated methane or
  chiral bromochlorofluoromethane has five coordinates including H.
  The input graph, atom count and coordinates are checked separately.
- For n centered points with nonzero first span, the third span squared
  is at most twice the sum of squared third-axis coordinates. That sum
  cannot exceed the first-axis sum. By the variance bound for an interval,
  the latter is at most n times the squared first span divided by four.
  Thus the ratio is at most √(n/2). The public stochastic checks use rank
  and this bound instead of a particular generated score.
- Pentane and bromochlorofluoromethane use explicit seeds 12345 and 91,
  each repeated with a cap of seven. The mean for the actual retained poses
  must match the independent Jacobi calculation and repeat within a build.
  Cross-version equality of the generated poses is not assumed. See
  [conformer indexing](conformer-index.md). The absolute 1e-11 tolerance
  allows double precision rotation and summation errors on these small,
  separated-axis fixtures. No unique orientation is required at a tie.

## Surface model scope

`SurfaceIncrementTest` and `BoronSurfaceTest` check all 20 nonpolar classes
and selected polar environments using hand assignments and the coefficients
of the named models. The total area predictor uses a regression trained on
estimates with a 1.4 Å solvent probe. It operates on atom types. Changing
the z coordinates leaves the sum unchanged. The separate TPSA model uses
different increments. These arithmetic checks do not establish accuracy
against measured exposure. Four float ulps allow the short grouped sums
to round at individual additions.

For tetrabutylammonium the nonpolar contribution is 12 × 13.76 + 4 × 19.01.
The nitrogen contributes −7.62 in the regression and zero in the TPSA model.
This gives a negative relative polar fraction. The signed coefficient is
explicit in the model. Neither clipping nor a retraining change is proposed.

## surfacearea-001

In standardized methylborane the boron has one carbon neighbor and two
hydrogens. The methyl contribution is 19.01 Å² and BH2 contributes
20.62 Å². Substituting D or T preserves the topology and the model has
no isotope-specific coefficients. The pin counts these retained hydrogens
in `getConnAtoms`. One isotope moves boron into the unrecognized bucket
and two select the three-neighbor increment of 7.85. The expected 39.63
thus becomes 19.01 or 26.86. This persists after IDCode and V2000
round trips with isotope counts checked.

The proposed fix counts only non-hydrogen neighbors for each boron class.
Charge, pi criteria and increments stay unchanged. Implicit and explicit
ordinary H, trimethylborane, tetrafluoroborate, a hydroxyl example and
unsupported environments check class boundaries. Hydrogen isotope controls
on C, N, O, S and P preserve both polar estimates and the nonpolar sum.
Only the public predictor was identified as a consumer in the pinned tree.
This check concerns internal type consistency, including small structures
outside the training mass range.

## Verification

- `Evidence` resolved 50 distinct signatures in 15 parameterless methods.
  `Challenge` passed all 15 with assertions enabled on pin 8b796f0e twice,
  release fca222ea, parent 4a80692d and union26 on 9056324c. Eight extra
  fresh JVM runs passed all 48 geometry checks.
- Three scratch expectation mutations failed as intended, changing the
  longest span denominator, capping 1.25 at one and changing the mean.
  Separately, the proposed boron expectations failed three tests on the
  pristine parent. The tracked PIN branches retain the observations.
- The isolated patch applied with zero fuzz and compiled with
  `javac --release 8`. All 15 passed on all four corrected builds.
  The draft example was checked before and after on each. The corrected
  pin passed 132 previous tests selected by
  `(Conformer.*|Prediction.*|.*Property.*|GenerationLimit|.*Isotop.*|Mmp.*)Test`.
  The proposal awaits independent review.
