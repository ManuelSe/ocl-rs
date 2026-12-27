# Column ranges and vector lengths

`ScalingTest` distinguishes the matrix overloads from the scalar
multiplication used in Lanczos. No downstream prediction claim follows
from these direct calls in the bundled Smile API.

* **rescale-001**. The JavaDoc promises [lo, hi]. Scaling rows (2,11)
  and (6,11) to [−2,6] gives (0,½) and (1,½) on all three originals.
  Map the relative position to the requested limits. A constant column
  keeps the existing midpoint convention, now 2 in this example. Before
  subtracting finite coordinates whose span overflows, halve both ends
  and the value. Test opposite input and output extremes independently.
  The corrected path covers 153 intervals using integer limits from −8
  to 8 and five exact quarter positions each. Preserve the near-zero
  threshold for negligible spreads.
* **rescale-002**. In exact arithmetic the direction of (3,4) is (0.6,0.8)
  for every positive common factor. At 2⁹⁰⁰ the original sum of squares
  overflows. At 2⁻¹⁰⁰⁰ it vanishes. The correction uses hypot for extreme
  sums and rescales finite inputs if the length itself cannot be used.
  A temporary column is needed for an overflowing matrix sum. Check the
  vector path at all 2,043 exponents −1022 through 1020, allowing one
  unit in the last place on length and 2e-16 on direction for rounding
  during normalization. Include minimum subnormals, a true overflow of
  the length, centered columns, zero columns and non-finite norm results.
  The near-zero matrix threshold and the undefined zero-vector direction
  remain unchanged. No guarantees are made for overflow of a prior mean.

The three originals fail the two corrected methods, each isolated
build fails only the other's method and the combined build passes all
five. Both examples were tested across all three originals and their
individual and combined corrections.
