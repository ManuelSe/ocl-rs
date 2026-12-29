# Last column in a singular value decomposition

## numerical-001

The public `NumericalRecipes.svdcmp` overwrites the input with U and
returns a vector of singular values and V. The documented product is
U diag(w) Vᵀ. For columns (0, 0) and (3, 4), the squared singular
values are the eigenvalues of diag(0, 25). The pin returns 0 and 4
and loses the first row on reconstruction. The minimum norm solution
for a right side (a, b) is (0, (3a + 4b) / 25). For (4, −3) the
reported second entry is −0.75 instead of zero.

The same [source](../upstream/openchemlib/src/main/java/com/actelion/research/util/NumericalRecipes.java#L201)
was checked on 8b796f0e, 4a80692d and 46b34fc3. The release check
also reproduced the example. No internal call to this public
decomposition was found. Other SVD classes have separate implementations.
The [JUnit characterization](../validation/java/src/test/java/SingularColumnTest.java)
keeps the observed pin and proposed outcomes separate. No accepted
reference or solver default has changed.

Cancellation runs while the loop index is below the last active column.
If the loop starts at that column, convergence is accepted without a
rotation. The isolated change e7664b4d includes the last column.
The first trial of this edit alone was rejected. It replaced an exact
zero with a small nonzero value in 12 previously passing basis solves
in the initial 655,787 matrices. Back substitution inverted it. For
example, take two copies of the row (0, 1, 1, 1) separated by two zero
rows. For the first unit right side, symmetry splits a sum of 1/2
across three entries, so each is 1/6.

The revised final rotation preserves an exact diagonal zero when its
only contribution is at most the working norm estimate times machine
epsilon. A wider trial cutoff also suppressed a genuine small column.
The regression includes a separate column of length 3.5 times machine
epsilon with each of two adjacent scales on another block. It checks
the small singular value within one unit in the last place and checks
the solution. This guard is local to the added step. At the numerical
rank boundary a small nonzero value may be real, and callers still
need to choose how to handle it.

## Reproduction

Use the comparison environment with NumPy 2.5.5, a clean pinned JAR
and a separately built candidate. Set PIN and CANDIDATE to the two
JAR paths. The [summary](../reports/svd-panel.json) includes both JAR
digests and the binary input and output digests. The combined build used
tree 55c78c9b on 46b34fc3. Temporary captures require about 1.5 GB.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONWARNINGS=error
python scripts/test_svd_panel.py
for run in first second
do
  python scripts/svd_panel.py "$PIN" "$CANDIDATE" "reports/local/svd-$run.json"
done
cmp reports/local/svd-first.json reports/local/svd-second.json
```

The [driver](../scripts/svd_panel.py) enumerates 631,301 matrices.
Entries range from −5 to 5 for 2×2, −1 to 1 for 3×3 and 4×3, and
0 to 1 for 4×4. Add 24,000 seeded dense, zero-column and low-rank
matrices, 486 power-of-two rescalings, 210,000 further dependent or
repeated-column examples and 72,000 rank-one outer products. These
are diagnostic families deliberately enriched for singularity.
Their failure fractions do not estimate real-world incidence.

The [probe](../validation/differential/SvdPanel.java) records all
factors, then solves on every unit right side. The second solve applies
a caller-side cutoff of the largest singular value times the larger
dimension times machine epsilon. The first uses the returned values
directly. For every rank-one outer product, use the Frobenius norm
as the single nonzero singular value and the transpose divided by
the squared norm as the pseudoinverse. For the other families compare
with NumPy SVD and pinv. The expected answers are computed from inputs
only.

Require nonnegative singular values, both orthogonality errors at most
1e−11, and maximum reconstruction and sorted-value errors at most
1e−11 times the maximum absolute entry. Use unit scale for a zero
matrix. Compare each complete basis solution to the reference using
relative Frobenius error below 1e−10, with unit denominator for zero.
A direct sum of squares overflowed for very large raw errors during
development. Repeating with a scaled norm and warnings promoted to
errors gave identical counts and binary digests.

| Check across 937,787 matrices | Pin failures | Combined failures | New failures |
|---|---:|---:|---:|
| Decomposition | 234,961 | 0 | 0 |
| Raw solves compared with numerical pseudoinverse | 365,040 | 252,869 | 0 |
| Solves with explicit cutoff | 232,079 | 0 | 0 |

Both complete runs agreed byte for byte. All factors and solutions for
the 516,289 inputs whose smallest independent singular value exceeded
1e−10 times the largest absolute entry were bit-identical between
builds. In separate two-row checks with one nonzero integer column,
28,144 of 30,576 solutions differed on the parent and none on the fix.

The raw comparison is diagnostic. A returned small nonzero value is
inverted by svbksb, whereas the numerical pseudoinverse may discard it.
The driver rejects any previously passing raw comparison that regresses.
It also rejects changed full-rank outputs, remaining decomposition or
cutoff failures, malformed lengths and nonfinite numbers. The
[negative controls](../scripts/test_svd_panel.py) perturb factors and
both solve modes and allow paired sign flips of singular vectors.
