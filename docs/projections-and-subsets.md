# Projected minima and bond subsets

Run `python3 scripts/project.py test-java` to include these checks.

## Fixed coordinates

[ProjectedMinimumTest](../validation/java/src/test/java/ProjectedMinimumTest.java)
uses four noninteracting sites with a synthetic isotropic restraint per site.
For each Cartesian coordinate x and target t, the energy contribution is
(x − t)²/2. Its derivative is x − t. All components are nonzero initially.
The central difference with step 1/8 is exact for this quadratic with
the chosen integer inputs. This model exercises the optimizer interface
independently of the MMFF coefficients and internal scaling.

Enumerate all 16 subsets of fixed atoms. The projected gradient is zero
on all three coordinates of each fixed site. Every other component stays
unchanged and a second projection must have no effect. Remove the mask
and recover the full gradient. In the 15 cases with a free variable the
unconstrained coordinates reach the reference and the other coordinates
retain their initial values. Compare an explicit initial snapshot with
the callback after the minimum is committed. The existing
[initial minimum study](mmff-initial-minimum.md) handles a fully fixed system.

Read a target geometry through Sdf.getPositions, including negative
components. Its coordinates are compared directly in the file convention.
Changing the first coordinate from 1 to 9 must fail the reference check.

## Recycled bond records

[FragmentPoolTest](../validation/java/src/test/java/FragmentPoolTest.java)
uses twelve bond positions including 0, 31, 32, 63, 64, 95, 96 and 127.
Enumerate all nonempty subsets through size seven. The sum of the first
seven nontrivial binomial coefficients of order twelve is 3,301.
Check membership against sets of ordinary integer indices. A record
constructed in reverse order must be rejected as a duplicate and its
slot returned. No two surviving records may share a slot. Clearing the
list returned by a query must leave the container intact.

Clear each size twice in nonmonotone order. At each step the available
capacity is 8,192 minus the remaining distinct sets. Reuse the pool for
paths with 128, 7, 65, 32 and 127 edges. Each path contributes n single
bonds and n − 1 consecutive pairs. Extending a copy must preserve the
original. These cases exercise storage independently of connectivity
filtering and avoid exhausted capacity.
