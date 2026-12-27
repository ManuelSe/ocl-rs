# Docking move distributions

## Prespecified development screen

Use 65,536 seed blocks. For block i from zero, use the big-endian
integer from the first six SHA-256 bytes of ASCII `ocl-moves-v1/i`.
Reject zero, duplicates and overlap with the three conformer studies.
Treat the blocks as independent draws for the power calculation.
Within-block independence is unnecessary.

In a disposable JVM, assign each seed to LigandPose.SEED before
constructing a new pose, then call randomPerturbation once. Restore
the default on exit. Use explicit staggered ethane with heavy sites
at (0,±0.77,0) Å and a methane site at (5,0,0). No rotatable bond
is available. The proposal should be a translation, a rotation or
a no-op with probabilities 1/3 each. Normalize translations by
2 Å and exponential rotation vectors by 2/0.77 radians. Both should
lie within the unit ball. The 0.0001 radian rotation dead zone moves
probability (0.0001 × 0.77 / 2)³ / 3 to the no-op cell.

Check three branch probabilities and, for each moving branch, eight
octants and four shells of equal volume. These 24 cells use the full
block denominator. Account for the dead zone in each octant and the
innermost shell. Reject movement in both blocks at once, out-of-range
vectors and nonfinite data. Use Rodrigues rotation and translation
on the initial sites to check pose positions within 10⁻⁹ Å. Sum the
two independent carbon-pair PLP values and compare with the PLP
contribution within 10⁻⁹ score units. These allowances exceed expected
floating point error for a handful of operations at these coordinates.

Separately use the same seed in a fresh Random with MCHelper on a
pentane graph. Start both rotor coordinates at zero. Check the eight
cells formed by the two bond choices and four equal signed angular
intervals from −π to π. One selected angle must be changed. Use a
fresh stream for the MCHelper acceptance probability at a score loss
of 0.0043, one temperature unit. This last check applies to the
higher-is-better similarity rule, distinct from the engine's energy rule.

For these 36 proportions use simultaneous two-sided Hoeffding bounds
with family error 0.01. Require every absolute deviation plus
sqrt(log(72 / 0.01) / (2 × 65536)) strictly below 0.02. At the
specified probabilities a simultaneous power lower bound is one minus
72 exp(−2 × 65536 × (0.02 − radius)²). The two percentage point margin
is a development screen for a distorted proposal distribution. It has
no interpretation as affinity accuracy. Require an exact replay with
different process counts. Retain all cases including failures.

## Observation on 2026-12-27

Both independent runs gave identical raw streams. The first used two
workers and four chunks. The second used three workers and six chunks,
including a final single-seed chunk. All 36 checks passed. The largest
absolute difference was 0.002594, for the second rotor in the second
angular quarter. Adding the radius of 0.008232 gives 0.010826, below
0.02. The simultaneous power bound at zero difference was 0.99999906.
Maximum coordinate error was below 1.85 × 10⁻¹⁵ Å and the largest PLP
error was below 6.22 × 10⁻¹⁵. See the [observed counts](../reports/moves.json).

Fifteen malformed inputs were rejected. Shifting counts between
octants without changing shell or branch totals failed the two
affected comparisons. An acceptance count of 24,880 passed at the
upper boundary and one additional success failed. An explicit quarter
turn and seven points on the pair potential test the geometry and score
calculations independently.

After setup and build-java, use `python3 scripts/moves.py` to capture
again. Use `python3 scripts/test_movement_reports.py` to check both
committed summaries and synthetic controls without rerunning the
experiments. The first capture used the identical Java probe from a
scratch directory. Its source, build and JAR digests matched at start
and finish. The raw data remain local. These idealized contacts do not
establish full-search ranking, enrichment or protein binding accuracy.

## Independent rigid geometry replay

For the idealized ethane fixture, check all 28 labelled pair distances
and two signed scalar triple products per pose without using the reported
rotation, translation or score. The C–C axis separates two triangles of
hydrogens. Each hydrogen has axial offset 1.09/3 Å and radial distance
1.09 √(8/9) Å. Across triangles, the radial separation is one radius
at 60 degrees or two radii at 180 degrees. A scalar triple product
of the axial bond and two C–H vectors is the axial length times the
signed area of the projected parallelogram. The two carbon sites use
opposite axis directions.

Use the original 10⁻⁹ Å distance bound. The three bond vectors have
lengths below 2 Å. Allowing each to move by 10⁻⁹ Å changes the determinant
by at most 12 × 10⁻⁹ Å³ to first order. Use 2 × 10⁻⁸ Å³ for this separate
diagnostic. The original per-site and score requirements still apply.

The 1,835,008 distances and 131,072 triple products deviated by at most
3.11 × 10⁻¹⁵ Å and 2.89 × 10⁻¹⁵ Å³ respectively. Reflecting the final
pose preserved every distance and changed the triple products by about
2.817 Å³. Moving just one hydrogen by 0.001 Å failed the distance check.
Labels are fixed for this test. Ethane is achiral.

Run the following from the checkout root with the retained captures.
The second capture contributes only to the byte comparison.

```python
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import math

cc, ch = 1.54, 1.09
r = ch * math.sqrt(8/9)
v = cc*r*r*math.sqrt(3)/2
def distance(i, j):
    if j == 1:
        return cc
    if i < 2:
        return ch if i == (j-2)//3 else math.hypot(cc+ch/3, r)
    if (i-2)//3 == (j-2)//3:
        return math.sqrt(3)*r
    return math.hypot(cc+2*ch/3, 2*r if (i,j) in {(2,6),(3,7),(4,5)} else r)

pairs = [(i,j,distance(i,j)) for i,j in combinations(range(8),2)]
def errors(p):
    def det(i,j,k,l):
        a,b,c = [[x-y for x,y in zip(p[h], p[i])] for h in (j,k,l)]
        return sum(a[t]*(b[t-2]*c[t-1]-b[t-1]*c[t-2]) for t in range(3))
    return (max(abs(math.dist(p[i],p[j])-d) for i,j,d in pairs),
            max(abs(det(0,1,2,3)+v), abs(det(1,0,5,6)-v)))

raw = Path("reports/local/moves-1.txt").read_bytes()
assert raw == Path("reports/local/moves-2.txt").read_bytes()
assert sha256(raw).hexdigest() == json.loads(Path("reports/moves.json").read_text())["raw"]
largest = (0,0)
for n,line in enumerate(raw.splitlines(),1):
    xyz = list(map(float, line.split()[7:31]))
    assert len(xyz) == 24 and all(map(math.isfinite,xyz))
    p = [xyz[j:j+3] for j in range(0,24,3)]
    d,t = errors(p)
    assert d <= 1e-9 and t <= 2e-8
    largest = max(largest[0],d), max(largest[1],t)
assert n == 65536
mirror = errors([(-x,y,z) for x,y,z in p])
assert mirror[0] == d and mirror[1] > 2e-8
p[2][0] += 0.001
assert errors(p)[0] > 1e-9
print(n*28, n*2, largest, mirror)
```
