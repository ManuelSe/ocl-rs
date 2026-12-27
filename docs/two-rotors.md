# Paired two-rotor return distributions

## Prespecified development screen

Use the unchanged pin and pure random torsion selection, no cache, no
fragment optimization and 400 torsion sets per fresh generator. Collect
the first three returns before energy relaxation. Keep all five heavy
atom coordinates, atomic numbers and ten bond orders. Require a complete
chain with single bonds and finite coordinates. Treat missing returns
or degenerate projections as failures. No replacement seeds.

Use pentane CCCCC and C(CCC)C in path order 01234 and 40123. Use
1-chlorobutane CCCCCl and ClCCCC in path order 01234 and 43210.
For each path classify both consecutive four-site projections. For each
dihedral take the nearest of anti and the two signed gauche states.
Use the projected cosine below −0.5 for anti and the sign of the triple
product for the remaining states. Check the boundaries and sign with
synthetic geometry. Count exact sector ties separately. The two
projections together give nine ordered states. Test the frequency of
each state at each return position across traversals, for 54 effects.
No assumption of uniform occupancy, independence between torsions
or independence between returns is needed.

Use 8,192 blocks, each with a common nonzero seed across all four
traversals. The seed is the big-endian first six bytes of the SHA-256
of ASCII `ocl-two-rotors-v1/i`, for i from 0 through 8191. Check
uniqueness and separation from both earlier powered studies.
As in the [single-rotor study](return-transitions.md), model seed
blocks as independent draws. For differences in [−1,1], use the
two-sided Hoeffding radius sqrt(2 log(2 × 54 / 0.01) / 8192).
Require every absolute effect plus that radius strictly below 0.10.
This coarse development margin screens for traversal distortions of
ten percentage points. It does not define a release tolerance.
The simultaneous power bound at zero effects is one minus
108 exp(−8192 (0.10 − radius)² / 2). Compare two independent JVM
captures with different worker counts byte for byte. Report failures
without changing the margin or dismissing any seed.

## Observation on 2026-12-27

Both captures produced 98,304 frames. The raw files matched byte for
byte. Within each paired traversal comparison there were no sector
disagreements and no ties. All nine cells were occupied at each slot.
Counts ranged from 877 to 952 of 8,192. The simultaneous radius was
0.04762, the maximum observed absolute difference was zero and the
power bound at zero difference was 0.99858. Every one of the 54 checks
passed the prespecified screen. See the [counts](../reports/two-rotors.json).

The comparator rejected 13 damaged examples and a joint frequency
shift that leaves each one-rotor marginal unchanged. For the fixed
sample size, a count difference of 429 passed and 430 failed. Geometry
controls cover reflection, axis reversal, rigid motion, zero projection
and the signed sector boundaries.

After setup and build-java, run `python3 scripts/two_rotors.py` for a
fresh capture and `python3 scripts/test_two_rotors.py` for synthetic
controls. The initial capture used the identical probe in a scratch
directory. Its source and the JAR were checked against the recorded
digests. Both raw streams remain local. Equal sectors do not imply
identical Cartesian coordinates between traversals, realistic relative
populations, or transfer to rings, flexible branches or later returns.

## Exploratory check of complete three-return sequences

A second calculation from the plane normals gives all 54 published counts.
For both compounds, the three ordered joint states were distinct in every
block. All 9 × 8 × 7 = 504 possible ordered triples without repetition
were seen, with counts from 6 to 33. Shifting one traversal forward by a
block with wraparound gives 8,177 disagreements out of 8,192 per compound.
That control preserves the entire histogram and breaks the pairing.

Even across compounds the sector triples were identical at each seed.
The [pure random strategy](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/gen/TorsionSetStrategyRandom.java#L74)
draws discrete indices without frequency weighting and retries previously
seen sets. The same random stream can therefore lead to identical sector
choices across molecules with similar options. Different coordinates and
physical populations remain possible. Treat the block as the sample unit.
No additional independent observations or prespecified tests are claimed.

Run this separate check from the checkout root after generating the two
captures. It binds the inputs to the original graph-checked report and
uses consecutive bond vectors. Their cross products define the two plane
normals. The triple product gives the sign. Synthetic orthogonal triples
check handedness and a planar zigzag checks the anti label.

```python
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path

def cross(a, b):
    x, y, z = a
    i, j, k = b
    return y*k-z*j, z*i-x*k, x*j-y*i

def dot(a, b):
    return math.fsum(i*j for i, j in zip(a, b, strict=True))

def label(a, b, c):
    n, m = cross(a, b), cross(b, c)
    assert math.hypot(*n) > 0 and math.hypot(*m) > 0
    phi = math.degrees(math.atan2(math.hypot(*b)*dot(a, m), dot(n, m)))
    assert phi not in (-120, 0, 120)
    return 0 if abs(phi) > 120 else (1 if phi > 0 else 2)

assert label((1,0,0), (0,1,0), (0,0,1)) == 1
assert label((1,0,0), (0,1,0), (0,0,-1)) == 2
assert label((1,0,0), (0,1,0), (1,0,0)) == 0
report = json.loads(Path("reports/two-rotors.json").read_text())
paths = {"CCCCC":"01234", "C(CCC)C":"40123", "CCCCCl":"01234", "ClCCCC":"43210"}
streams = {k: [] for k in paths}
raw = Path("reports/local/two-rotors-1.txt").read_bytes()
assert sha256(raw).hexdigest() == report["raw"]
assert raw == Path("reports/local/two-rotors-2.txt").read_bytes()
lines = iter(raw.decode().splitlines())
for block in range(8192):
    seed = int(sha256(f"ocl-two-rotors-v1/{block}".encode()).hexdigest()[:12], 16)
    for name, order in paths.items():
        seq = []
        for slot in (1, 2, 3):
            f = next(lines).split()
            assert len(f) == 33 and f[:3] == [str(slot), str(seed), name]
            points = [tuple(map(float, f[i:i+3])) for i in range(4, 23, 4)]
            p = [points[int(i)] for i in order]
            edges = [tuple(v-u for u,v in zip(a,b)) for a,b in zip(p,p[1:])]
            seq.append(3*label(*edges[:3]) + label(*edges[1:]))
        streams[name].append(tuple(seq))
assert next(lines, None) is None
for cell in report["comparisons"]:
    assert cell["counts"] == [
        sum(s[cell["slot"]-1] == cell["state"] for s in streams[name])
        for name in cell["names"]
    ]
for a,b in (("CCCCC","C(CCC)C"), ("CCCCCl","ClCCCC")):
    x,y = streams[a], streams[b]
    assert x == y
    shifted = sum(s != t for s,t in zip(x, y[1:]+y[:1]))
    assert shifted > 0
    counts = Counter(x)
    print(a, len(counts), min(counts.values()), max(counts.values()),
          sum(len(set(s)) < 3 for s in x), shifted)
print("cross-compound mismatches",
      sum(s != t for s,t in zip(streams["CCCCC"], streams["CCCCCl"])))
```
