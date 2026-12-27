# Fused and bridged graph identities

The [generator and oracle](../scripts/bridges.py) enumerate two
degree-three atoms connected by three internally disjoint paths. Each
path length is a positive edge count. At most one has length one.
With a direct bond the two rings share that edge. Longer paths cover
bridged systems. Atoms are neutral, all bonds single and stereochemistry
unspecified. These are synthetic graph tests. No feasibility or prevalence
in actual samples is claimed.

## Reproduce

After setup and build-java run the commands from the repository root.

```sh
python3 scripts/bridges.py 7
python3 scripts/bridges.py 10 --jobs 6
```

The fast run includes all profiles through seven atoms. The scheduled
comparison uses ten atoms with two workers. The second command runs
the same full comparison locally with six workers. Allow about 1 GB for
the larger local input and paired TSV files. All inputs and outputs stay
under reports/local/bridges-N. The [full report](../reports/bridges.json)
records the pin, library and code hashes, each profile, and stream digests.

## Construction and predictions

Sort the three lengths a, b and c. There are n = a + b + c − 1 vertices.
Use each pair of C and N labels at the ends. For the remaining n − 2
vertices independently choose C, N, O or carbon-13. The two end labels
and each path in order give the input word. Use valences 4, 3, 2 and 4.
The expected number of implicit hydrogens is valence minus degree.
Every cycle consists of exactly two paths. Thus each edge and each
internal vertex is in a smallest cycle of length equal to its path
length plus the shorter remaining length. The ends lie in a cycle
of size a + b.

The [Java probe](../validation/regression/BridgeCorpus.java) builds the
graph again with atom and edge insertion reversed and endpoints swapped.
Check mapped properties and identity, decode the IDCode and check the
mapped graph again. Require two fresh JVM outputs to match byte for byte.

Only the ends have degree three. Any isomorphism must preserve them
as a pair. In either orientation, paths with the same length may be
permuted. Take the lesser of the two tuples of terminal labels and
sorted path strings, reversing all paths when exchanging the ends.
This determines a complete isomorphism class. Require a bijection with
the Java codes and disallow code reuse between profiles.

Independently enumerate the automorphisms of each unlabeled skeleton.
For each permutation count the cycles on the internal vertices. With
k cycles the number of fixed labelings is 4ᵏ times four when the ends
are fixed individually, or 4ᵏ times two when exchanged. Burnside's
lemma gives the exact number of classes as the average over the group.
Check every profile against that count.

## Results

| Maximum atoms | Labelings | Distinct classes |
|---|---:|---:|
| 7 | 20,032 | 8,274 |
| 10 | 2,936,384 | 1,178,270 |

All 32 full-run profiles agreed. Controls reject split and merged orbits,
incorrect hydrogen and ring sizes, empty identities, row loss, duplication
and order changes. Exchanging equal-length paths or reversing the full
orientation preserves a control identity. Reversing a single asymmetric
path or removing its isotope label changes it. This result does not cover
stereo, unsaturated rings, metal coordination, spiro centers or arbitrary
polycyclic systems.

## Generator and order controls

Counting classes alone would miss loss of a labeling with another
representative. The reader independently checks word length, allowed
digits at each position, strict lexical order and 4ⁿ⁻¹ words per profile.
The expected set of path lengths is derived from nested bounds on the
three lengths. Ten damaged streams are rejected, including loss or
replacement of 0010 when 0001 still represents its class on profile 122.

Every input has a third construction in addition to forward and reverse.
An inside-out Fisher–Yates shuffle uses a Java Random seeded with
3890021 plus the input line's Java hash. The atom and bond permutations
are drawn separately, then a separate bit selects each bond orientation.
The same mapped graph, ring, hydrogen and identity checks apply. Both
full runs reproduced all original per-profile input and output digests.

## Replay diagnostics on December 27

The first attempt of [run 52003990487](https://github.com/ManuelSe/ocl-rs/actions/runs/52003990487/attempts/1)
reported different output digests for profile 123. The failed job did
not save the streams, so the cause remains unresolved. The same profile
reproduced the earlier 256-row capture in 240 fresh local JVMs. A
separate stress run with different JVM compilation settings reproduced
186,880 rows. Neither result rules out an intermittent difference.

The old probe wrote data to standard output. A controlled JVM warning
added bytes to that stream even with identical chemical records. The
current probe creates a dedicated ASCII file, allowing launcher messages
to stay in the job log. Write failures propagate to the driver. The
[transport tests](../scripts/test_bridges.py) enable JVM logging on
standard output in one process and still require byte-identical files.

The comparator still fails on the first unequal replay. In a failed CI
job the bridge artifact contains one diagnostic JSON file per mismatched
profile. It gives the 1-based row, affected columns, stream hashes,
source hashes, and the first 256 bytes of each differing synthetic row
in hex. A missing side is null. The tests inject a changed IDCode, three
changed measurements, truncation and a long malformed row. They also
check removal of stale diagnostics after a clean replay.

Both complete runs at limits 7 and 10 reproduced the previous inputs,
output digests, orbit counts and mapped measurements for every profile.
Only the probe and driver hashes changed in the full report.

## Formula counts by bridge profile

The aggregate number of identities would hide an extra class in one
isotope group balanced by a missing class in another. As a separate
check, count classes by profile and by the numbers of N, O and ¹³C.
These determine the remaining carbon count. Each graph on a atoms has
a + 1 single bonds. Subtracting twice that count from the sum of neutral
valences gives 2a − 2 − N − 2O implicit hydrogens, including when a
carbon isotope is specified.

Use the cycle decomposition of each permutation of equal-length paths.
If k paths are permuted cyclically, a position returns to the same path
after k steps. When the ends are exchanged and k is odd, this maps the
position to its opposite along the path. Positions then occur in cycles
of length 2k except for a possible middle position of length k.
Otherwise all positions have cycle length k. For each cycle of width w,
multiply the counting polynomial by 1 + Nʷ + Oʷ + Iʷ where I marks ¹³C.
At the degree-three ends use only 1 + Nʷ. Average each coefficient over
the group. A fractional result fails the check.

On the smallest profile 122 the two internal positions are exchangeable.
With no N or O there is one class each with zero, one and two isotope
labels. Moving the one-label count into the zero-label cell preserves
the overall 30 classes but fails the coefficient comparison.

All 5,168 occupied profile and composition combinations agreed. Of
1,178,270 identities, 1,046,824 had at least one ¹³C label. The
hydrogen balance held on all 2,936,384 rows. These are additional
checks on the same captures. No chemical stability is inferred.

Run this Python 3.12 block with assertions enabled after the full capture.

```python
from collections import Counter
from itertools import permutations
from pathlib import Path
import hashlib, json

def multiply(poly,k,internal):
    out = Counter()
    for (n,o,i),count in poly.items():
        out[n,o,i] += count
        out[n+k,o,i] += count
        if internal:
            out[n,o+k,i] += count
            out[n,o,i+k] += count
    return out

def predict(lengths):
    total = Counter()
    size = 0
    for perm in permutations(range(3)):
        if tuple(lengths[j] for j in perm) != lengths:
            continue
        for reverse in (False,True):
            size += 1
            poly = Counter({(0,0,0):1})
            for k in ([2] if reverse else [1,1]):
                poly = multiply(poly,k,False)
            todo = set(range(3))
            while todo:
                j = todo.pop()
                m = lengths[j]-1
                k = 1
                while perm[j] in todo:
                    j = perm[j]
                    todo.remove(j)
                    k += 1
                if reverse and k%2:
                    cycles = [2*k]*(m//2) + [k]*(m%2)
                else:
                    cycles = [k]*m
                for width in cycles:
                    poly = multiply(poly,width,True)
            total.update(poly)
    assert all(v%size == 0 for v in total.values())
    return Counter({key:v//size for key,v in total.items()})

small = predict((1,2,2))
assert small[0,0,0] == small[0,0,1] == small[0,0,2] == 1
assert small[0,0,3] == 0 and sum(small.values()) == 30
shift = small.copy()
shift[0,0,1] -= 1
shift[0,0,0] += 1
assert shift != small and sum(shift.values()) == 30

folder = Path("reports/local/bridges-10")
report = json.loads(Path("reports/bridges.json").read_text())
bins = rows = classes = labelled = 0
for profile,info in report["profiles"].items():
    lengths = tuple(map(int,profile))
    atoms = sum(lengths)-1
    path = folder/(profile+"-0.tsv")
    with path.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest() == info["output"]
    codes = {}
    with path.open("rb") as f:
        for line in f:
            _,word,code,h,_,_ = line.split(b"\t")
            n,o,i = word.count(b"1"),word.count(b"2"),word.count(b"3")
            assert sum(h)-48*atoms == 2*atoms-2-n-2*o
            assert codes.setdefault(code,(n,o,i)) == (n,o,i)
            rows += 1
    counts = Counter(codes.values())
    assert counts == predict(lengths)
    bins += len(counts)
    classes += len(codes)
    labelled += sum(v for (n,o,i),v in counts.items() if i)
print(bins,rows,classes,labelled)
```
