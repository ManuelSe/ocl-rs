# Cycle space and minimum ring sizes

The [ordered ring comparison](ring-inventory.md) found missing isometric
cycles on 86 development graphs. Two practical questions remain.
Can other listed rings generate the missing cycles by symmetric
difference? Does the ordinary ring helper miss cyclic atoms or bonds?

## Summary

Among 41,857 development graphs the raw lists fail to span the cycle
space on 36 graphs in original order and 52 in reverse. Even combining
both orders leaves 13 graphs with missing dimensions. Every deficit
occurs among the 86 graphs reaching the collection threshold.

The ordinary helper returned the correct minimum sizes and ring flags
on **every tested atom and bond** in both orders. It also agreed with
a separate RingCollection constructed with MODE_SMALL_AND_LARGE_RINGS.
The large-ring path searches for shortest rings separately. A bond
absent from every listed ring can still have a correct minimum size.

| Heavy graph sites | Tested | In a cycle | Minimum over seven |
| --- | ---: | ---: | ---: |
| Atoms | 1,095,286 | 633,687 | 11,902 |
| Bonds | 1,177,205 | 667,404 | 13,813 |

For the [raw lists](../reports/ordered-rings.json), 41,840 records had
byte-identical results on the pin and the guarded build. The 17 earlier
timeouts contribute guarded lists only. The minimum-size runs used
the unmodified pin on **all** records. The [aggregate](../reports/cycle-span.json)
separates the two populations. Each missing dimension is a linearly
independent direction unavailable from the listed cycles. A missed
bond is a cyclic edge in none of the listed cycles.

| Raw list source | Order | Graphs below full rank | Missing dimensions | Graphs missing bonds | Missed bonds |
| --- | --- | ---: | ---: | ---: | ---: |
| Pin matched | Original | 23 | 26 | 21 | 31 |
| Pin matched | Reverse | 35 | 42 | 34 | 47 |
| Pin matched | Union | 7 | 7 | 7 | 7 |
| Guard only | Original | 13 | 40 | 11 | 47 |
| Guard only | Reverse | 17 | 62 | 17 | 74 |
| Guard only | Union | 6 | 15 | 5 | 17 |

## Independent checks

Remove each heavy bond in turn. A shortest path between the endpoints
gives its minimum cycle length after adding back the bond. If there
is no path the answer is zero. An atom takes the least positive value
on its incident bonds or zero. Hydrogen positions are kept as −1.
The same result must be obtained after reversing atom insertion.

Use a spanning forest to compute the dimension as edges minus vertices
plus connected components. Each non-tree edge completes a fundamental
cycle with the tree path joining its endpoints. Their union must
reproduce exactly the cyclic bonds found by the shortest-path method.
Encode each raw cycle as an edge mask. Check even degree and measure
rank by elimination over the two-element field. Repeat in reverse
row order after projecting onto the non-tree edges. A cycle restricted
to a forest is empty, so this projection preserves rank.

Controls include a bridge joining a triangle to a square, a hydrogen,
and four two-edge paths joining the same two vertices. Two cycles on
the latter graph can cover every edge while missing a dimension.
Malformed cycles must be rejected. These are graph observations.
They do not change the documented enumeration limit or establish
chemical aromaticity.

## Local replay

Use the same projection and audited lists as in the
[ordered comparison](ring-inventory.md#reproduction) after the Java build.
The following Bash commands extract the supplementary probes from
this note. Run from the repository root with the project environment
active and keep the Java build fixed during the replay.

```sh
set -euo pipefail
work=reports/local/cycle-span
mkdir -p "$work"
input=reports/local/ccd-merged208/reference.jsonl
lists=reports/local/ordered-rings/guard.jsonl
cp=$(cat validation/java/target/cp)
sed '/^## Separate small-ring/,$d' docs/cycle-span.md | sed -n '/^```java$/,/^```$/p' | sed '1d;$d' >"$work/CcdRingSizes.java"
sed -n '/^```python$/,/^```$/p' docs/cycle-span.md | sed '1d;$d' >"$work/audit.py"
javac -proc:none -cp "$cp" -d "$work" validation/differential/CcdShortcuts.java "$work/CcdRingSizes.java"
for n in 1 2
do
  java -Xmx768m -XX:ActiveProcessorCount="$n" -cp "$work:$cp" CcdRingSizes <"$input" >"$work/sizes-$n"
  PYTHONPATH=scripts python3 "$work/audit.py" "$input" "$lists" "$work/sizes-$n" "$work/report-$n.json"
done
cmp "$work/sizes-1" "$work/sizes-2"
cmp "$work/report-1.json" "$work/report-2.json"
cmp "$work/report-1.json" reports/cycle-span.json
```

## Pinned observations

```java
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.RingCollection;
import com.actelion.research.chem.StereoMolecule;
import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.List;

/** Minimum ring sizes in projection indices. Run via the hash-checked driver. */
class CcdRingSizes {
  record Sizes(int[] atoms, int[] bonds) {}

  static Sizes project(CcdShortcuts.Input row, boolean reverse) {
    var mol = new StereoMolecule();
    int n = row.atoms().length;
    int[] map = new int[n], atom = new int[n], bond = new int[row.bonds().length];
    Arrays.fill(map, -1);
    for (int i = 0; i < n; i++) {
      int k = reverse ? n - 1 - i : i;
      var a = row.atoms()[k];
      if (a[0] == 1) continue;
      int j = mol.addAtom(a[0].intValue());
      map[k] = j;
      atom[j] = k;
      if (a[2] != null) mol.setAtomCharge(j, a[2].intValue());
    }
    for (int k = 0; k < bond.length; k++) {
      int[] pair = row.bonds()[k];
      int i = map[pair[0]], j = map[pair[1]];
      if (i < 0 || j < 0) continue;
      int type =
          switch (pair[2]) {
            case 1 -> Molecule.cBondTypeSingle;
            case 2 -> Molecule.cBondTypeDouble;
            case 3 -> Molecule.cBondTypeTriple;
            default -> throw new AssertionError("bond order");
          };
      bond[mol.addBond(i, j, type)] = k;
    }
    mol.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (mol.getAtoms() != mol.getAllAtoms() || mol.getBonds() != mol.getAllBonds())
      throw new AssertionError("unexpected hydrogen");
    var rings = new RingCollection(mol, RingCollection.MODE_SMALL_AND_LARGE_RINGS);
    mol.ensureHelperArrays(Molecule.cHelperRings);
    int[] atoms = new int[n], bonds = new int[bond.length];
    Arrays.fill(atoms, -1);
    Arrays.fill(bonds, -1);
    for (int i = 0; i < mol.getAtoms(); i++) {
      int size = rings.getAtomRingSize(i);
      if (size != mol.getAtomRingSize(i) || mol.isRingAtom(i) != (size > 0))
        throw new AssertionError(row.id() + " atom " + atom[i]);
      atoms[atom[i]] = size;
    }
    for (int i = 0; i < mol.getBonds(); i++) {
      int size = rings.getBondRingSize(i);
      if (size != mol.getBondRingSize(i) || mol.isRingBond(i) != (size > 0))
        throw new AssertionError(row.id() + " bond " + bond[i]);
      bonds[bond[i]] = size;
    }
    return new Sizes(atoms, bonds);
  }

  public static void main(String[] args) throws Exception {
    Gson gson = new Gson();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    for (String line; (line = input.readLine()) != null; ) {
      var row = gson.fromJson(line, CcdShortcuts.Input.class);
      System.out.println(gson.toJson(List.of(row.id(), project(row, false), project(row, true))));
    }
    if (System.out.checkError()) throw new AssertionError("incomplete");
  }
}
```

## Graph checks

```python
from collections import Counter, defaultdict, deque
from functools import reduce
from operator import or_, xor
from pathlib import Path
import sys

from common import jar, loads, read, require, sha, write
from ccd_shortcuts import inputs
from cycle_inventory import graph


def shortest(g, u, v):
    if u not in g or v not in g:
        return -1
    seen = {u}
    todo = deque([(u, 0)])
    while todo:
        i, depth = todo.popleft()
        for j in g[i]:
            if i == u and j == v:
                continue
            if j == v:
                return depth + 2
            if j not in seen:
                seen.add(j)
                todo.append((j, depth + 1))
    return 0

def minima(row):
    g = graph(row)
    atoms = [0 if i in g else -1 for i in range(len(row["atoms"]))]
    bonds = []
    for u, v, _ in row["bonds"]:
        length = shortest(g, u, v)
        bonds.append(length)
        if length > 0:
            for atom in (u, v):
                if not atoms[atom] or atoms[atom] > length:
                    atoms[atom] = length
    return dict(atoms=atoms, bonds=bonds)

def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def forest(g, edges):
    # Each vertex is labelled with the edge mask of its path to the root.
    path = {}
    tree = 0
    roots = 0
    for first in g:
        if first in path:
            continue
        path[first] = 0
        roots += 1
        stack = [first]
        while stack:
            u = stack.pop()
            for v in sorted(g[u]):
                if v not in path:
                    bit = edges[min(u, v), max(u, v)]
                    path[v] = path[u] | bit
                    tree |= bit
                    stack.append(v)
    chords = support = 0
    for (i, j), bit in edges.items():
        if not bit & tree:
            chords |= bit
            support |= bit | (path[i] ^ path[j])
    require(chords.bit_count() == len(edges) - len(g) + roots, "cycle dimension")
    return chords, support


def measure(row, original, reverse):
    g = graph(row)
    edges = {}
    ends = {}
    for k, (u, v, _) in enumerate(row["bonds"]):
        if u in g and v in g:
            edges[min(u, v), max(u, v)] = 1 << k
            ends[k] = (1 << u) | (1 << v)
    chords, support = forest(g, edges)

    def masks(cycles):
        data = []
        for item in cycles:
            bonds = item["bonds"]
            require(len(set(bonds)) == len(bonds) >= 3 and all(k in ends for k in bonds),
                    "invalid cycle edges")
            require(reduce(xor, (ends[k] for k in bonds)) == 0, "odd incidence")
            data.append(sum(1 << k for k in bonds))
        return data

    a, b = masks(original), masks(reverse)
    result = {}
    for name, values in (("original", a), ("reverse", b), ("union", a + b)):
        r = rank(values)
        covered = reduce(or_, values, 0)
        require(r == rank(v & chords for v in reversed(values)), "basis projection")
        require(covered & ~support == 0, "noncycle edge")
        lost = chords.bit_count() - r
        missed = (support & ~covered).bit_count()
        require(lost >= 0 and (lost or not missed), "support mismatch")
        result[name] = dict(deficit=lost, missed=missed)
    return dict(dimension=chords.bit_count(), cyclic=support.bit_count(), **result), support



def controls():
    # A triangle joined by a bridge to a square, with one hydrogen.
    pairs = [(0,1), (1,2), (2,0), (2,3), (3,4), (4,5), (5,6), (6,3), (6,7)]
    row = dict(atoms=[[6]]*7 + [[1]], bonds=[(i,j,1) for i,j in pairs])
    a, b = [{"bonds":[0,1,2]}], [{"bonds":[4,5,6,7]}]
    observed, _ = measure(row, a, b)
    require(observed["original"] == dict(deficit=1, missed=4), "square")
    require(observed["reverse"] == dict(deficit=1, missed=3), "triangle")
    require(observed["union"] == dict(deficit=0, missed=0), "union")
    require(minima(row) == dict(atoms=[3,3,3,4,4,4,4,-1],
                                bonds=[3,3,3,0,4,4,4,4,-1]), "bridge")
    for bad in ([0,1,3], [0,1,1], [0,1,8]):
        try:
            measure(row, [{"bonds":bad}], b)
        except ValueError:
            continue
        raise ValueError("invalid cycle accepted")

    # Four two-edge paths between poles. Two disjoint pairs of paths
    # cover every edge but do not span the three independent cycles.
    row = dict(atoms=[[6]]*6, bonds=[(i,j,1) for i in range(2,6) for j in (0,1)])
    pair = [{"bonds":[0,1,2,3]}, {"bonds":[4,5,6,7]}]
    result, _ = measure(row, pair, [{"bonds":[0,1,4,5]}])
    require(result["original"] == dict(deficit=1, missed=0), "all edges")
    require(result["union"] == dict(deficit=0, missed=0), "three dimensions")
    require(rank([3,5,6]) == 2, "dependent set")


def analyze(source, capture, sizes):
    manifest = read("reports/ordered-rings.json")
    ids = inputs(source)
    require(sha(jar) == manifest["library"] and sha(capture) == manifest["capture"]
            and sha(source) == manifest["source"], "digest")
    omitted = set(manifest["omittedOnPin"])
    totals = Counter()
    stats = {origin: {order: Counter() for order in ("original", "reverse", "union")}
             for origin in ("pinMatched", "guardOnly")}
    with source.open() as rows, capture.open() as lists, sizes.open() as measurements:
        for key, raw, line, measured in zip(ids, rows, lists, measurements, strict=True):
            row = loads(raw)
            name, a, b = loads(line)
            label, forward, backward = loads(measured)
            require(name == row["id"] == label == key, "identity")
            expected = minima(row)
            require(forward == expected == backward, "minimum " + key)
            result, support = measure(row, a, b)
            require(support == sum(1 << i for i,v in enumerate(expected["bonds"]) if v > 0),
                    "cyclic support")
            totals.update(records=1, dimension=result["dimension"],
                          threshold=int(max(len(a), len(b)) >= 1024))
            for kind, values in expected.items():
                totals[kind] += sum(i >= 0 for i in values)
                totals[kind + "Cyclic"] += sum(i > 0 for i in values)
                totals[kind + "Large"] += sum(i > 7 for i in values)
            group = stats["guardOnly" if key in omitted else "pinMatched"]
            for order, counts in group.items():
                deficit, missed = result[order]["deficit"], result[order]["missed"]
                require(not deficit or max(len(a),len(b)) >= 1024, "below threshold")
                counts.update(records=1, deficit=deficit, missed=missed,
                              deficientGraphs=int(deficit > 0), missedGraphs=int(missed > 0))
    return dict(totals=totals, stats=stats, source=sha(source), capture=sha(capture),
                sizes=sha(sizes), jar=sha(jar), probe=sha(Path(__file__).with_name("CcdRingSizes.java")),
                comparator=sha(__file__))


if __name__ == "__main__":
    controls()
    source, capture, sizes, result = map(Path, sys.argv[1:])
    report = analyze(source, capture, sizes)
    print(report["totals"])
    write(result, report)
```

## Separate small-ring flag check · ring-006

The ordinary isRingBond result and minimum size were correct even
where the separate isSmallRingBond flag was false for a triangle.
Both orders of five development records contributed 32 flag mismatches
on 26 distinct bonds. The counts across orders were 9UK (3), OSW (7),
OY5 (12), OY8 (9) and UZC (1). No atom flag differed. This result
uses the normal seven-atom threshold on the unchanged pin. It is
independent of the list comparison with a maximum size of 100.

To reproduce, in the Java probe above, immediately before assigning
the size to each output array, report indices satisfying the following
conditions in the respective loops. Preserve projection indices and
count both input orders. The size oracle above is independent of the
small-ring flag.

```java
if (mol.isSmallRingAtom(i) != (size > 0 && size <= 7))
  System.err.println(row.id() + " atom " + atom[i]);
```

```java
if (mol.isSmallRingBond(i) != (size > 0 && size <= 7))
  System.err.println(row.id() + " bond " + bond[i]);
```

A reduced example fills the collection with a seven-vertex complete
graph. The test bond is in a disconnected component and belongs to
triangles 7–9–10 and 7–9–11. The first component is a stress fixture
without a chemical interpretation.

```java
StereoMolecule m = new StereoMolecule();
for (int i = 0; i < 12; i++)
    m.addAtom(i < 7 ? 5 : 6);
for (int i = 0; i < 7; i++)
    for (int j = 0; j < i; j++)
        m.addBond(j, i, Molecule.cBondTypeSingle);

int[][] edges = {{7,8}, {7,9}, {7,10}, {8,10}, {9,10},
                 {7,11}, {8,11}, {9,11}};
for (int[] edge : edges)
    m.addBond(edge[0], edge[1], Molecule.cBondTypeSingle);
m.ensureHelperArrays(Molecule.cHelperRings);
int b = m.getBond(7, 9);
System.out.println(m.getBondRingSize(b) + " " + m.isSmallRingBond(b));
```

The pin and review parent 4a80692d printed `3 false`. The isolated
correction and combined proposal tree printed `3 true`. The public
method documents a cutoff of seven. In ExtendedMolecule.findRings
the small-ring flags are populated from the capped list, even where
the separate shortest-ring search has found additional small rings.
The proposal supplements the flags from those known sizes at the
threshold. Enumeration, aromaticity and crossed bond handling are
unchanged. The separate simple-only mode cannot supply a missing
size from the large-ring search. Use cHelperRings as documented.

The correction passed fresh, neighbour, simple-ring, ring and CIP
preparations followed by full ring helpers. A control without the
dense component, an eight-membered ring and a pendant bond passed
on both builds. The review parent reproduced all 32 discrepancies.
On both the isolated and combined builds all flags matched and the
two-order minimum-size output remained byte-identical. These checks
do not cover every downstream use of the changed flags.

A supplementary sweep starting with levels 0, 1, 3, 7, 15, 31, 63,
95 and 255 followed by cHelperRings reproduced the false flag on
4a80692d in all nine cases. The isolated fix and combined tree
6118389b returned true for all nine. The [test](../validation/java/src/test/java/SmallRingLimitTest.java)
keeps five representative histories and records the false flag on
the original library. The separate expectations patch requires true.

For an additional ordering check use SmallRingLimitTest.graph with
complete component sizes 0, 6, 7 and 8. For each size start a fresh
java.util.Random with each seed from 1 through 256. Shuffle the atom
table, then the bond table using the same generator. For each table,
descend from its last index i to 1, swapping i with nextInt(i+1)
unless the positions coincide. After cHelperRings every edge has a
triangle witness and must have minimum size three and both ring flags.

| Complete component | Bond checks | Parent missing flags | Affected permutations | Isolated and combined misses |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 2,048 | 0 | 0 | 0 |
| 6 | 5,888 | 0 | 0 | 0 |
| 7 | 7,424 | 152 | 112 | 0 |
| 8 | 9,216 | 196 | 128 | 0 |

All three builds retained every ordinary ring flag and minimum size.
Every missing small-ring flag was observed at the collection limit.
The complete graphs are stress fixtures only.
