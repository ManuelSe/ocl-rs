# Reading the NCI bonds directly

All 4,999 development strings use upper-case atom symbols and integer
bond orders. This permits a limited independent check without a choice
of aromaticity model. Follow the written order, restoring the preceding
atom after each branch. Pair each ring label with its next occurrence
and retain an explicit order on either end. Unmarked connections have
order one. Count a bracket hydrogen as part of the atom specification,
without testing hydrogen count. No standalone hydrogen occurs.

| Field checked on every record | Count | Differences |
| --- | ---: | ---: |
| Atomic number and formal charge by input position | 82,157 | 0 |
| Undirected endpoints with written bond order | 84,488 | 0 |

The pinned Java parser, Indigo and unsanitized RDKit agreed with this
reading on both fields. This includes the [eight disputed records](nci-readers.md).
None of those disagreements requires a lost bond or a changed charge
to explain it. Whether those valences are chemically appropriate remains
open. The check does not test sanitizer output, stereo, aromaticity,
radical assignment or the graph after an IDCode round trip.

## Replay

Use the [same local NCI inputs and versions](nci-readers.md#local-replay)
after the Java build. The following command extracts the two short
probes from this document. It keeps all molecule data local. The
Python check ties the two Java runs to the existing inspection codes
and checks for missing or duplicated records. Use Bash from the root.

```sh
set -euo pipefail
work=reports/local/nci/edges
mkdir -p "$work"
jar=.cache/source/target/openchemlib-2026.12.1.jar
sed -n '/^```java$/,/^```$/p' docs/nci-edges.md | sed '1d;$d' >"$work/NciEdges.java"
sed -n '/^```python$/,/^```$/p' docs/nci-edges.md | sed '1d;$d' >"$work/check.py"
javac -proc:none -cp "$jar" -d "$work" "$work/NciEdges.java"
java -XX:ActiveProcessorCount=1 -cp "$work:$jar" NciEdges <reports/local/nci/first_5K.smi >"$work/edges1"
tac reports/local/nci/first_5K.smi | java -XX:ActiveProcessorCount=2 -cp "$work:$jar" NciEdges >"$work/edges2"
python3 "$work/check.py"
```

## Java observation

```java
import com.actelion.research.chem.*;
import java.io.*;

class NciEdges {
  public static void main(String[] args) throws Exception {
    var input = new BufferedReader(new InputStreamReader(System.in));
    for (String line; (line = input.readLine()) != null;) {
      String[] fields = line.split("\\s+");
      var m = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES).parseMolecule(fields[0]);
      m.ensureHelperArrays(Molecule.cHelperRings);
      StringBuilder row = new StringBuilder(fields[1]).append(" ").append(m.getIDCode());
      for (int i = 0; i < m.getAllAtoms(); i++)
        row.append(" ").append(m.getAtomicNo(i)).append(":").append(m.getAtomCharge(i));
      row.append(" |");
      for (int i = 0; i < m.getAllBonds(); i++) {
        int a = m.getBondAtom(0, i), b = m.getBondAtom(1, i);
        row.append(" ").append(Math.min(a,b)).append(":").append(Math.max(a,b))
            .append(":").append(m.getBondOrder(i));
      }
      System.out.println(row);
    }
  }
}
```

## Independent reading and comparison

Only the syntax in this frozen sample is supported. Hand-drawn examples
check branch attachment, a separated salt and ring closure numbering.
Controls vary atom type, charge, connectivity, order and fragmentation.

```python
import hashlib, json, re
from collections import Counter
from pathlib import Path
from rdkit import Chem, rdBase
from indigo import Indigo

if not __debug__:
    raise RuntimeError("Assertions required")
data = Path("reports/local/nci")
work = Path(__file__).parent
source = (data / "first_5K.smi").read_bytes()
manifest = json.loads(Path("reports/nci.json").read_text())
assert hashlib.sha256(source).hexdigest() == manifest["input"]
assert manifest["pin"] == "8b796f0e9e24d0e216baf42419806ed62f863ccf"
elements = ("_ H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
            "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs "
            "Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb "
            "Bi Po At Rn Fr Ra Ac Th").split()

def trace(text):
    tokens = re.findall(r"\[[^\]]+\]|Cl|Br|[BCNOPSFI]|%\d\d|[0-9().=#-]", text)
    assert "".join(tokens) == text
    atoms, edges, branches, rings = [], [], [], {}
    current = order = None
    for t in tokens:
        if t == "(":
            branches.append(current)
        elif t == ")":
            current = branches.pop()
        elif t == ".":
            current = None
        elif t in ("-", "=", "#"):
            assert order is None
            order = "-=#".index(t) + 1
        elif t[0].isdigit() or t.startswith("%"):
            if t in rings:
                start, prior = rings.pop(t)
                assert not prior or not order or prior == order
                edges.append((start, current, prior or order or 1))
            else:
                rings[t] = (current, order)
            order = None
        else:
            atom = re.fullmatch(r"([A-Z][a-z]?)(?:H\d*)?([+-]+)?(\d*)", t.strip("[]"))
            symbol, sign, count = atom.groups()
            charge = (int(count) if count else len(sign or "")) * (-1 if sign and sign.startswith("-") else 1)
            if current is not None:
                edges.append((current, len(atoms), order or 1))
            current, order = len(atoms), None
            atoms.append((elements.index(symbol), charge))
    assert not rings and not branches and order is None
    return atoms, sorted(edges)

def tuples(fields):
    return [tuple(map(int, field.split(":"))) for field in fields]

rows = (work / "edges1").read_text().splitlines()
assert rows == (work / "edges2").read_text().splitlines()[::-1]
assert len(rows) == 4999
lib = Indigo()
assert lib.version().startswith("1.49.0.") and rdBase.rdkitVersion == "2025.09.3"
assert trace("C=1CC1") == trace("C1CC=1")
assert trace("C1CC1") == ([(6, 0)] * 3, [(0, 1, 1), (0, 2, 1), (1, 2, 1)])
assert trace("C%10CC%10") == trace("C1CC1")
assert trace("[Zn++].[O-]") == ([(30, 2), (8, -1)], [])
assert trace("ClC(=O)N") == ([(17, 0), (6, 0), (8, 0), (7, 0)],
                             [(0, 1, 1), (1, 2, 2), (1, 3, 1)])
for changed in ("NC(C)C", "C[C+](C)C", "CCCC", "CC(=C)C", "CC.CC"):
    assert trace(changed) != trace("CC(C)C")
ids = set()
totals = Counter()
for line, record, actual in zip(source.decode().splitlines(),
                                json.loads((data / "java.json").read_text()), rows, strict=True):
    text, key = line.split()
    a, b = actual.split(" | ")
    name, code, *fields = a.split()
    assert key not in ids
    ids.add(key)
    assert name == key == record["id"] and record["reference"]["sha"] == manifest["pin"]
    assert code == record["result"]["idcode"]
    labels, edges = trace(text)
    mol = lib.loadMolecule(text)
    rd = Chem.MolFromSmiles(text, sanitize=False)
    for tag, bonds in (("Indigo", [(b.source().index(), b.destination().index(), b.bondOrder())
                                   for b in mol.iterateBonds()]),
                       ("RDKit", [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble())
                                  for b in rd.GetBonds()])):
        decoded = sorted((min(i, j), max(i, j), order) for i, j, order in bonds)
        assert decoded == edges, (key, tag)
    assert tuples(fields) == labels and sorted(tuples(b.split())) == edges, key
    assert [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rd.GetAtoms()] == labels, key
    assert [(a.atomicNumber(), a.charge()) for a in mol.iterateAtoms()] == labels, key
    totals.update(atoms=len(labels), edges=len(edges))
assert totals == {"atoms": 82157, "edges": 84488}
print(len(ids), totals)
```
