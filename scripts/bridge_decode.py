"""Verify the mapping from each generated graph to its decoded IDCode."""

from collections import Counter
from itertools import permutations
import hashlib
import os
from tempfile import TemporaryDirectory

import bridge_corpus as b
from common import Path, jar, local, read, require, run, sha, write


PROBE = Path("validation/regression/BridgeDecoder.java")


def histogram():
    # Burnside's lemma, weighting each coloring by total hydrogen count.
    hist = Counter()
    for flip in (0, 1):
        for order in permutations(range(3)):
            perm = [flip, 1-flip] + [
                2 + 4*a + (3-i if flip else i) for a in order for i in range(4)]
            remaining = set(range(14))
            poly = {0: 1}
            while remaining:
                i = min(remaining)
                length = 0
                while i in remaining:
                    remaining.remove(i)
                    i = perm[i]
                    length += 1
                # A fixed labeling is constant on each permutation cycle.
                new = Counter()
                for total, count in poly.items():
                    for h in range(2 if i < 2 else 3):
                        new[total + h*length] += count
                poly = new
            hist.update(poly)
    require(all(n % 12 == 0 for n in hist.values()), "nonintegral class counts")
    return {str(k):v//12 for k,v in hist.items()}


def decode(labels, edges):
    require(len(labels) == 14 and set(labels) <= set("CNO"), "labels")
    adj = [set() for _ in labels]
    for u, v in edges:
        require(0 <= u < 14 and 0 <= v < 14 and u != v and v not in adj[u], "edge")
        adj[u].add(v)
        adj[v].add(u)
    require(sorted(map(len, adj)) == [2]*12 + [3, 3], "degrees")
    hubs = [i for i,n in enumerate(adj) if len(n) == 3]
    require(all(labels[i] in "CN" for i in hubs), "junction")
    keys = set()
    for a, b in (hubs, hubs[::-1]):
        arms = []
        used = {a, b}
        for x in adj[a]:
            path = [a, x]
            while path[-1] != b:
                prev, cur = path[-2:]
                require(cur not in used, "repeated interior site")
                used.add(cur)
                nxt, = adj[cur] - {prev}
                path.append(nxt)
            require(len(path) == 6, "path length")
            arms.append("".join(labels[i] for i in path[1:-1]))
        for perm in permutations(arms):
            keys.add(labels[a] + labels[b] + "".join(perm))
    return keys


def verify(raw, graphs, expected, other):
    from rdkit import Chem, __version__

    require(__version__ == other["rdkit"], "RDKit version")
    digest = hashlib.sha256()
    remaining = {}
    previous = ""
    with graphs.open() as source:
        for line in source:
            code, labels, *columns = line.rstrip("\n").split("\t")
            require(code and code not in remaining, "duplicate graph")
            edges = [tuple(map(int, x.split(","))) for x in columns]
            members = decode(labels, edges)
            remaining[code] = members
            key = min(members)
            # First occurrence of each class is its lexicographically first word.
            require(key > previous, "decoded classes out of order")
            previous = key
            mol = Chem.RWMol()
            for x in labels:
                mol.AddAtom(Chem.Atom(x))
            for u,v in edges:
                mol.AddBond(u, v, Chem.BondType.SINGLE)
            Chem.SanitizeMol(mol)
            canonical = Chem.MolToSmiles(mol, isomericSmiles=False)
            sm = key[0]+"12"+key[2:6]+key[1]+"("+key[6:10][::-1]+"1)"+key[10:][::-1]+"2"
            digest.update(f"{key}\t{sm}\t{canonical}\n".encode())
    require(len(remaining) == expected["classes"] == other["representatives"], "class count")
    require(digest.hexdigest() == other["digest"], "SMILES mismatch")
    require(histogram() == other["hydrogens"], "hydrogen distribution")
    with raw.open() as source:
        for word in b.keys():
            key, _, code = source.readline().rstrip("\n").split("\t")
            require(word == key and code in remaining and key in remaining[code], "wrong ID " + word)
            remaining[code].remove(key)
        require(not source.readline() and not any(remaining.values()), "incomplete partition")
    return dict(classes=len(remaining), digest=digest.hexdigest(), graphs=sha(graphs),
                capture=sha(raw), jar=sha(jar), probe=sha(PROBE))


def study():
    expected = read("reports/bridge-corpus.json")
    other = read("reports/bridge-rdkit.json")
    raw = local / "bridges/false.tsv"
    graphs = local / "bridges/graphs.tsv"
    require(sha(raw) == expected["capture"] == other["capture"], "wrong input")
    require(sha(jar) == expected["jar"], "wrong reference")
    with TemporaryDirectory() as tmp:
        run("javac", "-proc:none", "-cp", jar, "-d", tmp, PROBE)
        run("java", "-ea", "-Xmx256m", "-cp", os.pathsep.join([tmp, str(jar)]),
            "BridgeDecoder", raw, graphs, timeout=300)
    return verify(raw, graphs, expected, other)


if __name__ == "__main__":
    report = study()
    write(local / "bridge-decode.json", report)
    print(report)
