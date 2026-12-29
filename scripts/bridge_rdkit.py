"""Read one representative of every bridge class through a second graph syntax."""

from collections import Counter
import hashlib
import rdkit
from rdkit import Chem

import bridge_corpus as b
from common import local, read, require, sha, write


def check():
    seen = set()
    sizes = Counter()
    digest = hashlib.sha256()
    raw = local / "bridges/false.tsv"
    require(sha(raw) == read("reports/bridge-corpus.json")["capture"], "unverified bridge stream")
    with raw.open() as source:
        for key in b.keys():
            row = source.readline().rstrip("\n").split("\t")
            require(len(row) == 3 and row[0] == key, "broken input")
            if key != b.orbit(key):
                continue
            # Start both closure bonds at hub zero and walk the last two arms back.
            order = (0, 2, 3, 4, 5, 1, 9, 8, 7, 6, 13, 12, 11, 10)
            smiles = key[0]+"12"+key[2:6]+key[1]+"("+key[9:5:-1]+"1)"+key[13:9:-1]+"2"
            mol = Chem.MolFromSmiles(smiles)
            require(mol and mol.GetNumAtoms() == 14 and mol.GetNumBonds() == 15, key)
            require(all(a.GetSymbol() == key[i] and a.GetTotalNumHs() == int(row[1][i])
                        for a, i in zip(mol.GetAtoms(), order)), "labels or hydrogens " + key)
            code = Chem.MolToSmiles(mol, isomericSmiles=False)
            require(code and code not in seen, "canonical SMILES collision " + key)
            seen.add(code)
            sizes[sum(a.GetTotalNumHs() for a in mol.GetAtoms())] += 1
            digest.update(f"{key}\t{smiles}\t{code}\n".encode())
        require(not source.readline(), "extra inputs")
    require(len(seen) == b.cardinality(), "missing classes")
    return dict(rdkit=rdkit.__version__, capture=sha(raw), representatives=len(seen),
                digest=digest.hexdigest(), hydrogens=dict(sizes))


if __name__ == "__main__":
    report = check()
    write(local / "bridge-rdkit.json", report)
    print(report)
