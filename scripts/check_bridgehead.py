"""Check the marker generator with independent CIP labels before reading Java outcomes."""

import sys
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler


def check(lines):
    if rdBase.rdkitVersion != "2025.09.3":
        raise ValueError("version")
    hands = {"R": set(), "S": set()}
    words = set()
    for line in lines:
        hand, text = line.strip().split("\t")
        mol = Chem.MolFromSmiles(text)
        if not mol or text in words:
            raise ValueError("syntax or repetition")
        words.add(text)
        maps = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        rdCIPLabeler.AssignCIPLabels(mol)
        labels = {
            maps[a.GetIdx()]: a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")
        }
        if labels != {2: hand, 3: "S" if hand == "R" else "R"}:
            raise ValueError("bridgehead label")
        hands[hand].add(Chem.MolToSmiles(mol))
    if len(words) != 48 or any(len(h) != 1 for h in hands.values()) or hands["R"] == hands["S"]:
        raise ValueError("partition")
    print("48 forms, 96 absolute labels, 2 identities")


if __name__ == "__main__":
    check(sys.stdin)
