"""Local comparison on the NCI examples packaged with RDKit. No raw structures exported."""

from collections import Counter
import shutil
from rdkit import Chem, RDConfig, rdBase
from common import (
    Path,
    local,
    lock,
    java,
    jar,
    sha,
    read,
    write,
    require,
    output,
    dump,
    loads,
)


def capture(requests, size):
    batches = []
    for start in range(0, len(requests), size):
        part = requests[start : start + size]
        batches.append(
            dict(id=str(start), op="batch", schema=1, options={}, input=part)
        )
    raw = output(
        *java("Runner"), input="".join(dump(b) + "\n" for b in batches), timeout=180
    )
    answers = []
    for batch, line in zip(batches, raw.splitlines(), strict=True):
        row = loads(line)
        require(row["id"] == batch["id"] and row["status"] == "ok", batch["id"])
        for q, a in zip(batch["input"], row["result"], strict=True):
            require(
                a["id"] == q["id"]
                and a["reference"]["sha"] == lock["sha"]
                and a["op"] == q["op"],
                q["id"],
            )
            answers.append(a)
    return answers


def main():
    folder = local / "nci"
    folder.mkdir(exist_ok=True)
    path = Path(RDConfig.RDDataDir) / "NCI/first_5K.smi"
    require(
        rdBase.rdkitVersion == "2025.09.3"
        and sha(path)
        == "91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def",
        "NCI input",
    )
    require(
        sha(jar) == read(local / "build.json")["jar"]
        and read(local / "build.json")["inputs"]["pin"] == lock,
        "rebuild",
    )
    shutil.copy(path, folder / path.name)
    rows = [line.split() for line in path.read_text().splitlines()]
    require(len(rows) == len({key for _, key in rows}) == 4999, "ids")

    def request(key, op, fmt, value):
        return dict(
            id=key, schema=1, op=op, options={}, input=dict(format=fmt, value=value)
        )

    requests = [request(key, "inspect", "smiles", s) for s, key in rows]
    first = capture(requests, 64)
    require(first == capture(requests[::-1], 13)[::-1], "order or chunk dependent")
    write(folder / "java.json", first)
    decodes = [
        request(a["id"], "decode", "idcode", a["result"]["idcode"])
        for a in first
        if a["status"] == "ok"
    ]
    decoded = {a["id"]: a for a in capture(decodes, 32)}
    write(folder / "decode.json", decoded)
    failures = {}
    sizes = Counter()
    for (s, key), a in zip(rows, first, strict=True):
        mol = Chem.MolFromSmiles(s)
        flags = []
        if mol is None:
            flags.append("rdkit_rejected")
        if a["status"] != "ok":
            flags.append("java_" + a["error"]["code"])
        else:
            r = a["result"]
            atoms = r["table"]
            require(len(atoms) == r["allAtoms"] and r["idcode"], key)
            sizes[(r["allAtoms"] // 10) * 10] += 1
            back = decoded[key]
            if back["status"] != "ok" or back["result"]["idcode"] != r["idcode"]:
                flags.append("idcode_replay")
            if mol is not None:
                if sorted(x["z"] for x in atoms if x["z"] > 1) != sorted(
                    x.GetAtomicNum() for x in mol.GetAtoms() if x.GetAtomicNum() > 1
                ):
                    flags.append("heavy_elements")
                if sum(x["charge"] for x in atoms) != Chem.GetFormalCharge(mol):
                    flags.append("net_charge")
                if r["bonds"] != mol.GetNumBonds():
                    flags.append("bond_count")
        if flags:
            failures[key] = flags
    counts = Counter(f for flags in failures.values() for f in flags)
    result = dict(
        pin=lock["sha"],
        jar=sha(jar),
        input=sha(path),
        rdkit=rdBase.rdkitVersion,
        records=len(rows),
        unique_raw=len(set(s for s, _ in rows)),
        atom_bins=dict(sizes),
        counts=dict(counts),
        review=failures,
    )
    write(folder / "summary.json", result)
    print(len(rows), counts)
    from nci_validation import validate

    validate(path, rows, failures, first)
    current = read(folder / "summary.json")
    prior = read("reports/nci.json")
    for key in (
        "input",
        "pin",
        "rdkit",
        "records",
        "unique_raw",
        "atom_bins",
        "counts",
        "review",
    ):
        require(current[key] == prior[key], "NCI comparison changed: " + key)


if __name__ == "__main__":
    main()
