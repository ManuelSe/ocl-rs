"""Prepare the first PubChem Compound SDF shard without calling a chemistry parser."""

import argparse
import gzip
import hashlib
from collections import Counter
from pathlib import Path

from ccd import dump, partition, require, sha

ARCHIVE = "Compound_000000001_000500000.sdf.gz"
SOURCE = "8a32451440a50f8921cc9b5b284f49f287489d3850dcae30e1726b53a87843ad"


def blocks(path):
    with gzip.open(path, "rb") as stream:
        tail = b""
        while data := stream.read(1 << 20):
            *records, tail = (tail + data).split(b"\n$$$$\n")
            for record in records:
                yield record + b"\n"
        require(not tail, "missing SDF delimiter")


def decode(record):
    mol, marker, data = record.partition(b"M  END\n")
    require(marker and data.startswith(b"> <PUBCHEM_COMPOUND_CID>\n"), "molfile terminator")
    mol = (mol + marker).decode("ascii")
    lines = mol.splitlines()
    cid = lines[0]
    require(cid.isdigit() and cid.encode() == data.split(b"\n", 2)[1], "CID")
    require(lines[3].endswith("V2000"), f"version {cid}")
    n, m = int(lines[3][:3]), int(lines[3][3:6])
    require(n > 0 and len(lines) >= 5 + n + m, f"table size {cid}")
    symbols = [s[31:34].strip() for s in lines[4 : 4 + n]]
    require(all(s.isalpha() for s in symbols), f"symbol {cid}")
    return cid, mol, symbols, m


def split(archive, out):
    require(sha(archive) == SOURCE, "archive digest")
    out.mkdir(parents=True, exist_ok=False)
    counts, groups, variants, bonds = Counter(), {}, Counter(), Counter()
    atoms = edges = prev = 0
    with (out / "manifest.tsv").open("w") as manifest, (out / "development.jsonl").open("w") as dev:
        for record in blocks(archive):
            cid, mol, symbols, m = decode(record)
            require(prev < int(cid) <= 500000, f"CID order {cid}")
            prev = int(cid)
            key, subset = partition(symbols)
            require(groups.setdefault(key, subset) == subset, "composition leak")
            counts[subset] += 1
            print(cid, key, subset, hashlib.sha256(record).hexdigest(), sep="\t", file=manifest)
            if subset == "development":
                print(dump(dict(id=cid, mol=mol)), file=dev)
                n = len(symbols)
                atoms += n
                edges += m
                rows = mol.splitlines()
                variants.update(row[:6] for row in rows[4 + n + m : -1])
                bonds.update(int(row[6:9]) for row in rows[4 + n : 4 + n + m])
    summary = dict(
        source=SOURCE,
        records=counts,
        groups=Counter(groups.values()),
        atoms=atoms,
        bonds=edges,
        properties=variants,
        orders=bonds,
        manifest=sha(out / "manifest.tsv"),
        development=sha(out / "development.jsonl"),
    )
    (out / "split.json").write_text(dump(summary) + "\n")
    print(dump(summary))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    split(args.archive, args.output)
