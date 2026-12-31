"""Prepare six additional PubChem intervals, with no OCL execution."""

import argparse
from collections import Counter
import hashlib
from pathlib import Path

from pubchem_split import blocks, decode, dump, partition, require, sha

INTERVALS = (25, 50, 75, 100, 125, 150)


def split(base, archive, out, digest):
    require(base in INTERVALS and sha(archive) == digest, "source binding")
    low = base * 1000000
    high = low + 500000
    previous = low
    counts, groups = Counter(), {}
    out.mkdir(parents=True, exist_ok=False)
    with (out / "manifest.tsv").open("x") as manifest, (out / "development.jsonl").open("x") as dev:
        for record in blocks(archive):
            cid, mol, symbols, m = decode(record)
            require(previous < int(cid) <= high, f"interval or order {cid}")
            previous = int(cid)
            key, side = partition(symbols)
            require(groups.setdefault(key, side) == side, "leak")
            counts[side] += 1
            print(cid, key, side, hashlib.sha256(record).hexdigest(), sep="\t", file=manifest)
            if side == "development":
                counts["atoms"] += len(symbols)
                counts["bonds"] += m
                print(dump(dict(id=cid, mol=mol)), file=dev)
    require(previous > low, "empty shard")
    report = dict(
        source=digest,
        lower=low + 1,
        upper=high,
        records=counts,
        groups=Counter(groups.values()),
        manifest=sha(out / "manifest.tsv"),
        development=sha(out / "development.jsonl"),
    )
    (out / "interval.json").write_text(dump(report) + "\n")
    return report


def prepare(base, archive, root, digest):
    first = split(base, archive, root / "data", digest)
    second = split(base, archive, root / "repeat", digest)
    require(first == second and sha(archive) == digest, "changed archive or inputs")
    print(base, first["records"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=int, choices=INTERVALS)
    cli.add_argument("archive", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("digest")
    prepare(**vars(cli.parse_args()))
