"""Replay the frozen development comparisons in a subsequent CID interval."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
import json
import os
from pathlib import Path
import subprocess

import pubchem_angles
import pubchem_graph
import pubchem_parity
import pubchem_stereo
from pubchem_capture import READER
from pubchem_centres import centres
from pubchem_intervals import INTERVALS
from pubchem_split import dump, require, sha


def validated(root, digest):
    data = root / "data"
    for folder in (data, root / "repeat"):
        target = folder / "interval.json"
        require(sha(target) == digest, "interval digest")
        meta = json.loads(target.read_text())
        for name, key in (("manifest.tsv", "manifest"), ("development.jsonl", "development")):
            require(sha(folder / name) == meta[key], "interval contents")
    require(meta["lower"] - 1 in [k * 1000000 for k in INTERVALS], "interval start")
    require(meta["upper"] - meta["lower"] == 499999, "interval end")
    return data / "development.jsonl", meta


def predictions(source, out, binding):
    out.mkdir()
    counts = Counter(molecules=0)
    with source.open() as stream, (out / "requests.jsonl").open("x") as requests, (
        out / "predictions.jsonl"
    ).open("x") as labels:
        for line in stream:
            item = json.loads(line)
            rows = list(centres(item["mol"], counts))
            if rows:
                counts["molecules"] += 1
                print(dump(dict(id=item["id"], labels=rows)), file=labels)
                print(dump(dict(**item, sites=[r[0] for r in rows])), file=requests)
    info = dict(
        counts=counts,
        split=binding,
        requests=sha(out / "requests.jsonl"),
        predictions=sha(out / "predictions.jsonl"),
    )
    (out / "select.json").write_text(dump(info) + "\n")
    return info


def measure(source, sites, lib, gson, folder, name):
    cp = os.pathsep.join(map(str, (sites, lib, gson)))
    run = ["java", "-Xmx512m", "-XX:ActiveProcessorCount=2", "-cp", cp]
    subprocess.run([*run, "-ea", "CcdReader", "--self-test"], check=True, timeout=60)
    hashes = []
    for flag in ("ea", "da"):
        path = folder / f"{name}-{flag}.jsonl"
        with source.open("rb") as inputs, path.open("xb") as output, (
            folder / f"{name}-{flag}.log"
        ).open("xb") as log:
            subprocess.run(
                [*run, "-" + flag, "CcdReader"],
                stdin=inputs,
                stdout=output,
                stderr=log,
                check=True,
                timeout=3600,
            )
        hashes.append(sha(path))
        print(name, flag, hashes[-1], flush=True)
    require(hashes[0] == hashes[1], "assertion mismatch")
    stereo = pubchem_stereo.replay(sites / "requests.jsonl", lib, gson, sites, name)
    return dict(graph=hashes[0], stereo=stereo)


def orders(item):
    t = item["mol"].splitlines()
    base = 4 + int(t[3][:3])
    return sum(l[6:12] in ("  2  1", "  2  6") for l in t[base : base + int(t[3][3:6])])


def graph(source, capture, totals, file):
    controls = pubchem_graph.controls()
    counts = Counter()
    marked = 0
    with source.open() as records, capture.open() as rows, file.open("x") as report:
        for record, line in zip(records, rows, strict=True):
            item = json.loads(record)
            labels = pubchem_graph.compare(item, json.loads(line))
            ambiguous = orders(item)
            marked += ambiguous
            if labels or ambiguous:
                print(item["id"], ambiguous, *labels, file=report, sep="\t")
            counts[",".join(labels) or "agree"] += 1
    require(sum(counts.values()) == totals["development"], "incomplete comparison")
    return dict(counts=counts, controls=controls, marked=marked, differences=sha(file))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "output", "gson", "pin", "master", "combined"):
        cli.add_argument(name, type=Path)
    cli.add_argument("digest")
    opt = cli.parse_args()
    source, meta = validated(opt.root, opt.digest)
    out = opt.output
    out.mkdir(parents=True, exist_ok=False)
    libs = {k: getattr(opt, k) for k in ("pin", "master", "combined")}
    sites = out / "sites"
    inputs = list(
        chain(
            libs.values(),
            [READER, pubchem_stereo.PROBE, opt.gson],
            sorted(Path(__file__).parent.glob("pubchem*.py")),
        )
    )
    binding = {p.name: sha(p) for p in inputs if p not in libs.values()}
    hashes = {name: sha(lib) for name, lib in libs.items()}
    require(
        hashes == json.loads(Path("reports/pubchem.json").read_text())["java"]["builds"],
        "library version",
    )
    predictions(source, sites, opt.digest)
    cp = os.pathsep.join(map(str, (opt.pin, opt.gson)))
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", sites, READER, pubchem_stereo.PROBE],
        check=True,
        timeout=60,
    )
    with ThreadPoolExecutor(3) as pool:
        jobs = {
            name: pool.submit(measure, source, sites, lib, opt.gson, out, name)
            for name, lib in libs.items()
        }
        measured = {name: job.result() for name, job in jobs.items()}
    require(sha(source) == meta["development"], "source changed")
    require(hashes == {name: sha(lib) for name, lib in libs.items()}, "library changed")
    require(binding == {p.name: sha(p) for p in inputs if p not in libs.values()}, "probe changed")
    (out / "capture.json").write_text(
        dump(dict(binding=binding, builds=hashes, interval=opt.digest, measured=measured)) + "\n"
    )
    # Only identical byte streams may share a comparison.
    groups = {}
    comparison = {}
    for build, result in measured.items():
        h = result["graph"]
        if h not in groups:
            groups[h] = graph(
                source, out / f"{build}-ea.jsonl", meta["records"], out / f"{build}.tsv"
            )
        comparison[build] = groups[h]
    (out / "graph.json").write_text(dump(comparison) + "\n")
    print(comparison, flush=True)
    pubchem_angles.compare(sites, out / "angles")
    pubchem_parity.compare(sites, out / "angles")


if __name__ == "__main__":
    main()
