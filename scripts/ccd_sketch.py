"""Paired Sketch reader replay on the pinned CCD development split only."""

import argparse
import base64
import hashlib
import json
import math
import os
import subprocess
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "validation/differential/CcdSketch.java"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


def select(folder, target):
    pin = json.loads((ROOT / "reports/ccd.json").read_text())
    refs, requests = (folder / name for name in ("reference.jsonl", "requests.jsonl"))
    for path in (refs, requests):
        require(digest(path) == pin["inputs"][path.name], "wrong CCD input")
    eligible = []
    large = set()
    with refs.open() as stream:
        for row in map(json.loads, stream):
            atoms = row["atoms"]
            if len(atoms) > 256:
                large.add(row["id"])
            elif (
                all(v is not None and math.isfinite(v) for a in atoms for v in a[3:])
                and len({a[5] for a in atoms}) > 1
            ):
                eligible.append(row["id"])
    chosen = set(
        sorted(
            eligible,
            key=lambda key: hashlib.sha256(
                ("ocl-rs-sketch-1/" + key).encode()
            ).digest(),
        )[:2048]
    )
    require(len(chosen) == 2048 and len(large) == 16, "sample sizes")
    ids = []
    with requests.open() as stream, target.open("w") as out:
        for row in map(json.loads, stream):
            key = row["id"]
            if key in chosen or key in large:
                ids.append(key)
                row["large"] = key in large
                out.write(json.dumps(row, sort_keys=True) + "\n")
    require(len(ids) == 2064 and set(ids) == chosen | large, "sample membership")
    return ids, large, len(eligible)


def local_flag(encoded):
    """Check the actual presence of the chiral object, independently of OCL's reader."""
    data = base64.b64decode(encoded, validate=True)
    i = depth = 0
    found = False
    while i < len(data):
        require(i + 3 <= len(data), "short Sketch property")
        tag = data[i]
        end = i + 1 + int.from_bytes(data[i + 1 : i + 3], "little")
        require(i + 3 <= end <= len(data), "invalid Sketch length")
        if tag == 19:
            depth += 1
        elif tag == 20:
            depth -= 1
        elif tag == 3 and data[i + 3 : end] == bytes([19]):
            require(depth == 1, "unexpected chiral flag scope")
            found = True
        i = end
    require(depth == -1, "incomplete drawing")
    return found


def rows(path, ids):
    with path.open() as f:
        result = list(map(json.loads, f))
    require(
        [row["id"] for row in result] == ids, "changed reader order or missing rows"
    )
    return result


def compare(before, after):
    require(before.keys() == after.keys(), "inconsistent snapshot")
    return [key for key, value in before.items() if value != after[key]]


def controls():
    # All compared dimensions must be sensitive to a local change.
    probe = dict(
        code="id",
        chirality=0,
        atoms=[],
        edges=[],
        parity=[],
        esr=[],
        valences=[],
        problems=[],
    )
    for key in probe:
        require(
            compare(probe, dict(probe, **{key: None})) == [key],
            "undetected field mutation",
        )
    flag = bytes([19, 2, 0, 3, 3, 0, 19, 20, 2, 0, 20, 2, 0])
    require(local_flag(base64.b64encode(flag)), "missing marker")
    require(
        not local_flag(base64.b64encode(flag[:6] + bytes([33]) + flag[7:])),
        "false marker",
    )


def audit(out, ids, large, readers):
    inputs = rows(out / "wire.jsonl", ids)
    by_name = {name: rows(out / (name + ".jsonl"), ids) for name in readers}
    counts = {name: Counter() for name in readers}
    layout = []
    with (out / "audit.jsonl").open("w") as stream:
        for i, (key, original) in enumerate(zip(ids, inputs, strict=True)):
            item = {"id": key, "large": key in large, "readers": {}}
            if "error" in original:
                item["encodeError"] = original["error"]
            else:
                drawing = original["drawing"]
                item["marker"] = local_flag(original["wire"])
                item["layoutChanged"] = drawing["code"] != original["source"]
                if item["layoutChanged"]:
                    layout.append(key)
                require(
                    (len(drawing["atoms"]) > 256) == (key in large),
                    "unexpected size stratum",
                )
            for name, outputs in by_name.items():
                result = outputs[i]
                stats = counts[name]
                stats["records"] += 1
                if "error" in result:
                    stats["error/" + result["error"]] += 1
                    item["readers"][name] = {"error": result["error"]}
                    continue
                diff = {
                    mode: compare(drawing, result[mode]) for mode in ("restored", "cip")
                }
                item["readers"][name] = diff
                stats["read"] += 1
                stats["marked" if item["marker"] else "unmarked"] += 1
                for mode, changes in diff.items():
                    stats[mode + "/" + ("+".join(changes) or "same")] += 1
                prior = by_name["pin"][i]
                if "error" in prior:
                    stats["recovered"] += 1
                else:
                    for k, value in drawing.items():
                        was = value == prior["restored"][k]
                        now = k not in diff["restored"]
                        change = (
                            ("kept" if was else "restored")
                            if now
                            else ("lost" if was else "different")
                        )
                        stats["paired/" + k + "/" + change] += 1
                    if prior == result:
                        stats["identicalToPin"] += 1
                    elif not item["marker"]:
                        stats["changedUnmarked"] += 1
            stream.write(json.dumps(item, sort_keys=True) + "\n")
    return dict(counts=counts, layout=layout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("development", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("pin", type=Path)
    parser.add_argument("gson", type=Path)
    parser.add_argument("--reader", action="append", default=[], metavar="LABEL=JAR")
    args = parser.parse_args()
    controls()
    require(
        digest(args.pin) == json.loads((ROOT / "reports/ccd.json").read_text())["jar"],
        "wrong pin",
    )
    libs = {"pin": args.pin}
    for spec in args.reader:
        key, path = spec.split("=", 1)
        require(
            key.isalnum() and key not in {*libs, "sample", "wire"},
            "duplicate or invalid label",
        )
        libs[key] = Path(path)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    ids, large, eligible = select(args.development, out / "sample.jsonl")
    classes = out / "classes"
    classes.mkdir()

    def cp(*paths):
        return os.pathsep.join(map(str, paths))

    subprocess.run(
        ["javac", "-proc:none", "-cp", cp(args.pin, args.gson), "-d", classes, SOURCE],
        check=True,
    )

    def run(mode, jar, before, after):
        source = out / (before + ".jsonl")
        for rep in ("", ".repeat"):
            dest = out / (after + rep + ".jsonl")
            with source.open("rb") as inp, dest.open("wb") as data, dest.with_suffix(
                ".log"
            ).open("wb") as log:
                subprocess.run(
                    [
                        "java",
                        "-ea",
                        "-Xmx512m",
                        "-XX:ActiveProcessorCount=2",
                        "-cp",
                        cp(classes, jar, args.gson),
                        "CcdSketch",
                        mode,
                    ],
                    stdin=inp,
                    stdout=data,
                    stderr=log,
                    check=True,
                    timeout=300,
                )
        require(
            digest(dest) == digest(out / (after + ".jsonl")),
            "non-reproducible " + after,
        )

    run("encode", args.pin, "sample", "wire")
    for name, jar in libs.items():
        run("decode", jar, "wire", name)
    report = audit(out, ids, large, libs)
    report.update(
        eligible=eligible,
        large=len(large),
        sample=len(ids),
        jars={k: digest(v) for k, v in libs.items()},
        gson=digest(args.gson),
        captures={path.name: digest(path) for path in out.glob("*.jsonl")},
    )
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )


if __name__ == "__main__":
    main()
