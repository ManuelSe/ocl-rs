"""Compare PubChem radical fields and counterfactual multiplicity changes."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import subprocess

from pubchem_capture import SPLIT
from pubchem_split import dump, require, sha

PROBE = Path("validation/differential/PubchemRadicals.java")


def cases(folder):
    source = folder / "development.jsonl"
    require(
        sha(folder / "split.json") == SPLIT
        and sha(source) == json.loads((folder / "split.json").read_text())["development"],
        "input",
    )
    for line in source.open():
        item = json.loads(line)
        rows = item["mol"].splitlines()
        n, m = int(rows[3][:3]), int(rows[3][3:6])
        direct = [2 if int(t[36:39]) == 4 else 0 for t in rows[4 : 4 + n]]
        stored = [0] * n
        for prop in rows[4 + n + m : -1]:
            if prop.startswith("M  RAD"):
                count, *pairs = map(int, prop[6:].split())
                require(len(pairs) == 2 * count, "radical property")
                for a, v in zip(pairs[::2], pairs[1::2]):
                    require(1 <= a <= n and 1 <= v <= 3 and stored[a - 1] == 0, "radical site")
                    stored[a - 1] = v
        require(direct == stored, "inconsistent sources")
        if any(stored):
            # setAtomAbnormalValence(2) on carbon implies singlet carbene.
            implicit = [
                int(t[31:34].strip() == "C" and int(t[48:51]) == 2) for t in rows[4 : 4 + n]
            ]
            require(not any(x and y for x, y in zip(stored, implicit)), "conflicting states")
            yield item, [x + y for x, y in zip(stored, implicit)]
            # Preserve geometry, remove both sources of the radical flags.
            plain = [r for r in rows if not r.startswith("M  RAD")]
            for a, v in enumerate(stored):
                if v:
                    t = plain[4 + a]
                    plain[4 + a] = t[:36] + "  0" + t[39:]
            cid = item["id"] + "-clear"
            plain[0] = cid
            yield dict(id=cid, mol="\n".join(plain) + "\n"), implicit
            if any(implicit):
                for i, v in enumerate(implicit):
                    if v:
                        t = plain[i + 4]
                        plain[i + 4] = t[:48] + "  0" + t[51:]
                cid += "-valence"
                plain[0] = cid
                yield dict(id=cid, mol="\n".join(plain) + "\n"), [0] * n


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "output", "gson", "pin", "master", "combined"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    samples = list(cases(opt.folder))
    require(len(samples) == 781, "panel count")
    values = Counter(v for item, row in samples if item["id"].isdigit() for v in row)
    payload = "".join(dump(item) + "\n" for item, _ in samples).encode()
    opt.output.mkdir(parents=True, exist_ok=False)
    cp = os.pathsep.join(map(str, (opt.pin, opt.gson)))
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", opt.output, PROBE], check=True, timeout=60
    )
    hashes = {}
    for name in ("pin", "master", "combined"):
        lib = getattr(opt, name)
        cp = os.pathsep.join(map(str, (opt.output, lib, opt.gson)))
        for flag in ("-ea", "-da"):
            path = opt.output / (name + flag + ".jsonl")
            with path.open("xb") as out:
                subprocess.run(
                    ["java", flag, "-Xmx256m", "-cp", cp, "PubchemRadicals"],
                    input=payload,
                    check=True,
                    stdout=out,
                    timeout=90,
                )
            with path.open() as results:
                for line, (item, expected) in zip(results, samples, strict=True):
                    require(json.loads(line) == [item["id"], expected], "radical " + item["id"])
            hashes[name + flag] = sha(path)
    require(len(set(hashes.values())) == 1, "replay")
    result = dict(
        source=SPLIT,
        reader=sha(PROBE),
        comparator=sha(Path(__file__)),
        states=values,
        records=sum(item["id"].isdigit() for item, _ in samples),
        variants=len(samples),
        capture=hashes["pin-ea"],
        gson=sha(opt.gson),
        libraries={name: sha(getattr(opt, name)) for name in ("pin", "master", "combined")},
    )
    (opt.output / "summary.json").write_text(dump(result) + "\n")
    print(values)


if __name__ == "__main__":
    main()
