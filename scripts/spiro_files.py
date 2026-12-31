"""Track a junction through an optional native-code step and molfile exchange."""

from base64 import b64decode
from collections import Counter
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
import json
import sys

from rdkit import rdBase
from rdkit.Chem import rdinchi
from spiro_pairs import require, inchi, panel


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def table(value, fmt):
    block = b64decode(value, validate=True).decode("ascii")
    require(block.splitlines()[3].endswith(fmt), "molfile version")
    result, status, message, *_ = rdinchi.MolBlockToInchi(block)
    require(status in (0, 1) and result.startswith("InChI=1S/"), "InChI reader")
    return result, message


def compare(root, probe):
    captures = {}
    warnings = Counter()
    counts = Counter()
    with ExitStack() as stack:
        files = {}
        for prefix in ("", "decoded-"):
            for build in ("source", "fixed", "combined"):
                label = prefix + build
                p = root / f"{label}-ea.tsv"
                captures[label] = digest(p)
                require(captures[label] == digest(root / f"{label}-da.tsv"), "assertions")
                if build == "combined":
                    require(captures[label] == captures[prefix + "fixed"], "combined run")
                else:
                    files[label] = stack.enter_context(p.open())
        for equal in (True, False):
            for s, key, _ in panel(equal):
                ref = inchi(s)
                affected = equal and key[-1] != -1
                if affected:
                    unspecified = inchi("C" + s.split("]", 1)[1])
                    require(ref != unspecified and "?" in unspecified, "unmarked control")
                original = {}
                for label, stream in files.items():
                    parts = next(stream).rstrip("\n").split("\t")
                    require(len(parts) == 21 and parts[0] == s, "record")
                    build = label.split("-")[-1]
                    for pos, fmt in [(1, "V2000"), (11, "V3000")]:
                        before = parts[pos : pos + 3]
                        require(
                            before == parts[pos + 4 : pos + 7] == parts[pos + 7 : pos + 10],
                            "Java roundtrip",
                        )
                        require(original.setdefault(build, before) == before, "native roundtrip")
                        actual, msg = table(parts[pos + 3], fmt)
                        warnings[f"{label}/{fmt}/{msg or 'none'}"] += 1
                        lost = label == "decoded-source" and affected
                        require(actual == (unspecified if lost else ref), "external configuration")
                        counts[f"{label}/{fmt}/" + ("unspecified" if lost else "match")] += 1
                require((original["source"][0] != original["fixed"][0]) == affected, "code change")
        for label, stream in files.items():
            require(
                next(stream, None) is None and captures[label] == digest(Path(stream.name)),
                "capture",
            )
    return dict(
        checker=digest(Path(__file__)),
        probe=digest(probe),
        rdkit=rdBase.rdkitVersion,
        generator=digest(Path(__file__).with_name("spiro_pairs.py")),
        counts=counts,
        warnings=warnings,
        captures=captures,
    )


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
