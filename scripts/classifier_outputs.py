"""Compare classification records for identical mapped inputs on two local builds."""

import json
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def capture(jar, source, work):
    # The prepared dependency list begins with the pin. Only use its dependencies.
    deps = Path("validation/java/target/cp").read_text().strip().split(os.pathsep)[1:]
    cp = os.pathsep.join([str(jar.resolve(strict=True)), *deps])
    tests = Path("validation/java/src/test/java")
    subprocess.run([
        "javac", "-proc:none", "-cp", cp, "-d", work, source,
        tests / "ClassifierCarbonTest.java", tests / "ChildJvm.java",
    ], check=True, timeout=60)
    text = subprocess.check_output([
        "java", "-Xmx512m", "-XX:ActiveProcessorCount=2", "-ea",
        "-cp", str(work) + os.pathsep + cp, "ClassifierOutputs", str(work),
    ], cwd=work, timeout=90, text=True)
    rows = [json.loads(line) for line in text.splitlines()]
    assert len(rows) == 504
    keys = set()
    for first, repeat in zip(rows[::2], rows[1::2], strict=True):
        assert first[3] == 0 and repeat[3] == 1
        assert first[:3] == repeat[:3] and first[4:] == repeat[4:]
        keys.add(tuple(first[:3]))
    assert len(keys) == 252
    return rows


def endpoints(label, reverse):
    if label in ("halide", "ethyl"):
        return [0, 0] if reverse else [0, 1]
    if label.startswith("electro"):
        return [0, 0]
    if reverse or label == "cope":
        return [0, 0, 0, 0]
    return {"DA": [0, 1, 0, 1], "two": [0, 1, 0, 1], "mixed": [0, 1, 2, 1]}[label]


def compare(before, after):
    # Restrict differences to specific fields and cases. This is a side-effect
    # check. The independent chemistry checks are in the separate JUnit tests.
    counts = Counter()
    for row, actual in zip(before, after, strict=True):
        label, reverse, mode, rep, status, graph, result = row
        if label == "same":
            assert status == (1 if mode == 2 else 18) and result is None
            assert row == actual
            continue
        assert status == 0 and result["mUnitRxns"] == 1
        refunc = label in ("sub", "oxo", "hydr")
        if mode == 2:
            for i, words in enumerate(result["mIndex"][0]):
                if words[0] == 0:
                    assert words == [0] * len(words)
                    continue
                packed = i == 0 and not refunc
                assert words[0] == (0x7FFFFFFF if packed else 0x1FFFFF)
                words[0] = 0x5B123456 if packed else 0x123456
                counts["headers"] += 1
        if label in ("halide", "ethyl", "mixed"):
            names = result["mUnitName"]
            prefix = ("EFF" if reverse else "ACC") if label == "mixed" else None
            assert names[0] == prefix
            names[0] = (prefix + " " if prefix else "") + ("XF XF" if reverse else "RC RC")
            counts["names"] += 1
        if not refunc:
            targets = endpoints(label, reverse)
            start = 4 - len(targets)
            mols = result["mFlashMol"][0]
            assert mols[start:4] == [-1] * len(targets)
            assert min(result["mFlashAtom"][0][start:4]) >= 0
            mols[start:4] = targets
            counts["molecules"] += len(targets)
        assert result["mUnitName"][0] is not None
        for mols, atoms in zip(result["mFlashMol"], result["mFlashAtom"], strict=True):
            assert all((m == -1) == (a == -1) for m, a in zip(mols, atoms, strict=True))
        assert row == actual, (label, reverse, mode, rep)
    assert counts == {"headers": 348, "molecules": 1008, "names": 36}
    return counts


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Run with assertions and paths to the original and pooled JARs")
    source = Path("validation/differential/ClassifierOutputs.java")
    with TemporaryDirectory() as first, TemporaryDirectory() as second:
        old = capture(Path(sys.argv[1]), source, Path(first).resolve())
        new = capture(Path(sys.argv[2]), source, Path(second).resolve())
        print(len(old), "classifications per build", dict(compare(old, new)))
