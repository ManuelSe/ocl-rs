"""Temporary diagnostic to associate the same shuffled priorities with physical edges."""

from pathlib import Path
import sys

old = """			for (int bond=0; bond<mMol.getBonds(); bond++)
				randomAndBondIndex[bond] = bond + (mRandom.nextInt(0x00007FFF) << 16);
			Arrays.sort(randomAndBondIndex);"""

new = """			Integer[] order = new Integer[mMol.getBonds()];
			for (int b=0; b<order.length; b++) order[b] = b;
			Arrays.sort(order, java.util.Comparator.comparingLong(b -> {
				int l = diagnosticMap[mMol.getBondAtom(0,b)];
				int r = diagnosticMap[mMol.getBondAtom(1,b)];
				return (((long)Math.min(l,r))<<32) | Math.max(l,r);
			}));
			for (int b=0; b<order.length; b++)
				randomAndBondIndex[b] = b + (mRandom.nextInt(0x00007FFF) << 16);
			Arrays.sort(randomAndBondIndex);
			for (int b=0; b<order.length; b++)
				randomAndBondIndex[b] = order[randomAndBondIndex[b] & 0x0000FFFF];"""


def modify(src, probe, dest):
    text = src.read_text()
    marker = "private final Random mRandom;"
    before = probe.read_text()
    call = "new BondOrderCalculator(m).calculateBondOrders();"
    if text.count(old) != 1 or text.count(marker) != 1 or before.count(call) != 1:
        raise ValueError("source drift")
    dest.mkdir(exist_ok=True)
    (dest / src.name).write_text(
        text.replace(marker, marker + "\n public static int[] diagnosticMap;").replace(old, new)
    )
    (dest / probe.name).write_text(
        before.replace(call, "BondOrderCalculator.diagnosticMap=original;\n    " + call)
    )


def diagnose(source, probes, ref, jar, captured):
    import json, os, subprocess
    from tempfile import TemporaryDirectory
    from tree_followup import analyze, rows, SITES, digest, require, variants, prepare

    inputs = captured / "perturb.in"
    selected = [r for r in rows(ref) if r["id"] in SITES]
    require(len(selected) == 8, "selection")
    with inputs.open() as stream:
        for row in selected:
            for label, other in variants(row):
                require(
                    next(stream).strip()
                    == row["id"] + "/" + label + " " + prepare(other).split(" ", 1)[1],
                    "input",
                )
        require(next(stream, None) is None, "extra input")
    require(
        digest(source) == "bfb76856ead07994e1755f78eac1677275c25354dd21c0108f8a046dc1092fca", "pin"
    )
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        probe = probes / "TreeOrders.java"
        modify(source, probe, folder)
        subprocess.run(
            [
                "javac",
                "-proc:none",
                "-cp",
                jar,
                "-d",
                folder,
                folder / source.name,
                folder / probe.name,
                probes / "TreeFollowup.java",
            ],
            check=True,
        )
        for mode in ("-ea", "-da"):
            with inputs.open("rb") as reader, (folder / mode).open("wb") as writer:
                run = subprocess.run(
                    [
                        "java",
                        mode,
                        "-Xmx512m",
                        "-XX:ActiveProcessorCount=2",
                        "-cp",
                        os.pathsep.join(map(str, [folder, jar])),
                        "TreeFollowup",
                    ],
                    stdin=reader,
                    stdout=writer,
                    stderr=subprocess.PIPE,
                    check=True,
                )
                require(not run.stderr, "diagnostic stderr")
        require(digest(folder / "-ea") == digest(folder / "-da"), "assertions")
        with (folder / "-ea").open() as stream:
            results = analyze(selected, stream)
        print(
            json.dumps(
                dict(
                    overlay=digest(folder / source.name),
                    runner=digest(folder / probe.name),
                    source=digest(source),
                    jar=digest(jar),
                    inputs=digest(inputs),
                    checker=digest(Path(__file__)),
                    capture=digest(folder / "-ea"),
                    results=results,
                ),
                indent=2,
                sort_keys=True,
            )
        )


if __name__ == "__main__":
    diagnose(*map(Path, sys.argv[1:]))
