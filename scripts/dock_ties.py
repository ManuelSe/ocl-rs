"""Compare unmodified MCS docking with traced and ordered controls in isolated JVMs."""

import argparse
from pathlib import Path
import subprocess
import tempfile


def instrument(source, mode):
    def change(before, after):
        nonlocal source
        if source.count(before) != 1:
            raise ValueError(before)
        source = source.replace(before, after)

    if mode in ("ordered", "subsets"):
        change("confsWithRMSDs = new HashMap", "confsWithRMSDs = new LinkedHashMap")
    change(
        "for(Conformer conf : confSet) {",
        """
        java.util.List<Conformer> seen = new java.util.ArrayList<>();
        for(Conformer conf : confSet) {""",
    )
    change(
        "confsWithRMSDs.put(conf, rmsd);",
        """
        int i = seen.size();
        seen.add(conf);
        System.out.print(" r"+rmsd);
        for (Coordinates t : conf.getCoordinates())
            System.out.print("/"+t.x+","+t.y+","+t.z);
        """
        + ('if ((Integer.getInteger("tie.mask") & (1 << i)) != 0) ' if mode == "subsets" else "")
        + "confsWithRMSDs.put(conf, rmsd);",
    )
    change(
        "entry = iterator.next();",
        """
        entry = iterator.next();
        for (int j=0; j<seen.size(); j++)
            if(seen.get(j)==entry.getKey()) System.out.print(" s"+j);""",
    )
    return source


def capture(root, jar, out, assertion):
    source = (
        root / "src/main/java/com/actelion/research/chem/docking/DockingEngine.java"
    ).read_text()
    with tempfile.TemporaryDirectory() as tmp:
        for mode in ("subsets", "raw", "ordered", "trace"):
            sub = Path(tmp) / mode
            sub.mkdir()
            files = [Path(__file__).resolve().parents[1] / "validation/ensembles/DockTies.java"]
            if mode != "raw":
                altered = sub / "DockingEngine.java"
                altered.write_text(instrument(source, mode))
                files.append(altered)
            subprocess.run(["javac", "-proc:none", "-cp", jar, "-d", sub, *files], check=True)
            with (out / mode).open("x") as log:
                subprocess.run(
                    [
                        "java",
                        assertion,
                        "-Xmx512m",
                        "-XX:ActiveProcessorCount=2",
                        "-cp",
                        f"{sub}:{jar}",
                        "DockTies",
                        mode,
                    ],
                    stdout=log,
                    check=True,
                    timeout=600,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("root", "jar", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--disable", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    capture(args.root, args.jar, args.out, "-da" if args.disable else "-ea")
