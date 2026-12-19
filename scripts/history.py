"""Rebuild both sides of OpenChemLib #184 without modifying the reference checkout."""

import os
import shutil
import tempfile
import zipfile

from common import (
    Path,
    git,
    jar,
    java,
    local,
    loads,
    pilot,
    require,
    run,
    sha,
    up,
    write,
    output,
)

before = "4a8ecf04f5d05ea4ecd04726c86faf3377ad68fa"
after = "2b68fc53aeafb97a4c41da0dc0b718b85ecebe15"


def reproduce(mvn):
    require(git("rev-parse", after + "^") == before, "history changed")
    require(
        git("diff", "--name-only", before, after)
        == "src/main/java/com/actelion/research/chem/conf/BondAngleSet.java",
        "review historical delta",
    )
    evidence = {}
    for rev in (before, after):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            archive = folder / "src.zip"
            run("git", "-C", up, "archive", "-o", archive, rev, "src")
            with zipfile.ZipFile(archive) as z:
                z.extractall(folder)
            shutil.copy("scripts/source.xml", folder / "pom.xml")
            mvn(folder, "package")
            artifact = folder / "target" / jar.name
            command = java("BridgeTest", rev, str(artifact))
            i = command.index("-cp") + 1
            command[i] = os.pathsep.join(
                [str(artifact), str(pilot / "target/test-classes")]
                + [
                    p
                    for p in command[i].split(os.pathsep)
                    if Path(p).resolve() != jar.resolve()
                ]
            )

            def sample():
                return loads(output(*command, timeout=90))

            first = sample()
            require(first == sample(), "unstable historical replay")
            evidence[rev] = dict(jar=sha(artifact), measurements=first)
            print(rev, first)
    write(local / "history.json", evidence)
