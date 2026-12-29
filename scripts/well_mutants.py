"""Sensitivity checks for the standalone search experiment, outside the gate denominator."""

import os
from tempfile import TemporaryDirectory

import pose_acceptance as a
from common import Path, jar, output, require, run, up

ENGINE = up / "src/main/java/com/actelion/research/chem/docking/DockingEngine.java"
CHANGES = {
    "inclusive cutoff": ("energyMC<MINI_CUTOFF", "energyMC<=MINI_CUTOFF"),
    "unrelaxed energy": ("energy = pose.getFGValue(new double[bestState.length]);", "energy = energyMC;"),
    "no tie draw": ("energy<oldEnergy", "energy<=oldEnergy"),
    "wrong sign": ("-dE / BOLTZMANN_FACTOR", "dE / BOLTZMANN_FACTOR"),
    "wrong temperature": ("-dE / BOLTZMANN_FACTOR", "-dE / 1.0"),
    "compare to best": ("energy - oldEnergy", "energy - bestEnergy"),
    "lost rollback": ("pose.setState(oldState);", ""),
    "forget best": ("pose.setState(bestState);", "pose.setState(oldState);"),
    "constraints retained": ("pose.removeConstraints();", ""),
    "energy returned": ("return pose.getScore();", "return bestEnergy;"),
}


def challenge(probe=a.PROBE):
    text = ENGINE.read_text()
    head, search = text.split("private double mcSearch(")
    search, rest = search.split("public void setMCSReference(")
    cases = a.schedule(True)
    data = "".join(" ".join(map(str, (seed, *levels))) + "\n" for seed, levels in cases)
    for name, (before, after) in {"control": ("energyMC<", "energyMC<"), **CHANGES}.items():
        require(search.count(before) == 1, name)
        with TemporaryDirectory() as scratch:
            patch = Path(scratch) / ENGINE.name
            patch.write_text(head + "private double mcSearch(" + search.replace(before, after)
                             + "public void setMCSReference(" + rest)
            run("javac", "-proc:none", "-cp", jar, "-d", scratch, patch, probe, a.moves.probe)
            result = output("java", "-ea", "-XX:ActiveProcessorCount=2", "-Xmx512m",
                            "-cp", os.pathsep.join([scratch, str(jar)]),
                            "PoseAcceptance", "relax", input=data, timeout=120)
            try:
                a.check(cases, result.splitlines(), True)
            except ValueError as ex:
                require(name != "control" and str(ex).startswith(("wrong events at ", "wrong draw at ")),
                        "unexpected rejection")
                print(name, ex, flush=True)
            else:
                require(name == "control", f"survivor {name}")
                print("control passed", flush=True)


if __name__ == "__main__":
    challenge()
