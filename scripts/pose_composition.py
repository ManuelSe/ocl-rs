"""Check proposed movements against independent draws and rotations on three axes."""

import argparse
import math
import os
from tempfile import TemporaryDirectory

import pose_paths as paths
from common import Path, jar, local, require, run, sha, write

BASIS = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
COUNT = 2048


class Draws:
    """java.util.Random's specified 48-bit sequence, without Java code."""

    def __init__(self, seed):
        self.state = seed ^ 0x5DEECE66D

    def draw(self, n):
        self.state = (self.state * 0x5DEECE66D + 11) % (1 << 48)
        return self.state >> (48 - n)

    def uniform(self):
        return (self.draw(26) * 2**27 + self.draw(27)) / 2**53

    def ball(self):
        while True:
            q = [2 * self.uniform() - 1 for i in range(3)]
            if sum(x*x for x in q) < 1:
                return q


def rotate(points, vector):
    return list(paths.moves.transform(points, (0, 0, 0), vector))


def spin_error(old, delta, observed):
    expected = rotate(rotate(BASIS, old), delta)
    got = rotate(BASIS, observed)
    return max(math.dist(x, y) for x, y in zip(expected, got))


def check(draws, sign, old, state, observed):
    kind = int(3 * draws.uniform())
    error = 0.0
    if kind == 0:
        expected = [x + 2*d for x, d in zip(old, draws.ball())]
        require(math.dist(expected, state[:3]) < 1e-12, "shift")
    elif kind == 1:
        # Rg^2 = sum of all squared pair distances divided by twice N^2.
        c = paths.geometry(sign, old)[:5]
        radius = math.sqrt(sum(math.dist(x, y)**2 for x in c for y in c) / 50)
        delta = [2*x / radius for x in draws.ball()]
        if math.hypot(*delta) <= 0.0001:
            delta = [0.0] * 3
        error = spin_error(old[3:6], delta, state[3:6])
    else:
        delta = draws.uniform() * math.pi * (1 if draws.draw(1) else -1)
        kind += draws.draw(1)
        diff = state[4+kind] - old[4+kind] - delta
        require(abs(math.remainder(diff, math.tau)) < 1e-12, "torsion increment")
    require(kind == observed, "branch mismatch")
    return error


def compare(file, count=COUNT):
    first = later = failed = affected = 0
    maximum = 0.0
    with file.open() as source:
        for i, seed in enumerate(paths.SEEDS[:count]):
            sign = (-1)**i
            old = [0.0]*6 + [-sign*math.pi/3]*2
            draws = Draws(seed)
            seen = bad = False
            for t in range(1, paths.STEPS+1):
                state, kind, *_ = paths.frame(source.readline(), i, t, None if t == 1 else old)
                error = check(draws, sign, old, state, kind)
                if kind == 1:
                    if not seen:
                        require(error < 1e-9, "first rotation")
                        first += 1
                    else:
                        later += 1
                        if error > 1e-9:
                            bad = True
                            failed += 1
                    maximum = max(error, maximum)
                    seen = True
                old = state
            affected += bad
        require(not source.readline(), "extra observations")
    return dict(blocks=count, first=first, later=later, failedLater=failed,
                maxError=maximum, affected=affected, sha256=sha(file))


def capture(candidate, override=None):
    with TemporaryDirectory() as folder:
        cp = os.pathsep.join([folder, str(candidate)])
        probes = [paths.moves.probe, paths.first.PROBE, paths.PROBE]
        if override:
            probes.append(override)
        run("javac", "-proc:none", "-cp", candidate, "-d", folder, *probes)
        data = "".join(f"{seed} {(-1)**i}\n" for i, seed in enumerate(paths.SEEDS[:COUNT]))
        file = local / "pose-composition.txt"
        with file.open("wb") as out:
            run("java", "-ea", "-XX:ActiveProcessorCount=2", "-Xmx384m",
                "-cp", cp, "PosePathProbe", input=data.encode(), stdout=out, timeout=300)
        report = compare(file)
        report.update(jar=sha(candidate), override=sha(override) if override else None)
        return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--jar", type=Path, default=jar)
    parser.add_argument("--override", type=Path)
    args = parser.parse_args()
    result = capture(args.jar, args.override)
    write(local / "pose-composition.json", result)
    print(result)
    require(result["failedLater"] == 0, "rotation composition failed")
