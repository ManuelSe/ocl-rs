"""Relate each docking pose to its aligned input using intersection over all triples."""

from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import sys


def require(condition, name):
    if not condition:
        raise ValueError(name)


def analyze(folder):
    inputs, aligned = set(), set()
    poses = {}
    effects = Counter()
    variants = {}
    scores = {}
    indices = set(range(9))
    universe = {tuple(c) for c in combinations(range(9), 3)}

    def rows(mode):
        lines = (folder / mode).read_text().splitlines()
        require(len(lines) == (85 if mode == "subsets" else 20), "row count")
        for number, line in enumerate(lines):
            k, xyz, *parts = line.split()
            require(len(xyz) == 192 and len(bytes.fromhex(xyz)) == 96, "input hashes")
            inputs.add(xyz)
            trace = mode != "raw"
            n = 9 if mode == "subsets" and number == 0 else 3
            selected = ()
            if trace:
                conf, starts, parts = parts[:9], parts[9 : 9 + n], parts[9 + n :]
                require(len(set(conf)) == 9, "different starts")
                require(all(x.startswith("r") for x in conf), "rmsd")
                aligned.add(tuple(conf))
                rmsd = [float(x[1:].split("/")[0]) for x in conf]
                require(all(math.isfinite(x) and x >= 0 for x in rmsd), "distance")
                rank = sorted(range(9), key=rmsd.__getitem__)
                selected = tuple(int(s[1:]) for s in starts if s.startswith("s"))
                require(len(set(selected)) == n and set(selected) <= indices, "subset")
                require(
                    [rmsd[x] for x in selected] == sorted(rmsd[x] for x in selected),
                    "distance order",
                )
                if mode == "subsets":
                    require(0 < int(k) < 512, "mask bounds")
                    require(selected == tuple(x for x in rank if int(k) & 1 << x), "mask")
                elif mode == "ordered":
                    require(selected == tuple(rank[:3]), "encounter order")
            if mode != "subsets":
                require(int(k) == number, "trial")
            require(len(parts) == n, "pose count")
            result = {}
            for part in parts:
                energy, digest = part[1:].split("/")
                require(part.startswith("p") and len(digest) == 64, "pose")
                require(
                    len(bytes.fromhex(digest)) == 32 and math.isfinite(float(energy)), "pose data"
                )
                result[digest] = float(energy)
            require(
                len(result) == n and list(result.values()) == sorted(result.values()), "ranking"
            )
            yield tuple(sorted(selected)), result

    for selected, result in rows("subsets"):
        require(selected not in poses, "repeated subset")
        poses[selected] = result
        for digest, energy in result.items():
            scores.setdefault(digest, []).append(energy)
            effects[digest] += 1
            variants.setdefault(digest, indices.copy()).intersection_update(selected)
    full = poses.pop(tuple(range(9)))
    require(set(poses) == universe, "coverage")
    require(set(scores) == set(full) and set(effects.values()) == {29}, "multiplicity")
    require(all(len(v) == 1 for v in variants.values()), "ambiguous correspondence")
    mapping = {next(iter(v)): k for k, v in variants.items()}
    require(set(mapping) == indices, "bijection")
    by_pose = {tuple(result): key for key, result in poses.items()}
    require(len(by_pose) == 84, "projection")
    bests = [next(iter(result.values())) for result in poses.values()]
    counts = Counter(next(iter(result)) for result in poses.values())
    require(
        [counts[d] for d in full] == [math.comb(n, 2) for n in reversed(range(9))], "rank frequency"
    )
    rmsd = [float(x[1:].split("/")[0]) for x in next(iter(aligned))]
    top = sorted(rmsd)[:3]
    admissible = {k for k in poses if sorted(rmsd[i] for i in k) == top}
    require(len(admissible) > 1, "no boundary tie")
    best = [next(iter(poses[k].values())) for k in admissible]
    observed = {}
    for mode in ("ordered", "trace", "raw"):
        distinct = set()
        for selected, result in rows(mode):
            require(tuple(result) in by_pose, "unseen pose sequence")
            key = by_pose[tuple(result)]
            require(key in admissible, "cutoff")
            require(not selected or key == selected, "traced order")
            require(result == poses[key], "inconsistent subset energy")
            distinct.add(key)
        observed[mode] = len(distinct)
    require(len(inputs) == len(aligned) == 1, "changing geometry")
    return dict(
        triples=len(poses),
        observed=observed,
        all=[min(bests), max(bests)],
        eligible=len(admissible),
        best=[min(best), max(best)],
        rmsd=Counter(rmsd),
        maxSpread=max(max(s) - min(s) for s in scores.values()),
    )


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        print(Path(folder).name, json.dumps(analyze(Path(folder)), sort_keys=True))
