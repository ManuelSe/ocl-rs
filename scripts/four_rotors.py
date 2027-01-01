"""Paired slot and end-distance comparisons for four-rotor chains."""

from hashlib import file_digest, sha256
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

import four_rotor_capture as plan
from common import local, require, read, sha, write

PATHS = ((0, 1, 2, 3, 4, 5, 6), (6, 5, 4, 3, 2, 1, 0), (6, 5, 0, 1, 2, 3, 4))
MODES = (2, 4)
CUTOFFS = (4, 5, 6, 7)
SLOTS = 82


def dot(a, b):
    return (a * b).sum(axis=-1)


def events(points):
    require(np.isfinite(points).all(), "nonfinite coordinates")
    diff = points[:, 1:] - points[:, :-1]
    length = np.sqrt(dot(diff, diff))
    require(((length > 1.1) & (length < 1.95)).all(), "bond length")
    axis = diff[:, 1:-1] / length[:, 1:-1, None]

    def project(v):
        return v - dot(axis, v)[:, :, None] * axis

    x, y = project(-diff[:, :-2]), project(diff[:, 2:])
    scale = np.sqrt(dot(x, x) * dot(y, y))
    require((scale > 0.25).all(), "degenerate torsion")
    cosine = dot(x, y) / scale
    signed = dot(axis, np.cross(x, y))
    digits = np.where(cosine < -0.5, 0, np.where(signed > 0, 1, 2))
    ties = int(np.count_nonzero((cosine == -0.5) | ((signed == 0) & (cosine >= -0.5))))
    ends = points[:, 0] - points[:, -1]
    distance2 = dot(ends, ends)
    folds = distance2[:, None] < np.square(CUTOFFS)
    return digits @ [27, 9, 3, 1], folds @ [1, 2, 4, 8], ties


def block(stream, seeds):
    rows = []
    loc = []
    result = np.zeros((len(seeds), 2, 3, SLOTS, 2), dtype=np.uint8)
    result[..., 0] = 81
    for n, seed in enumerate(seeds):
        for j, mode in enumerate(MODES):
            for k, name in enumerate(plan.CASES):
                ended = False
                for slot in range(SLOTS):
                    raw = next(stream, b"")
                    header = f"{mode} {slot+1} {seed} {name} ".encode()
                    require(raw.startswith(header) and raw.endswith(b"\n"), "schedule")
                    rest = raw[len(header) :]
                    if rest == b"exhausted\n":
                        require(slot > 0, "empty path")
                        ended = True
                    else:
                        require(not ended and slot < SLOTS - 1, "invalid exhaustion")
                        require(rest.count(b" ") == 48, "field count")
                        rows.append(rest)
                        loc.append((n, j, k, slot))
    data = np.fromstring(b"".join(rows), sep=" ", dtype=np.float64)
    require(data.size == 49 * len(rows), "numeric rows")
    data = data.reshape(-1, 49)
    pick = tuple(np.array(loc).T)
    order = np.array(PATHS)[pick[2]]
    atoms = data[:, :28].reshape(-1, 7, 4)[np.arange(len(rows))[:, None], order]
    require((atoms[:, :, 0] == [6] * 6 + [17]).all(), "path elements")
    bonds = np.array(
        [[abs(p.index(a) - p.index(b)) == 1 for a, b in combinations(range(7), 2)] for p in PATHS]
    )
    require((data[:, 28:] == bonds[pick[2]]).all(), "path bonds")
    states, masks, ties = events(atoms[:, :, 1:])
    result[pick] = np.stack([states, masks], axis=-1)
    return result, ties


def summarize(tensor):
    require(tensor.shape == (plan.N, 2, 3, SLOTS, 2), "tensor")
    counts = {}
    largest = 0
    failures = []
    effects = 0
    for j, mode in enumerate(MODES):
        obs = tensor[:, j]
        totals = np.zeros((3, SLOTS, 86), dtype=np.int64)
        for k in range(3):
            for slot in range(SLOTS):
                state, mask = obs[:, k, slot].T
                totals[k, slot, :82] = np.bincount(state, minlength=82)
                totals[k, slot, 82:] = np.count_nonzero(mask[:, None] & [1, 2, 4, 8], axis=0)
        for a, b in combinations(range(3), 2):
            gaps = np.abs(totals[a] - totals[b])
            effects += gaps.size
            largest = max(largest, int(gaps.max()))
            for slot, event in np.argwhere(gaps / plan.N + plan.RADIUS >= plan.MARGIN):
                failures.append([mode, a, b, int(slot + 1), int(event), int(gaps[slot, event])])
        counts[str(mode)] = totals.tolist()
    require(effects == plan.EFFECTS, "comparison family")
    return dict(counts=counts, maxGap=largest, failures=failures, comparisons=effects)


def check_repeat(path, expected):
    with path.open("rb") as raw:
        require(file_digest(raw, "sha256").hexdigest() == expected, "second capture")


def analyze():
    power = plan.plan()
    meta = read(local / "four-rotor-capture.json")
    require(meta == dict(**plan.binding(), capture=meta["capture"]), "capture inputs")
    check_repeat(local / "four-rotors-2.txt", meta["capture"])
    pieces = []
    ties = 0
    digest = sha256()
    with (local / "four-rotors-1.txt").open("rb") as f:

        def lines():
            for row in f:
                digest.update(row)
                yield row

        stream = lines()
        for n in range(0, plan.N, 64):
            values, extra = block(stream, plan.SEEDS[n : n + 64])
            pieces.append(values)
            ties += extra
        require(next(stream, None) is None and digest.hexdigest() == meta["capture"], "capture")
    tensor = np.concatenate(pieces)
    with (local / "four-rotors-audit.bin").open("rb") as f:
        require(f.read() == tensor.tobytes(), "independent per-frame disagreement")
    result = summarize(tensor)
    result.update(
        blocks=plan.N,
        margin=plan.MARGIN,
        radius=plan.RADIUS,
        power=power,
        ties=ties,
        collector=meta,
        checker=sha(__file__),
        numpy=np.__version__,
        audit=sha(plan.ROOT / "validation/ensembles/FourRotorAudit.java"),
        frames=sha256(tensor.tobytes()).hexdigest(),
    )
    write(local / "four-rotors.json", result)
    return not result["failures"]


if __name__ == "__main__":
    sys.exit(0 if analyze() else 2)
