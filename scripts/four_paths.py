"""Describe same-seed path agreement separately from the four-rotor marginal tests."""

from hashlib import sha256
from itertools import combinations

import numpy as np

from common import local, read, require, write
from four_rotors import MODES, SLOTS, plan


def describe(tensor):
    require(tensor.shape == (plan.N, 2, 3, SLOTS, 2), "tensor")
    state, mask = tensor[..., 0], tensor[..., 1]
    present = state != 81
    require((state <= 81).all() and np.isin(mask, [0, 8, 12, 14, 15]).all(), "events")
    require((mask[~present] == 0).all(), "exhausted distance")
    require(present[..., 0].all() and not present[..., -1].any(), "endpoints")
    require(not (~present[..., :-1] & present[..., 1:]).any(), "resurrection")
    out = {}
    for j, mode in enumerate(MODES):
        records = []
        for a, b in combinations(range(3), 2):
            left, right = tensor[:, j, a], tensor[:, j, b]
            equal = left == right
            same = np.all(equal, axis=-1)
            length = np.sum(np.logical_and.accumulate(same, axis=1), axis=1)
            hist = np.bincount(length, minlength=SLOTS + 1)
            gap = np.sum(present[:, j, a], axis=1) - np.sum(present[:, j, b], axis=1)
            records.append(
                dict(
                    pair=[a, b],
                    sameFirstSector=int(equal[:, 0, 0].sum()),
                    sameFirstFoldMask=int(equal[:, 0, 1].sum()),
                    sameLength=int(np.count_nonzero(gap == 0)),
                    maxLengthGap=int(np.abs(gap).max()),
                    sameSequence=int(hist[SLOTS]),
                    identicalPrefix=hist.tolist(),
                )
            )
        out[str(mode)] = dict(returned=present[:, j].sum(axis=(0, 2)).tolist(), comparisons=records)
    return out


def analyze():
    main = read(local / "four-rotors.json")
    raw = (local / "four-rotors-audit.bin").read_bytes()
    require(sha256(raw).hexdigest() == main["frames"], "different recount")
    require(not main["ties"], "boundary ties")
    tensor = np.frombuffer(raw, dtype=np.uint8).reshape(plan.N, 2, 3, SLOTS, 2)
    counts = describe(tensor)
    for mode in MODES:
        bins = np.array(main["counts"][str(mode)])
        require(bins.shape == (3, SLOTS, 86), "counts")
        totals = bins[:, :, :81].sum(axis=(1, 2))
        require(totals.tolist() == counts[str(mode)]["returned"], "presence totals")
    return dict(frames=main["frames"], blocks=plan.N, observations=counts)


if __name__ == "__main__":
    write(local / "four-paths.json", analyze())
