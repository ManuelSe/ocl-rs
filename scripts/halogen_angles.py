"""Post hoc lookup support diagnostic on saved four-slot paths."""

from collections import Counter
import json
from pathlib import Path
import sys

import halogen_capture as design
from halogen_paths import STRATEGIES
from handed_angles import angle
from common import require, sha


def inspect(path, n):
    tally = {}
    error = 0
    with path.open() as stream:
        for seed in design.SEEDS[:n]:
            for index, smiles in enumerate(design.CASES):
                order = (4, 2, 3, 1, 0) if index % 2 else range(5)
                for strategy, label in STRATEGIES.items():
                    counts = tally.setdefault(smiles + "/" + label, Counter())
                    for slot in range(1, 5):
                        fields = next(stream, "").split()
                        require(
                            fields[:4] == [str(strategy), str(slot), str(seed), smiles], "identity"
                        )
                        if fields[4:] == ["exhausted"]:
                            counts["stop"] += 1
                            continue
                        xyz = [list(map(float, fields[5 + 4 * i : 8 + 4 * i])) for i in order]
                        value = -angle(xyz[2], xyz[1], xyz[3], xyz[4])
                        error = max(error, abs(value - round(value)))
                        counts[str(round(value) % 360)] += 1
        require(next(stream, None) is None, "trailing row")
    return dict(
        blocks=n, largestResidual=error, counts=tally, trace=sha(path), checker=sha(Path(__file__))
    )


if __name__ == "__main__":
    print(json.dumps(inspect(Path(sys.argv[1]), int(sys.argv[2])), sort_keys=True, indent=2))
