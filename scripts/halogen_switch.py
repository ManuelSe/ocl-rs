"""Compare ordinary and inverse-lookup development captures in matching seed order."""

from collections import Counter
from pathlib import Path
import sys
import json

from common import require
import halogen_angles
import halogen_capture as design
from halogen_paths import path, STRATEGIES


def compare(original, override):
    versions = (original, override)
    stats = [halogen_angles.inspect(file, 64) for file in versions]
    output = {}
    with original.open() as one, override.open() as two:
        for seed in design.SEEDS[:64]:
            for index, smiles in enumerate(design.CASES):
                for strategy, label in STRATEGIES.items():
                    lines = [[next(stream) for _ in range(4)] for stream in (one, two)]
                    if index < 6:
                        require(lines[0] == lines[1], "unrelated path affected")
                    counts = output.setdefault(smiles + "/" + label, [Counter(), Counter()])
                    for raw, bucket in zip(lines, counts, strict=True):
                        states, _ = path(iter(raw), seed, index, strategy)
                        bucket[states] += 1
    return dict(angles=stats, paths=output)


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
