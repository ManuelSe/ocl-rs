"""Apply the original comparisons to fresh JVMs with one omitted torsion record."""

import fcntl
import handed_capture as h
import handed_conformers as screen
import inverse_capture as study
from common import local, read, require, sha, write


def matching_forward(original, trial, seeds):
    dimension = 0
    for seed in seeds:
        for i in range(len(h.cases)):
            for slot in (1, 2, 3):
                raw = next(original, None)
                changed = next(trial, None)
                require(raw and changed, "truncated pair")
                screen.frame(raw, seed, i, slot)
                if i < 2:
                    require(raw == changed, "forward drift")
                    dimension += 1
                yield changed
    require(next(original, None) is None and next(trial, None) is None, "extra pairs")
    require(dimension == 6 * len(seeds), "forward count")


def main():
    path = local / "inverse-results.json"
    path.unlink(missing_ok=True)
    raw = local / "inverse-1.txt"
    inputs = read(local / "inverse-inputs.json")
    require(dict(**study.binding(), capture=sha(raw)) == inputs, "stale inputs")
    require(sha(local / "inverse-2.txt") == inputs["capture"], "capture mismatch")
    with (local / "handed-1.txt").open("rb") as a, raw.open("rb") as b:
        paired = matching_forward(
            (s.decode("ascii") for s in a), (s.decode("ascii") for s in b), h.seeds
        )
        result = screen.inspect(paired)
    require(dict(**study.binding(), capture=sha(raw)) == inputs, "changed inputs")
    write(
        path,
        dict(
            **inputs,
            **result,
            pairedForward=6 * h.N,
            diagnostic=sha(__file__),
            comparison=sha(screen.__file__),
            sector=sha(screen.two_rotors.__file__)
        ),
    )
    print(result["counts"], result["minimumOrientation"])
    print(
        "effects",
        sum(t["passed"] for t in result["tests"]),
        max(abs(t["delta"]) for t in result["tests"]),
    )
    require(result["passed"], "inspect inverse effects")


if __name__ == "__main__":
    with (local / "inverse.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
