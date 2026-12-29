"""Check local PR heads against a fixed upstream commit without changing any refs."""

import argparse
import json
import os
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path


def check(repo, base, heads, held):
    if not heads or not held.keys() <= heads.keys():
        raise ValueError("missing review heads")
    env = os.environ.copy()

    def git(*args, allow_conflict=False):
        result = subprocess.run(
            ["git", *args], cwd=repo, env=env, capture_output=True, text=True
        )
        if result.returncode == 1 and allow_conflict:
            return None
        result.check_returncode()
        return result.stdout.strip()

    def merge(left, right):
        return git("merge-tree", "--write-tree", "--no-messages", left, right,
                   allow_conflict=True)

    def commit(tree, left, right):
        return git("commit-tree", tree, "-p", left, "-p", right, "-m", "Review simulation")

    def integrate(names, squash=False):
        rev = base
        previous = git("rev-parse", base + "^{tree}")
        for name in names:
            tree = merge(rev, heads[name])
            if not tree:
                raise ValueError(f"aggregate conflict at {name}")
            if tree == previous:
                raise ValueError(f"redundant aggregate change at {name}")
            previous = tree
            if squash:
                # A squash commit records the patch but omits its branch parent.
                rev = git("commit-tree", tree, "-p", rev, "-m", "Review squash simulation")
            else:
                rev = commit(tree, rev, heads[name])
        return previous

    files = {}
    for name, rev in [("upstream", base), *heads.items()]:
        if len(rev) != 40 or not all(c in "0123456789abcdef" for c in rev):
            raise ValueError(f"invalid revision for {name}")
        if git("rev-parse", rev + "^{commit}") != rev:
            raise ValueError(f"invalid commit for {name}")
        if name != "upstream":
            fork = git("merge-base", base, rev)
            paths = git("diff", "--no-renames", "--name-only", "-z", fork, rev)
            if not paths:
                raise ValueError(f"empty change for {name}")
            files[name] = set(paths.rstrip("\0").split("\0"))

    with tempfile.TemporaryDirectory() as scratch:
        objects = git("rev-parse", "--path-format=absolute", "--git-path", "objects")
        env.update(GIT_OBJECT_DIRECTORY=scratch, GIT_ALTERNATE_OBJECT_DIRECTORIES=objects)
        pairs = 0
        conflicts = set()
        first = {}
        upstream_tree = git("rev-parse", base + "^{tree}")
        for name, rev in heads.items():
            tree = merge(base, rev)
            if not tree:
                raise ValueError(f"upstream conflict at {name}")
            if tree == upstream_tree:
                raise ValueError(f"already present upstream at {name}")
            first[name] = commit(tree, base, rev)
        for left, right in combinations(sorted(heads), 2):
            if files[left].isdisjoint(files[right]):
                continue
            pairs += 1
            direct = merge(heads[left], heads[right])
            if direct != merge(heads[right], heads[left]):
                raise ValueError(f"order-dependent pair {left}, {right}")
            forward = merge(first[left], heads[right])
            backward = merge(first[right], heads[left])
            if forward != backward:
                raise ValueError(f"order-dependent pair on upstream {left}, {right}")
            if not direct or not forward:
                conflicts.add((left, right))
        expected = {tuple(sorted(pair)) for pair in held.items()}
        if conflicts != expected:
            raise ValueError(f"unexpected conflict set {conflicts}, expected {expected}")
        ready = sorted(heads.keys() - held.keys())
        tree = integrate(ready)
        if integrate(reversed(ready)) != tree:
            raise ValueError("order-dependent aggregate")
        for order in (ready, reversed(ready)):
            if integrate(order, squash=True) != tree:
                raise ValueError("aggregate differs after squash")
        return dict(base=base, heads=len(heads), overlapping_pairs=pairs,
                    aggregate_checks=["forward", "reverse", "squash-forward", "squash-reverse"],
                    pair_checks=["direct", "reverse", "upstream-left", "upstream-right"],
                    conflicts=sorted(conflicts), integrated=len(ready), tree=tree)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("base")
    parser.add_argument("heads", type=Path, help="JSON mapping draft names to full commit hashes")
    parser.add_argument("--hold", nargs=2, action="append", default=[], metavar=("DRAFT", "PEER"))
    args = parser.parse_args()
    print(json.dumps(check(args.repo, args.base, json.loads(args.heads.read_text()),
                           dict(args.hold)), indent=2))
