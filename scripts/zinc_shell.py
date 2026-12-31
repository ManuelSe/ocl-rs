"""Exhaustive proper rotations for a four-point receptor alignment."""

from itertools import permutations
import json
import numpy as np

ZN = np.array([-6.720, -1.684, 15.288])
OCC = (
    np.array([ZN, [-7.451, -0.821, 13.649], [-5.944, -3.406, 14.670], [-8.181, -2.362, 16.497]])
    - ZN
)
N1 = np.array([-5.424, -0.555, 16.188]) - ZN
AXIS = [[0, 0, 2.2], [0, 0, -2.2]]
TEMPLATES = [
    [[2.074, 0, -0.733], [-1.037, 1.796, -0.733], [-1.037, -1.796, -0.733], AXIS[0]],
    AXIS + [[-1.1, 1.905, 0], [-1.1, -1.905, 0], [2.2, 0, 0]],
    AXIS + [[x, y, 0] for x in (1.555, -1.555) for y in (1.555, -1.555)],
]


def oracle():
    outcomes = []
    for template in TEMPLATES:
        fits = []
        for ids in permutations(range(len(template)), 3):
            x = np.array([[0, 0, 0], *[template[i] for i in ids]])
            y = OCC - OCC.mean(axis=0)
            centered = x - x.mean(axis=0)
            u, _, v = np.linalg.svd(centered.T @ y)
            r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ v))]) @ v
            assert abs(np.linalg.det(r) - 1) < 1e-12
            d = np.sqrt(np.sum((centered @ r - y) ** 2) / 4)
            sites = []
            for i, p in enumerate(template):
                if i in ids:
                    continue
                q = (np.array(p) - x.mean(axis=0)) @ r + OCC.mean(axis=0)
                sites.append(2.2 * q / np.linalg.norm(q))
            fits.append((d, ids, sites))
        outcomes.append((len(fits), min(f[0] for f in fits)))
        if len(template) == 4:
            distances = [np.linalg.norm(points[0] - N1) for d, _, points in fits if d < 0.3]
            reverse = [np.linalg.norm(points[0] - 2 * N1) for d, _, points in fits if d < 0.3]
            occupied = [
                np.linalg.norm(points[0] - site)
                for d, _, points in fits
                if d < 0.3
                for site in OCC[1:]
            ]
            worst = min(min(d for d, ids, _ in fits if ids[0] == i) for i in range(4))
            maximum = max(min(d for d, ids, _ in fits if ids[0] == i) for i in range(4))
    if not (
        len(distances) == 12
        and maximum < min(d for n, d in outcomes[1:])
        and worst == outcomes[0][1]
        and max(distances) < 0.6
        and min(occupied) > 0.8
        and min(reverse) > 0.8
    ):
        raise ValueError("shell")
    return dict(
        rmsd=[(n, round(float(d), 8)) for n, d in outcomes],
        restricted=round(float(maximum), 8),
        native=[round(float(x), 8) for x in (min(distances), max(distances))],
        occupied=round(float(min(occupied)), 8),
        radial=round(float(min(reverse)), 8),
    )


if __name__ == "__main__":
    print(json.dumps(oracle(), sort_keys=True, indent=2))
