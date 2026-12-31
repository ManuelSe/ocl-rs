"""Report integrity tests. Synthetic timings never enter a stored benchmark."""

from copy import deepcopy
import unittest
from unittest.mock import patch

import domain_bench as bench


class DomainChecks(unittest.TestCase):
    def setUp(self):
        plan = bench.workload()
        keys = self.keys = "a" * 64
        oracles = {
            "carbonyl": bench.digest([0, 0, 1, 1, 2, 3, 1, 1]),
            "rigidFit": bench.digest([[float(x) for x in row]
                                      for row in plan["rigidReferenceAngstrom"]]),
            "ffp512": keys,
            "isotopeEdit": bench.digest([*range(11), 10, 11, 12, 12, 12]),
            "mmffWater": bench.digest(plan["waterExpected"]),
            "stereo": bench.digest([0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7]),
        }
        rows = [
            dict(fork=fork, domain=name, workers=n,
                 operationsPerBatch=plan["operationsPerWorkerBatch"][name] * n,
                 peakRssKiB=1000, preflightNs=10**8, processNs=3 * 10**9,
                 measuredNs=[10**8] * 12, warmupNs=[10**8] * 12,
                 oracleSha256=oracles[name], gc=[dict(name="collector", collections=0, ms=0)])
            for fork, name, n in bench.order(plan)
        ]
        self.result = dict(plan=plan, runs=rows, wallNs=120 * 10**9,
                           summary=bench.summarize(plan, rows), provenance=bench.provenance(),
                           environment=bench.environment())

    def evaluate(self, result):
        with patch.object(bench, "output", return_value=self.keys):
            return bench.verify(dict(result=result, sha256=bench.digest(result)))

    def test_intact(self):
        self.assertEqual(self.result, self.evaluate(self.result))
        self.result["runs"][0]["gc"][0].update(ms=-1, collections=-1)
        self.assertEqual(self.result, self.evaluate(self.result))

    def test_water_cartesian_derivatives(self):
        for p in self.result["plan"]["waterAngstrom"]:
            _, gradient = bench.water_energy_gradient(p)
            for i, component in enumerate(gradient):
                for h in (1e-5, 1e-6):
                    hi, lo = p.copy(), p.copy()
                    hi[i] += h
                    lo[i] -= h
                    difference = (bench.water_energy_gradient(hi)[0]
                                  - bench.water_energy_gradient(lo)[0]) / (2 * h)
                    self.assertAlmostEqual(component, difference, delta=1e-6)

    def test_water_rigid_changes(self):
        rows = self.result["plan"]["waterExpected"]
        # Rotate (x,y,z) to (z,x,y) and translate. The derivatives rotate too.
        self.assertEqual(rows[2], [rows[0][i] for i in (0, 3, 1, 2, 6, 4, 5, 9, 7, 8)])
        self.assertEqual(rows[4], rows[3][:4] + rows[3][7:] + rows[3][4:7])
        self.assertEqual(rows[7], [rows[6][0]] + [-x for x in rows[6][1:]])

    def test_water_stale_expectation(self):
        for index in (0, 1, 9):
            changed = deepcopy(self.result["plan"])
            changed["waterExpected"][0][index] += 1
            with patch.object(bench, "read", return_value=changed):
                with self.assertRaisesRegex(ValueError, "water oracle mismatch"):
                    bench.workload()

    def test_broken_isotope_plan(self):
        for key, index, value in (("isotopeOrbits", 11, 9), ("alcohols", 0, "OCCCO"),
                                  ("operationsPerWorkerBatch", "isotopeEdit", 120)):
            changed = deepcopy(self.result["plan"])
            changed[key][index] = value
            with self.subTest(key=key), patch.object(bench, "read", return_value=changed):
                with self.assertRaises(ValueError):
                    bench.workload()

    def test_forged_payloads(self):
        for domain in ("ffp512", "carbonyl", "rigidFit", "stereo", "mmffWater", "isotopeEdit"):
            changed = deepcopy(self.result)
            for row in changed["runs"]:
                if row["domain"] == domain:
                    row["oracleSha256"] = "b" * 64
            changed["summary"] = bench.summarize(changed["plan"], changed["runs"])
            with self.subTest(domain=domain), self.assertRaisesRegex(ValueError, "unexpected oracle"):
                self.evaluate(changed)

    def test_inconsistent_fields(self):
        changes = [
            (("wallNs",), 0),
            (("runs", 0, "preflightNs"), 3 * 10**9),
            (("runs", 0, "gc"), []),
            (("runs", 0, "gc", 0, "ms"), -2),
            (("runs", 0, "gc", 0, "collections"), False),
            (("runs", 0, "operationsPerBatch"), 4096.0),
            (("runs", 0, "workers"), True),
            (("runs", 0, "fork"), False),
            (("runs", 0, "peakRssKiB"), True),
            (("runs", 0, "measuredNs", 0), 0),
            (("plan", "workers", 0), True),
            (("environment",), {}),
            (("environment", "utc"), "2026-01-01"),
            (("environment", "dirty"), 0),
            (("environment", "loadAverage"), [2, -1, 3]),
            (("environment", "affinity"), [0, 0]),
            (("summary", "carbonyl", "1", "volatile"), 0),
        ]
        for path, value in changes:
            changed = deepcopy(self.result)
            node = changed
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.evaluate(changed)

    def test_stale_checksum(self):
        with self.assertRaisesRegex(ValueError, "report checksum"):
            bench.verify(dict(result=self.result, sha256="0" * 64))


if __name__ == "__main__":
    unittest.main()
