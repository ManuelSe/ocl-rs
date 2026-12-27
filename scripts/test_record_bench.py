"""Fast controls for record benchmarks. Synthetic timings never enter reports."""

from copy import deepcopy
import hashlib
import unittest

import record_bench as rb


class RecordChecks(unittest.TestCase):
    def setUp(self):
        plan = self.plan = rb.read(rb.plan_path)
        payload, expected = rb.corpus(plan)
        self.outputs = tuple(hashlib.sha256(x).hexdigest() for x in (payload, expected))
        self.rows = [
            dict(domain=domain, fork=fork, workers=n, operationsPerBatch=n * 512,
                 preflightNs=10**8, processNs=3 * 10**9, uptimeMs=20, peakRssKiB=1000,
                 oracleSha256=self.outputs[domain != "copy"],
                 warmupNs=[10**8] * 12, measuredNs=[10**8] * 12)
            for fork, domain, n in rb.bench.order(plan)
        ]
        self.wall = 60 * 10**9

    def test_order_and_identity(self):
        payload, expected = rb.corpus(self.plan)
        def split(data):
            parts = [row.split(b"\t") for row in data.splitlines()]
            return list(zip(*parts, strict=True))

        ids, _ = split(payload)
        keys, values = split(expected)
        self.assertEqual(512, len(set(ids)))
        self.assertEqual(ids, keys)
        self.assertNotEqual(values[4], values[5])
        self.assertNotEqual(values[6], values[7])
        self.assertEqual(values[:8] * 64, values)
        summary = rb.summarize(self.plan, self.rows, self.wall)
        for value in summary.values():
            self.assertEqual(2, value["scale2over1"])
            self.assertEqual(0, value["1"]["madOpsPerSec"])
            self.assertFalse(value["2"]["volatile"])

    def test_wrong_records_across_all_forks(self):
        for row in self.rows:
            row["oracleSha256"] = self.outputs[row["domain"] == "copy"]
        with self.assertRaisesRegex(ValueError, "record checksum"):
            rb.summarize(self.plan, self.rows, self.wall)

    def test_measurement_controls(self):
        for field, invalid in (("peakRssKiB", 0), ("uptimeMs", True),
                               ("operationsPerBatch", 1), ("measuredNs", [0]),
                               ("processNs", 2400000000), ("workers", 3)):
            rows = deepcopy(self.rows)
            rows[0][field] = invalid
            with self.subTest(field=field), self.assertRaises(ValueError):
                rb.summarize(self.plan, rows, self.wall)
        for rows, wall in ((self.rows[:-1], self.wall), (self.rows[::-1], self.wall),
                           (self.rows, 1)):
            with self.assertRaises(ValueError):
                rb.summarize(self.plan, rows, wall)

    def test_report_binding(self):
        summary = rb.summarize(self.plan, self.rows, self.wall)
        result = dict(plan=self.plan, runs=self.rows, provenance=rb.provenance(),
                      wallNs=self.wall, summary=summary, environment=rb.bench.environment())
        digest = rb.bench.digest(result)
        rb.verify(dict(result=result, sha256=digest))
        with self.assertRaisesRegex(ValueError, "report checksum"):
            rb.verify(dict(result=result, sha256="0"*64))
        for field in ("provenance", "summary", "plan"):
            changed = dict(result, **{field: {}})
            with self.subTest(field=field), self.assertRaises(ValueError):
                rb.verify(dict(result=changed, sha256=rb.bench.digest(changed)))


if __name__ == "__main__":
    unittest.main()
