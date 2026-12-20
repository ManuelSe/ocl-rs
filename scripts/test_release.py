"""Synthetic release packet fixtures. No fixture is a production trust anchor."""

import unittest
from release import consistent, digest


class ReleaseEvidence(unittest.TestCase):
    def setUp(self):
        self.build()

    def build(self):
        binding = {
            k: digest(k)
            for k in "jar resources corpus tests comparators inventory".split()
        }
        binding["pin"] = "a" * 40
        self.scope = dict(
            binding=dict(binding),
            authors=["author"],
            components={"graph": "compute"},
            signatures={"C.h": dict(normal=["T.normal"], failure=["T.edge"])},
            domains=dict(
                graph=dict(
                    independent=["T.normal"],
                    boundary=["T.edge"],
                    negative=["T.control"],
                )
            ),
            tests=["T.normal", "T.edge", "T.control"],
            unknowns=[],
            artifacts={
                k: digest(k)
                for k in [
                    "benchmark",
                    "replay",
                    "release",
                    "stochastic",
                    "ci",
                    "graph/branches",
                    "graph/lines",
                    "graph/mutation",
                    "D/scientific",
                ]
            },
            discrepancies={"D": ["T.edge", "T.control"]},
        )
        self.runs = dict(
            binding=dict(binding),
            passed=list(self.scope["tests"]),
            skipped=[],
            failed=[],
            calls={test: ["C.h"] for test in self.scope["tests"]},
            artifacts={
                k: dict(input=v, output=digest([k]), passed=True)
                for k, v in self.scope["artifacts"].items()
            },
        )
        self.packet = dict(
            components={
                "graph": dict(classification="compute", rationale="public graph API")
            },
            operations={
                "C.h": {
                    "normal": dict(target="C.h", test="T.normal"),
                    "failure": dict(target="C.h", test="T.edge"),
                }
            },
            domains={
                "graph": dict(
                    independent="T.normal",
                    boundary="T.edge",
                    negative="T.control",
                    limitations="Synthetic single component",
                )
            },
            dispositions={
                "D": dict(
                    status="bounded-exception",
                    bounds="fixture only",
                    reason="fixture edge",
                )
            },
        )
        self.review = dict(
            decision="accepted",
            reviewer="fixture-reviewer",
            date="2026-01-01",
            findings="Synthetic packet for consistency tests only",
        )
        self.bind()

    def bind(self):
        self.packet.update(scope=digest(self.scope), observations=digest(self.runs))
        self.review.update(scope=digest(self.scope), packet=digest(self.packet))
        self.anchor = digest(self.review)

    def evaluate(self):
        return consistent(self.scope, self.runs, self.packet, self.review, self.anchor)

    def test_intact_fixture_and_absent_trust(self):
        self.assertTrue(self.evaluate())
        self.anchor = None
        self.assertFalse(self.evaluate())

    def test_group_requires_direct_representative(self):
        self.scope["signatures"]["C.other"] = dict(normal=["T.normal"])
        witness = dict(
            test="T.normal", target="C.h", equivalence="Fixed default on the fixture"
        )
        self.packet["operations"]["C.other"] = dict(normal=witness)
        self.bind()
        self.assertTrue(self.evaluate())
        del witness["equivalence"]
        self.bind()
        self.assertFalse(self.evaluate())

    def test_binding_types(self):
        for role in self.scope["binding"]:
            self.build()
            self.runs["binding"][role] = self.scope["binding"][role] = None
            self.bind()
            self.assertFalse(self.evaluate())

    def test_omitted_discrepancy(self):
        self.scope["discrepancies"].clear()
        self.packet["dispositions"].clear()
        self.bind()
        self.assertFalse(self.evaluate())

    def test_wrong_semantic_witness(self):
        self.packet["operations"]["C.h"]["normal"]["test"] = "T.control"
        self.bind()
        self.assertFalse(self.evaluate())

    def test_drift(self):
        for obj, key in [
            (self.scope["binding"], "resources"),
            (self.scope["binding"], "jar"),
            (self.scope["binding"], "pin"),
            (self.runs["artifacts"]["release"], "input"),
            (self.runs["artifacts"]["benchmark"], "output"),
            (self.packet["dispositions"]["D"], "bounds"),
            (self.review, "reviewer"),
        ]:
            with self.subTest(key=key):
                old = obj[key]
                obj[key] = "changed"
                self.assertFalse(self.evaluate())
                obj[key] = old

    def test_consistent_digests_do_not_excuse_gaps(self):
        # Recompute every digest after each corruption. The semantics alone must reject it.
        for path, value in [
            (("runs", "calls", "T.normal"), "prefixC.hSuffix"),
            (("runs", "calls", "T.normal"), {"C.h": False}),
            (("runs", "artifacts", "replay", "output"), "?"),
            (("runs", "artifacts", "release", "failed"), ["case"]),
            (("runs", "timeouts"), ["T.control"]),
            (("scope", "authors"), [None]),
            (("scope", "tests"), {t: 1 for t in self.runs["passed"]}),
            (("scope", "unknowns"), ["unclassified"]),
            (("scope", "artifacts", "ci"), None),
            (("runs", "skipped"), ["T.edge"]),
            (("runs", "failed"), ["T.control"]),
            (("runs", "passed"), ["T.normal", "T.edge", "T.edge"]),
            (("runs", "calls", "T.normal"), []),
            (("runs", "binding", "resources"), "old"),
            (("runs", "artifacts", "graph/mutation", "passed"), False),
            (("runs", "artifacts", "stochastic", "input"), "stale"),
            (("runs", "artifacts", "release", "output"), ""),
            (("packet", "components", "graph", "classification"), "excluded"),
            (("packet", "operations"), {}),
            (("packet", "operations", "C.h"), {}),
            (("packet", "domains", "graph", "negative"), "T.normal"),
            (("packet", "domains", "graph", "lines"), "ci"),
            (("packet", "dispositions"), {}),
            (("packet", "dispositions", "D", "status"), "pending"),
            (("packet", "dispositions", "D", "scientific"), "benchmark"),
            (("review", "reviewer"), "author"),
            (("review", "reviewer"), "AUTHOR"),
            (("review", "reviewer"), "author "),
            (("review", "date"), "impossible"),
            (("review", "decision"), "pending"),
            (("review", "findings"), " "),
        ]:
            with self.subTest(path=path):
                self.build()
                root, *steps = path
                obj = getattr(self, root)
                for key in steps[:-1]:
                    obj = obj[key]
                obj[steps[-1]] = value
                self.bind()
                self.assertFalse(self.evaluate())


if __name__ == "__main__":
    unittest.main()
