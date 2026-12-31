"""Synthetic release packet fixtures. No fixture is a production trust anchor."""

from copy import deepcopy
from itertools import permutations
import unittest
from release import consistent, digest, protocol_digest


class ReleaseEvidence(unittest.TestCase):
    def setUp(self):
        self.build()

    def build(self):
        binding = {
            k: digest(k)
            for k in "jar resources corpus tests comparators inventory".split()
        }
        binding["pin"] = "a" * 40
        roles = [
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
        self.current = dict(
            components={"graph": "compute"},
            behaviors={"C.h": ["normal", "failure"]},
            binding=dict(binding),
            inputs={k: digest(k) for k in roles},
            coverage={
                "graph/lines": {
                    "C": dict(total=3, covered=3),
                    "Helper": dict(total=2, covered=1),
                },
                "graph/branches": {
                    "C": dict(total=2, covered=2),
                    "Helper": dict(total=0, covered=0),
                },
            },
        )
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
            artifacts={k: digest(k) for k in roles},
            measurements={
                "graph/lines": dict(
                    units={"C": 3, "Helper": 2}, minimum=4, rationale="Fixture lines"
                ),
                "graph/branches": dict(
                    units={"C": 2, "Helper": 0}, minimum=2, rationale="Fixture decisions"
                ),
                "graph/mutation": dict(
                    units={"edge": ["T.edge", "T.control"], "default": ["T.normal"]},
                    minimum=1, rationale="One surviving synthetic mutation allowed",
                ),
            },
            release=dict(
                grouping="Synthetic family assignments v1",
                development=[dict(id="pilot", raw=digest("pilot"),
                                  transformed=digest(["pilot"]), family=digest("group0"))],
                reserved=[
                    dict(id=name, raw=digest(name), transformed=digest([name]),
                         family=digest("group1"), status=status, result=digest([name, status]))
                    for name, status in [("A", "ok"), ("B", "rejected")]
                ],
            ),
            benchmark=dict(
                memory=dict(forks=["f1", "f2"], operations=512,
                            warmupNs=1200000000, result=digest("converted"))
            ),
            stochastic=dict(
                outcome=dict(seeds=[str(i) for i in range(384)],
                             radius=64, margin=120, powerBps=9500, basis="Synthetic count bounds")
            ),
            discrepancies={"D": dict(
                basis="Independent fixture calculation",
                reproduction=dict(test="T.edge", case=digest("edge input"),
                                  pinned=digest(3), scientific=digest(4)),
                control=dict(test="T.control", case=digest("ordinary input"),
                             pinned=digest(1), scientific=digest(1)),
            )},
            replay=dict(projections={"T.normal": digest("normal output")},
                        rationale="Exact deterministic fixture output"),
        )
        self.reports = {
            role: dict(
                role=role,
                binding=digest(binding),
                input=source,
                passed=True,
                evidence={"fixture": role},
            )
            for role, source in self.scope["artifacts"].items()
        }
        self.reports["graph/lines"]["evidence"] = dict(
            observed={"C": 3, "Helper": 1}, total=5, covered=4
        )
        self.reports["graph/branches"]["evidence"] = dict(
            observed={"C": 2, "Helper": 0}, total=2, covered=2
        )
        self.reports["graph/mutation"]["evidence"] = dict(
            observed={"edge": ["T.edge", "T.control"], "default": []}, total=2, covered=1
        )
        self.reports["D/scientific"]["evidence"] = dict(
            reproduction=dict(test="T.edge", case=digest("edge input"),
                              characterization=digest(3), correction=digest(4)),
            control=dict(test="T.control", case=digest("ordinary input"),
                         characterization=digest(1), correction=digest(1)),
        )
        self.reports["ci"]["evidence"] = dict(
            run="fixture-run", passed=list(self.scope["tests"]), failed=[], skipped=[]
        )
        self.reports["replay"]["evidence"] = {
            run: dict(raw=digest(run), projections={"T.normal": digest("normal output")})
            for run in ("first", "second")
        }
        self.reports["release"]["evidence"] = dict(
            records=deepcopy(self.scope["release"]["reserved"])
        )
        self.reports["benchmark"]["evidence"] = dict(
            memory={
                fork: dict(operations=512, warmupNs=1200000001, elapsedNs=900000000,
                           result=digest("converted"))
                for fork in ("f1", "f2")
            }
        )
        self.reports["stochastic"]["evidence"] = dict(
            outcome=dict(seeds=[str(i) for i in range(384)],
                         left=[1, 0]*192, right=[0, 1]*192)
        )
        self.runs = dict(
            binding=dict(binding),
            passed=list(self.scope["tests"]),
            skipped=[],
            failed=[],
            calls={test: ["C.h"] for test in self.scope["tests"]},
            artifacts={
                k: dict(input=v, output=digest(self.reports[k]), passed=True)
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
        self.current["kills"] = {
            "graph/mutation": {"edge": ["T.edge", "T.control"], "default": []}
        }
        self.current["protocol"] = protocol_digest(self.scope)
        self.current["calls"] = deepcopy(self.runs["calls"])
        self.current["outputs"] = {k: digest(v) for k, v in self.reports.items()}
        self.bind()

    def bind(self):
        self.packet.update(scope=digest(self.scope), observations=digest(self.runs))
        self.review.update(scope=digest(self.scope), packet=digest(self.packet))
        self.anchor = digest(self.review)

    def evaluate(self):
        return consistent(
            self.scope, self.runs, self.packet, self.review, self.anchor, self.reports,
            current=self.current,
        )

    def test_after_collection_changes(self):
        for role, name, field, value in (
            ("measurements", "graph/lines", "minimum", 0),
            ("measurements", "graph/branches", "minimum", 0),
            ("measurements", "graph/mutation", "minimum", 0),
            ("benchmark", "memory", "warmupNs", 1),
            ("stochastic", "outcome", "margin", 384),
            ("stochastic", "outcome", "powerBps", 9000),
        ):
            with self.subTest(name=name, field=field):
                self.build()
                first = self.anchor
                self.scope[role][name][field] = value
                self.bind()
                self.assertFalse(self.evaluate())
                # A separate study can have a different plan and fresh review.
                self.current["protocol"] = protocol_digest(self.scope)
                self.assertTrue(self.evaluate())
                self.anchor = first
                self.assertFalse(self.evaluate())

    def test_unchanged_observations_cannot_be_rescued(self):
        for role in ("stochastic", "benchmark"):
            with self.subTest(role=role):
                self.build()
                data = self.reports[role]["evidence"]
                if role == "stochastic":
                    # Absolute gap 56 plus radius 64 touches the strict margin.
                    data["outcome"]["right"][:112] = [0] * 112
                else:
                    data["memory"]["f1"]["warmupNs"] = 1199999999
                self.assertFalse(self.remeasure(role))
                if role == "stochastic":
                    self.scope[role]["outcome"]["margin"] = 121
                else:
                    self.scope[role]["memory"]["warmupNs"] = 1199999999
                self.bind()
                self.assertFalse(self.evaluate())

    def test_intact_fixture_and_absent_trust(self):
        self.assertTrue(self.evaluate())
        self.anchor = None
        self.assertFalse(self.evaluate())

    def test_whole_archive_against_current_inputs(self):
        # The review and all recorded digests remain intact in every case.
        for role, value in self.current["binding"].items():
            with self.subTest(role=role):
                self.build()
                self.current["binding"][role] = "b" * len(value)
                self.assertFalse(self.evaluate())
                del self.current["binding"][role]
                self.assertFalse(self.evaluate())
        for bad in [None, {}, {"binding": self.scope["binding"]}]:
            self.current = bad
            self.assertFalse(self.evaluate())

    def test_archive_against_current_role_inputs(self):
        # The archive, original review and all seven execution hashes stay intact.
        for role in self.current["inputs"]:
            with self.subTest(role=role):
                self.build()
                self.current["inputs"][role] = digest("replacement input")
                self.assertFalse(self.evaluate())
                del self.current["inputs"][role]
                self.assertFalse(self.evaluate())
        self.build()
        self.current["inputs"]["unlisted"] = digest("extra")
        self.assertFalse(self.evaluate())

    def test_rebound_role_inputs(self):
        # A new review of the wrong measurement input still fails comparison.
        for role in self.reports:
            with self.subTest(role=role):
                self.build()
                prior_review = self.anchor
                replacement = digest(["replacement", role])
                self.scope["artifacts"][role] = replacement
                self.runs["artifacts"][role]["input"] = replacement
                self.reports[role]["input"] = replacement
                self.assertFalse(self.remeasure(role))
                self.current["inputs"][role] = replacement
                self.assertTrue(self.evaluate())
                self.anchor = prior_review
                self.assertFalse(self.evaluate())

    def test_omitted_entire_scientific_record(self):
        del self.scope["discrepancies"]["D"], self.packet["dispositions"]["D"]
        for table in (self.scope["artifacts"], self.runs["artifacts"], self.reports):
            del table["D/scientific"]
        self.bind()
        self.assertFalse(self.evaluate())
        # An independent inventory can genuinely contain no discrepancies.
        del self.current["inputs"]["D/scientific"]
        self.assertFalse(self.evaluate())
        del self.current["outputs"]["D/scientific"]
        self.assertTrue(self.evaluate())

    def test_original_coverage_rows(self):
        # Recompute totals and every seal. Preserve the per-class denominator.
        role = "graph/lines"
        for c, helper in ((2, 2), (3, 2)):
            with self.subTest(c=c, helper=helper):
                self.build()
                self.reports[role]["evidence"].update(
                    observed={"C": c, "Helper": helper}, covered=c + helper
                )
                self.assertFalse(self.remeasure(role))
                rows = self.current["coverage"][role]
                rows["C"]["covered"], rows["Helper"]["covered"] = c, helper
                self.assertTrue(self.evaluate())

    def test_shifted_class_sizes(self):
        # Preserve the domain denominator, covered count and every hit count.
        role = "graph/lines"
        self.scope["measurements"][role]["units"].update(C=4, Helper=1)
        self.current["protocol"] = protocol_digest(self.scope)
        self.bind()
        self.assertFalse(self.evaluate())
        rows = self.current["coverage"][role]
        rows["C"]["total"], rows["Helper"]["total"] = 4, 1
        self.assertTrue(self.evaluate())

    def test_current_coverage_inventory(self):
        role = "graph/branches"
        self.scope["measurements"][role]["units"].pop("Helper")
        self.reports[role]["evidence"]["observed"].pop("Helper")
        self.assertFalse(self.remeasure(role))
        for change in (
            lambda coverage: coverage.pop(role),
            lambda coverage: coverage.update({"other/lines": {}}),
            lambda coverage: coverage[role].pop("Helper"),
            lambda coverage: coverage[role].update({"extra": dict(total=0, covered=0)}),
            lambda coverage: coverage[role]["C"].update(total=3),
            lambda coverage: coverage[role]["C"].update(covered=1),
            lambda coverage: coverage[role]["C"].pop("covered"),
            lambda coverage: coverage[role]["Helper"].update(total=False),
            lambda coverage: coverage[role]["Helper"].update(covered=0.0),
        ):
            self.build()
            change(self.current["coverage"])
            self.assertFalse(self.evaluate())

    def test_control_call_omission_after_rebinding(self):
        self.runs["calls"]["T.control"] = []
        self.bind()
        self.assertFalse(self.evaluate())
        # A known indirect control is still allowed.
        self.current["calls"]["T.control"] = []
        self.assertTrue(self.evaluate())

    def test_independent_call_map(self):
        self.group("C.other")
        self.current["calls"]["T.normal"].append("C.other")
        self.runs["calls"]["T.normal"].insert(0, "C.other")
        self.bind()
        self.assertTrue(self.evaluate())
        self.current["calls"]["T.normal"].append("C.other")
        self.assertFalse(self.evaluate())
        del self.current["calls"]["T.normal"]
        self.assertFalse(self.evaluate())

    def group(self, alias, target="C.h", test="T.normal"):
        self.current["behaviors"][alias] = ["normal"]
        self.scope["signatures"][alias] = dict(normal=[test])
        witness = dict(
            test=test, target=target, equivalence="Fixed default on the fixture"
        )
        self.packet["operations"][alias] = dict(normal=witness)
        return witness

    def test_inventory_changes_after_rebinding(self):
        # A grouped alias may have no direct calls. Current execution
        # counters alone cannot detect that it disappeared.
        for change in ("classification", "component", "alias", "behavior"):
            with self.subTest(change=change):
                self.build()
                self.group("C.alias")
                self.current["components"]["helper"] = "noncomputational"
                self.scope["components"]["helper"] = "noncomputational"
                self.packet["components"]["helper"] = dict(
                    classification="noncomputational", rationale="UI fixture"
                )
                self.bind()
                self.assertTrue(self.evaluate())
                old_review = self.anchor
                if change == "classification":
                    self.scope["components"]["helper"] = "compute"
                    self.packet["components"]["helper"]["classification"] = "compute"
                elif change == "component":
                    del self.scope["components"]["helper"]
                    del self.packet["components"]["helper"]
                elif change == "alias":
                    del self.scope["signatures"]["C.alias"]
                    del self.packet["operations"]["C.alias"]
                else:
                    del self.scope["signatures"]["C.h"]["failure"]
                    del self.packet["operations"]["C.h"]["failure"]
                self.bind()
                self.assertFalse(self.evaluate())
                # A new independent inventory and review can change scope.
                if change == "classification":
                    self.current["components"]["helper"] = "compute"
                elif change == "component":
                    del self.current["components"]["helper"]
                elif change == "alias":
                    del self.current["behaviors"]["C.alias"]
                else:
                    self.current["behaviors"]["C.h"] = ["normal"]
                self.assertTrue(self.evaluate())
                self.anchor = old_review
                self.assertFalse(self.evaluate())

    def test_behavior_inventory_is_an_unordered_set(self):
        self.current["behaviors"]["C.h"].reverse()
        self.assertTrue(self.evaluate())
        for value in (["normal", "normal", "failure"], ["normal", "failure", "state"], []):
            self.current["behaviors"]["C.h"] = value
            self.assertFalse(self.evaluate())
        self.build()
        self.current["behaviors"]["C.extra"] = ["normal"]
        self.assertFalse(self.evaluate())

    def test_group_requires_direct_representative(self):
        witness = self.group("C.other")
        self.bind()
        self.assertTrue(self.evaluate())
        del witness["equivalence"]
        self.bind()
        self.assertFalse(self.evaluate())

    def test_group_witness_must_exercise_same_behavior(self):
        # T.edge calls C.h, but the scope only credits it for C.h failure.
        self.group("C.other", test="T.edge")
        self.bind()
        self.assertFalse(self.evaluate())

    def test_group_may_use_a_different_eligible_test(self):
        test = "T.alternate"
        self.scope["tests"].append(test)
        self.runs["passed"].append(test)
        self.reports["ci"]["evidence"]["passed"].append(test)
        self.runs["artifacts"]["ci"]["output"] = digest(self.reports["ci"])
        self.current["outputs"]["ci"] = digest(self.reports["ci"])
        self.runs["calls"][test] = ["C.h"]
        self.scope["signatures"]["C.h"]["normal"].append(test)
        self.group("C.other", test=test)
        self.runs["calls"]["T.normal"].append("C.other")
        self.current["calls"] = deepcopy(self.runs["calls"])
        self.bind()
        self.assertTrue(self.evaluate())
        # The suite still calls both operations, but this test lost its target.
        self.runs["calls"][test] = ["C.other"]
        self.current["calls"] = deepcopy(self.runs["calls"])
        self.bind()
        self.assertFalse(self.evaluate())

    def test_group_chain_and_cycle(self):
        first = self.group("C.first")
        self.group("C.second", target="C.first")
        self.runs["calls"]["T.normal"].extend(["C.first", "C.second"])
        self.current["calls"] = deepcopy(self.runs["calls"])
        self.bind()
        self.assertFalse(self.evaluate())
        first["target"] = "C.second"
        self.bind()
        self.assertFalse(self.evaluate())

    def test_substituted_reports_with_valid_digests(self):
        for left, right in [
            ("graph/lines", "graph/branches"),
            ("release", "replay"),
            ("D/scientific", "benchmark"),
        ]:
            with self.subTest(left=left, right=right):
                self.build()
                results = self.runs["artifacts"]
                results[left], results[right] = results[right], results[left]
                self.bind()
                self.assertFalse(self.evaluate())

    def test_swapped_outputs_for_shared_inputs(self):
        for swap_reports in (False, True):
            with self.subTest(swap_reports=swap_reports):
                self.build()
                a, b = "graph/lines", "graph/branches"
                # Both measurements can legitimately use the same execution data.
                source = self.scope["artifacts"][a]
                self.current["inputs"][b] = self.current["inputs"][a]
                self.scope["artifacts"][b] = source
                self.reports[b]["input"] = source
                results = self.runs["artifacts"]
                results[b].update(input=source, output=digest(self.reports[b]))
                self.current["outputs"][b] = digest(self.reports[b])
                self.bind()
                self.assertTrue(self.evaluate())
                left, right = results[a], results[b]
                left["output"], right["output"] = right["output"], left["output"]
                if swap_reports:
                    self.reports[a], self.reports[b] = self.reports[b], self.reports[a]
                self.bind()
                self.assertFalse(self.evaluate())

    def test_report_inventory_and_content(self):
        for role in self.reports:
            with self.subTest(role=role):
                self.build()
                report = self.reports.pop(role)
                self.assertFalse(self.evaluate())
                self.reports[role] = report
                report["evidence"]["fixture"] = "modified after execution"
                self.assertFalse(self.evaluate())
        self.build()
        self.reports["unlisted"] = self.reports["ci"]
        self.assertFalse(self.evaluate())

    def test_rebound_report_still_has_to_match_execution(self):
        for key, value in [
            ("role", "replay"),
            ("binding", digest("other jar")),
            ("input", digest("other dataset")),
            ("passed", False),
            ("passed", 1),
            ("evidence", {}),
            ("evidence", None),
            ("undeclared", True),
        ]:
            with self.subTest(key=key, value=value):
                self.build()
                report = self.reports["release"]
                report[key] = value
                self.runs["artifacts"]["release"]["output"] = digest(report)
                self.bind()
                self.assertFalse(self.evaluate())

    def test_original_outputs(self):
        for role in self.reports:
            with self.subTest(role=role):
                self.build()
                self.current["outputs"][role] = digest("another run")
                self.assertFalse(self.evaluate())
                del self.current["outputs"][role]
                self.assertFalse(self.evaluate())
        self.build()
        self.current["outputs"]["extra"] = digest("extra")
        self.assertFalse(self.evaluate())

    def test_rebound_observations(self):
        # Each substitution on its own satisfies the role-specific constraints.
        for role in ("ci", "benchmark", "replay", "stochastic"):
            with self.subTest(role=role):
                self.build()
                prior = self.anchor
                data = self.reports[role]["evidence"]
                if role == "ci":
                    data["run"] = "another passing job"
                elif role == "benchmark":
                    data["memory"]["f1"]["elapsedNs"] += 1
                elif role == "replay":
                    data["first"]["raw"] = digest("other trace")
                else:
                    # Preserve counts but change which seed produced each outcome.
                    values = data["outcome"]["left"]
                    values[0], values[1] = values[1], values[0]
                self.runs["artifacts"][role]["output"] = digest(self.reports[role])
                self.bind()
                self.assertFalse(self.evaluate())
                self.current["outputs"][role] = digest(self.reports[role])
                self.assertTrue(self.evaluate())
                self.anchor = prior
                self.assertFalse(self.evaluate())

    def remeasure(self, role):
        # For content tests supply matching protocol and output records.
        # Independent plan changes are exercised separately via bind().
        self.current["protocol"] = protocol_digest(self.scope)
        self.current["outputs"][role] = digest(self.reports[role])
        self.runs["artifacts"][role]["output"] = digest(self.reports[role])
        self.bind()
        return self.evaluate()

    def test_nested_field_integrity(self):
        """Delete, null or substitute every position, then rebuild the digests."""
        def paths(obj, prefix=()):
            if isinstance(obj, (dict, list)):
                for key in (obj.keys() if isinstance(obj, dict) else range(len(obj))):
                    yield prefix + (key,)
                    yield from paths(obj[key], prefix + (key,))

        def payload(role):
            if role in self.reports:
                return self.reports[role]["evidence"]
            return getattr(self, role)

        # bind() writes these fields unconditionally. Test stale digests separately.
        generated = {("packet", "scope"), ("packet", "observations"),
                     ("review", "scope"), ("review", "packet")}
        accepted = set()
        for role in [*self.reports, "scope", "runs", "packet", "review", "current"]:
            self.build()
            for path in paths(payload(role)):
                if (role, path[0]) in generated:
                    continue
                for op in ("omit", "null", "container"):
                    self.build()
                    obj = payload(role)
                    for key in path[:-1]:
                        obj = obj[key]
                    key = path[-1]
                    if op == "omit":
                        del obj[key]
                    elif op == "null":
                        obj[key] = None
                    else:
                        obj[key] = [] if type(obj[key]) != list else {}
                    if role in self.reports:
                        ok = self.remeasure(role)
                    else:
                        self.bind()
                        ok = self.evaluate()
                    if ok:
                        self.assertEqual(op, "omit", (role, path))
                        accepted.add((role, path))
        self.assertEqual(accepted, set())
        self.build()
        self.reports["graph/mutation"]["evidence"]["observed"]["edge"] = []
        self.assertFalse(self.remeasure("graph/mutation"))

    def test_all_rebound_evidence_substitutions(self):
        for role, other in permutations(self.reports, 2):
            with self.subTest(role=role, other=other):
                self.build()
                self.reports[role]["evidence"] = deepcopy(self.reports[other]["evidence"])
                self.assertFalse(self.remeasure(role))

    def test_release_accounting(self):
        for edit in (
            lambda r: r.pop(),
            lambda r: r.reverse(),
            lambda r: r.append(r[0]),
            lambda r: r[0].update(raw=digest("new")),
            lambda r: r[1].update(status="ok"),
            lambda r: r[0].update(transformed=digest("stale")),
        ):
            self.build()
            edit(self.reports["release"]["evidence"]["records"])
            self.assertFalse(self.remeasure("release"))
        self.build()
        self.scope["release"]["development"][0]["id"] = "B"
        self.assertFalse(self.remeasure("release"))

    def test_split_overlap(self):
        # Include the expected rejection. It also belongs to the holdout.
        for index in (0, 1):
            for src, dst in (("raw", "raw"), ("raw", "transformed"),
                             ("transformed", "raw"), ("transformed", "transformed"),
                             ("family", "family")):
                with self.subTest(index=index, src=src, dst=dst):
                    self.build()
                    plan = self.scope["release"]
                    plan["development"][0][dst] = plan["reserved"][index][src]
                    self.assertFalse(self.remeasure("release"))

    def test_split_manifest(self):
        for change in (
            lambda plan: plan.pop("grouping"),
            lambda plan: plan.update(grouping=" "),
            lambda plan: plan.update(development=[]),
            lambda plan: plan["development"][0].pop("family"),
            lambda plan: plan["development"][0].update(raw="bad"),
            lambda plan: plan["development"].append(plan["development"][0]),
        ):
            self.build()
            change(self.scope["release"])
            self.assertFalse(self.remeasure("release"))
        self.build()
        plan = self.scope["release"]
        # Multiple records in one family are expected on the same side.
        plan["development"].append(dict(plan["development"][0], id="second"))
        self.assertTrue(self.remeasure("release"))

    def test_benchmark_protocol(self):
        for field, value in [
            ("operations", 513), ("operations", 512.0), ("warmupNs", 1199999999),
            ("elapsedNs", 0), ("elapsedNs", True), ("result", digest("incorrect")),
        ]:
            self.build()
            self.reports["benchmark"]["evidence"]["memory"]["f2"][field] = value
            self.assertFalse(self.remeasure("benchmark"))
        self.build()
        del self.reports["benchmark"]["evidence"]["memory"]["f2"]
        self.assertFalse(self.remeasure("benchmark"))

    def test_paired_counts(self):
        for side in ("left", "right"):
            self.build()
            data = self.reports["stochastic"]["evidence"]["outcome"]
            data[side][:110] = [1]*110
            self.assertTrue(self.remeasure("stochastic"))
            data[side][:112] = [1]*112
            self.assertFalse(self.remeasure("stochastic"))
        for edit in (
            lambda d: d["seeds"].reverse(),
            lambda d: d["right"].pop(),
            lambda d: d["left"].__setitem__(0, True),
            lambda d: d["left"].__setitem__(1, 2),
        ):
            self.build()
            edit(self.reports["stochastic"]["evidence"]["outcome"])
            self.assertFalse(self.remeasure("stochastic"))
        self.build()
        self.scope["stochastic"]["outcome"]["radius"] = 63
        self.assertFalse(self.remeasure("stochastic"))

    def test_zero_effect_power(self):
        # 2 exp(-53^2 / 768) > .05, but 2 exp(-54^2 / 768) < .05.
        study = self.scope["stochastic"]["outcome"]
        study["margin"] = 118
        self.assertTrue(self.remeasure("stochastic"))
        study["margin"] = 117
        self.assertFalse(self.remeasure("stochastic"))
        for power in (0, True, 9500.0, "9500", 9999, 10000, 10001):
            self.build()
            self.scope["stochastic"]["outcome"]["powerBps"] = power
            self.assertFalse(self.remeasure("stochastic"), power)

    def test_previous_schedule_is_inconclusive(self):
        # The old schedule fits the interval at observed delta zero, but cannot
        # establish the requested power, even when all observed pairs agree.
        seeds = [str(i) for i in range(128)]
        self.scope["stochastic"]["outcome"].update(seeds=seeds, radius=37, margin=40)
        self.reports["stochastic"]["evidence"]["outcome"].update(
            seeds=seeds, left=[1]*128, right=[1]*128)
        self.assertFalse(self.remeasure("stochastic"))

    def test_family_power(self):
        # With two endpoints the required slack rises to 59 counts.
        studies = self.scope["stochastic"]
        observations = self.reports["stochastic"]["evidence"]
        studies["second"] = deepcopy(studies["outcome"])
        observations["second"] = deepcopy(observations["outcome"])
        for study in studies.values():
            study.update(radius=68, margin=127)
        self.assertTrue(self.remeasure("stochastic"))
        studies["second"]["margin"] = 126
        self.assertFalse(self.remeasure("stochastic"))
        studies["second"].update(radius=67, margin=127)
        self.assertFalse(self.remeasure("stochastic"))

    def test_science_observations(self):
        role = "D/scientific"
        for field, value in [
            ("test", "T.control"), ("case", digest("ordinary input")),
            ("characterization", digest(4)), ("correction", digest(3)),
            ("correction", None), ("extra", True),
        ]:
            with self.subTest(field=field):
                self.build()
                self.reports[role]["evidence"]["reproduction"][field] = value
                self.assertFalse(self.remeasure(role))
        for key in ("test", "case"):
            self.build()
            plan = self.scope["discrepancies"]["D"]
            actual = self.reports[role]["evidence"]
            actual["control"][key] = plan["control"][key] = plan["reproduction"][key]
            self.assertFalse(self.remeasure(role))
        self.build()
        self.scope["discrepancies"]["D"]["control"]["pinned"] = digest(2)
        self.reports[role]["evidence"]["control"]["characterization"] = digest(2)
        self.assertFalse(self.remeasure(role))

    def shared_discrepancy(self):
        role = "E/scientific"
        self.current["inputs"][role] = self.current["inputs"]["D/scientific"]
        self.scope["artifacts"][role] = self.scope["artifacts"]["D/scientific"]
        self.runs["artifacts"][role] = deepcopy(self.runs["artifacts"]["D/scientific"])
        self.reports[role] = deepcopy(self.reports["D/scientific"])
        self.reports[role]["role"] = role
        plans = self.scope["discrepancies"]
        plans["E"] = deepcopy(plans["D"])
        decisions = self.packet["dispositions"]
        decisions["E"] = deepcopy(decisions["D"])
        return role, plans["E"], self.reports[role]["evidence"]

    def test_conflicting_shared_observations(self):
        for case, field, outcome, value in [
            ("reproduction", "pinned", "characterization", 5),
            ("reproduction", "scientific", "correction", 5),
            ("control", "pinned", "characterization", 2),
        ]:
            with self.subTest(case=case, field=field):
                self.build()
                role, plan, data = self.shared_discrepancy()
                self.assertTrue(self.remeasure(role))
                plan[case][field] = data[case][outcome] = digest(value)
                if case == "control":
                    plan[case]["scientific"] = data[case]["correction"] = digest(value)
                self.assertFalse(self.remeasure(role))

    def test_shared_case_cannot_disagree_across_roles(self):
        for swap in (False, True):
            with self.subTest(swap=swap):
                self.build()
                role, plan, data = self.shared_discrepancy()
                # This issue claims agreement on the very input that reproduces D.
                self.packet["dispositions"]["E"]["status"] = "resolved"
                plan["reproduction"]["pinned"] = digest(4)
                data["reproduction"]["characterization"] = digest(4)
                if swap:
                    for record in (plan, data):
                        record["reproduction"], record["control"] = (
                            record["control"], record["reproduction"]
                        )
                self.assertFalse(self.remeasure(role))

    def test_distinct_scientific_observations(self):
        for field, value in [("case", digest("another edge")), ("test", "T.normal")]:
            with self.subTest(field=field):
                self.build()
                role, plan, data = self.shared_discrepancy()
                plan["reproduction"][field] = data["reproduction"][field] = value
                plan["reproduction"]["pinned"] = digest(5)
                data["reproduction"]["characterization"] = digest(5)
                self.assertTrue(self.remeasure(role))

    def test_resolution_requires_agreement(self):
        role = "D/scientific"
        decision = self.packet["dispositions"]["D"]
        decision["status"] = "resolved"
        self.assertFalse(self.remeasure(role))
        self.scope["discrepancies"]["D"]["reproduction"]["pinned"] = digest(4)
        self.reports[role]["evidence"]["reproduction"]["characterization"] = digest(4)
        self.assertTrue(self.remeasure(role))
        decision["status"] = "bounded-exception"
        self.assertFalse(self.remeasure(role))

    def test_replay_projections(self):
        for key, value in [
            ("projections", {}), ("projections", {"T.edge": digest("normal output")}),
            ("projections", {"T.normal": digest("drift")}), ("raw", "invalid"),
        ]:
            self.build()
            self.reports["replay"]["evidence"]["second"][key] = value
            self.assertFalse(self.remeasure("replay"))
        self.build()
        runs = self.reports["replay"]["evidence"]
        runs["first"]["raw"] = runs["second"]["raw"]
        self.assertTrue(self.remeasure("replay"))
        del runs["second"]
        self.assertFalse(self.remeasure("replay"))

    def test_ci_cases(self):
        for key, value in [
            ("passed", ["T.normal"]), ("passed", ["T.normal", "T.edge", "T.edge"]),
            ("failed", ["T.normal"]), ("skipped", ["T.control"]), ("run", " "),
        ]:
            self.build()
            self.reports["ci"]["evidence"][key] = value
            self.assertFalse(self.remeasure("ci"))

    def test_rebound_coverage(self):
        for name, observed, total, covered in [
            ("lines", {"C": 3}, 3, 3),
            ("lines", {"C": 3, "extra": 1}, 5, 4),
            ("lines", {"C": 3, "Helper": True}, 5, 4),
            ("lines", {"C": 3, "Helper": 1.0}, 5, 4),
            ("lines", {"C": 4, "Helper": 0}, 5, 4),
            ("lines", {"C": 3, "Helper": -1}, 5, 2),
            ("lines", {"C": 2, "Helper": 1}, 5, 3),
            ("lines", {"C": 3, "Helper": 1}, 4, 4),
            ("lines", {"C": 3, "Helper": 1}, 5, 5),
            ("branches", {"C": 1, "Helper": 1}, 2, 2),
            ("branches", {"C": 2}, 2, 2),
            ("branches", {"C": 1, "Helper": 0}, 2, 1),
            ("branches", {"C": 2, "Helper": 0}, 2.0, 2),
        ]:
            with self.subTest(name=name, observed=observed, total=total, covered=covered):
                self.build()
                role = "graph/" + name
                self.reports[role]["evidence"].update(
                    observed=observed, total=total, covered=covered
                )
                self.assertFalse(self.remeasure(role))

    def test_mutant_witnesses_with_identical_counts(self):
        role = "graph/mutation"
        observed = self.current["kills"][role]
        observed["edge"].reverse()
        self.assertTrue(self.evaluate())
        observed["edge"].pop()
        self.assertFalse(self.evaluate())
        self.reports[role]["evidence"]["observed"]["edge"] = ["T.control"]
        self.assertTrue(self.remeasure(role))
        observed["edge"].append("T.control")
        self.assertFalse(self.evaluate())
        observed["edge"].pop()
        del observed["default"]
        self.assertFalse(self.evaluate())

    def test_mutant_outcomes(self):
        role = "graph/mutation"
        for observed, count in [
            ({"edge": ["T.edge"]}, 1),
            ({"edge": ["T.edge"], "other": []}, 1),
            ({"edge": [], "default": []}, 0),
            ({"edge": ["T.normal"], "default": []}, 1),
            ({"edge": ["T.edge", "T.edge"], "default": []}, 1),
            ({"edge": ["T.unknown"], "default": []}, 1),
            ({"edge": ["T.control"], "default": None}, 1),
            ({"edge": ["T.control"], "default": []}, True),
            ({"edge": ["T.edge", "T.control"], "default": []}, 2),
        ]:
            with self.subTest(observed=observed, count=count):
                self.build()
                self.reports[role]["evidence"].update(observed=observed, covered=count)
                self.assertFalse(self.remeasure(role))

    def test_measurement_scope(self):
        role = "graph/branches"
        for key, value in [
            ("units", {"C": 2, "Helper": False}),
            ("units", {"C": 2, "Helper": -1}),
            ("minimum", True),
            ("minimum", -1),
            ("minimum", 3),
            ("rationale", " "),
        ]:
            with self.subTest(key=key, value=value):
                self.build()
                self.scope["measurements"][role][key] = value
                self.assertFalse(self.remeasure(role))
        self.build()
        del self.scope["measurements"][role]
        self.assertFalse(self.remeasure(role))

    def test_zero_branch_scope(self):
        role = "graph/branches"
        self.scope["measurements"][role].update(
            units={"Helper": 0}, minimum=0, rationale="Only a straight-line method"
        )
        self.reports[role]["evidence"].update(observed={"Helper": 0}, total=0, covered=0)
        self.assertFalse(self.remeasure(role))
        del self.current["coverage"][role]["C"]
        self.assertTrue(self.evaluate())
        del self.reports[role]["evidence"]["observed"]["Helper"]
        self.assertFalse(self.remeasure(role))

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
