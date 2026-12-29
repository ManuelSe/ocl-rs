"""Small synthetic controls for the missing mapping diagnostic."""

import unittest
import xml.etree.ElementTree as ET

import unmapped_audit as audit
from common import dump, lock


class TestAudit(unittest.TestCase):
    def test_symbols(self):
        # Both roots reach X through a private helper. Preserve the literal owner
        # and descriptor. Unseen inherited targets cannot be filled by guessing.
        lines = [
            "M\tB#run()V\t1",
            "E\tB#run()V\t183\tZ#helper()V",
            "M\tA#run()V\t1",
            "E\tA#run()V\t184\tZ#helper()V",
            "M\tZ#helper()V\t2",
            "E\tZ#helper()V\t182\tX#x()I",
            "E\tZ#helper()V\t185\tY#x()I",
            "M\tX#x()I\t1",
            "E\tX#x()I\t184\tA#run()V",
            "M\tX#x()D\t1",
            "M\tY#x()D\t1",
        ]
        _, edges = audit.graph(lines)
        paths = audit.paths(edges, ["B#run()V", "A#run()V"])
        self.assertEqual(
            paths["X#x()I"], [("A#run()V", "static"), ("Z#helper()V", "virtual")]
        )
        self.assertEqual(len(paths), 4)
        for change in (
            lines[0],
            "E\tX#x()I\t999\tA#run()V",
            "E\tQ#x()V\t184\tA#run()V",
        ):
            with self.assertRaises(ValueError):
                audit.graph(lines + [change])

    def test_scope(self):
        name = "com.actelion.research.chem.Test"
        method = name + "#call()V"
        base = dict(source="Test.java", modifiers="[public]")
        inv = dict(
            pin=lock["sha"],
            sources={"Test.java": dict(component=name)},
            components={name: dict(public=2, sources=["Test.java"])},
            summary=dict(public=2),
            api={
                name: dict(kind="CLASS", inherited=[], **base),
                method: dict(kind="METHOD", **base),
            },
        )
        tests = {"T.a": [method]}
        table = [
            dump(dict(id=name, kind="CLASS", component=name, domain="graph")),
            dump(
                dict(
                    id=method,
                    kind="METHOD",
                    component=name,
                    domain="graph",
                    calls=["T.a"],
                    entered=True,
                    declaringType="publicChain",
                )
            ),
        ]
        self.assertEqual(set(audit.reconcile(inv, tests, {method}, table)), {method})
        for cases, hits, rows in [
            (tests, set(), table),
            ({}, {method}, table),
            (tests, {method}, table + table),
            (tests, {method}, table[1:]),
        ]:
            with self.assertRaises(ValueError):
                audit.reconcile(inv, cases, hits, rows)

    def test_counters(self):
        body = '<method name="x" desc="()D"><counter type="METHOD" missed="0" covered="1"/><counter type="INSTRUCTION" missed="1" covered="2"/></method>'

        def scan(methods):
            return audit.counters(
                ET.fromstring('<class name="p/A">' + methods + "</class>")
            )

        self.assertEqual(
            scan(body),
            {"p.A#x()D": dict(entered=True, instructions=(2, 1), branches=(0, 0))},
        )
        for broken in (
            body + body,
            body.replace('missed="0"', 'missed="1"'),
            body.replace('covered="2"', 'covered="-1"'),
            body.replace("INSTRUCTION", "METHOD"),
        ):
            with self.assertRaises(ValueError):
                scan(broken)

    def test_generated(self):
        static = dict(kind="METHOD", modifiers="[public, static]", implicit=True)
        self.assertEqual(audit.role("A#values()[LA;", static, 9, "ENUM"), "enumHelper")
        for key in ("A#values()[LB;", "A#valueOf(I)LA;", "A#somethingElse()V"):
            with self.assertRaises(ValueError):
                audit.role(key, static, 9, "ENUM")
        self.assertEqual(
            audit.role(
                "A#main([Ljava/lang/String;)V", dict(static, implicit=False), 9, "CLASS"
            ),
            "entryPoint",
        )
        self.assertEqual(
            audit.role("A#main()V", dict(static, implicit=False), 9, "CLASS"), "method"
        )

    def setUp(self):
        self.api = {"A": {"kind": "CLASS"}}
        self.rows = {}
        self.data = {}
        self.flags = {}
        for name, mapped, entered, missed in [
            ("<init>", True, True, 0),
            ("read", True, True, 1),
            ("missing", True, False, 7),
            ("next", False, False, 3),
            ("high", False, False, 9),
            ("callback", False, True, 0),
            ("native", False, False, None),
            ("abs", False, False, None),
            ("read(I)", False, False, 3),
        ]:
            key = "A#" + name + ("V" if "(" in name else "()V")
            self.flags[key] = dict(native=257, abs=1025).get(name, 1)
            modifiers = dict(native="[public, native]", abs="[public, abstract]").get(
                name, "[public]"
            )
            self.api[key] = dict(
                kind="METHOD", modifiers=modifiers, source="A.java", line=15
            )
            self.rows[key] = dict(
                calls=["T.one"] if mapped else [],
                entered=entered,
                domain="models",
                component="group",
                declaringType="publicChain",
            )
            if missed is not None:
                self.data[key] = dict(
                    entered=entered,
                    branches=(0, missed),
                    instructions=(int(entered), 12),
                )
        self.api["A#<init>()V"]["kind"] = "CONSTRUCTOR"
        self.edges = {
            "A#read()V": [("A#next()V", "virtual")],
            "A#missing()V": [("A#high()V", "virtual")],
        }

    def scan(self):
        return audit.classify(self.api, self.rows, (self.flags, self.edges), self.data)

    def test_partition(self):
        entries = self.scan()
        self.assertEqual(entries["A#next()V"]["via"], "symbolic")
        self.assertEqual(entries["A#high()V"]["via"], "constructor")
        self.assertEqual(entries["A#callback()V"]["state"], "entered")
        self.assertEqual(
            entries["A#callback()V"]["path"], [("A#<init>()V", "ownerOnly")]
        )
        self.assertEqual(entries["A#read(I)V"]["mappedSiblings"], ["A#read()V"])
        self.assertEqual(entries["A#abs()V"]["role"], "abstract")
        self.assertEqual(entries["A#native()V"]["role"], "native")
        report = audit.summarize(entries)
        self.assertEqual(report["total"], 6)
        queues = report["queues"]["models"]
        self.assertEqual(queues["unentered"], ["A#high()V", "A#next()V", "A#read(I)V"])
        self.assertEqual(queues["noCounter"], ["A#abs()V", "A#native()V"])
        self.assertEqual(queues["entered"], ["A#callback()V"])

    def test_inconsistent_records(self):
        for damage in [
            lambda: self.flags.clear(),
            lambda: self.flags.update({"A#next()V": 0}),
            lambda: self.flags.update({"A#next()V": 9}),
            lambda: self.data.pop("A#next()V"),
            lambda: self.data.update({"A#abs()V": self.data["A#next()V"]}),
            lambda: self.data["A#next()V"].update(entered=True),
        ]:
            self.setUp()
            damage()
            with self.assertRaises(ValueError):
                self.scan()


if __name__ == "__main__":
    unittest.main()
