"""Challenge mappings without changing the checked-in pin or JAR."""

from copy import deepcopy
import unittest
from binary_inventory import reconcile
from common import read
from scope import signature_types, signature_summary
from scope import owner_routes, owner_summary, component_reach, targets, domain
from resource_inventory import audit, classify


class InventoryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = read("inventory/generated.json")
        cls.api = cls.data["api"]
        cls.binary = cls.data["compiledOnly"]
        cls.key = next(k for k, r in cls.api.items() if len(r.get("captures", [])) == 5)

    def test_named_helper(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from common import jar, java, loads, output

        # Resolve real declarations without running the synthetic test methods.
        with TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "Bridge.java").write_text(
                """package com.actelion.research.chem.mmp;
import com.actelion.research.chem.Molecule;
import java.util.function.ToIntFunction;
public class Bridge {
    public static int count(Molecule m) { return total(m); }
    private static int total(Molecule m) {
        ToIntFunction<Molecule> f = Molecule::getAllBonds;
        return m.getAllAtoms() + f.applyAsInt(m);
    }
    public static int count(Molecule m, int i) { return m.getAtomicNo(i); }
    public static Object hidden() throws Exception { return new MMPairs(); }
    public static int unused(Molecule m) { return m.getAtomCharge(0); }
}
"""
            )
            (root / "Calls.java").write_text(
                """import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.mmp.Bridge;
import org.junit.jupiter.api.Test;
class Calls {
    @Test void mapped() { Bridge.count(null); }
    @Test void other() { Bridge.count(null, 1); }
    @Test void direct() { new Molecule(); }
    @Test void hidden() throws Exception { Bridge.hidden(); }
}
"""
            )
            calls = loads(output(*java("Evidence", root, jar), timeout=60))
        owner = "com.actelion.research.chem.Molecule#"
        self.assertEqual(
            calls,
            {
                "Calls.mapped": [owner + "getAllAtoms()I", owner + "getAllBonds()I"],
                "Calls.other": [owner + "getAtomicNo(I)I"],
                "Calls.direct": [owner + "<init>()V"],
                "Calls.hidden": [],
            },
        )

    def test_measured_inputs(self):
        from pathlib import Path
        from review import generated
        from metrics import includes

        self.assertTrue(generated(Path("validation/java/target/classes/Test.class")))
        self.assertTrue(generated(Path("scripts/__pycache__/tool.cpython-312.pyc")))
        for folder in ("target", "__pycache__"):
            self.assertFalse(
                generated(Path("validation/java/src/test/java") / folder / "Test.java")
            )
        self.assertFalse(generated(Path("validation/target/inputs.json")))
        self.assertIn(
            "org.machinelearning.*", includes(["org.machinelearning.svm.libsvm.svm"])
        )
        with self.assertRaisesRegex(ValueError, "uninstrumented class"):
            includes(["unlisted.Owner"])

    def test_linked_source(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from review import tracked_inputs

        with TemporaryDirectory() as temp:
            root = Path(temp)
            src = root / "sources"
            src.mkdir()
            path = src / "target" / "Test.java"
            path.parent.mkdir()
            path.write_text("class Test {}")
            self.assertEqual(list(tracked_inputs(src)), [path])
            (src / "fixtures").symlink_to(path.parent, target_is_directory=True)
            with self.assertRaisesRegex(ValueError, "linked review input"):
                list(tracked_inputs(src))

    def test_reconcile(self):
        result = reconcile(self.api, self.binary)
        self.assertEqual(61, result["capturedConstructors"])
        self.assertEqual(len(self.binary), sum(result["binaryKinds"].values()))
        self.assertEqual(314, result["binaryKinds"]["bridge"])

    def test_constructor_damage(self):
        row = self.api[self.key]
        for change in (
            dict(implicit=False),
            dict(modifiers="[public]"),
            dict(binaryConstructor=self.key),
            dict(captures=row["captures"][:-1]),
            dict(captures=row["captures"] * 2),
            dict(unmatched=True),
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                reconcile(self.api | {self.key: row | change}, self.binary)
        with self.assertRaises(ValueError):
            reconcile(self.api, self.binary | {row["binaryConstructor"]: 0x1000})

    def test_additions(self):
        for flags in [1, 0x1000]:
            with self.assertRaises(ValueError):
                reconcile({}, {"Review#newOperation()V": flags})
        with self.assertRaises(ValueError):
            classify("Review.java", "foreign.load(x)")

        owner = self.key.split("#")[0]
        for member, flags in [
            ("extra()V", 0x1041),
            ("extra()V", -1),
            ("lambda$bogus()V", 0x1002),
            ("<init>(I)V", 0x1001),
        ]:
            with self.subTest(member=member, flags=flags), self.assertRaises(
                ValueError
            ):
                reconcile(self.api, self.binary | {owner + "#" + member: flags})

    def test_resolved_calls(self):
        resource = "java.lang.Class#getResource(Ljava/lang/String;)Ljava/net/URL;"
        self.assertEqual(classify("Review.java", resource), "classpath")
        with self.assertRaises(ValueError):
            classify("Review.java", "other.Loader#load(Ljava/net/URL;)V")
        sources = deepcopy(self.data["sources"])
        entry = next(row for row in sources.values() if row.get("dynamic"))
        entry["dynamicTargets"].clear()
        with self.assertRaisesRegex(ValueError, "missing call"):
            audit(sources, deepcopy(self.data["resources"]))

    def test_indirect_assets(self):
        resources = self.data["resources"]
        sources = self.data["sources"]
        copy = deepcopy(resources)
        audit(sources, copy)
        self.assertEqual(copy, resources)
        for name in ["closeButton@2x.png", "maxButton@2x.png"]:
            copy = deepcopy(resources)
            del copy["src/main/resources/images/" + name]
            with self.assertRaisesRegex(ValueError, "HiDPI"):
                audit(sources, copy)
        with self.assertRaisesRegex(ValueError, "atom type tables"):
            audit(sources, resources | {"bad.typ": {}})

    def test_scope(self):
        calls = read("inventory/test-api.json")
        name = next(name for names in calls.values() for name in names)
        rows = targets(self.data, calls, {name})
        self.assertEqual(self.data["summary"]["public"], len(rows))
        self.assertTrue(rows[name]["entered"])
        self.assertTrue(rows[name]["calls"])
        self.assertEqual(1, sum(bool(row.get("entered")) for row in rows.values()))
        for change in [
            ["missing"],
            [name, name],
            [next(k for k in rows if "#" not in k)],
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                targets(self.data, {"bad": change}, set())
        with self.assertRaises(ValueError):
            domain("com.actelion.research.chem.future.Type")
        altered = dict(self.data, pin="other")
        with self.assertRaisesRegex(ValueError, "scope pin"):
            targets(altered, calls, set())

    def test_owner_routes(self):
        def record(kind, modifiers, *inherited):
            return dict(kind=kind, modifiers=modifiers, inherited=list(inherited))

        api = {
            "a.Base": record("CLASS", "[]"),
            "a.Base#x()V": record("METHOD", "[public]"),
            "a.Base#<init>()V": record("CONSTRUCTOR", "[public]"),
            "a.Base$Nested": record("CLASS", "[public, static]"),
            "a.Base$Nested#y()V": record("METHOD", "[public]"),
            "a.Visible": record("CLASS", "[public]", "a.Base#x()V"),
            "a.Visible$Inner": record("INTERFACE", "[public]"),
            "a.Visible$Inner#z()I": record("METHOD", "[public, abstract]"),
        }
        self.assertEqual(owner_routes(api), {
            "a.Base#x()V": "inheritedByPublic",
            "a.Base#<init>()V": "restrictedChain",
            "a.Base$Nested#y()V": "restrictedChain",
            "a.Visible$Inner#z()I": "publicChain",
        })
        for name in ("a.Visible", "a.Base$Nested"):
            damaged = dict(api)
            del damaged[name]
            with self.assertRaises(ValueError):
                owner_routes(damaged)
        api["a.Visible"]["inherited"].append("a.Base#<init>()V")
        with self.assertRaisesRegex(ValueError, "inherited constructor"):
            owner_routes(api)

    def test_declaring_type_counts(self):
        rows = targets(self.data, read("inventory/test-api.json"), set())
        counts = owner_summary(rows)
        self.assertEqual(10268, sum(c["callable"] for c in counts.values()))
        self.assertEqual(489, counts["restrictedChain"]["callable"])
        self.assertEqual(6, counts["inheritedByPublic"]["callable"])
        self.assertEqual(0, sum(c["entered"] for c in counts.values()))
        self.assertEqual(
            sum(bool(row.get("calls")) for row in rows.values()),
            sum(c["explicit"] for c in counts.values()),
        )

    def test_signature_types(self):
        types = {"a.One", "a.One$Hidden", "a.Other"}
        visible = {"a.One"}
        key = "a.One#f([[La/One$Hidden;La/Other;La/Other;[I)[La/Other;"
        self.assertEqual(signature_types(key, types, visible), {
            "restrictedParameters": ["a.One$Hidden", "a.Other"],
            "restrictedReturn": ["a.Other"],
        })
        key = "a.One#g(La/One;Ljava/lang/String;)[[Ljava/lang/String;"
        self.assertEqual(signature_types(key, types, visible), {
            "externalParameters": ["java.lang.String"],
            "externalReturn": ["java.lang.String"],
        })
        self.assertEqual(signature_types("a.One#<init>(I[B)V", types, visible), {})
        with self.assertRaisesRegex(ValueError, "unclassified descriptor"):
            signature_types("a.One#f()La/Missing;", types, visible)
        rows = targets(self.data, {}, set())
        counts = signature_summary(rows)
        self.assertEqual(counts["publicChain"]["restrictedParameters"], 2)
        self.assertEqual(counts["publicChain"]["restrictedReturn"], 3)
        self.assertEqual(counts["publicChain"]["restrictedEither"], 5)
        self.assertEqual(counts["inheritedByPublic"]["restrictedEither"], 3)
        self.assertEqual(counts["restrictedChain"]["restrictedEither"], 53)

    def test_component_reach(self):
        groups = {
            "a": dict(order=0, dependencies=[], covered=0),
            "b": dict(order=1, dependencies=["a"], covered=1),
            "c": dict(order=2, dependencies=["a", "b"], covered=1),
            "d": dict(order=3, dependencies=[], covered=0),
        }
        rows = {
            "x": dict(component="a", calls=[], entered=True),
            "y": dict(component="b", calls=["test"], entered=False),
            "z": dict(component="c", calls=["test"], entered=True),
            "field": dict(component="d"),
        }
        result = component_reach(groups, rows)
        self.assertEqual(2, result["withCalls"])
        self.assertEqual(2, result["withEntries"])
        self.assertEqual(["d"], result["withoutCallables"])
        self.assertEqual(
            [
                dict(
                    component="c",
                    signatures=1,
                    dependencies=2,
                    dependenciesMissingOverlap=2,
                )
            ],
            result["allCalledAndEntered"],
        )
        for change in [
            dict(order=1),
            dict(dependencies=["missing"]),
            dict(dependencies=["c"]),
            dict(dependencies=["a", "a"]),
            dict(covered=0),
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                component_reach(groups | {"c": groups["c"] | change}, rows)

    def test_missing_target(self):
        resources = deepcopy(self.data["resources"])
        del resources["src/main/resources/html/styles.css"]
        with self.assertRaisesRegex(ValueError, "styles.css"):
            audit(self.data["sources"], resources)


if __name__ == "__main__":
    unittest.main()
