"""Challenge mappings without changing the checked-in pin or JAR."""

from copy import deepcopy
import unittest
from binary_inventory import reconcile
from common import read
from resource_inventory import audit, classify


class InventoryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = read("inventory/generated.json")
        cls.api = cls.data["api"]
        cls.binary = cls.data["compiledOnly"]
        cls.key = next(k for k, r in cls.api.items() if len(r.get("captures", [])) == 5)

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
            with self.subTest(member=member, flags=flags), self.assertRaises(ValueError):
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

    def test_missing_target(self):
        resources = deepcopy(self.data["resources"])
        del resources["src/main/resources/html/styles.css"]
        with self.assertRaisesRegex(ValueError, "styles.css"):
            audit(self.data["sources"], resources)


if __name__ == "__main__":
    unittest.main()
