"""Controls for the supplemental call-site observations."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from call_windows import PROBE, aliases, dispatch, launch, observations, pilot, run, summarize

SAMPLE = """
import org.junit.jupiter.api.Test;
import java.util.function.Supplier;
import static org.junit.jupiter.api.Assertions.*;

class Called {
  Called() {}
  Called(int i) { throw new IllegalStateException(); }
  static int bad() { throw new IllegalArgumentException(); }
  static long wide(double value) { return (long)value; }
  static long wide(int value) { return value; }
  static String later() { return "value"; }
  void nothing() {}
}
class CallerTest {
  @Test void success() throws Exception {
    assertTrue(java.lang.reflect.Modifier.isPublic(Class.forName("CallLog").getModifiers()));
    new Called().nothing();
    assertEquals(4L, Called.wide(4.5));
    Supplier<String> ref=Called::later;
    assertNotNull(ref);
  }
  @Test void failure() {
    assertThrows(IllegalStateException.class, () -> new Called(2));
    assertThrows(IllegalArgumentException.class, () -> Called.bad());
  }
}
"""


class TestCallWindows(unittest.TestCase):
    def test_hierarchy(self):
        index = dispatch.Hierarchy(
            [
                "C\tA\t1\t\t",
                "C\tB\t1\tA\t",
                "C\tC\t1\tB\tI",
                "C\tI\t1\t\t",
                "M\tA#f()D\t1",
                "M\tI#f()D\t1",
                "M\tA#<init>()V\t1",
            ]
        )
        self.assertEqual(aliases(index), {"B#f()D": "A#f()D"})

    def test_routes(self):
        from call_windows import receiver_routes

        index = dispatch.Hierarchy(
            ["C\tA\t1\t\t", "C\tB\t1\tA\t", "C\tC\t1\tA\t", "M\tA#f()D\t1", "M\tB#f()D\t1"]
        )
        k = "A#f()D"
        pair = ("test", k)

        def route(receiver, attempts=True):
            returned = {"test": [k + "\t" + receiver]}
            return receiver_routes(
                index,
                {pair},
                {k: k},
                dict(tests=["test"], attempts=returned if attempts else {}, returns=returned),
            )

        self.assertEqual(route("B")["other"], [pair])
        self.assertEqual(route("C")["same"], [pair])
        self.assertEqual(route("External")["unresolved"], [pair])
        with self.assertRaises(ValueError):
            route("B", False)
        with self.assertRaises(ValueError):
            route("<null>")

    def test_unpaired(self):
        row = dict(records={"t": {"after": ["s"]}}, candidates=["s"], references=[])
        with self.assertRaises(ValueError):
            observations(row, {("t", "s")})
        with self.assertRaises(ValueError):
            observations(row, {("other", "s")})
        a = summarize({("t", "s")}, set(), {("t", "s", "before")}, set())
        self.assertEqual(a["counts"], {"matched/unseen": 1})
        self.assertEqual(a["different"], [("t", "s", "before")])

    def test_instructions(self):
        with TemporaryDirectory() as d:
            tmp = Path(d)
            src = tmp / "CallerTest.java"
            src.write_text(SAMPLE)
            tests = tmp / "compiled"
            tests.mkdir()
            cp = os.pathsep.join([d, (pilot / "target/cp").read_text().strip()])
            run(
                "javac",
                "-proc:none",
                "-cp",
                cp,
                "-d",
                tmp,
                PROBE,
                PROBE.with_name("CallLog.java"),
                timeout=30,
            )
            run("javac", "-proc:none", "-cp", cp, "-d", tests, src, timeout=30)
            roots = ["CallerTest.success", "CallerTest.failure"]
            members = [
                "<init>()V",
                "<init>(I)V",
                "nothing()V",
                "bad()I",
                "wide(D)J",
                "wide(I)J",
                "later()Ljava/lang/String;",
            ]
            pairs = {(t, "Called#" + m) for t in roots for m in members}
            orders = launch(tmp, cp, tests, pairs, 0, "Called\n", "")
            self.assertEqual(orders[0], orders[1])
            summary = summarize(pairs, set(), *orders)
            self.assertEqual(
                summary["counts"],
                {
                    "matched/returned": 3,
                    "matched/attempted": 2,
                    "matched/reference": 1,
                    "matched/unseen": 8,
                },
            )
            self.assertIn((roots[0], "Called#wide(I)J"), summary["groups"]["matched/unseen"])
            self.assertIn((roots[1], "Called#<init>(I)V"), summary["groups"]["matched/attempted"])


if __name__ == "__main__":
    unittest.main()
