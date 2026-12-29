"""Receiver probe controls, including category-two slots and exceptional returns."""

from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from receivers import analyze, capture


FIXTURE = """
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
interface Example<T> {
  double calculate(long n, double d, int[] array, T label);
  void reject();
  boolean unused();
}
class ReceiverFixture implements Example<String> {
  public double calculate(long n, double d, int[] a, String label) {
    return n + d + a[0] + label.length();
  }
  public void reject() { throw new IllegalArgumentException(); }
  public boolean unused() { return false; }
  @Test void calls() {
    Example<String> e = this;
    assertEquals(15.25, 1.0 + e.calculate(7L, 0.25, new int[]{4}, "abc"));
    try { e.reject(); fail(); } catch (IllegalArgumentException expected) {}
    try { ((Example<?>)null).unused(); fail(); } catch (NullPointerException expected) {}
  }
}
"""
TEST = "ReceiverFixture.calls"
CALL = "Example#calculate(JD[ILjava/lang/Object;)D"
REJECT = "Example#reject()V"
UNUSED = "Example#unused()Z"
BODY = "ReceiverFixture#calculate(JD[ILjava/lang/String;)D"


class Receivers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = {
            k: dict(roots=[TEST], kind="interface", candidates=[])
            for k in [CALL, REJECT, UNUSED]
        }
        cls.targets[CALL]["candidates"].append(dict(
            body=BODY, receivers=["ReceiverFixture"], entered=True,
            bridges=[CALL.replace("Example#", "ReceiverFixture#")],
        ))
        with TemporaryDirectory() as folder:
            tmp = Path(folder)
            (tmp / "ReceiverFixture.java").write_text(FIXTURE)
            cls.data = capture(cls.targets, tmp, tmp)

    def test_outcomes(self):
        report = analyze(self.targets, self.data)
        self.assertEqual(report["attempts"]["triples"], 3)
        self.assertEqual(report["returns"]["triples"], 1)
        event, = [e for e in report["events"] if e["returned"]]
        self.assertEqual(event["implementation"], BODY)
        self.assertEqual(len(event["bridges"]), 1)
        self.assertIn(UNUSED + "\t<null>", self.data["attempts"][TEST])

    def test_damaged(self):
        for damage in [
            lambda d: d.update(tests=[]),
            lambda d: d["returns"].update(extra=["bad"]),
            lambda d: d["returns"][TEST].append(UNUSED + "\t<null>"),
            lambda d: d["attempts"][TEST].pop(0),
            lambda d: d["attempts"][TEST].append("unknown\tclass"),
            lambda d: d["returns"][TEST].extend(d["returns"][TEST]),
            lambda d: d.update(returns={}),
        ]:
            data = deepcopy(self.data)
            damage(data)
            with self.assertRaises(ValueError):
                analyze(self.targets, data)

    def test_ambiguous_body(self):
        targets = deepcopy(self.targets)
        targets[CALL]["candidates"] *= 2
        with self.assertRaises(ValueError):
            analyze(targets, self.data)


if __name__ == "__main__":
    unittest.main()
