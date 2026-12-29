import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.sar.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ScaffoldLimitTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(13);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static CoreBasedSARAnalyzer load(boolean bridge, String... rows) {
    var q = parse(bridge ? "FCl" : "FCCl");
    q.setFragment(true);
    if (bridge)
      q.setBondQueryFeature(0, (1 << cBondQFBridgeMinShift) | (1 << cBondQFBridgeSpanShift), true);
    var c = new CoreBasedSARAnalyzer(q, rows.length + 1);
    for (int i = 0; i < rows.length; i++)
      assertEquals(1, c.setMolecule(parse(rows[i]), i), rows[i]);
    assertEquals(0, c.setMolecule(parse("CCO"), rows.length));
    assertNull(c.getMoleculeData(rows.length));
    return c;
  }

  private static List<String> labels(SARScaffold s) {
    var scaffold = s.getScaffoldWithRGroups();
    var result = new ArrayList<String>();
    for (int i = 0; i < scaffold.getAllAtoms(); i++)
      if (scaffold.getAtomLabel(i).startsWith("R")) result.add(scaffold.getAtomLabel(i));
    Collections.sort(result);
    return result;
  }

  private static void longChain(int positions) {
    // Distinct terminal halogens anchor the direction of the carbon chain.
    String query = "F" + "C".repeat(positions) + "Cl";
    var q = parse(query);
    q.setFragment(true);
    var c = new CoreBasedSARAnalyzer(q, 2);
    assertEquals(1, c.setMolecule(parse(query), 0));
    assertEquals(1, c.setMolecule(parse("F" + "C(Br)".repeat(positions) + "Cl"), 1));
    if (positions == 16) {
      assertTrue(c.analyze(1));
      assertEquals(16, labels(c.getMoleculeData(0).getScaffold()).size());
    } else {
      if (PIN) assertThrows(NullPointerException.class, () -> c.analyze(1));
      else assertFalse(c.analyze(1));
      assertNull(c.getMoleculeData(1).getScaffold());
    }
    assertEquals(positions, c.getRGroupCount());
  }

  @Test
  void boundaryNumbers() {
    longChain(16);
    for (boolean bridge : new boolean[] {false, true}) {
      for (int start : new int[] {1, 3, 15}) {
        var c = load(bridge, "FCCl", "FC(Br)(I)Cl");
        assertTrue(c.analyze(start));
        assertEquals(2, c.getRGroupCount());
        var s = c.getMoleculeData(0).getScaffold();
        assertSame(s, c.getMoleculeData(1).getScaffold());
        assertEquals(List.of("R" + start, "R" + (start + 1)), labels(s));
        for (int i = 0; i < 2; i++) {
          var v = s.getExitVector(i);
          assertEquals(bridge ? -1 : 1, v.getQueryAtom());
          assertEquals(i, v.getIndex());
          assertEquals(i, v.getTopicity());
          assertEquals(i, s.getExitVectorIndex(s.getCoreAtom(i), i, -1));
          assertEquals(start + i, v.getRGroupNo());
          assertTrue(v.substituentVaries());
          assertTrue(v.hasSeenBondOrder(1));
          assertTrue(v.hasSeenBondOrder(0));
          assertFalse(v.hasSeenBondOrder(2));
        }
      }
      var one = load(bridge, "FCCl", "FC(Br)Cl");
      assertTrue(one.analyze(16));
      assertEquals(List.of("R16"), labels(one.getMoleculeData(1).getScaffold()));
    }
  }

  private static void overflow(boolean bridge, boolean reversed) {
    String a = "FCCl", b = "FC(Br)(I)Cl";
    var c = load(bridge, reversed ? b : a, reversed ? a : b);
    var s = c.getMoleculeData(0).getScaffold();
    assertEquals(PIN, c.analyze(16));
    assertEquals(2, s.getRGroupCount());
    if (PIN) {
      assertEquals(17, s.getExitVector(1).getRGroupNo());
      assertEquals(List.of("R1", "R16"), labels(s));
    } else {
      assertNull(s.getScaffoldWithRGroups());
      for (int i = 0; i < 2; i++) assertNull(c.getMoleculeData(i).getScaffold());
    }
  }

  private static void mixed() {
    // Carbon bridges of length one and two have separate sets of varying positions.
    var c = load(true, "FCCl", "FC(Br)(I)Cl", "FCCCl", "FC(Br)CCl");
    assertEquals(2, c.getScaffoldGroup().getScaffoldList().size());
    assertEquals(PIN, c.analyze(16));
    var valid = c.getMoleculeData(2).getScaffold();
    assertSame(valid, c.getMoleculeData(3).getScaffold());
    assertEquals(List.of("R16"), labels(valid));
    if (!PIN) assertNull(c.getMoleculeData(0).getScaffold());
  }

  @Test
  void offsetOverflow() {
    assertAll(
        () -> overflow(false, false),
        () -> overflow(false, true),
        () -> overflow(true, false),
        () -> overflow(true, true),
        ScaffoldLimitTest::mixed,
        () -> longChain(17));
  }
}
