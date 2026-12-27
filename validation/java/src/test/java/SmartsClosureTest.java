import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class SmartsClosureTest {
  private static final boolean PIN = true;
  private static final String[] DIGITS = {"0", "1", "9", "%10", "%16", "%99"};

  private static StereoMolecule read(String s, int mode) throws Exception {
    var p = new SmilesParser(mode);
    p.setRandomSeed(42);
    var m = new StereoMolecule();
    p.parse(m, s);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static StereoMolecule query(String s) throws Exception {
    var q = read(s, SMARTS_MODE_IS_SMARTS);
    assertTrue(q.isFragment());
    return q;
  }

  private static boolean match(StereoMolecule q, String target) throws Exception {
    var search = new SSSearcher();
    search.setMol(q, read(target, SMARTS_MODE_IS_SMILES));
    return search.isFragmentInMolecule();
  }

  private static int flags(StereoMolecule q, int a, int b) {
    return q.getBondQueryFeatures(q.getBond(a, b));
  }

  @Test
  void closingBond() throws Exception {
    for (String d : DIGITS)
      for (String op : new String[] {"~", "-,="}) {
        var q = query("C" + d + "CC" + op + d);
        int mask = cBondTypeSingle | cBondTypeDouble;
        if (op.equals("~")) mask |= cBondTypeTriple | cBondTypeDelocalized;
        assertEquals(PIN ? 0 : mask, flags(q, 0, 2));
        assertTrue(match(q, "C1CC1"));
        assertEquals(!PIN, match(q, "C1=CC1"));
        assertFalse(match(q, "CCC"));
        assertFalse(match(q, "C1CO1"));
        assertEquals(!PIN, q.getIDCode().equals(query("C" + op + d + "CC" + d).getIDCode()));
      }
  }

  @Test
  void controls() throws Exception {
    for (String d : DIGITS) {
      var q = query("C~" + d + "CC" + d);
      assertTrue(match(q, "C1=CC1"));
      assertTrue(match(q, "C1CC1"));
      assertFalse(match(q, "CCC"));
      for (boolean first : new boolean[] {true, false}) {
        String s = "C" + (first ? "=" : "") + d + "CC" + (first ? "" : "=") + d;
        var doubleBond = read(s, SMARTS_MODE_IS_SMILES);
        assertFalse(doubleBond.isFragment());
        assertEquals(2, doubleBond.getBondOrder(doubleBond.getBond(0, 2)));
        assertEquals(0, flags(doubleBond, 0, 2));
      }
    }
    assertTrue(match(query("C@C"), "C1CC1"));
    assertFalse(match(query("C@C"), "CC"));
    assertFalse(match(query("C!@C"), "C1CC1"));
    assertTrue(match(query("C!@C"), "CC"));
  }

  @Test
  void ringMembership() throws Exception {
    // A closure can connect two disconnected pieces. Its target bond need not be in a ring.
    for (String d : DIGITS)
      for (boolean first : new boolean[] {true, false})
        for (boolean ring : new boolean[] {false, true}) {
          String op = ring ? "@" : "!@";
          var q = query("C" + (first ? op : "") + d + ".C" + (first ? "" : op) + d);
          assertEquals(1, q.getBonds());
          assertEquals(PIN ? 0 : ring ? cBondQFRing : cBondQFNotRing, flags(q, 0, 1));
          assertEquals(PIN || ring, match(q, "C1CC1"));
          assertEquals(PIN || !ring, match(q, "CC"));
          assertFalse(match(q, "CO"));
          assertEquals(!PIN, q.getIDCode().equals(query("C" + op + "C").getIDCode()));
        }
  }

  @Test
  void combined() throws Exception {
    for (String d : DIGITS)
      for (boolean first : new boolean[] {true, false}) {
        var q = query("[C:7]" + (first ? "=;@" : "") + d + ".[C:9]" + (first ? "" : "=;@") + d);
        assertEquals(7, q.getAtomMapNo(0));
        assertEquals(9, q.getAtomMapNo(1));
        assertEquals(PIN && first ? 1 : 2, q.getBondOrder(0));
        assertEquals(PIN ? 0 : cBondQFRing, q.getBondQueryFeatures(0));
        assertEquals(PIN && first, match(q, "C1CC1"));
        assertTrue(match(q, "C1=CC1"));
        assertEquals(PIN && !first, match(q, "C=C"));
        assertEquals(PIN && first, match(q, "CC"));
      }
  }

  @Test
  void reusedDigits() throws Exception {
    for (String d : DIGITS) {
      var q = query("C" + d + "CC-,=" + d + "C" + d + "CC" + d);
      assertEquals(7, q.getBonds());
      assertEquals(PIN ? 0 : cBondTypeSingle | cBondTypeDouble, flags(q, 0, 2));
      assertEquals(0, flags(q, 3, 5));
      assertEquals(0, flags(q, 2, 3));
    }
  }
}
