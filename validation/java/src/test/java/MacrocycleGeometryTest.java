import static com.actelion.research.chem.IsomericSmilesCreator.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.coords.CoordinateInventor;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;

class MacrocycleGeometryTest {
  private static final boolean PIN = true;

  private static String ring(int n, boolean trans) {
    return "C1/C=C" + (trans ? "/" : "\\") + "C".repeat(n - 3) + "1";
  }

  private static StereoMolecule read(String s, boolean draw) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    var m = new StereoMolecule();
    parser.parse(m, s.getBytes(StandardCharsets.US_ASCII), draw, true);
    if (draw) m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  // Sign of the oriented triangle (a, b, substituent), using the same a->b axis at both ends.
  private static double side(StereoMolecule m, int a, int b, int end, int opposite) {
    assertEquals(2, m.getConnAtoms(end));
    int c = m.getConnAtom(end, m.getConnAtom(end, 0) == opposite ? 1 : 0);
    double cross =
        (m.getAtomX(b) - m.getAtomX(a)) * (m.getAtomY(c) - m.getAtomY(a))
            - (m.getAtomY(b) - m.getAtomY(a)) * (m.getAtomX(c) - m.getAtomX(a));
    assertTrue(Math.abs(cross) > 0.01);
    return cross;
  }

  private static void observed(StereoMolecule m, int bond, boolean trans, boolean defined) {
    assertEquals(2, m.getBondOrder(bond));
    int a = m.getBondAtom(0, bond), b = m.getBondAtom(1, bond);
    assertEquals(trans, side(m, a, b, a, b) * side(m, a, b, b, a) < 0);
    assertEquals(
        defined ? (trans ? cBondCIPParityEorP : cBondCIPParityZorM) : cBondCIPParityNone,
        m.getBondCIPParity(bond));
  }

  private static int alkene(StereoMolecule m, int n) {
    assertEquals(n, m.getAtoms());
    assertEquals(n, m.getBonds());
    int found = -1;
    for (int b = 0; b < n; b++) {
      assertEquals(n, m.getBondRingSize(b));
      assertEquals(1, m.getBondLength(b), 1e-9);
      if (m.getBondOrder(b) == 2) {
        assertEquals(-1, found);
        found = b;
      }
    }
    assertTrue(found >= 0);
    return found;
  }

  @Test
  void macrocycle() throws Exception {
    for (int n : new int[] {32, 33, 63, 64, 65, 96, 125}) {
      var trans = read(ring(n, true), true);
      var cis = read(ring(n, false), true);
      observed(trans, alkene(trans, n), !PIN, true);
      observed(cis, alkene(cis, n), false, true);
      assertEquals(PIN, trans.getIDCode().equals(cis.getIDCode()));
      var copy = read(createSmiles(trans), true);
      assertEquals(trans.getIDCode(), copy.getIDCode());
      observed(copy, alkene(copy, n), !PIN, true);
    }
  }

  @Test
  void invention() throws Exception {
    for (int n : new int[] {32, 64}) {
      String s = "C/%99=C\\" + "C".repeat(n - 2) + "%99";
      var m = read(s, false);
      int b = m.getBond(0, 1);
      assertEquals(cBondParityEor1, m.getBondParity(b));
      var inventor = new CoordinateInventor();
      inventor.setRandomSeed(42);
      inventor.invent(m);
      assertEquals(cBondParityEor1, m.getBondParity(b));
      m.ensureHelperArrays(cHelperCIP);
      observed(m, alkene(m, n), !PIN, true);
      assertEquals(read(ring(n, true), true).getIDCode(), m.getIDCode());
    }
  }

  @Test
  void controls() throws Exception {
    for (int n : new int[] {8, 26, 30, 31}) {
      var trans = read(ring(n, true), true);
      var cis = read(ring(n, false), true);
      observed(trans, alkene(trans, n), true, true);
      observed(cis, alkene(cis, n), false, true);
      assertNotEquals(trans.getIDCode(), cis.getIDCode());
    }
    for (int n : new int[] {32, 64}) {
      var cis = read(ring(n, false), true);
      observed(cis, alkene(cis, n), false, true);
      var chain = read("C".repeat(n - 3) + "/C=C/F", true);
      observed(chain, chain.getBond(n - 3, n - 2), true, true);
    }
  }

  private static int mapped(StereoMolecule m, int id) {
    int atom = -1;
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.getAtomMapNo(i) == id) {
        assertEquals(-1, atom);
        atom = i;
      }
    assertTrue(atom >= 0);
    return atom;
  }

  @Test
  void independentSites() throws Exception {
    // The two double bonds in this 64-membered ring are 32 positions apart.
    for (boolean first : new boolean[] {false, true})
      for (boolean second : new boolean[] {false, true}) {
        String s =
            "C1/[CH:31]=[CH:32]"
                + (first ? "/" : "\\")
                + "C".repeat(30)
                + "/[CH:63]=[CH:64]"
                + (second ? "/" : "\\")
                + "C".repeat(29)
                + "1";
        var m = read(s, true);
        String out = new IsomericSmilesCreator(m, MODE_INCLUDE_MAPPING).getSmiles();
        var copy = read(out, true);
        assertEquals(m.getIDCode(), copy.getIDCode());
        for (var x : new StereoMolecule[] {m, copy}) {
          assertEquals(64, x.getAtoms());
          observed(x, x.getBond(mapped(x, 31), mapped(x, 32)), first && !PIN, true);
          observed(x, x.getBond(mapped(x, 63), mapped(x, 64)), second && !PIN, true);
        }
      }
  }

  @Test
  void nearlyLinear() throws Exception {
    // At 126, 2*pi/n first drops below the existing 0.05-radian linearity cutoff.
    // Correct drawing orientation alone does not make these valid CIP assignments.
    for (int n : new int[] {126, 128}) {
      for (boolean e : new boolean[] {false, true}) {
        var m = read(ring(n, e), true);
        int b = alkene(m, n);
        observed(m, b, e && !PIN, false);
        assertEquals(cBondParityUnknown, m.getBondParity(b));
      }
    }
  }
}
