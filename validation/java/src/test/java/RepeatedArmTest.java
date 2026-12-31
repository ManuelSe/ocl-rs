import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RepeatedArmTest {
  // chirality-007
  private static final boolean PIN = true;
  private static final String A = "[C@H](F)[C@H](Cl)C";
  private static final String B = "[C@H](F)[C@@H](Cl)C";
  private static final String C = "[C@@H](F)[C@@H](Cl)C";
  private static final String D = "[C@@H](F)[C@H](Cl)C";

  private static String code(boolean reverse, String a, String b, String c, String d, int level) {
    String root = reverse ? "[C@@]" : "[C@]";
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    var m = parser.parseMolecule(root + "(" + a + ")(" + b + ")(" + c + ")" + d);
    assertNotNull(m);
    m.ensureHelperArrays(level);
    assertEquals(21, m.getAllAtoms());
    return m.getIDCode();
  }

  @Test
  void repeated() {
    for (int level : new int[] {Molecule.cHelperCIP, Molecule.cHelperAll}) {
      String first = code(false, A, B, C, C, level);
      String second = code(true, A, B, C, C, level);
      assertEquals(!PIN, first.equals(second));
    }
  }

  @Test
  void separate() {
    for (int level : new int[] {Molecule.cHelperCIP, Molecule.cHelperAll}) {
      assertNotEquals(code(false, A, B, C, D, level), code(true, A, B, C, D, level));
      assertNotEquals(code(false, A, A, C, C, level), code(false, A, C, C, C, level));
      assertNotEquals(code(false, A, A, D, C, level), code(false, A, D, C, C, level));
    }
  }
}
