import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.io.RXNFileV3Creator;
import com.actelion.research.chem.reaction.Reaction;
import org.junit.jupiter.api.Test;

class ReactionCountAuditTest {
  private static final boolean PIN = true;

  private static Reaction fixture(int left, int right) {
    var r = new Reaction();
    var a = new SmilesParser().parseMolecule("F[C@H](Cl)Br");
    var b = new SmilesParser().parseMolecule("F[C@@H](Cl)Br");
    for (int i = 0; i < left; i++) r.addReactant(new StereoMolecule(a));
    for (int i = 0; i < right; i++) r.addProduct(new StereoMolecule(b));
    return r;
  }

  private static void count(Reaction r, int left, int right) {
    assertEquals(left, r.getReactants());
    assertEquals(right, r.getProducts());
    for (int i = 0; i < left + right; i++) {
      var m = r.getMolecule(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(i < left ? Molecule.cAtomParity2 : Molecule.cAtomParity1, m.getAtomParity(1));
    }
  }

  private static String field(int n) {
    return (n < 10 ? "  " : n < 100 ? " " : "") + n;
  }

  private static void check(int left, int right) throws Exception {
    var r = fixture(left, right);
    var parser = new RXNFileParser();
    String text = new RXNFileCreator(r).getRXNfile();
    count(r, left, right);
    String line = text.lines().skip(4).findFirst().orElseThrow();
    var copy = parser.getReaction(text, true);
    if (PIN && (left >= 10 || right >= 10)) {
      assertEquals("  " + left + "  " + right, line);
      assertEquals(Integer.parseInt(line.substring(0, 3).trim()), copy.getReactants());
      assertEquals(Integer.parseInt(line.substring(3, 6).trim()), copy.getProducts());
      assertTrue(left != copy.getReactants() || right != copy.getProducts());
    } else {
      assertEquals(field(left) + field(right), line);
      count(copy, left, right);
    }
  }

  @Test void decimalBoundaries() throws Exception {
    for (int n : new int[]{10, 11, 99, 100, 101, 999}) {
      check(n, 1);
      check(1, n);
    }
    check(10, 10);
  }

  @Test void countControls() throws Exception {
    for (int n = 1; n <= 9; n++) check(n, 10 - n);
    for (int n : new int[]{9, 10, 99, 100}) {
      var r = fixture(n, 1);
      var text = new RXNFileV3Creator(r).getRXNfile();
      count(new RXNFileParser().getReaction(text, true), n, 1);
    }
  }
}
