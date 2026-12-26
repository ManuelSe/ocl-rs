import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.reaction.Reaction;
import org.junit.jupiter.api.Test;

class RacemicGroupAuditTest {
  private static final boolean PIN = true;
  private static final int[] CENTER = {1, 3, 5};

  private static StereoMolecule fixture(int singleton, int pattern, int level) {
    String smiles = "F" + ch(pattern, 1) + "(Cl)" + ch(pattern, 2) + "(Br)" + ch(pattern, 4) + "(I)N";
    var m = new SmilesParser().parseMolecule(smiles);
    for (int i = 0; i < 3; i++) {
      int group = singleton == 3 ? i : i == singleton ? 0 : 1;
      m.setAtomESR(CENTER[i], cESRTypeAnd, group);
    }
    if (level != cHelperNone) m.ensureHelperArrays(level);
    return m;
  }

  private static String ch(int pattern, int bit) {
    return (pattern & bit) == 0 ? "[C@H]" : "[C@@H]";
  }

  private static void groups(StereoMolecule m, int singleton) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(8, m.getAllAtoms());
    for (int i = 0; i < 3; i++) {
      int a = CENTER[i];
      assertEquals(6, m.getAtomicNo(a));
      assertTrue(m.getAtomParity(a) == cAtomParity1 || m.getAtomParity(a) == cAtomParity2);
      assertEquals(cESRTypeAnd, m.getAtomESRType(a));
      for (int j = 0; j < i; j++) {
        assertEquals(singleton != 3 && i != singleton && j != singleton,
            m.getAtomESRGroup(a) == m.getAtomESRGroup(CENTER[j]));
      }
    }
  }

  private static void verify(StereoMolecule source, StereoMolecule result, int singleton) {
    groups(source, singleton);
    int expected = PIN && singleton == 0 ? 3 : singleton;
    groups(result, expected);
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < i; j++) {
        if (expected == 3 || i == expected || j == expected) continue;
        assertEquals(source.getAtomParity(CENTER[i]) == source.getAtomParity(CENTER[j]),
            result.getAtomParity(CENTER[i]) == result.getAtomParity(CENTER[j]));
      }
    }
  }

  private static StereoMolecule parse(String text) {
    var m = new StereoMolecule();
    assertTrue(new MolfileParser().parse(m, text));
    return m;
  }

  private static void v2(int singleton, int pattern, int level) throws Exception {
    var m = fixture(singleton, pattern, level);
    String text = new MolfileCreator(m).getMolfile();
    var lines = text.lines().toList();
    assertEquals("  0", lines.get(3).substring(12, 15));
    boolean firstOnly = singleton == 3 || PIN && singleton == 0;
    int[] stereo = new int[8];
    for (int i = 12; i < 19; i++) {
      int a = Integer.parseInt(lines.get(i).substring(0, 3).trim()) - 1;
      int code = Integer.parseInt(lines.get(i).substring(9, 12).trim());
      if (code != 0) stereo[a] = code;
    }
    for (int i = 0; i < 3; i++) {
      boolean wedge = firstOnly ? i == 0 : i != singleton;
      int code = stereo[CENTER[i]];
      if (wedge) assertTrue(code == 1 || code == 6);
      else assertEquals(4, code);
    }
    verify(m, parse(text), singleton);
    var r = new Reaction();
    r.addReactant(m);
    r.addProduct(new StereoMolecule(m));
    var out = new RXNFileParser().getReaction(new RXNFileCreator(r).getRXNfile(), true);
    verify(m, out.getReactant(0), singleton);
    verify(m, out.getProduct(0), singleton);
  }

  @Test void largestGroup() throws Exception {
    for (int level : new int[]{cHelperNone, cHelperNeighbours, cHelperRings, cHelperParities,
        cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity}) {
      for (int pattern = 0; pattern < 8; pattern++) v2(0, pattern, level);
    }
  }

  @Test void groupControls() throws Exception {
    for (int pattern = 0; pattern < 8; pattern++) {
      // Single group, first pair split by a singleton, pair first, all independent.
      for (int index : new int[]{-1, 1, 2, 3}) v2(index, pattern, cHelperCIP);
      for (int index = -1; index <= 3; index++) {
        var m = fixture(index, pattern, cHelperCIP);
        groups(parse(new MolfileV3Creator(m).getMolfile()), index);
      }
    }
  }

  @Test void tiedPairs() {
    for (int pattern = 0; pattern < 16; pattern++) {
      String smiles = "F" + ch(pattern, 1) + "(Cl)" + ch(pattern, 2) + "(Br)"
          + ch(pattern, 4) + "(I)" + ch(pattern, 8) + "(N)O";
      var m = new SmilesParser().parseMolecule(smiles);
      for (int a : new int[]{1, 3, 5, 7})
        m.setAtomESR(a, cESRTypeAnd, a == 1 || a == 7 ? 1 : 0);
      var out = parse(new MolfileCreator(m).getMolfile());
      out.ensureHelperArrays(cHelperCIP);
      for (int a : new int[]{1, 3, 5, 7}) assertEquals(cESRTypeAnd, out.getAtomESRType(a));
      assertEquals(out.getAtomESRGroup(1), out.getAtomESRGroup(7));
      assertNotEquals(out.getAtomESRGroup(3), out.getAtomESRGroup(5));
      assertNotEquals(out.getAtomESRGroup(1), out.getAtomESRGroup(3));
      assertNotEquals(out.getAtomESRGroup(1), out.getAtomESRGroup(5));
    }
  }
}
