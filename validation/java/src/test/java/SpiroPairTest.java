import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class SpiroPairTest {
  private static final boolean PIN = true;

  private static StereoMolecule read(int size, String marker, String first, String second) {
    var m =
        new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES)
            .parseMolecule(
                "[C" + marker + "]12(" + ring(size, first, 1) + ")" + ring(size, second, 2));
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String ring(int size, String signs, int digit) {
    String a = signs.charAt(0) == '+' ? "@" : "@@";
    String b = signs.charAt(1) == '+' ? "@" : "@@";
    return "[C" + a + "H](F)" + "C".repeat(size - 3) + "[C" + b + "H]" + digit + "F";
  }

  private static int type(StereoMolecule m) {
    m.ensureHelperArrays(cHelperCIP);
    return m.getChirality() & ~cChiralityIsomerCountMask;
  }

  @Test
  void equivalentRings() {
    for (int size : new int[] {4, 3, 5, 6, 7, 8, 9, 10}) {
      var a = read(size, "@", "+-", "+-");
      var b = read(size, "@@", "+-", "+-");
      // Swapping rings is even. Neither pair of like neighbours can move alone.
      assertEquals(PIN, a.getIDCode().equals(b.getIDCode()));
      var unspecified = read(size, "", "+-", "+-");
      assertEquals(PIN, a.getIDCode().equals(unspecified.getIDCode()));
      assertEquals(
          PIN ? (size == 3 ? cChiralityMeso : cChiralityKnownEnantiomer) : cChiralityUnknown,
          type(unspecified));
      for (var m : new StereoMolecule[] {a, b}) {
        String id = m.getIDCode();
        assertEquals(PIN ? 4 : 5, m.getStereoCenterCount());
        assertEquals(!PIN, m.isAtomStereoCenter(0));
        assertEquals(PIN && size == 3 ? cChiralityMeso : cChiralityKnownEnantiomer, type(m));
        m.swapAtoms(0, 1);
        assertEquals(id, m.getIDCode());
        var decoded = new IDCodeParser().getCompactMolecule(id);
        assertEquals(id, decoded.getIDCode());
        assertEquals(type(m), type(decoded));
      }

      // The mirror of the ++ ring is the -- ring. The junction is redundant.
      var mirror = read(size, "@", "++", "--");
      assertEquals(PIN && size != 3 ? cChiralityKnownEnantiomer : cChiralityMeso, type(mirror));
      assertEquals(mirror.getIDCode(), read(size, "@@", "++", "--").getIDCode());
      assertEquals(4, mirror.getStereoCenterCount());
    }
  }

  @Test
  void controls() {
    for (int size = 3; size <= 10; size++) {
      var a = read(size, "@", "++", "++");
      var b = read(size, "@@", "--", "--");
      assertEquals(cChiralityKnownEnantiomer, type(a));
      assertEquals(cChiralityKnownEnantiomer, type(b));
      assertNotEquals(a.getIDCode(), b.getIDCode());
      assertEquals(a.getIDCode(), read(size, "@@", "++", "++").getIDCode());
      assertEquals(4, a.getStereoCenterCount());
      assertEquals(
          read(size, "@", "+-", "++").getIDCode(), read(size, "@@", "++", "+-").getIDCode());
      assertEquals(
          read(size, "@", "+-", "+-").getIDCode(), read(size, "@@", "-+", "+-").getIDCode());
    }
  }
}
