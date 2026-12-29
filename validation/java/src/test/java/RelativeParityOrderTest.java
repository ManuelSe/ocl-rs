import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RelativeParityOrderTest {
  private static final boolean PIN = true;

  private static String code(int inversion, int level) {
    StringBuilder s = new StringBuilder("C");
    for (int i = 0; i < 6; i++)
      s.append(((1 ^ inversion) & (1 << i)) == 0 ? "[C@H](F)" : "[C@@H](F)");
    var m = new SmilesParser().parseMolecule(s.append('C').toString());
    for (int i = 0; i < 6; i++) m.setAtomESR(2 * i + 1, cESRTypeAnd, i / 2);
    if (level != 0) m.ensureHelperArrays(level);
    return m.getIDCode();
  }

  @Test
  void middlePair() {
    for (int level :
        new int[] {
          0,
          cHelperNeighbours,
          cHelperRings,
          cHelperParities,
          cHelperCIP,
          cHelperSymmetrySimple,
          cHelperSymmetryStereoHeterotopicity
        }) {
      assertEquals(PIN, !code(0, level).equals(code(12, level)), "level " + level);
    }
  }

  @Test
  void oneCentre() {
    assertNotEquals(code(0, cHelperCIP), code(4, cHelperCIP));
    assertEquals(code(0, cHelperCIP), code(3, cHelperCIP));
  }
}
