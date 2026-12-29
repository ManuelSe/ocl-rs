import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class OrGroupRankingTest {
  private static final boolean PIN = true;

  private static String id(int type, int group, int level) {
    var m = new SmilesParser().parseMolecule("I[C@H](Br)[C@H](Cl)CC(O)(C[C@H](F)C)C[C@@H](F)C");
    for (int i : new int[] {1, 9}) m.setAtomESR(i, type, group);
    for (int i : new int[] {3, 13}) m.setAtomESR(i, type, 1 - group);
    if (level != 0) m.ensureHelperArrays(level);
    String id = m.getIDCode();
    for (int i : new int[] {1, 3, 9, 13}) assertEquals(type, m.getAtomESRType(i));
    assertEquals(m.getAtomESRGroup(1), m.getAtomESRGroup(9));
    assertEquals(m.getAtomESRGroup(3), m.getAtomESRGroup(13));
    assertNotEquals(m.getAtomESRGroup(1), m.getAtomESRGroup(3));
    return id;
  }

  @Test
  void rename() {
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
      String a = id(cESRTypeOr, 0, level), b = id(cESRTypeOr, 1, level);
      assertEquals(PIN, !a.equals(b), "helper level " + level);
      assertEquals(a, new IDCodeParser().getCompactMolecule(b).getIDCode());
    }
  }

  @Test
  void distinct() {
    String a = id(cESRTypeAnd, 0, cHelperCIP);
    assertEquals(a, id(cESRTypeAnd, 1, cHelperCIP));
    assertNotEquals(a, id(cESRTypeOr, 0, cHelperCIP));
  }
}
