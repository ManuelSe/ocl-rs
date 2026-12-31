import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PendingGroupTest {
  private static final boolean PIN = true;

  static StereoMolecule make(int bits, int type, int helpers) {
    StringBuilder s = new StringBuilder("Cl");
    for (int j = 0; j < 5; j++) s.append((bits & (1 << j)) == 0 ? "[C@H](F)" : "[C@@H](F)");
    SmilesParser parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(109);
    StereoMolecule m = parser.parseMolecule(s + "Cl");
    for (int i = 1; i < 11; i += 2) m.setAtomESR(i, type, 0);
    if (helpers != 0) m.ensureHelperArrays(helpers);
    return m;
  }

  @Test
  void inverted() {
    checkInversion();
    // On the pin, words 1 and 5 also change on a coordinate round trip.
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int word : new int[] {1, 2, 5, 6}) {
        String id = make(word, type, cHelperCIP).getIDCode();
        assertEquals(
            !PIN || (word != 1 && word != 5),
            id.equals(new IDCodeParser().getCompactMolecule(id).getIDCode()));
      }
  }

  static void checkInversion() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int h :
          new int[] {
            0,
            cHelperNeighbours,
            cHelperRings,
            cHelperParities,
            cHelperCIP,
            cHelperSymmetrySimple,
            cHelperSymmetryStereoHeterotopicity
          })
        for (int word : new int[] {1, 2, 5, 6}) {
          String a = make(word, type, h).getIDCode(), b = make(word ^ 31, type, h).getIDCode();
          assertEquals(!PIN, a.equals(b));
        }
  }

  @Test
  void controls() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      Set<String> ids = new HashSet<>();
      for (int word : new int[] {1, 2, 5, 6}) {
        StereoMolecule m = make(word, type, cHelperCIP);
        String id = m.getIDCode();
        assertTrue(ids.add(id));
        for (int i = 1; i < 11; i += 2) m.setAtomESR(i, type, 4);
        assertEquals(id, m.getIDCode());
      }
    }
  }
}
