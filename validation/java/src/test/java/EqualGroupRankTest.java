import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class EqualGroupRankTest {
  private static final boolean PIN = true;

  private static String id(int bits, int first, int helper) {
    var sm = new StringBuilder("C");
    for (int i = 0; i < 4; i++) sm.append((bits & (1 << i)) == 0 ? "[C@H](F)" : "[C@@H](F)");
    var m = new SmilesParser().parseMolecule(sm.append("C").toString());
    for (int i = 0; i < 4; i++) m.setAtomESR(2 * i + 1, cESRTypeAnd, first ^ (i / 2));
    if (helper != 0) m.ensureHelperArrays(helper);
    return m.getIDCode();
  }

  @Test
  void labels() {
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
      Set<String> ids = new HashSet<>();
      int split = 0;
      for (int i = 0; i < 16; i++) {
        String a = id(i, 0, level), b = id(i, 1, level);
        if (!a.equals(b)) split++;
        ids.add(a);
        ids.add(b);
      }
      assertEquals(PIN ? 8 : 0, split, "helper level " + level);
      assertEquals(PIN ? 4 : 3, ids.size());
    }
  }

  @Test
  void patterns() {
    // Both pairs alike, one unlike, or both unlike cannot be identified with each other.
    assertEquals(
        3, Set.of(id(0, 0, cHelperCIP), id(1, 0, cHelperCIP), id(5, 0, cHelperCIP)).size());
  }
}
