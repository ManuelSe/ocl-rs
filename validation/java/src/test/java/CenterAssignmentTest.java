import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.*;
import org.junit.jupiter.api.Test;

class CenterAssignmentTest {
  @Test
  void equalClasses() {
    for (int n = 2; n <= 4; n++) CenterClassAccess.assignments(n, n);
  }

  @Test
  void unequalClasses() {
    for (int n = 1; n <= 4; n++)
      for (int m = 1; m <= 4; m++) if (n != m) CenterClassAccess.assignments(n, m);
  }

  private static StereoMolecule diamine() {
    var m = new SmilesParser().parseMolecule("NCCN");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void sharedOrientation() {
    // Two permutations per element. Reversing only one element breaks both C-N bonds.
    for (int blocked = 0; blocked < 4; blocked++) {
      for (int target : new int[] {blocked, 3 - blocked}) {
        int[] a = new int[4], b = new int[4];
        boolean[][] veto = new boolean[4][];
        veto[blocked] = new boolean[4];
        veto[blocked][target] = true;
        var center = new ReactionCenterMapper(diamine(), diamine(), a, b, 0, veto);
        assertArrayEquals(new int[4], a);
        assertArrayEquals(new int[4], b);
        assertEquals(0f, center.completeAndScoreMapping(), 0f);
        for (int i = 0; i < 4; i++) {
          int partner = blocked == target ? 3 - i : i;
          assertTrue(a[i] > 0);
          assertEquals(a[i], b[partner]);
          for (int j = 0; j < i; j++) assertNotEquals(a[i], a[j]);
        }
      }
    }
  }

  @Test
  void vetoLeavesNoPermutation() {
    int[] a = new int[4], b = new int[4];
    boolean[][] veto = {{true, false, false, true}, null, null, null};
    var center = new ReactionCenterMapper(diamine(), diamine(), a, b, 0, veto);
    // Record the rejection sentinel independently of the bond score.
    assertEquals(-1e10f, center.completeAndScoreMapping());
    assertArrayEquals(new int[4], a);
    assertArrayEquals(new int[4], b);
  }
}
