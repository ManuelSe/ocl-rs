import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class IonVetoTest {
  private static final boolean PIN = true;

  private static StereoMolecule read(String smiles) {
    StereoMolecule m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void alternatingPath() {
    for (String ion : List.of("[Na+]", "[Cl-]")) {
      StereoMolecule r = read(ion + "." + ion), p = read(ion + "." + ion);
      int[] a = new int[2], b = new int[2];
      boolean[][] veto = {null, {false, true}};
      SimilarityGraphBasedReactionMapper mapper = new SimilarityGraphBasedReactionMapper();
      assertTrue(mapper.map(r, p, a, b, veto));
      assertEquals(0, mapper.getGraphMapNoCount());
      assertArrayEquals(PIN ? new int[] {1, 0} : new int[] {1, 2}, a);
      assertArrayEquals(PIN ? new int[] {1, 0} : new int[] {2, 1}, b);
    }
    // Only 0 -> 1 -> 2 -> 3 -> 0 can satisfy all four sodium ions.
    StereoMolecule r = read("[13CH4].[Li+].[Na+].[Na+].[Na+].[Na+]");
    StereoMolecule p = read("[Na+].[Na+].[Na+].[Na+].[Li+].[13CH4]");
    int[] a = {1, 0, 0, 0, 0, 0}, b = {0, 0, 0, 0, 0, 1};
    boolean[][] veto = new boolean[6][];
    for (int i = 0; i < 4; i++) {
      veto[i + 2] = new boolean[6];
      Arrays.fill(veto[i + 2], true);
      if (i < 3) veto[i + 2][i] = false;
      veto[i + 2][(i + 1) % 4] = false;
    }
    ReactionCenterMapper mapper = new ReactionCenterMapper(r, p, a, b, 1, veto);
    for (int pass = 0; pass < 2; pass++) {
      assertEquals(0f, mapper.completeAndScoreMapping(), 0f);
      assertEquals(PIN ? 4 : 5, mapper.getMappedAtomCount());
      assertArrayEquals(new int[] {1, 2, 3, 4, 5, PIN ? 0 : 6}, a);
      assertArrayEquals(PIN ? new int[] {3, 4, 5, 0, 2, 1} : new int[] {6, 3, 4, 5, 2, 1}, b);
    }
  }

  @Test
  void allowedAndImpossible() {
    for (int mode = 0; mode < 3; mode++) {
      StereoMolecule r = read("[Na+].[Na+]"), p = read("[Na+].[Na+]");
      int[] a = new int[2], b = new int[2];
      boolean[] row = {true, false};
      boolean[][] veto = mode == 0 ? null : new boolean[][] {row, mode == 1 ? null : row};
      ReactionCenterMapper mapper = new ReactionCenterMapper(r, p, a, b, 0, veto);
      assertEquals(0f, mapper.completeAndScoreMapping(), 0f);
      assertEquals(mode == 2 ? 1 : 2, mapper.getMappedAtomCount());
      assertArrayEquals(new int[] {1, mode == 2 ? 0 : 2}, a);
      assertArrayEquals(mode == 0 ? new int[] {1, 2} : new int[] {mode == 2 ? 0 : 2, 1}, b);
    }
  }
}
