import static com.actelion.research.chem.reaction.ReactionClassifier.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CopeClassificationTest {
  // Labels 1..6 identify the same carbons before and after [3,3] rearrangement.
  // Methyl at 1 breaks the symmetry of the parent 1,5-hexadiene.
  private static StereoMolecule side(boolean shifted, boolean methyl, boolean reverse) {
    int[] path = shifted ? new int[] {3, 2, 1, 6, 5, 4} : new int[] {1, 2, 3, 4, 5, 6};
    int n = methyl ? 7 : 6;
    int[] ix = new int[n + 1];
    var m = new StereoMolecule();
    for (int row = 0; row < n; row++) {
      int map = reverse ? n - row : row + 1;
      ix[map] = m.addAtom(6);
      m.setAtomMapNo(ix[map], map, false);
    }
    for (int i = 1; i < path.length; i++)
      m.addBond(ix[path[i - 1]], ix[path[i]], i == 1 || i == 5 ? 2 : 1);
    if (methyl) m.addBond(ix[1], ix[7], 1);
    return m;
  }

  private static List<String> panel(boolean child) throws Exception {
    if (!child) return ClassifierCarbonTest.observe(CopeClassificationTest.class, cmd -> ChildJvm.launch(cmd));
    var rows = new ArrayList<String>();
    var classifier = new ReactionClassifier();
    for (int mask = 0; mask < 16; mask++) {
      boolean shifted = (mask & 1) != 0, methyl = (mask & 2) != 0;
      for (int mode : ClassifierCarbonTest.MODES) {
        for (boolean same : new boolean[] {false, true}) {
          var r = new DatabaseReaction();
          r.addReactant(side(shifted, methyl, (mask & 4) != 0));
          r.addProduct(side(same ? shifted : !shifted, methyl, (mask & 8) != 0));
          int status = classifier.classify(mode, r);
          var c = classifier.getClassificationResult();
          if (c == null) {
            rows.add(Integer.toString(status));
            continue;
          }
          var arms = new TreeSet<String>();
          for (int i = 4; i < 8; i += 2) {
            if (c.mFlashMol[0][i] != 0 || c.mFlashMol[0][i + 1] != 0)
              throw new AssertionError("Expected reactant strand");
            var m = r.getReactant(0);
            arms.add(m.getAtomMapNo(c.mFlashAtom[0][i]) + "-" + m.getAtomMapNo(c.mFlashAtom[0][i + 1]));
          }
          var row = new StringJoiner("/");
          row.add(Integer.toString(status)).add(Integer.toString(c.mUnitRxns)).add(c.mClassName)
              .add(c.mUnitName[0]).add(Arrays.toString(c.mRearStrandLen)).add(arms.toString());
          for (int i = 0; i < 2; i++) {
            var m = r.getMolecule(i);
            var marked = new TreeSet<Integer>();
            for (int a = 0; a < m.getAtoms(); a++)
              if (m.isMarkedAtom(a)) marked.add(m.getAtomMapNo(a));
            row.add(marked.toString());
          }
          rows.add(row.toString());
        }
      }
    }
    return rows;
  }

  public static void main(String[] args) throws Exception {
    ClassifierCarbonTest.guard(args);
    panel(true).forEach(System.out::println);
  }

  @Test
  void allylStrands() throws Exception {
    var rows = panel(false);
    assertEquals(96, rows.size());
    int index = 0;
    for (int mask = 0; mask < 16; mask++) {
      // Bond 1-6 forms as 3-4 cleaves. Both three-carbon arms move one pi bond.
      String arms = (mask & 1) == 0 ? "[1-3, 6-4]" : "[3-1, 4-6]";
      String marked = "/[1, 2, 3, 4, 5, 6]";
      String expected = "0/1/symmetric rearrangement/FC' FC'/[3, 3]/" + arms + marked + marked;
      for (int mode : ClassifierCarbonTest.MODES) {
        assertEquals(expected, rows.get(index++));
        int noChange = mode == cIndexFullPermutation ? cErrorNoChangeNorEFG : cErrorNoChangingAtoms;
        assertEquals(Integer.toString(noChange), rows.get(index++));
      }
    }
  }
}
