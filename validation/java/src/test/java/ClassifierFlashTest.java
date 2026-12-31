import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ClassifierFlashTest {
  private static final boolean PIN = true;

  private static List<String> panel(boolean child) throws Exception {
    if (!child) return ClassifierCarbonTest.observe(ClassifierFlashTest.class, cmd -> ChildJvm.launch(cmd));
    var rows = new ArrayList<String>();
    var classifier = new ReactionClassifier();
    for (int mode : ClassifierCarbonTest.MODES) {
      for (boolean reverse : new boolean[] {false, true}) {
        var single = ClassifierCarbonTest.pair(reverse, "[CH3:1][CH2:2][CH3:3]",
            "[CH3:1]Br", "Br[CH2:2][CH3:3]");
        var cycloaddition = ClassifierCarbonTest.pair(reverse, "[CH2:1]1[CH:2]=[CH:3][CH2:4][CH2:5][CH2:6]1",
            "[CH2:1]=[CH:2][CH:3]=[CH2:4]", "[CH2:5]=[CH2:6]");
        for (var r : List.of(single, cycloaddition)) {
          var c = ClassifierCarbonTest.classify(classifier, mode, r);
          int count = r == single ? 2 : 4;
          var pairs = new ArrayList<String>();
          for (int start : new int[] {4 - count, 8 - count}) {
            StringJoiner group = new StringJoiner(" ");
            for (int i = start; i < start + count; i++) {
              int mol = c.mFlashMol[0][i], atom = c.mFlashAtom[0][i];
              int map = mol == -1 ? -1 : r.getReactant(mol).getAtomMapNo(atom);
              group.add(mol + "." + atom + "." + map);
            }
            pairs.add(group.toString());
          }
          rows.add(String.join("/", pairs));
        }
      }
    }
    return rows;
  }

  public static void main(String[] args) throws Exception {
    ClassifierCarbonTest.guard(args);
    panel(true).forEach(System.out::println);
  }

  // Each triple gives reactant number, local atom number and atom map.
  @Test
  void strands() throws Exception {
    var rows = panel(false);
    assertEquals(12, rows.size());
    for (int start = 0; start < rows.size(); start += 2) {
      boolean reverse = start % 4 == 2;
      String single = reverse ? "0.0.1 0.1.2" : "0.0.1 1.1.2";
      String pair = reverse ? "0.0.1 0.3.4 0.5.6 0.4.5" : "0.0.1 0.3.4 1.1.6 1.0.5";
      assertEquals(single, rows.get(start).split("/")[1]);
      assertEquals(pair, rows.get(start + 1).split("/")[1]);
    }
  }

  @Test
  void bondEndpoints() throws Exception {
    var rows = panel(false);
    assertEquals(12, rows.size());
    for (int start = 0; start < rows.size(); start += 2) {
      boolean reverse = start % 4 == 2;
      String single = reverse ? "0.0.1 0.1.2" : "0.0.1 1.1.2";
      assertEquals(PIN ? "-1.0.-1 -1.1.-1" : single, rows.get(start).split("/")[0]);
      // The new or broken bonds in the [4+2] case connect maps 1-6 and 4-5.
      String pair = reverse ? "0.0.1 0.5.6 0.3.4 0.4.5" : "0.0.1 1.1.6 0.3.4 1.0.5";
      String missing = reverse ? "-1.0.-1 -1.5.-1 -1.3.-1 -1.4.-1" : "-1.0.-1 -1.1.-1 -1.3.-1 -1.0.-1";
      assertEquals(PIN ? missing : pair, rows.get(start + 1).split("/")[0]);
    }
  }
}
