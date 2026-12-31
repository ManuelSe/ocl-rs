import static com.actelion.research.chem.reaction.ReactionClassifier.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ClassifierWordTest {
  private static final boolean PIN = true;
  private static final int[] IDS = {0, 1, 2, 3, 127, 128, 255, 256, 0x123456, 0xFFFFFF};
  private static final int[] OBSERVED = {0, 1, 3, 3, 127, 255, 255, 511, 0x1FFFFF, 0xFFFFFF};

  private static List<String> panel(boolean child) throws Exception {
    if (!child) return ClassifierCarbonTest.observe(ClassifierWordTest.class, cmd -> ChildJvm.launch(cmd));
    var rows = new ArrayList<String>();
    var classifier = new ReactionClassifier();
    for (int id : IDS) {
      for (int percent : new int[] {0, 91, -1}) {
        for (int shape : new int[] {-1, 0, 3}) {
          var r = shape == -1 ? ClassifierCarbonTest.pair(false, "[CH3:1]O", "[CH3:1]Br")
              : ClassifierCarbonTest.electrocyclic(shape);
          r.setReactionRegNo(id);
          r.setReactionYield(percent);
          var c = ClassifierCarbonTest.classify(classifier, cIndexFullPermutation, r);
          if (r.getReactionRegNo() != id || r.getReactionYield() != percent)
            throw new AssertionError("metadata changed");
          int[][] words = c.mIndex[0];
          rows.add(words[0][0] + "/" + words[1][0] + "/" + words[0][1] + "/" + words[1][1]);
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
  void aligned() throws Exception {
    var rows = panel(false);
    assertEquals(90, rows.size());
    for (int i = 0; i < IDS.length; i++) {
      for (int j = 0; j < 9; j++) {
        var fields = rows.get(9 * i + j).split("/");
        // Registry and yield never alter the chemical portion of either permutation.
        var control = rows.get(j % 3).split("/");
        assertEquals(control[2], fields[2]);
        assertEquals(control[3], fields[3]);
        if (j < 3 && (IDS[i] & (IDS[i] + 1)) == 0) {
          assertEquals(IDS[i], Integer.parseInt(fields[0]));
          assertEquals(IDS[i], Integer.parseInt(fields[1]));
        }
      }
    }
  }

  @Test
  void registry() throws Exception {
    var rows = panel(false);
    assertEquals(90, rows.size());
    int index = 0;
    for (int i = 0; i < IDS.length; i++) {
      int registry = PIN ? OBSERVED[i] : IDS[i];
      for (int percent : new int[] {0, 91, -1}) {
        for (int shape = 0; shape < 3; shape++) {
          var fields = rows.get(index++).split("/");
          // Full-permutation substitution uses the registry alone. Electrocyclic
          // records include the yield byte in the first permutation only.
          int header = shape == 0 || percent == 0 ? registry
              : PIN ? (percent == 91 ? Integer.MAX_VALUE : -1) : (percent << 24) | IDS[i];
          assertEquals(header, Integer.parseInt(fields[0]));
          assertEquals(registry, Integer.parseInt(fields[1]));
        }
      }
    }
  }
}
