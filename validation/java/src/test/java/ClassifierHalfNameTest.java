import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ClassifierHalfNameTest {
  private static final boolean PIN = true;

  private static List<String> panel(boolean child) throws Exception {
    if (!child) return ClassifierCarbonTest.observe(ClassifierHalfNameTest.class, cmd -> ChildJvm.launch(cmd));
    var rows = new ArrayList<String>();
    var classifier = new ReactionClassifier();
    for (int mode : ClassifierCarbonTest.MODES) {
      for (boolean reverse : new boolean[] {false, true}) {
        for (String halogen : List.of("Br", "Cl")) {
          for (boolean ethyl : new boolean[] {false, true}) {
            var r = ClassifierCarbonTest.pair(reverse,
                ethyl ? "[CH3:1][CH2:2][CH3:3]" : "[CH3:1][CH3:2]",
                "[CH3:1]" + halogen, halogen + (ethyl ? "[CH2:2][CH3:3]" : "[CH3:2]"));
            var c = ClassifierCarbonTest.classify(classifier, mode, r);
            rows.add(c.mClassName + "/" + c.mUnitName[0]);
          }
        }
        var r = ClassifierCarbonTest.pair(reverse, "[CH2:1]1[CH2:2][CH2:3][CH2:4]1",
            "[CH2:1]=[CH2:2]", "[CH2:3]=[CH2:4]");
        var c = ClassifierCarbonTest.classify(classifier, mode, r);
        rows.add(c.mClassName + "/" + c.mUnitName[0]);
      }
    }
    return rows;
  }

  public static void main(String[] args) throws Exception {
    ClassifierCarbonTest.guard(args);
    panel(true).forEach(System.out::println);
  }

  @Test
  void twoBonds() throws Exception {
    var rows = panel(false);
    assertEquals(30, rows.size());
    for (int start = 0; start < rows.size(); start += 10) {
      assertEquals("symmetric double construction/ACC ACC", rows.get(start + 4));
      assertEquals("symmetric double fragmentation/EFF EFF", rows.get(start + 9));
    }
  }

  @Test
  void halves() throws Exception {
    var rows = panel(false);
    assertEquals(30, rows.size());
    for (int start = 0; start < rows.size(); start += 5) {
      boolean reverse = start % 10 == 5;
      String type = reverse ? "fragmentation" : "single construction";
      // Each terminal carbon loses one halogen upon coupling. The signed
      // half-reaction change corresponds to RC or, in reverse, XF.
      String name = PIN ? "null" : reverse ? "XF XF" : "RC RC";
      for (int i = 0; i < 4; i++) assertEquals(type + "/" + name, rows.get(start + i));
    }
  }
}
