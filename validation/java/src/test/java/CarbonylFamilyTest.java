import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFunctionalGroups;
import com.actelion.research.chem.reaction.FunctionalGroupClassifier;
import java.util.*;
import org.junit.jupiter.api.Test;

class CarbonylFamilyTest {
  // Offsets within the three ten-leaf dictionary families. Class 3 is any halogen.
  private static final int[][] PAIRS = {{0, 1, 2, 3}, {1, 4, 5, 6}, {2, 5, 8, 9}, {3, 6, 9, 10}};
  private static final String[] END = {"O", "S", "NC"};
  private static final String[] ARM = {"NC", "OC", "SC", "F", "Cl", "Br", "I"};
  private static final int[] TWO = {0x280, 0x2c0, 0x230};
  private static final int[] ACYL = {0x294, 0x2d0, 0x224};
  private static final int[] FORMYL = {0x29c, 0x2d4, 0x22c};

  static boolean target(int k) {
    return k >= 0x220 && k <= 0x23a
        || k >= 0x280 && k <= 0x2b5
        || k >= 0x2c0 && k <= 0x2ca
        || k >= 0x2d0 && k <= 0x2d7
        || (k >= 0x1b0 && k <= 0x1be)
        || k == 0x1d5;
  }

  static void check(String text, int... ids) {
    var expected = new TreeMap<Integer, Integer>();
    for (int id : ids) expected.merge(id, 1, Integer::sum);
    StereoMolecule mol = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(text);
    assertNotNull(mol, text);
    var original = mol.getIDCode();
    var all = new FunctionalGroupClassifier(mol).getFunctionGroupCountMap();
    var chosen = new TreeMap<Integer, Integer>();
    all.forEach(
        (id, n) -> {
          if (target(id)) chosen.put(id, n);
        });
    assertEquals(expected, chosen, text);
    var h = new DescriptorHandlerFunctionalGroups();
    int[][] groups = h.createDescriptor(mol);
    int[][] wanted =
        all.entrySet().stream()
            .map(e -> new int[] {e.getKey(), e.getValue()})
            .toArray(int[][]::new);
    assertArrayEquals(wanted, groups, text);
    assertArrayEquals(groups, h.decode(h.encode(groups)), text);
    assertEquals(original, mol.getIDCode(), text);
  }

  @Test
  void twoArms() {
    for (int end = 0; end < END.length; end++)
      for (int a = 0; a < ARM.length; a++)
        for (int b = 0; b < ARM.length; b++) {
          int id = TWO[end] + PAIRS[Math.min(3, a)][Math.min(3, b)];
          for (String carbon : new String[] {"C", "[13C]"})
            check(carbon + "(=" + END[end] + ")(" + ARM[a] + ")" + ARM[b], id);
        }
  }

  @Test
  void oneArm() {
    for (int end = 0; end < END.length; end++)
      for (int a = 0; a < ARM.length; a++) {
        String suffix = "(=" + END[end] + ")" + ARM[a];
        int family = Math.min(3, a);
        check("CC" + suffix, ACYL[end] + family);
        check("C[13C]" + suffix, ACYL[end] + family);
        check("C" + suffix, FORMYL[end] + family);
        check("[13CH]" + suffix, FORMYL[end] + family);
      }
  }

  @Test
  void bridges() {
    for (int end = 0; end < END.length; end++)
      for (int other = 0; other < END.length; other++)
        for (int a = 0; a < 3; a++)
          for (int mask = 0; mask < 4; mask++) {
            String left = ((mask & 1) == 0 ? "CC" : "C") + "(=" + END[end] + ")";
            String right = "C(=" + END[other] + ")" + ((mask & 2) == 0 ? "C" : "");
            int x = ((mask & 1) == 0 ? ACYL : FORMYL)[end] + a - (end == 1 ? 0 : 4);
            int y = ((mask & 2) == 0 ? ACYL : FORMYL)[other] + a - (other == 1 ? 0 : 4);
            check(left + ARM[a].substring(0, 1) + right, x, y);
          }
  }

  @Test
  void aldehydes() {
    String[] r = {
      "c1ccccc1",
      null,
      "C=C",
      "C#C",
      "C(C)(C)C",
      null,
      "C(C)C",
      "CC",
      "C(F)(F)F",
      null,
      "C(F)(F)C",
      "C(F)F",
      "CF",
      "C(F)C",
      "C(F)(C)C"
    };
    for (int j = 0; j < r.length; j++)
      if (r[j] != null) {
        check("O=C" + r[j], 0x1b0 + j);
        check("[13CH](=O)" + r[j], 0x1b0 + j);
      }
    check("C=O", 0x1d5);
    check("[13CH2]=O", 0x1d5);
  }

  static void pair(int code, String a, String b) {
    for (String c : List.of("C", "[13C]")) {
      check("O=" + c + "(" + a + ")" + b, code);
      check(c + "(" + b + ")(=O)" + a, code);
    }
  }

  @Test
  void ketones() {
    String ar = "c1ccccc1", vinyl = "C=C", tertiary = "C(C)(C)C", secondary = "C(C)C";
    pair(0x2a0, ar, vinyl);
    pair(0x2a1, vinyl, vinyl);
    pair(0x2b0, ar, ar);
    pair(0x2b4, tertiary, secondary);
    pair(0x2b5, "CC", "CC");
    String[] partners = {tertiary, secondary, "C(F)(F)F", "C(F)(F)C", "C(F)(C)C", "C(F)C"};
    int[] aromatic = {0x2b2, 0x2b3, 0x2ac, 0x2ad, 0x2ae, 0x2af};
    for (int j = 0; j < partners.length; j++) {
      pair(0x2a2 + j, vinyl, partners[j]);
      pair(aromatic[j], ar, partners[j]);
    }
    pair(0x2a8, "C(F)(F)C", "C(F)(F)F");
    pair(0x2a9, "C(F)(F)C", "C(F)(F)C");
    pair(0x2aa, "C(F)C", "C(F)(C)C");
    pair(0x2ab, "C(F)C", "CC");
  }
}
