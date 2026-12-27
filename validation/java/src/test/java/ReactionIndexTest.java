import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionIndexTest {
  private static final boolean PIN = true;

  private static Reaction rxn(String a, String b) {
    var p = new SmilesParser();
    p.setRandomSeed(131);
    var r = new Reaction();
    r.addReactant(p.parseMolecule(a));
    r.addProduct(p.parseMolecule(b));
    return r;
  }

  private static void keys(Reaction r, int... pairs) {
    byte[] expected = new byte[59];
    for (int i = 0; i < pairs.length; i += 2) expected[pairs[i]] = (byte) pairs[i + 1];
    var index = new ReactionIndexer(false);
    byte[] actual = index.getKeys(r);
    assertArrayEquals(expected, actual, index::getFoundKeys);
    assertEquals(pairs.length != 0, index.hasKeys());
    Arrays.fill(actual, (byte) 0);
    assertEquals(pairs.length != 0, index.hasKeys());
    assertEquals(pairs.length == 0, index.getFoundKeys().isEmpty());
  }

  @Test
  void repeatedNeighbors() {
    multiplicities();
    for (String halogen : List.of("Cl", "F", "Br")) {
      String one = "[CH3:1]" + halogen;
      String two = "[CH2:1](" + halogen + ")" + halogen;
      int create = halogen.equals("Cl") ? 10 : 11;
      int delete = halogen.equals("Cl") ? 51 : halogen.equals("F") ? 50 : 52;
      keys(rxn(two, two), PIN ? new int[] {0, 1, create, 1} : new int[0]);
      keys(rxn(two, one), PIN ? new int[0] : new int[] {40, 1, 53, 1, delete, 1});
      keys(rxn(one, two), 0, 1, create, 1);
    }
  }

  @Test
  void distinctNeighbors() {
    keys(rxn("[CH2:1](Br)Cl", "Cl[CH2:1]Br"));
    keys(rxn("[CH2:1](Br)Cl", "Cl[CH3:1]"), 40, 1, 53, 1, 52, 1);
    keys(rxn("[CH3:1]Cl", "[CH3:1]O"), 40, 1, 53, 1, 51, 1, 0, 1, 8, 1);
    keys(rxn("[CH2:1]([Cl:2])[Cl:3]", "[Cl:3][CH2:1][Cl:2]"));
  }

  private static void multiplicities() {
    for (int a = 0; a <= 4; a++)
      for (int b = 0; b <= 4; b++) {
        String left = "[C:1]" + "(Cl)".repeat(a);
        String right = "[C:1]" + "(Cl)".repeat(b);
        int gone = PIN && b > 0 ? 0 : Math.max(0, a - b);
        int added = PIN && a > 0 ? Math.max(0, b - 1) : Math.max(0, b - a);
        var r = rxn(left, right);
        if (gone > 0) keys(r, 40, gone, 51, gone, 53, gone);
        else if (added > 0) keys(r, 0, added, 10, added);
        else keys(r);
      }
  }

  @Test
  void genericCreation() {
    for (String[] pair : List.of(new String[]{"[OH2:1].[OH2:2]", "[OH:1][OH:2]"},
        new String[]{"[CH4:1].[SH2:2]", "[CH3:1][SH:2]"},
        new String[]{"[SH2:1].[SH2:2]", "[SH:2][SH:1]"})) {
      keys(rxn(pair[0], pair[1]), 0, PIN ? 2 : 1);
      keys(rxn(pair[1], pair[0]), 40, 1);
    }
  }

  @Test
  void typedCreation() {
    String[] atoms = {"[CH4:1]", "[NH3:1]", "[OH2:1]"};
    String[] bound = {"[CH3:1]", "[NH2:1]", "[OH:1]"};
    for (int[] row : new int[][] {{0,0,1,41}, {0,1,5,45}, {0,2,8,48}, {1,1,12,54}, {1,2,14,56}}) {
      String a = atoms[row[0]] + "." + atoms[row[1]].replace(":1", ":2");
      String b = bound[row[1]].replace(":1", ":2") + bound[row[0]];
      keys(rxn(a, b), 0, 1, row[2], 1);
      keys(rxn(b, a), 40, 1, row[3], 1);
    }
  }

  @Test
  void orderChanges() {
    for (String partner : List.of("C", "N", "O")) {
      String[] bonds = {"", "=", "#"};
      int[][] ids = {{-1,16,18},{17,-1,20},{19,21,-1}};
      int count = partner.equals("O") ? 2 : 3;
      for (int x = 0; x < count; x++)
        for (int y = 0; y < count; y++) {
          String a = "[C:7]" + bonds[x] + "[" + partner + ":3]";
          String b = "[" + partner + ":3]" + bonds[y] + "[C:7]";
          int index = partner.equals("O") ? 38 + x : ids[x][y] + (partner.equals("N") ? 12 : 0);
          keys(rxn(a, b), x == y ? new int[0] : new int[]{58, 1, index, 1});
        }
    }
  }

  private static Reaction multiple(int n) {
    var r = new Reaction();
    for (int side = 0; side < 2; side++) {
      var m = new StereoMolecule();
      for (int i = 0; i < 2 * n; i++) {
        m.setAtomMapNo(m.addAtom(6), i + 1, false);
        if (side == 1 && i % 2 == 1) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
      }
      if (side == 0) r.addReactant(m);
      else r.addProduct(m);
    }
    return r;
  }

  @Test
  void highCounts() {
    Locale initial = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.forLanguageTag("ar-EG-u-nu-arab"));
      byte[] one = new byte[59];
      one[0] = 1;
      String text = ReactionIndexer.getKeysString(one);
      assertEquals(PIN ? "\u0661" : "1", text.substring(0, 1));
      assertEquals(!PIN, Arrays.equals(one, ReactionIndexer.getKeysFromString(text)));
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, initial);
    }
    var index = new ReactionIndexer();
    for (int n : new int[] {10, 11, 99, 100, 127, 128}) {
      var r = multiple(n);
      int cap = Math.min(n, 127);
      keys(r, 0, cap, 1, cap);
      String encoded = index.getKeysString(r);
      if (PIN) {
        assertEquals(59 + 2 * (cap >= 100 ? 2 : 1), encoded.length());
        assertEquals("Invalid KeyString Length",
            assertThrows(RuntimeException.class, () -> ReactionIndexer.getKeysFromString(encoded)).getMessage());
      } else {
        assertEquals(59, encoded.length());
        assertArrayEquals(index.getKeys(r), ReactionIndexer.getKeysFromString(encoded));
      }
    }
  }

  @Test
  void ordinaryCounts() {
    var index = new ReactionIndexer();
    assertFalse(index.hasKeys());
    assertEquals(59, ReactionIndexer.NUMKEYS);
    assertEquals("CR_ONLY", ReactionIndexer.getKeyName(0));
    assertEquals("CH_ONLY", ReactionIndexer.getKeyName(58));
    for (int n = 1; n <= 9; n++) {
      String digits = String.valueOf(n).repeat(2) + "0".repeat(57);
      var r = multiple(n);
      assertEquals(digits, index.getKeysString(r));
      assertEquals(digits, ReactionIndexer.getKeysString(index.getKeys(r)));
      assertArrayEquals(index.getKeys(r), ReactionIndexer.getKeysFromString(digits));
    }
    assertArrayEquals(new byte[59], ReactionIndexer.getKeysFromString(null));
    assertEquals("0".repeat(59), index.getKeysString(new Reaction()));
    assertFalse(index.hasKeys());
    for (int n : new int[] {0, 58, 60})
      assertThrows(RuntimeException.class, () -> ReactionIndexer.getKeysFromString("0".repeat(n)));
  }

  private static String capture(boolean interleave) {
    var before = System.out;
    var result = new ByteArrayOutputStream();
    try (var output = new PrintStream(result, true, StandardCharsets.UTF_8)) {
      System.setOut(output);
      var quiet = new ReactionIndexer();
      if (interleave) new ReactionIndexer(true);
      quiet.debug("one");
      var verbose = new ReactionIndexer(true);
      if (interleave) new ReactionIndexer(false);
      verbose.debug("two");
    } finally {
      System.setOut(before);
      new ReactionIndexer();
    }
    return result.toString(StandardCharsets.UTF_8);
  }

  @Test
  void independentDebug() {
    assertEquals(PIN ? "one" : "two", capture(true));
  }

  @Test
  void defaultDebug() {
    assertEquals("two", capture(false));
  }
}
