import static com.actelion.research.chem.IsomericSmilesCreator.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class AromaticSmilesTest {
  // smiles-004. Observed text multiplicities and periods are isolated
  // from the graph predictions. No canonical spelling is prescribed.
  private static final boolean PIN = true;

  private static StereoMolecule read(String text) {
    var p = new SmilesParser();
    p.setRandomSeed(42);
    var m = p.parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String roundTrip(StereoMolecule m) {
    String id = m.getIDCode();
    String out = createSmiles(m);
    assertEquals(id, read(out).getIDCode(), out);
    assertEquals(id, m.getIDCode(), out);
    assertEquals(out, new IsomericSmilesCreator(m).getSmiles());
    return out;
  }

  private static void cycle(String text, int period) {
    var seen = new ArrayList<String>();
    String id = read(text).getIDCode();
    for (int i = 0; i < 6; i++) {
      var m = read(text);
      assertEquals(id, m.getIDCode());
      text = createSmiles(m);
      if (i >= period) assertEquals(seen.get(i - period), text);
      seen.add(text);
    }
    assertEquals(period, new HashSet<>(seen).size());
  }

  @Test
  void reportedCycle() {
    // OpenChemLib issue 180, successive parses and writes of methylquinoline.
    cycle("Cc(cc1)cc2c1nccc2", PIN ? 3 : 1);
  }

  @Test
  void alternativeAssignments() {
    for (String[] pair :
        List.of(
            new String[] {"N1=CC=NC=C1", "N1C=CN=CC=1"},
            new String[] {"N1=NC=CC=C1", "N1N=CC=CC=1"})) {
      var left = read(pair[0]);
      var right = read(pair[1]);
      assertEquals(left.getIDCode(), right.getIDCode());
      for (int i = 0; i < 6; i++) {
        int j = (i + 1) % 6;
        int a = left.getBond(i, j), b = right.getBond(i, j);
        assertTrue(left.isDelocalizedBond(a));
        assertTrue(right.isDelocalizedBond(b));
        assertEquals(3, left.getBondOrder(a) + right.getBondOrder(b));
      }
      assertEquals(!PIN, roundTrip(left).equals(roundTrip(right)));
    }
  }

  @Test
  void reindexing() {
    for (String s : List.of("n1ccncc1", "n1ccccc1c1ncccc1")) {
      var m = read(s);
      String id = m.getIDCode(), first = roundTrip(m);
      int different = 0;
      for (int a = 0; a < m.getAtoms(); a++)
        for (int b = 0; b < a; b++) {
          var copy = new StereoMolecule(m);
          copy.swapAtoms(a, b);
          copy.ensureHelperArrays(cHelperCIP);
          assertEquals(id, copy.getIDCode());
          if (!first.equals(roundTrip(copy))) different++;
        }
      assertEquals(PIN ? (m.getAtoms() == 6 ? 4 : 5) : 0, different);
    }
  }

  private static String word(int bits, int... slots) {
    StringBuilder s = new StringBuilder();
    for (int slot : slots) s.append((bits & (1 << slot)) == 0 ? 'c' : 'n');
    return s.toString();
  }

  private static String reverse(String s) {
    return new StringBuilder(s).reverse().toString();
  }

  private static void checkClasses(Map<String, Set<String>> classes, int graphs, int words) {
    assertEquals(graphs, classes.size());
    Set<String> all = new HashSet<>();
    for (Set<String> forms : classes.values()) for (String form : forms) assertTrue(all.add(form));
    assertEquals(words, all.size());
  }

  @Test
  void sixRing() {
    Map<String, Set<String>> ids = new HashMap<>(), smiles = new HashMap<>();
    for (int bits = 0; bits < 64; bits++) {
      String seq = word(bits, 0, 1, 2, 3, 4, 5);
      String text = seq.substring(0, 1) + "1" + seq.substring(1) + "1";
      // Rotation and reversal generate every automorphism of a six-cycle.
      String key = seq;
      for (String s : List.of(seq, reverse(seq)))
        for (int i = 0; i < 6; i++) {
          String candidate = s.substring(i) + s.substring(0, i);
          if (candidate.compareTo(key) < 0) key = candidate;
        }
      var m = read(text);
      assertEquals(6, m.getAtoms());
      assertEquals(6, m.getBonds());
      for (int i = 0; i < 6; i++) {
        boolean nitrogen = seq.charAt(i) == 'n';
        assertEquals(nitrogen ? 7 : 6, m.getAtomicNo(i));
        assertEquals(nitrogen ? 0 : 1, m.getImplicitHydrogens(i));
        assertTrue(m.isAromaticBond(i));
      }
      ids.computeIfAbsent(key, k -> new HashSet<>()).add(m.getIDCode());
      smiles.computeIfAbsent(key, k -> new HashSet<>()).add(roundTrip(m));
    }
    checkClasses(ids, 13, 13);
    checkClasses(smiles, 13, PIN ? 18 : 13);
  }

  @Test
  void fusedRings() {
    Map<String, Set<String>> ids = new HashMap<>(), smiles = new HashMap<>();
    for (int bits = 0; bits < 256; bits++) {
      // Two fixed carbon junctions are joined by two four-site paths
      // and one edge. Exchange the paths or reverse both simultaneously.
      String a = word(bits, 2, 1, 0, 7), b = word(bits, 3, 4, 5, 6);
      String key = Collections.min(List.of(a + b, b + a, reverse(a + b), reverse(b + a)));
      String text = word(bits, 0) + "1" + word(bits, 1, 2) + "c2" + b + "c2" + word(bits, 7) + "1";
      var m = read(text);
      assertEquals(10, m.getAtoms());
      assertEquals(11, m.getBonds());
      int junctions = 0, h = 0;
      for (int i = 0; i < 10; i++) {
        if (m.getConnAtoms(i) == 3) {
          assertEquals(6, m.getAtomicNo(i));
          junctions++;
        }
        h += m.getImplicitHydrogens(i);
      }
      assertEquals(2, junctions);
      assertEquals(8 - Integer.bitCount(bits), h);
      ids.computeIfAbsent(key, k -> new HashSet<>()).add(m.getIDCode());
      smiles.computeIfAbsent(key, k -> new HashSet<>()).add(roundTrip(m));
    }
    checkClasses(ids, 76, 76);
    checkClasses(smiles, 76, PIN ? 144 : 76);
  }

  @Test
  void stableControls() {
    for (String text :
        List.of("c1ccccc1", "n1ccccc1", "c1cc[nH]c1", "c1occc1", "CN(C)CO", "C1=CC=CCC1"))
      cycle(text, 1);
    Set<String> isomers = new HashSet<>();
    for (String text : List.of("n1ncccc1", "n1cnccc1", "n1ccncc1")) {
      var m = read(text);
      assertTrue(isomers.add(m.getIDCode()));
      assertNotEquals(m.getIDCode(), read("C1=CC=CCC1").getIDCode());
    }
  }

  @Test
  void stereo() {
    Set<String> ids = new HashSet<>();
    for (String marker : List.of("@", "@@")) {
      var m = read("C[C" + marker + "H](F)c1cnccn1");
      // F > ring C > methyl > H. The local order is 3,4,1,2.
      int expected = marker.equals("@") ? cAtomCIPParitySorP : cAtomCIPParityRorM;
      assertEquals(expected, m.getAtomCIPParity(1));
      assertTrue(ids.add(m.getIDCode()));
      assertEquals(expected, read(roundTrip(m)).getAtomCIPParity(1));
    }
    for (String slash : List.of("/", "\\")) {
      var m = read("F/C=C" + slash + "c1cnccn1");
      int expected = slash.equals("/") ? cBondCIPParityEorP : cBondCIPParityZorM;
      assertEquals(expected, m.getBondCIPParity(m.getBond(1, 2)));
      assertTrue(ids.add(m.getIDCode()));
      var n = read(roundTrip(m));
      assertEquals(expected, n.getBondCIPParity(n.getBond(1, 2)));
    }
  }

  @Test
  void otherModes() {
    Set<String> kekule = new HashSet<>(), smarts = new HashSet<>();
    for (String text : List.of("N1=CC=NC=C1", "N1C=CN=CC=1")) {
      var m = read(text);
      String explicit = new IsomericSmilesCreator(m, MODE_KEKULIZED_OUTPUT).getSmiles();
      assertEquals(3, explicit.chars().filter(c -> c == '=').count());
      assertEquals(m.getIDCode(), read(explicit).getIDCode());
      kekule.add(explicit);
      smarts.add(createSmarts(m));
    }
    // Both modes retain the existing traversal preference.
    assertEquals(2, kekule.size());
    assertEquals(2, smarts.size());
  }

  @Test
  void mappedIsotope() {
    var m = read("[n:1]1[cH:2][13cH:3][n:4][cH:5][cH:6]1");
    String text = new IsomericSmilesCreator(m, MODE_INCLUDE_MAPPING).getSmiles();
    var copy = read(text);
    assertEquals(m.getIDCode(), copy.getIDCode());
    Set<Integer> maps = new HashSet<>();
    for (int a = 0; a < 6; a++) {
      int index = copy.getAtomMapNo(a);
      assertTrue(maps.add(index));
      assertEquals(index == 3 ? 13 : 0, copy.getAtomMass(a));
      assertEquals(index == 1 || index == 4 ? 7 : 6, copy.getAtomicNo(a));
      for (int j = 0; j < 2; j++) {
        int gap = Math.abs(index - copy.getAtomMapNo(copy.getConnAtom(a, j)));
        assertTrue(gap == 1 || gap == 5);
      }
    }
    assertEquals(Set.of(1, 2, 3, 4, 5, 6), maps);
  }
}
