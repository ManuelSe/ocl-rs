import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class AlditolTest {
  // In the chain traversal the three heavy neighbours are predecessor, OH and successor.
  private static StereoMolecule build(int n, int word, int label) {
    StringBuilder s = new StringBuilder(label == 1 ? "O[13CH2]" : "OC");
    for (int i = 0; i < n; i++)
      s.append((word & (1 << i)) == 0 ? "[C@H](O)" : "[C@@H](O)");
    s.append(label == 2 ? "[13CH2]O" : "CO");
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(19);
    return parser.parseMolecule(s.toString());
  }

  // The only possible exchange reverses the chain and swaps two neighbours at every site.
  private static int reverse(int n, int word) {
    return Integer.reverse(~word) >>> (32 - n);
  }

  private static String check(StereoMolecule m, int n, int word, int label) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(2*n + 4, m.getAllAtoms());
    // For an odd chain, identical arms make the middle marker redundant.
    boolean redundant = label == 0 && n % 2 == 1
        && (word ^ reverse(n, word)) == (1 << (n / 2));
    int count = redundant ? n - 1 : n;
    assertEquals(count, m.getStereoCenterCount());
    for (int i = 0; i < n; i++) {
      int site = 2*i + 2;
      assertEquals(!redundant || i != n/2, m.isAtomStereoCenter(site));
      if (m.isAtomStereoCenter(site)) {
        assertEquals(cESRTypeAbs, m.getAtomESRType(site));
        int parity = m.getAtomParity(site);
        assertTrue(parity == cAtomParity1 || parity == cAtomParity2);
      }
    }
    String id = m.getIDCode();
    StereoMolecule copy = new IDCodeParser().getCompactMolecule(id);
    assertEquals(count, copy.getStereoCenterCount());
    assertEquals(id, copy.getIDCode());
    int labels = 0;
    for (int i = 0; i < copy.getAllAtoms(); i++)
      if (copy.getAtomMass(i) != 0) {
        assertEquals(13, copy.getAtomMass(i));
        assertEquals(6, copy.getAtomicNo(i));
        assertEquals(2, copy.getConnAtoms(i));
        labels++;
      }
    assertEquals(label == 0 ? 0 : 1, labels);
    return id;
  }

  private static void enumerate(int n, boolean isotopes) {
    int size = 1 << n;
    var codes = new String[size];
    var labelled = new String[size];
    Set<String> unique = new HashSet<>();
    for (int w = 0; w < size; w++) {
      codes[w] = check(build(n, w, 0), n, w, 0);
      unique.add(codes[w]);
    }
    int fixed = n % 2 == 0 ? 1 << (n/2) : 0;
    assertEquals((size + fixed)/2, unique.size());
    Set<String> distinct = new HashSet<>();
    for (int w = 0; w < size; w++) {
      assertEquals(codes[w], codes[reverse(n, w)]);
      int mirror = w ^ (size - 1);
      assertEquals(reverse(n, w) == mirror, codes[w].equals(codes[mirror]));
      if (isotopes) {
        for (int end : new int[]{1, 2}) {
          var m = build(n, w, end);
          String id = check(m, n, w, end);
          assertFalse(unique.contains(id));
          int index = end == 1 ? w : reverse(n, w);
          if (labelled[index] == null) {
            assertTrue(distinct.add(id));
            labelled[index] = id;
          } else {
            assertEquals(labelled[index], id);
          }
          m.setAtomMass(end == 1 ? 1 : 2*n + 2, 0);
          assertEquals(codes[w], check(m, n, w, 0));
        }
      }
    }
    if (isotopes) assertEquals(size, distinct.size());
  }

  @Test void reversalAndMirror() {
    for (int n = 1; n <= 7; n++) enumerate(n, false);
  }

  @Test void terminalCarbon() {
    for (int n = 1; n <= 5; n++) enumerate(n, true);
  }

  public static void main(String[] args) {
    for (int n = 1; n <= 10; n++) {
      enumerate(n, true);
      System.out.println("passed " + n);
    }
  }
}
