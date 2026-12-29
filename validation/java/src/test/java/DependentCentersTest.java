import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class DependentCentersTest {
  private static final boolean PIN = true;

  static StereoMolecule chain(String ends, String sites) throws Exception {
    var s = new StringBuilder(ends.substring(0, 1));
    for (char h : sites.toCharArray())
      s.append("C(").append(h == 'B' ? "Br" : h == 'L' ? "Cl" : "F").append(')');
    return new SmilesParser().parseMolecule(s.append(ends.charAt(1)).toString());
  }

  static int reverse(int word, int n) {
    return Integer.reverse(word) >>> (32 - n);
  }

  static int orbit(int word, int n) {
    return Math.min(word, ((1 << n) - 1) ^ reverse(word, n));
  }

  static void check(String sites, boolean symmetric, boolean skip, int helpers) throws Exception {
    int n = sites.length(), mid = n / 2;
    var m = chain(symmetric ? "CC" : "CO", sites);
    m.validate();
    m.ensureHelperArrays(helpers);
    for (int i = 0; i < n; i++)
      assertEquals(symmetric && i == mid ? 0 : 3, m.getAtomParity(2 * i + 1));
    String original = m.getIDCode();
    m.invalidateHelperArrays(Molecule.cHelperBitsStereo);
    m.ensureHelperArrays(helpers);
    var e = new StereoIsomerEnumerator(m, skip);
    boolean missing = PIN && symmetric;
    int size = 1 << (n - (missing ? 1 : 0) - (skip ? 1 : 0));
    assertEquals(size, e.getStereoIsomerCount());
    assertEquals(skip, e.isSkippingEnantiomers());
    Set<Integer> expected = new HashSet<>(), seen = new HashSet<>();
    for (int word = 0; word < 1 << n; word++) expected.add(symmetric ? orbit(word, n) : word);
    Map<Integer, String> byWord = new HashMap<>();
    int unresolved = 0, collapsed = 0;
    for (int i = size - 1; i >= 0; i--) {
      StereoMolecule p = e.getStereoIsomer(i);
      p.ensureHelperArrays(Molecule.cHelperCIP);
      assertTrue(e.isCorrectStereoIsomer(p, i));
      for (int j = 0; j < p.getAtoms(); j++)
        assertEquals(missing && j == 2 * mid + 1 && p.getAtomParity(j) == 3, p.getStereoProblem(j));
      if (missing && p.getAtomParity(2 * mid + 1) == 3) {
        assertEquals(
            StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED,
            assertThrows(Exception.class, p::validate).getMessage());
      } else p.validate();
      int word = 0;
      for (int j = 0; j < n; j++) {
        if (symmetric && j == mid) continue;
        int par = p.getAtomParity(2 * j + 1);
        assertTrue(par == 1 || par == 2);
        if (par == 1) word |= 1 << j;
      }
      if (symmetric) {
        int center = p.getAtomParity(2 * mid + 1);
        int mask = (1 << mid) - 1;
        if (((word ^ reverse(word, n)) & mask) == mask) {
          assertEquals(0, center);
          collapsed++;
        } else if (missing) {
          assertEquals(3, center);
          unresolved++;
          continue;
        } else {
          assertTrue(center == 1 || center == 2);
          if (center == 1) word |= 1 << mid;
        }
      }
      int key = symmetric ? orbit(word, n) : word;
      seen.add(key);
      if (skip) seen.add(symmetric ? orbit(word ^ ((1 << n) - 1), n) : word ^ ((1 << n) - 1));
      String code = p.getIDCode();
      assertEquals(code, byWord.computeIfAbsent(key, k -> code));
      assertEquals(code, new IDCodeParser().getCompactMolecule(code).getIDCode());
    }
    assertEquals(byWord.size(), new HashSet<>(byWord.values()).size());
    if (symmetric) assertEquals(1 << (mid + (missing ? 0 : 1) - (skip ? 1 : 0)), collapsed);
    if (missing) {
      assertEquals(size - collapsed, unresolved);
      assertEquals(1 << mid, seen.size());
      assertTrue(expected.containsAll(seen));
    } else {
      assertEquals(0, unresolved);
      assertEquals(expected, seen);
    }
    assertEquals(original, m.getIDCode());
  }

  @Test
  void symmetric() throws Exception {
    for (int h :
        new int[] {Molecule.cHelperParities, Molecule.cHelperCIP, Molecule.cHelperSymmetrySimple})
      for (boolean skip : new boolean[] {false, true}) check("FFF", true, skip, h);
  }

  @Test
  void extended() throws Exception {
    for (String sites : List.of("FLF", "LBL", "FFFFF", "FLBLF", "LFBFBFL"))
      for (boolean skip : new boolean[] {false, true})
        check(sites, true, skip, Molecule.cHelperCIP);
  }

  @Test
  void unlikeEnds() throws Exception {
    for (String sites : List.of("FFF", "FLF", "FLBLF"))
      for (boolean skip : new boolean[] {false, true})
        check(sites, false, skip, Molecule.cHelperCIP);
  }

  @Test
  void threeArms() throws Exception {
    for (String s : List.of("C(C(F)C)(C(F)C)C(F)C", "C(C(F)C)(C(F)C)(C(F)C)C(F)C")) {
      var m = new SmilesParser().parseMolecule(s);
      var e = new StereoIsomerEnumerator(m, false);
      assertEquals(1 << ((m.getAtoms() - 1) / 3), e.getStereoIsomerCount());
      for (int i = 0; i < e.getStereoIsomerCount(); i++) {
        var p = e.getStereoIsomer(i);
        p.ensureHelperArrays(Molecule.cHelperCIP);
        assertFalse(p.isAtomStereoCenter(0));
      }
    }
  }
}
