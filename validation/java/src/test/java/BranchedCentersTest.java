import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class BranchedCentersTest {
  private static final boolean PIN = true;

  // Exchange equivalent branches, reversing the central orientation.
  static int swap(int word, int bit) {
    int different = ((word >> bit) ^ (word >> (bit + 1))) & 1;
    return word ^ (3 * different << bit) ^ 16;
  }

  static int orbit(int word) {
    int x = swap(word, 0), y = swap(word, 2);
    return Math.min(Math.min(word, x), Math.min(y, swap(x, 2)));
  }

  static void check(String smiles, boolean skip, int helper) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    m.validate();
    String input = m.getIDCode();
    m.invalidateHelperArrays(Molecule.cHelperBitsStereo);
    m.ensureHelperArrays(helper);
    assertEquals(0, m.getAtomParity(0));
    var e = new StereoIsomerEnumerator(m, skip);
    int divisor = skip ? 2 : 1;
    assertEquals(skip, e.isSkippingEnantiomers());
    assertEquals((PIN ? 16 : 32) / divisor, e.getStereoIsomerCount());
    Set<Integer> expected = new HashSet<>(), seen = new HashSet<>();
    for (int w = 0; w < 32; w++) expected.add(orbit(w));
    assertEquals(10, expected.size());
    Map<Integer, String> ids = new HashMap<>();
    int unresolved = 0, central = 0;
    for (int i = 0; i < e.getStereoIsomerCount(); i++) {
      var p = e.getStereoIsomer(i);
      p.ensureHelperArrays(Molecule.cHelperCIP);
      assertTrue(e.isCorrectStereoIsomer(p, i));
      int w = 0;
      for (int a = 0; a < 4; a++) {
        int parity = p.getAtomParity(3 * a + 1);
        assertTrue(parity == 1 || parity == 2);
        if (parity == 1) w |= 1 << a;
      }
      boolean distinct = ((w ^ (w >> 1)) & 5) == 5;
      int middle = p.getAtomParity(0);
      if (distinct && PIN) {
        assertEquals(3, middle);
        assertTrue(p.getStereoProblem(0));
        assertEquals(
            StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED,
            assertThrows(Exception.class, p::validate).getMessage());
        unresolved++;
        continue;
      }
      p.validate();
      if (distinct) {
        central++;
        assertTrue(middle == 1 || middle == 2);
        if (middle == 1) w |= 16;
      } else assertEquals(0, middle);
      int key = orbit(w);
      seen.add(key);
      if (skip) seen.add(orbit(w ^ 31));
      String code = p.getIDCode();
      assertEquals(code, ids.computeIfAbsent(key, k -> code));
      assertEquals(code, new IDCodeParser().getCompactMolecule(code).getIDCode());
    }
    assertEquals((PIN ? 4 : 0) / divisor, unresolved);
    assertEquals((PIN ? 0 : 8) / divisor, central);
    assertEquals(ids.size(), new HashSet<>(ids.values()).size());
    if (PIN) {
      expected.remove(orbit(5));
      expected.remove(orbit(21));
    }
    assertEquals(expected, seen);
    assertEquals(input, m.getIDCode());
  }

  @Test
  void pairedArms() throws Exception {
    for (int h :
        new int[] {Molecule.cHelperParities, Molecule.cHelperCIP, Molecule.cHelperSymmetrySimple})
      for (boolean skip : new boolean[] {false, true})
        for (String s :
            List.of(
                "C(C(F)C)(C(F)C)(C(Cl)C)C(Cl)C",
                "C(C(Cl)C)(C(Cl)C)(C(F)C)C(F)C",
                "C(C(Br)C)(C(Br)C)(C(Cl)C)C(Cl)C"))
          check(s, skip, h);
  }

  @Test
  void identicalMethylPair() throws Exception {
    var m = new SmilesParser().parseMolecule("C(C(F)C)(C(F)C)(C)C");
    var e = new StereoIsomerEnumerator(m, false);
    assertEquals(4, e.getStereoIsomerCount());
    Set<String> ids = new HashSet<>();
    for (int i = 0; i < 4; i++) {
      var p = e.getStereoIsomer(i);
      p.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(0, p.getAtomParity(0));
      p.validate();
      ids.add(p.getIDCode());
    }
    assertEquals(3, ids.size());
  }
}
