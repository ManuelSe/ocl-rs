import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MirrorBalanceTest {
  // chirality-002. Local mirror matches can reuse the lone opposite arm.
  private static final boolean PIN = true;

  private static StereoMolecule read(String x, int arms, int mask) {
    String smiles = "C";
    for (int i = 0; i < arms; i++) {
      String group = ((mask >> i & 1) == 0 ? "[C@H]" : "[C@@H]") + "(" + x + ")C";
      smiles += i == arms - 1 ? group : "(" + group + ")";
    }
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(smiles);
    assertNotNull(m, smiles);
    m.ensureHelperArrays(cHelperCIP);
    assertFalse(m.isFragment());
    for (int i = 0; i < arms; i++) {
      assertEquals(cESRTypeAbs, m.getAtomESRType(1 + 3 * i));
      assertEquals(
          (mask >> i & 1) == 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP,
          m.getAtomCIPParity(1 + 3 * i));
    }
    return m;
  }

  private static void verify(boolean mixed) {
    for (String x : List.of("F", "Cl", "O"))
      for (int n : List.of(3, 4)) {
        var ids = new HashMap<Integer, String>();
        for (int mask = 0; mask < 1 << n; mask++) {
          int s = Integer.bitCount(mask);
          boolean meso = 2 * s == n;
          boolean unbalanced = !meso && s > 0 && s < n;
          if (mixed != unbalanced) continue;
          var m = read(x, n, mask);
          boolean extra = PIN && n == 3 && s == 2;
          int expected =
              extra
                  ? cChiralityUnknown
                  : meso || PIN && unbalanced ? cChiralityMeso : cChiralityKnownEnantiomer;
          for (int helper : List.of(cHelperCIP, cHelperAll)) {
            m.ensureHelperArrays(helper);
            assertEquals(
                expected, m.getChirality() & ~cChiralityIsomerCountMask, x + " " + n + " " + mask);
            assertEquals(n + (extra ? 1 : 0), m.getStereoCenterCount());
            assertEquals(extra ? cAtomParityUnknown : cAtomParityNone, m.getAtomParity(0));
            assertFalse(m.isAtomStereoCenter(0));
          }
          assertEquals(ids.computeIfAbsent(s, k -> m.getIDCode()), m.getIDCode());
        }
        assertEquals(mixed ? 2 : n == 3 ? 2 : 3, new HashSet<>(ids.values()).size());
      }
  }

  @Test
  void unbalancedArms() {
    verify(true);
  }

  @Test
  void controls() {
    verify(false);
  }

  @Test
  void balancedRoundTrip() {
    // chirality-003. Four fully absolute centers become three ABS and one AND.
    for (String x : List.of("F", "Cl", "O")) {
      var ids = new HashSet<String>();
      for (int mask = 0; mask < 16; mask++) {
        if (Integer.bitCount(mask) != 2) continue;
        var m = read(x, 4, mask);
        assertEquals(cChiralityMeso + (PIN ? 2 : 1), m.getChirality());
        String id = m.getIDCode();
        ids.add(id);
        for (var d :
            List.of(
                new IDCodeParser().getCompactMolecule(id),
                new IDCodeParser().getCompactMolecule(id, m.getIDCoordinates()))) {
          d.ensureHelperArrays(cHelperAll);
          assertEquals(id, d.getIDCode());
          assertEquals(PIN ? cChiralityRacemic : cChiralityMeso + 1, d.getChirality());
          int andCount = 0;
          for (int atom = 0; atom < d.getAtoms(); atom++)
            if (d.getAtomESRType(atom) == cESRTypeAnd) andCount++;
            else assertEquals(cESRTypeAbs, d.getAtomESRType(atom));
          assertEquals(PIN ? 1 : 0, andCount);
        }
        m.swapAtoms(0, 4);
        m.ensureHelperArrays(cHelperAll);
        assertEquals(id, m.getIDCode());
      }
      assertEquals(1, ids.size());
    }
  }
}
