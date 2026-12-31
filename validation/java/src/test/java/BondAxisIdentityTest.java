import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.HashMap;
import java.util.Map;
import java.util.Random;
import org.junit.jupiter.api.Test;

class BondAxisIdentityTest {
  private static final boolean PIN = true;
  private static final String AXIS = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";
  private static final String PAIR = AXIS + "CC" + AXIS.replace("Br", "N");

  private static StereoMolecule molecule(
      String smiles, int mask, int type, int[] groups, int seed) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(91);
    StereoMolecule m = parser.parseMolecule(smiles);
    m.ensureHelperArrays(cHelperCIP);
    int[] axes = new int[groups.length];
    int n = 0;
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) {
        axes[n] = b;
        int parity = ((mask >> n++) & 1) == 0 ? cBondParityEor1 : cBondParityZor2;
        m.setBondParity(b, parity, false);
        m.setStereoBondFromBondParity(b);
      }
    assertEquals(axes.length, n);
    if (seed != 0) {
      Random random = new Random(seed);
      for (int a = m.getAllAtoms() - 1; a > 0; a--) m.swapAtoms(a, random.nextInt(a + 1));
      for (int b = m.getAllBonds() - 1; b > 0; b--) {
        int other = random.nextInt(b + 1);
        m.swapBonds(b, other);
        for (int i = 0; i < n; i++) {
          if (axes[i] == b) axes[i] = other;
          else if (axes[i] == other) axes[i] = b;
        }
      }
    }
    m.invalidateHelperArrays(cHelperBitsStereo);
    m.ensureHelperArrays(cHelperCIP);
    for (int i = 0; i < n; i++) {
      int b = axes[i];
      assertTrue(m.isBINAPChiralityBond(b));
      assertTrue(m.getBondParity(b) == cBondParityEor1 || m.getBondParity(b) == cBondParityZor2);
      // Assign ESR after any ring rebuild, which clears OR on the pin.
      m.setBondESR(b, type, seed == 0 ? groups[i] : 7 - groups[i]);
    }
    return m;
  }

  private static int partition(String smiles, int type, int mode, int... groups) {
    boolean directed =
        type == cESRTypeAbs
            || (type == cESRTypeOr && mode == Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS);
    Map<Integer, String> idByRepresentative = new HashMap<>();
    for (int mask = 0; mask < 1 << groups.length; mask++) {
      int representative = mask;
      if (!PIN && !directed)
        for (int g : groups) {
          int flip = 0;
          for (int i = 0; i < groups.length; i++) if (groups[i] == g) flip |= 1 << i;
          representative = Math.min(representative, representative ^ flip);
        }
      for (int seed : new int[] {0, 11, 32}) {
        StereoMolecule m = molecule(smiles, mask, type, groups, seed);
        Canonizer c = new Canonizer(m, mode);
        for (int b = 0; b < m.getBonds(); b++)
          if (m.isBINAPChiralityBond(b)) assertEquals(type, c.getEZESRType(b));
        String id = c.getIDCode();
        if (idByRepresentative.containsKey(representative))
          assertEquals(idByRepresentative.get(representative), id);
        else {
          assertFalse(idByRepresentative.containsValue(id));
          idByRepresentative.put(representative, id);
        }
        if (type != cESRTypeOr) {
          assertEquals(id, new Canonizer(c.getCanMolecule(), mode).getIDCode());
          assertEquals(
              id, new Canonizer(new IDCodeParser().getCompactMolecule(id), mode).getIDCode());
        }
      }
    }
    return idByRepresentative.size();
  }

  @Test
  void singleAxis() {
    assertEquals(PIN ? 2 : 1, partition(AXIS, cESRTypeAnd, 0, 0));
    assertEquals(
        PIN ? 2 : 1, partition(AXIS, cESRTypeAnd, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS, 0));
  }

  @Test
  void jointAndIndependent() {
    assertEquals(PIN ? 4 : 2, partition(PAIR, cESRTypeAnd, 0, 0, 0));
    assertEquals(PIN ? 4 : 1, partition(PAIR, cESRTypeAnd, 0, 0, 1));
    String three = PAIR + "." + AXIS.replace("Br", "O");
    assertEquals(PIN ? 8 : 2, partition(three, cESRTypeAnd, 0, 0, 1, 0));
  }

  @Test
  void orGroup() {
    assertEquals(PIN ? 4 : 2, partition(PAIR, cESRTypeOr, 0, 0, 0));
    assertEquals(PIN ? 4 : 1, partition(PAIR, cESRTypeOr, 0, 0, 1));
  }

  @Test
  void directedControls() {
    assertEquals(4, partition(PAIR, cESRTypeAbs, 0, 0, 0));
    assertEquals(4, partition(PAIR, cESRTypeOr, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS, 0, 0));
  }

  @Test
  void repeatedComponentLimit() {
    // Two identical isolated axes admit only like and opposite relative configurations.
    String repeated = AXIS + "." + AXIS;
    String[] ids = new String[4];
    for (int mask = 0; mask < 4; mask++) {
      StereoMolecule m = molecule(repeated, mask, cESRTypeAnd, new int[] {0, 0}, 0);
      ids[mask] = new Canonizer(m).getIDCode();
      assertEquals(ids[mask], new IDCodeParser().getCompactMolecule(ids[mask]).getIDCode());
    }
    assertEquals(ids[1], ids[2]);
    assertNotEquals(ids[0], ids[1]);
    if (PIN) assertNotEquals(ids[0], ids[3]);
    else assertEquals(ids[0], ids[3]);
  }
}
