import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.HashMap;
import java.util.Map;
import java.util.Random;
import org.junit.jupiter.api.Test;

class MixedAxisIdentityTest {
  private static final boolean PIN = true;
  private static final String ARYL = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";

  private static StereoMolecule build(
      int bits, boolean allene, boolean two, int type, int group, int seed) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(91);
    StereoMolecule m =
        parser.parseMolecule(
            ARYL
                + (allene ? "C(F)=C=C(Br)Cl" : "[C" + ((bits & 1) == 0 ? "@" : "@@") + "H](F)Cl")
                + (two ? "." + ARYL.replace("Br", "N") : ""));
    m.ensureHelperArrays(cHelperCIP);
    int center = allene ? 18 : 16;
    if (allene) {
      assertTrue(m.isCentralAlleneAtom(center));
      m.setAtomParity(center, 1 + (bits & 1), false);
      m.setStereoBondFromAtomParity(center);
    }
    int i = 1;
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) {
        m.setBondParity(b, 1 + ((bits >> i++) & 1), false);
        m.setStereoBondFromBondParity(b);
      }
    assertEquals(two ? 3 : 2, i);
    m.invalidateHelperArrays(cHelperBitsStereo);
    m.ensureHelperArrays(cHelperCIP);
    assertTrue(m.getAtomParity(center) == cAtomParity1 || m.getAtomParity(center) == cAtomParity2);
    m.setAtomESR(center, type, group);
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) {
        assertTrue(m.getBondParity(b) == cBondParityEor1 || m.getBondParity(b) == cBondParityZor2);
        m.setBondESR(b, type, group);
      }
    if (seed != 0) {
      Random r = new Random(seed);
      for (int a = m.getAllAtoms() - 1; a > 0; a--) m.swapAtoms(a, r.nextInt(a + 1));
      for (int b = m.getAllBonds() - 1; b > 0; b--) m.swapBonds(b, r.nextInt(b + 1));
    }
    return m;
  }

  private static void partition(boolean allene, boolean two, int type, int mode, boolean joint) {
    int n = two ? 8 : 4;
    Map<Integer, String> classes = new HashMap<>();
    for (int bits = 0; bits < n; bits++)
      for (int seed : new int[] {0, 12, 97}) {
        StereoMolecule m = build(bits, allene, two, type, seed == 0 ? 0 : 6, seed);
        Canonizer c = new Canonizer(m, mode);
        String id = c.getIDCode();
        // Reversing all members of the group exchanges the two enantiomers.
        int representative = joint ? Math.min(bits, bits ^ (PIN ? 1 : n - 1)) : bits;
        if (classes.containsKey(representative)) assertEquals(classes.get(representative), id);
        else {
          assertFalse(classes.containsValue(id));
          classes.put(representative, id);
        }
        assertEquals(id, new Canonizer(c.getCanMolecule(), mode).getIDCode());
        assertEquals(
            id, new Canonizer(new IDCodeParser().getCompactMolecule(id), mode).getIDCode());
      }
    assertEquals(joint ? n / 2 : n, classes.size());
  }

  @Test
  void sharedGroup() {
    partition(false, false, cESRTypeAnd, 0, true);
    partition(false, false, cESRTypeAnd, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS, true);
  }

  @Test
  void mixedAllene() {
    partition(true, false, cESRTypeAnd, 0, true);
  }

  @Test
  void threeSites() {
    partition(false, true, cESRTypeAnd, 0, true);
  }

  @Test
  void absolute() {
    partition(false, false, cESRTypeAbs, 0, false);
    partition(true, false, cESRTypeAbs, 0, false);
    partition(false, true, cESRTypeAbs, 0, false);
  }

  private static boolean sameSign(StereoMolecule m) {
    m.ensureHelperArrays(cHelperCIP);
    int atom = 0, bond = 0;
    for (int a = 0; a < m.getAtoms(); a++)
      if (m.getAtomParity(a) != cAtomParityNone) atom = m.getAtomCIPParity(a);
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) bond = m.getBondCIPParity(b);
    assertTrue(atom == 1 || atom == 2);
    assertTrue(bond == 1 || bond == 2);
    return atom == bond;
  }

  @Test
  void copyAndDecode() {
    for (boolean allene : new boolean[] {false, true}) {
      int copied = 0, decoded = 0;
      for (int bits = 0; bits < 4; bits++) {
        StereoMolecule m = build(bits, allene, false, cESRTypeAnd, 0, 0);
        boolean same = sameSign(m);
        Canonizer c = new Canonizer(m);
        StereoMolecule copy = c.getCanMolecule();
        if (sameSign(copy) != same) copied++;
        if (sameSign(new IDCodeParser().getCompactMolecule(c.getIDCode())) != same) decoded++;
        assertEquals(same, sameSign(m));
      }
      assertEquals(PIN && !allene ? 2 : 0, copied);
      assertEquals(PIN ? 2 : 0, decoded);
    }
  }

  @Test
  void independent() {
    for (int bits = 0; bits < 4; bits++) {
      StereoMolecule m = build(bits, false, false, cESRTypeAnd, 0, 0);
      String joint = new Canonizer(m).getIDCode();
      m.setBondESR(4, cESRTypeAnd, 1);
      String separate = new Canonizer(m).getIDCode();
      assertNotEquals(joint, separate);
      m.setAtomESR(16, cESRTypeOr, 1);
      String or = new Canonizer(m).getIDCode();
      assertNotEquals(separate, or);
      assertNotEquals(or, joint);
    }
  }
}
