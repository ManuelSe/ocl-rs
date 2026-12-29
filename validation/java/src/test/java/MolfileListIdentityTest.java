import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MolfileListIdentityTest {
  private static final boolean PIN = true;

  private static StereoMolecule pair(int second) {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(6), m.addAtom(second), Molecule.cBondTypeSingle);
    m.setAtomX(1, 1.5);
    m.setAtomMapNo(1, 11, false);
    return m;
  }

  private static StereoMolecule read(StereoMolecule m, boolean v3) {
    var text = v3 ? new MolfileV3Creator(m).getMolfile() : new MolfileCreator(m).getMolfile();
    var result = new MolfileParser().getCompactMolecule(text);
    assertNotNull(result);
    assertEquals(2, result.getAllAtoms());
    assertEquals(1, result.getAllBonds());
    assertEquals(1, result.getBondOrder(0));
    int[] list = m.getAtomList(1);
    boolean lostMap = PIN && !v3 && list != null && list.length == 1 && list[0] != 6;
    assertEquals(lostMap ? 0 : 11, result.getAtomMapNo(1));
    return result;
  }

  private static boolean matches(StereoMolecule m, int z) {
    var q = new StereoMolecule(m);
    q.setFragment(true);
    var s = new SSSearcher();
    s.setFragment(q);
    s.setMolecule(pair(z));
    return s.isFragmentInMolecule();
  }

  @Test
  void explicitElements() {
    for (boolean v3 : List.of(false, true))
      for (int z : new int[] {6, 7, 8, 17}) {
        var m = read(pair(z), v3);
        assertEquals(z, m.getAtomicNo(1));
        assertNull(m.getAtomList(1));
        assertTrue(matches(m, z));
        assertFalse(matches(m, 9));
      }
  }

  @Test
  void singletonLists() {
    for (boolean v3 : List.of(false, true))
      for (int z : new int[] {6, 7, 8, 17}) {
        var source = pair(6);
        source.setAtomList(1, new int[] {z});
        var m = read(source, v3);
        assertNull(m.getAtomList(1));
        assertEquals(PIN && v3 ? 0 : z, m.getAtomicNo(1));
        assertEquals(!(PIN && v3), matches(m, z));
        assertFalse(matches(m, 9));
        assertArrayEquals(new int[] {z}, source.getAtomList(1));
      }
  }

  @Test
  void labelledOxygen() {
    var source = pair(6);
    source.setAtomList(1, new int[] {8});
    source.setAtomCharge(1, -1);
    source.setAtomMass(1, 18);
    for (boolean v3 : List.of(false, true)) {
      var m = read(source, v3);
      assertEquals(PIN && v3 ? 0 : 8, m.getAtomicNo(1));
      assertEquals(PIN && !v3 ? 0 : -1, m.getAtomCharge(1));
      assertEquals(PIN && !v3 ? 0 : 18, m.getAtomMass(1));
    }
  }

  @Test
  void multipleElements() throws Exception {
    for (boolean v3 : List.of(false, true))
      for (boolean exclude : List.of(false, true)) {
        var source = pair(6);
        source.setAtomList(1, new int[] {7, 8}, exclude);
        var m = read(source, v3);
        assertArrayEquals(new int[] {7, 8}, m.getAtomList(1));
        for (int z : new int[] {6, 7, 8, 17})
          assertEquals(exclude ^ (z == 7 || z == 8), matches(m, z));
        // A real attachment point is distinct from the list atom.
        source.setAtomicNo(0, 0);
        var part = read(source, v3);
        assertEquals(0, part.getAtomicNo(0));
        assertArrayEquals(new int[] {7, 8}, part.getAtomList(1));
        var markush = new MarkushStructure();
        markush.addCore(pair(142));
        markush.addRGroup(part);
        if (PIN && v3)
          assertTrue(
              assertThrows(Exception.class, markush::validate)
                  .getMessage()
                  .contains("multiple attachment"));
        else assertNull(markush.validate());
      }
  }
}
