import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dReuseTest {
  private static final boolean PIN = true;

  private static Molecule3D used() {
    var m = new Molecule3D(1, 1);
    for (int i = 0; i < 3; i++) {
      int c = m.addAtom(6);
      m.setAtomFlags(c, RIGID);
      m.setAttachedHydrogenCount(c, 2);
      m.setAtomName(c, "old");
      m.setPPP(c, new int[] {11, 12});
      m.setPartialCharge(c, 0.25);
    }
    assertTrue(m.getMaxAtoms() >= 3);
    assertEquals(0, m.getNMovables());
    m.deleteAtom(2);
    return m;
  }

  private static void clean(Molecule3D m, int n) {
    assertEquals(n, m.getAllAtoms());
    for (int a = 0; a < n; a++) {
      assertEquals(0, m.getAtomFlags(a));
      assertEquals(0, m.getAttachedHydrogenCount(a));
      assertEquals(0.0, m.getPartialCharge(a));
      assertNull(m.getAtomName(a));
      assertNull(m.getPPP(a));
    }
    assertEquals(n, m.getNMovables());
  }

  @Test
  void plainSource() {
    var src = new StereoMolecule();
    src.addBond(src.addAtom(8), src.addAtom(6), cBondTypeSingle);
    src.addBond(1, src.addAtom(7), cBondTypeSingle);
    src.setAtomMass(0, 18);
    src.ensureHelperArrays(cHelperCIP);
    for (int route = 0; route < 5; route++) {
      var m = used();
      if (PIN) {
        assertThrowsExactly(StackOverflowError.class, m::clear);
        assertEquals(2, m.getAllAtoms());
        return;
      }
      assertDoesNotThrow(m::clear);
      switch (route) {
        case 0 -> {
          for (int a = 0; a < 3; a++) src.copyAtom(m, a, 0, 0);
        }
        case 1 -> m.addMolecule(src);
        case 2 -> src.copyMolecule(m);
        case 3 -> src.copyMoleculeByAtoms(m, new boolean[] {true, true, true}, false, null);
        case 4 -> src.copyMoleculeByBonds(m, new boolean[] {true, true}, false, null);
      }
      clean(m, 3);
      assertEquals(18, m.getAtomMass(0));
      assertEquals(8, m.getAtomicNo(0));
      assertEquals(route == 0 ? 0 : 2, m.getAllBonds());
    }
  }

  @Test
  void directAddAndTypedCopy() {
    var src = used();
    var m = new Molecule3D(src);
    m.setAtomName(0, "copy");
    assertEquals("old", src.getAtomName(0));
    if (PIN) {
      assertThrowsExactly(StackOverflowError.class, m::clear);
      assertArrayEquals(new int[] {11, 12}, src.getPPP(0));
      return;
    }
    assertDoesNotThrow(m::clear);
    assertDoesNotThrow(m::clear);
    m.addAtom(8);
    clean(m, 1);
    assertDoesNotThrow(m::clear);
    assertArrayEquals(new int[] {11, 12}, src.getPPP(0));

    src.copyAtom(m, 0, 0, 0);
    for (var mol : new Molecule3D[] {src, m}) {
      assertArrayEquals(new int[] {11, 12}, mol.getPPP(0));
      assertEquals("old", mol.getAtomName(0));
      assertEquals(2, mol.getAttachedHydrogenCount(0));
      assertEquals(0.25, mol.getPartialCharge(0));
      assertEquals(0, mol.getNMovables());
    }
    m.setAtomName(0, "changed");
    m.getPPP(0)[0] = 99;
    assertDoesNotThrow(m::clear);
    assertEquals("old", src.getAtomName(0));
    assertArrayEquals(new int[] {11, 12}, src.getPPP(0));
    assertEquals(2, src.getAllAtoms());
    assertEquals(0.25, src.getPartialCharge(0));
  }
}
