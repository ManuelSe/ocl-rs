import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dCapacityTest {
  // molecule3d-006
  private static final boolean PIN = true;

  private static void populate(Molecule m) {
    m.addBond(m.addAtom(6), m.addAtom(8), cBondTypeSingle);
    m.setAtomX(0, 2.5);
    m.setAtomList(0, new int[] {6, 7});
    m.setAtomCustomLabel(1, "site");
    if (m instanceof Molecule3D d) d.setAtomName(0, "C");
  }

  private static void verifyAndGrow(Molecule m) {
    assertArrayEquals(new int[] {6, 7}, m.getAtomList(0));
    assertEquals("site", m.getAtomCustomLabel(1));
    assertEquals(2.5, m.getAtomX(0));
    assertEquals(8, m.getAtomicNo(1));
    assertEquals(1, m.getBondOrder(0));
    assertEquals(1, m.addBond(1, m.addAtom(6), cBondTypeSingle));
    if (m instanceof Molecule3D d) {
      assertEquals("C", d.getAtomName(0));
      assertNull(d.getAtomName(2));
    }
  }

  @Test
  void shrinkAndReuse() {
    for (var m :
        new Molecule[] {new Molecule(8, 8), new StereoMolecule(8, 8), new Molecule3D(8, 8)}) {
      populate(m);
      // Leave optional lists and labels in spare slots beyond the live graph.
      int tail = m.addAtom(6);
      m.setAtomList(tail, new int[] {6, 8});
      m.setAtomCustomLabel(tail, "deleted");
      m.deleteAtom(tail);
      Runnable shrink =
          m instanceof Molecule3D d ? d::compact : () -> m.setMaxAtoms(m.getAllAtoms());
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, shrink::run);
      else {
        shrink.run();
        assertEquals(2, m.getMaxAtoms());
        if (m instanceof Molecule3D) assertEquals(1, m.getMaxBonds());
        verifyAndGrow(m);
      }
    }
    var zero = new Molecule3D(0, 0);
    var empty = new Molecule3D();
    var one = new Molecule3D(1, 1);
    one.addAtom(6);
    one.compact();
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> zero.addAtom(6));
      assertThrows(ArrayIndexOutOfBoundsException.class, empty::compact);
      assertEquals(0, one.getMaxBonds());
      assertThrows(
          ArrayIndexOutOfBoundsException.class,
          () -> one.addBond(0, one.addAtom(8), cBondTypeSingle));
    } else {
      empty.compact();
      for (var m : new Molecule3D[] {zero, empty, one}) {
        assertEquals(1, m.getMaxAtoms());
        assertEquals(1, m.getMaxBonds());
        if (m.getAllAtoms() == 0) m.addAtom(6);
        assertEquals(0, m.addBond(0, m.addAtom(8), cBondTypeSingle));
      }
    }
  }

  @Test
  void exactAndGrowth() {
    var m = new Molecule3D(2, 1);
    populate(m);
    m.compact();
    assertEquals(2, m.getMaxAtoms());
    assertEquals(1, m.getMaxBonds());
    verifyAndGrow(m);
    m.setMaxAtoms(32);
    m.setMaxBonds(16);
    assertEquals("site", m.getAtomCustomLabel(1));
    assertEquals("C", m.getAtomName(0));
    assertEquals(2, m.getAllBonds());
  }
}
