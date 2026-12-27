import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dPropertiesTest {
  @Test
  void namesAndConstructors() {
    var m = new Molecule3D();
    assertEquals("Molecule", m.toString());
    m.setName(null);
    assertEquals("", m.getName());
    assertEquals("", m.getShortName());
    m.setName("ABCDEFGHIJKLM ligand");
    assertEquals("ABCDEFGHIJKL", m.getShortName());
    m.setName("A ligand");
    assertEquals("A", m.getShortName());
    m.setCovalentLigand(true);
    m.setAtomName(m.addAtom(6), "C");
    m.setAtomFlags(0, LIGAND);
    m.setPartialCharge(0, -0.25);
    int[] p = {4, 6};
    m.setPPP(0, p);
    var list = new java.util.ArrayList<String>();
    m.setAuxiliaryInfo("records", list);
    var copy = new Molecule3D(m);
    assertSame(list, copy.getAuxiliaryInfo("records"));
    copy.getAuxiliaryInfos().clear();
    assertSame(list, m.getAuxiliaryInfo("records"));
    assertSame(p, copy.getPPP(0));
    assertTrue(m.isCovalentLigand());
    assertFalse(copy.isCovalentLigand());
    assertEquals("C", copy.getAtomName(0));
    assertEquals(LIGAND, copy.getAtomFlags(0));
    assertEquals(-0.25, copy.getPartialCharge(0));
    assertEquals(m, m);
    assertNotEquals(m, copy);
    assertEquals(0, m.compareTo(copy));
    assertEquals(1, m.compareTo(null));
    copy.setName("B");
    assertTrue(m.compareTo(copy) < 0);
    var plain = new Molecule3D((StereoMolecule) m);
    assertEquals(6, plain.getAtomicNo(0));
    assertNull(plain.getAtomName(0));
    assertEquals(0, plain.getPartialCharge(0));
    assertTrue(plain.getAuxiliaryInfos().isEmpty());
  }

  @Test
  void coordinateViewsAndHydrogen() {
    var m = new Molecule3D();
    int h = m.addAtom(1);
    int o = m.addAtom(8);
    m.addBond(h, o, cBondTypeSingle);
    m.setAtomName(o, "O");
    m.setAtomName(h, "H");
    Coordinates pos = new Coordinates(1, -2, 3);
    m.setCoordinates(o, pos);
    pos.z = 4;
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals("O", m.getAtomName(0));
    assertEquals("H", m.getAtomName(1));
    var coords = m.getCoordinates();
    assertEquals(1, coords.length);
    assertEquals(1, coords[0].x);
    assertEquals(-2, coords[0].y);
    assertEquals(3, coords[0].z);
    assertSame(m.getAtomCoordinates(0), coords[0]);
    coords[0].x = -9;
    coords[0] = new Coordinates();
    assertEquals(-9, m.getCoordinates()[0].x);
    assertEquals(0, m.getBond(1, 0));
  }

  @Test
  void subsetAndDeletion() {
    var m = new Molecule3D(1, 1);
    for (int i = 0; i < 5; i++) {
      int a = m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, cBondTypeSingle);
      assertEquals(-1, m.getResSequence(a));
      assertEquals(-1, m.getAtomSequence(a));
      assertNull(m.getAtomName(a));
      assertThrows(NullPointerException.class, () -> m.getAtomBfactor(a));
      assertThrows(NullPointerException.class, () -> m.getInteractionAtomType(a));
      m.setAtomAmino(a, "ALA");
      m.setAtomChainId(a, "A");
      m.setAtomName(a, "C" + i);
      m.setResSequence(a, 100 + i);
      m.setAtomSequence(a, i);
      m.setAtomDescription(a, "atom " + i);
      m.setInteractionAtomType(a, 10 + i);
      m.setAtomBfactor(a, 20.5 + i);
      m.setAtomMapNo(a, i + 1, false);
      m.setAtomX(a, 3 * i);
      m.setPartialCharge(a, -i / 16.0);
    }
    var subset = new Molecule3D();
    int[] map = new int[5];
    m.copyMoleculeByAtoms(subset, new boolean[] {false, true, true, true, false}, false, map);
    assertArrayEquals(new int[] {-1, 0, 1, 2, -1}, map);
    var removed = new java.util.ArrayList<>(java.util.List.of(4, 0));
    m.deleteAtoms(removed);
    assertEquals(java.util.List.of(0, 4), removed);
    for (var graph : new Molecule3D[] {subset, m}) {
      assertEquals(3, graph.getAllAtoms());
      assertEquals(2, graph.getAllBonds());
      graph.ensureHelperArrays(cHelperNeighbours);
      for (int i = 1; i <= 3; i++) {
        int a = i - 1;
        assertEquals("ALA", graph.getAtomAmino(a));
        assertEquals("A", graph.getAtomChainId(a));
        assertEquals("C" + i, graph.getAtomName(a));
        assertEquals(100 + i, graph.getResSequence(a));
        assertEquals(i, graph.getAtomSequence(a));
        assertEquals("atom " + i, graph.getAtomDescription(a));
        assertEquals(10 + i, graph.getInteractionAtomType(a));
        assertEquals(20.5 + i, graph.getAtomBfactor(a));
        assertEquals(i + 1, graph.getAtomMapNo(a));
        assertEquals(3 * i, graph.getAtomX(a));
        assertEquals(-i / 16.0, graph.getPartialCharge(a));
        if (a > 0) assertEquals(a - 1, graph.getBond(a - 1, a));
      }
    }
    for (int order : new int[] {2, 3, 1}) {
      subset.setBondOrder(0, order);
      assertEquals(order, subset.getBondOrder(0));
      assertEquals(1, m.getBondOrder(0));
    }
  }
}
