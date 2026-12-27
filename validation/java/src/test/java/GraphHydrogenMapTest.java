import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import org.junit.jupiter.api.Test;

class GraphHydrogenMapTest {
  // graphedit-005
  private static final boolean PIN = true;

  private static StereoMolecule alcohol(boolean protect, boolean spatial) {
    var m = new StereoMolecule();
    m.setHydrogenProtection(protect);
    m.addBond(m.addAtom(6), m.addAtom(6), cBondTypeSingle);
    m.addBond(1, m.addAtom(8), cBondTypeSingle);
    m.addBond(0, m.addAtom(1), cBondTypeSingle);
    for (int i = 0; i < 4; i++) {
      m.setAtomX(i, i - 2.5);
      m.setAtomMapNo(i, 21 + i, (i & 1) != 0);
    }
    if (spatial) m.setAtomZ(1, 1.25);
    return m;
  }

  @Test
  void normalizedCopy() {
    for (boolean atoms : new boolean[] {true, false})
      for (boolean rings : new boolean[] {true, false})
        for (boolean protect : new boolean[] {true, false})
          for (boolean spatial : new boolean[] {true, false})
            for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
              var m = alcohol(protect, spatial);
              m.ensureHelperArrays(level);
              var dest = new StereoMolecule();
              int[] map = {9, 9, 9, 9, 77};
              if (atoms)
                m.copyMoleculeByAtoms(dest, new boolean[] {true, true, false, true}, rings, map);
              else
                assertSame(
                    map,
                    m.copyMoleculeByBonds(dest, new boolean[] {true, false, true}, rings, map));
              boolean retained = protect || spatial;
              assertTrue(dest.isFragment());
              assertEquals(retained ? 3 : 2, dest.getAllAtoms());
              assertEquals(retained ? 2 : 1, dest.getAllBonds());
              assertEquals(
                  retained ? 0 : cAtomQFNot0Hydrogen,
                  dest.getAtomQueryFeatures(0) & cAtomQFHydrogen);
              assertArrayEquals(new int[] {0, 1, -1, PIN || retained ? 2 : -1, 77}, map);
              assertEquals(21, dest.getAtomMapNo(0));
              assertEquals(22, dest.getAtomMapNo(1));
              assertTrue(dest.isAutoMappedAtom(1));
              if (retained) assertEquals(24, dest.getAtomMapNo(map[3]));
              assertEquals(4, m.getAllAtoms());
              assertEquals(24, m.getAtomMapNo(3));
            }
    // A retained H can become simple only after its coordination link is omitted.
    var complex = new StereoMolecule();
    complex.addBond(complex.addAtom(6), complex.addAtom(6), cBondTypeSingle);
    complex.addBond(0, complex.addAtom(1), cBondTypeSingle);
    complex.addBond(2, complex.addAtom(29), cBondTypeMetalLigand);
    complex.ensureHelperArrays(cHelperNeighbours);
    assertEquals(4, complex.getAtoms());
    for (boolean atoms : new boolean[] {true, false}) {
      var part = new StereoMolecule();
      int[] projection = new int[4];
      if (atoms)
        complex.copyMoleculeByAtoms(
            part, new boolean[] {true, true, true, false}, false, projection);
      else complex.copyMoleculeByBonds(part, new boolean[] {true, true, false}, false, projection);
      assertEquals(2, part.getAllAtoms());
      assertArrayEquals(new int[] {0, 1, PIN ? 2 : -1, -1}, projection);
    }
    // Keeping an isolated H can also move it ahead of a still-attached H.
    for (boolean protect : new boolean[] {false, true})
      for (boolean wedge : new boolean[] {false, true}) {
        var m = new StereoMolecule();
        m.setHydrogenProtection(protect);
        m.addBond(m.addAtom(6), m.addAtom(8), cBondTypeSingle);
        m.addBond(1, m.addAtom(6), cBondTypeSingle);
        m.addBond(0, m.addAtom(1), cBondTypeSingle);
        m.addBond(wedge ? 0 : 2, m.addAtom(1), wedge ? cBondTypeUp : cBondTypeSingle);
        for (int i = 0; i < 5; i++) m.setAtomMapNo(i, 11 + i, true);
        m.ensureHelperArrays(cHelperNeighbours);
        var d = new StereoMolecule();
        int[] map = new int[5];
        m.copyMoleculeByAtoms(d, new boolean[] {true, true, false, true, true}, false, map);
        assertEquals(protect ? 4 : 3, d.getAllAtoms());
        int last = protect && wedge ? 3 : 2;
        int first = protect ? (wedge ? 2 : 3) : -1;
        assertArrayEquals(new int[] {0, 1, -1, PIN ? 2 : first, PIN ? 3 : last}, map);
        assertEquals(15, d.getAtomMapNo(last));
        assertTrue(d.isAutoMappedAtom(last));
        if (protect) assertEquals(14, d.getAtomMapNo(first));
        if (wedge) assertEquals(cBondTypeUp, d.getBondType(d.getBond(0, last)));
      }
  }

  @Test
  void preparedSourceIndices() {
    var m = new StereoMolecule();
    m.addAtom(1);
    m.addAtom(6);
    m.addAtom(8);
    m.addAtom(6);
    m.addBond(0, 1, cBondTypeSingle);
    m.addBond(1, 2, cBondTypeSingle);
    m.addBond(1, 3, cBondTypeSingle);
    for (int i = 0; i < 4; i++) m.setAtomMapNo(i, 10 + i, false);
    assertArrayEquals(new int[] {3, 1, 2, 0}, m.getHandleHydrogenMap());
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(10, m.getAtomMapNo(3));
    assertEquals(13, m.getAtomMapNo(0));
    int[] map = {9, 9, 9, 66};
    var d = new StereoMolecule();
    m.copyMoleculeByAtoms(d, new boolean[] {true, true, true}, false, map);
    assertArrayEquals(new int[] {0, 1, 2, 66}, map);
    assertEquals(13, d.getAtomMapNo(0));
    assertEquals(3, d.getAllAtoms());
    m.copyMoleculeByAtoms(d, new boolean[] {true, true, true, true}, false, map);
    assertArrayEquals(new int[] {0, 1, 2, 3}, map);
    assertEquals(4, d.getAllAtoms());
    assertFalse(d.isFragment());
    var isotope = alcohol(false, false);
    isotope.setAtomMass(3, 2);
    isotope.ensureHelperArrays(cHelperNeighbours);
    int[] all = isotope.copyMoleculeByBonds(d, new boolean[] {true, false, true}, false, null);
    assertArrayEquals(new int[] {0, 1, -1, 2}, all);
    assertEquals(2, d.getAtomMass(2));
    assertEquals(0, d.getAtomQueryFeatures(0) & cAtomQFHydrogen);
  }
}
