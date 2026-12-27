import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StructureSelectionTest {
  private static final boolean PIN = true;

  private static Molecule3D mixture() {
    var m = new Molecule3D();
    m.setName("mixture");
    m.setAuxiliaryInfo("source", "synthetic");
    for (int z : new int[] {6, 7, 8, 6, 17}) {
      int i = m.addAtom(z);
      m.setAtomMapNo(i, 10 + i, false);
      m.setAtomFlags(i, i < 2 ? LIGAND : RIGID);
      m.setAtomName(i, "site" + i);
      m.setPartialCharge(i, .125 * i);
    }
    m.setAtomX(0, 1);
    m.setAtomX(1, 2);
    m.setAtomMass(1, 15);
    m.setAtomX(2, -1.5);
    m.setAtomX(3, -3);
    m.setAtomY(4, 2);
    m.setAtomCharge(4, -1);
    m.addBond(0, 1, cBondTypeTriple);
    m.addBond(2, 3, cBondTypeSingle);
    m.ensureHelperArrays(cHelperNeighbours);
    return m;
  }

  private static void verify(Molecule3D m, Molecule3D part, int... ids) {
    assertEquals(ids.length, part.getAllAtoms());
    assertEquals("synthetic", part.getAuxiliaryInfos().get("source"));
    assertNotSame(m.getAuxiliaryInfos(), part.getAuxiliaryInfos());
    for (int a = 0; a < ids.length; a++) {
      int i = ids[a];
      assertEquals(m.getAtomicNo(i), part.getAtomicNo(a));
      assertEquals(m.getAtomMass(i), part.getAtomMass(a));
      assertEquals(m.getAtomCharge(i), part.getAtomCharge(a));
      assertEquals(m.getAtomMapNo(i), part.getAtomMapNo(a));
      assertEquals(m.getAtomName(i), part.getAtomName(a));
      assertEquals(m.getAtomFlags(i), part.getAtomFlags(a));
      assertEquals(m.getPartialCharge(i), part.getPartialCharge(a));
      assertNotSame(m.getAtomCoordinates(i), part.getAtomCoordinates(a));
      assertEquals(0, m.getAtomCoordinates(i).distance(part.getAtomCoordinates(a)));
    }
    part.ensureHelperArrays(cHelperNeighbours);
    int count = 0;
    for (int i = 0; i < ids.length; i++)
      for (int j = 0; j < i; j++) {
        int src = m.getBond(ids[i], ids[j]), dst = part.getBond(i, j);
        if (src < 0) assertEquals(-1, dst);
        else {
          assertTrue(dst >= 0);
          assertEquals(m.getBondType(src), part.getBondType(dst));
          count++;
        }
      }
    assertEquals(count, part.getAllBonds());
  }

  @Test
  void outside() {
    var m = mixture();
    for (double radius : new double[] {-1, 0, .9}) {
      var p = crop(m, new Coordinates(), radius);
      verify(m, p);
      assertEquals("mixture Crop", p.getName());
    }
    assertEquals(5, m.getAllAtoms());
    assertEquals(2, m.getAllBonds());
  }

  // structurecalc-006
  @Test
  void cropSelection() {
    var origin = new Coordinates();
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
      var m = mixture();
      m.ensureHelperArrays(level);
      if (PIN) {
        for (double r : new double[] {1, 1.99, 2, 3}) {
          var err = assertThrows(NullPointerException.class, () -> crop(m, origin, r));
          assertEquals("getAllConnAtoms", err.getStackTrace()[0].getMethodName());
        }
      } else {
        verify(m, crop(m, origin, 1));
        verify(m, crop(m, origin, 1.99));
        var part = crop(m, origin, 2);
        verify(m, part, 0, 1, 4);
        assertEquals("mixture Crop", part.getName());
        var full = crop(m, origin, 3);
        verify(m, full, 0, 1, 2, 3, 4);
        assertEquals("mixture", full.getName());
        part.setAtomX(0, 91);
        assertEquals(1, m.getAtomX(0));
        var shift = new Coordinates(2, -3, 5);
        for (int i = 0; i < 5; i++) m.getAtomCoordinates(i).add(shift);
        verify(m, crop(m, shift, 2), 0, 1, 4);
      }
      assertEquals(5, m.getAllAtoms());
      assertEquals(2, m.getAllBonds());
      assertEquals(0, origin.dist());
    }
  }

  @Test
  void standalone() {
    assertThrows(IllegalArgumentException.class, () -> extractLigand(null));
    assertEquals(0, extractLigand(new Molecule3D()).getAllAtoms());
    var m = mixture();
    m.setAllAtomFlag(RIGID, false);
    verify(m, extractLigand(m), 0, 1, 2, 3, 4);
    m.setAllAtomFlag(LIGAND, false);
    verify(m, extractLigand(m), 0, 1, 2, 3, 4);
  }

  // structurecalc-007
  @Test
  void mixedExtraction() {
    for (boolean reversed : List.of(false, true)) {
      var m = mixture();
      if (reversed) m.swapAtoms(0, 4);
      m.ensureHelperArrays(cHelperCIP);
      var part = extractLigand(m);
      assertEquals(PIN ? 7 : 2, part.getAllAtoms());
      assertEquals(!PIN && reversed ? 14 : 10, m.getAtomMapNo(0));
      if (!PIN) {
        if (reversed) verify(m, part, 1, 4);
        else verify(m, part, 0, 1);
        assertEquals(2, part.getNMovables());
        assertEquals(cBondTypeTriple, part.getBondType(0));
        part.setAtomFlags(0, 0);
        assertTrue(m.isAtomFlag(reversed ? 1 : 0, LIGAND));
      }
    }
    var rigid = mixture();
    rigid.setAllAtomFlag(RIGID, true);
    rigid.setAllAtomFlag(LIGAND, false);
    assertEquals(PIN ? 5 : 0, extractLigand(rigid).getAllAtoms());
  }

  @Test
  void placement() {
    for (double offset : new double[] {5, 5.25, -8}) {
      var host = new Molecule3D();
      host.setAtomFlags(host.addAtom(7), RIGID);
      host.setAtomY(0, 9);
      var ligand = new Molecule3D();
      ligand.addAtom(6);
      insertLigand(host, ligand, new Coordinates(offset, 0, 0));
      assertEquals(2, host.getAllAtoms());
      assertEquals(LIGAND | PREOPTIMIZED, host.getAtomFlags(1));
      double x = Math.abs(offset) > 5 ? offset : 0;
      assertEquals(x, host.getAtomX(1));
      var replacement = new Molecule3D();
      replacement.addAtom(8);
      replaceLigand(host, replacement);
      assertEquals(8, host.getAtomicNo(1));
      assertEquals(x, host.getAtomX(1));
      replaceLigand(host, null, new Coordinates());
      assertEquals(1, host.getAllAtoms());
      assertEquals(9, host.getAtomY(0));
      assertEquals(0, ligand.getAtomX(0));
    }
  }

  @Test
  void movableFragment() {
    var m = mixture();
    var fragment = new Molecule3D();
    fragment.addBond(fragment.addAtom(6), fragment.addAtom(7), cBondTypeSingle);
    fragment.ensureHelperArrays(cHelperNeighbours);
    // In this API carbon acts as a wildcard and bond order is ignored.
    var match = getFragmentMatches(fragment, m);
    assertEquals(1, match.size());
    assertArrayEquals(new int[] {0, 1}, match.getFirst());
    fragment.setAtomicNo(1, 6);
    fragment.ensureHelperArrays(cHelperNeighbours);
    var wildcard = getFragmentMatches(fragment, m);
    assertEquals(2, wildcard.size());
    assertArrayEquals(new int[] {0, 1}, wildcard.getFirst());
    assertArrayEquals(new int[] {1, 0}, wildcard.getLast());
  }
}
