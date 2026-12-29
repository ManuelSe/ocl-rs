import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StructurePartitionTest {
  private static final boolean PIN = true;
  private static final int[] HELPERS = {cHelperNone, cHelperNeighbours, cHelperRings, cHelperCIP};

  private static int add(Molecule3D m, int z, int tag, int flags) {
    int a = m.addAtom(z);
    m.setAtomName(a, "site" + tag);
    m.setAtomMapNo(a, tag, false);
    m.setPartialCharge(a, .125 * tag);
    m.setAtomFlags(a, flags);
    m.setAtomX(a, tag);
    m.setAtomY(a, -tag);
    m.setAtomZ(a, .25 * tag);
    return a;
  }

  private static void identity(Molecule3D m, int a, int tag, int z, int flags) {
    assertEquals(z, m.getAtomicNo(a));
    assertEquals("site" + tag, m.getAtomName(a));
    assertEquals(tag, m.getAtomMapNo(a));
    assertEquals(.125 * tag, m.getPartialCharge(a));
    assertEquals(flags, m.getAtomFlags(a));
    assertEquals(tag, m.getAtomX(a));
    assertEquals(-tag, m.getAtomY(a));
    assertEquals(.25 * tag, m.getAtomZ(a));
  }

  private static Molecule3D chain(int... sizes) {
    var m = new Molecule3D();
    for (int n : sizes) {
      for (int i = 0; i < n; i++) {
        int a = add(m, 6, m.getAllAtoms() + 1, IMPORTANT);
        if (i > 0) m.addBond(a - 1, a, cBondTypeSingle);
      }
    }
    return m;
  }

  @Test
  void componentLimits() {
    for (int n : new int[] {1, 6, 7, 8, 89, 90, 91}) {
      for (boolean second : List.of(true, false)) {
        var m = second ? chain(n, 2) : chain(n);
        m.ensureHelperArrays(cHelperNeighbours);
        boolean ligand = !second || n >= 7 && n <= 90;
        for (int pass = 0; pass < 2; pass++) {
          markLigands(m);
          for (int a = 0; a < m.getAllAtoms(); a++) {
            int expected = a < n && ligand ? LIGAND : RIGID;
            identity(m, a, a + 1, 6, IMPORTANT | expected);
          }
        }
      }
    }
    var m = chain(7, 8, 6);
    m.ensureHelperArrays(cHelperCIP);
    m.setAllAtomFlag(RIGID, true);
    m.setAllAtomFlag(LIGAND, true);
    markLigands(m);
    for (int a = 0; a < 21; a++) identity(m, a, a + 1, 6, IMPORTANT | (a < 15 ? LIGAND : RIGID));
  }

  private static Molecule3D pair(int[] order) {
    var m = new Molecule3D();
    int[] site = new int[5];
    for (int k : order)
      site[k] =
          add(
              m,
              k == 1 ? 8 : k == 2 ? 6 : 1,
              k,
              (k == 1 || k == 3) ? BACKBONE : LIGAND | IMPORTANT);
    m.setAtomMass(site[2], 13);
    m.addBond(site[1], site[3], cBondTypeSingle);
    m.addBond(site[2], site[4], cBondTypeSingle);
    return m;
  }

  private static void rigid(Molecule3D m, boolean stale) {
    int[] retained = new int[3];
    int count = 0;
    for (int a = 0; a < 4; a++) if (m.getAtomMapNo(a) != 3) retained[count++] = m.getAtomMapNo(a);
    makeProteinRigid(m);
    assertEquals(3, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    int[] index = new int[5];
    for (int a = 0; a < 3; a++) {
      int tag = retained[a];
      index[tag] = a;
      int flags = tag == 1 ? BACKBONE | RIGID : LIGAND | IMPORTANT;
      if (stale && tag == 4) flags |= RIGID;
      identity(m, a, tag, tag == 1 ? 8 : tag == 2 ? 6 : 1, flags);
    }
    assertEquals(13, m.getAtomMass(index[2]));
    assertEquals(Set.of(index[2], index[4]), Set.of(m.getBondAtom(0, 0), m.getBondAtom(1, 0)));
    assertEquals(cBondTypeSingle, m.getBondType(0));
  }

  @Test
  void ligandFirst() {
    for (int h : HELPERS) {
      var m = pair(new int[] {1, 2, 4, 3});
      if (h != 0) m.ensureHelperArrays(h);
      rigid(m, false);
      makeProteinRigid(m);
      identity(m, 2, 4, 1, LIGAND | IMPORTANT);
      assertEquals(1, m.getAllBonds());
    }
  }

  @Test
  void partitionFlags() {
    for (int h : HELPERS) {
      var m = pair(new int[] {1, 2, 3, 4});
      if (h != 0) m.ensureHelperArrays(h);
      rigid(m, PIN);
    }
    var m = chain(7, 2);
    markLigands(m);
    for (int a = 0; a < 9; a++)
      identity(m, a, a + 1, 6, IMPORTANT | (PIN ? 0 : a < 7 ? LIGAND : RIGID));
    var early = new Molecule3D();
    add(early, 1, 31, PREOPTIMIZED);
    for (int i = 1; i <= 9; i++) {
      add(early, 6, i, IMPORTANT);
      if (i != 8) early.addBond(i - 1, i, cBondTypeSingle);
    }
    markLigands(early);
    identity(early, 0, 31, 1, PREOPTIMIZED);
    for (int a = 1; a <= 9; a++)
      identity(early, a, a, 6, IMPORTANT | (PIN ? 0 : a <= 7 ? LIGAND : RIGID));
    // Changing connectivity after neighbour preparation must change the classification.
    var merged = chain(7, 2);
    merged.ensureHelperArrays(cHelperNeighbours);
    markLigands(merged);
    merged.addBond(6, 7, cBondTypeSingle);
    markLigands(merged);
    for (int a = 0; a < 9; a++)
      identity(merged, a, a + 1, 6, IMPORTANT | (PIN && a >= 7 ? RIGID : LIGAND));
  }

  // Inactive methods are recorded for compatibility. The controls exercise real neighbors.
  @Test
  void inactiveTraversal() {
    var m = chain(6, 2);
    m.addBond(0, 5, cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(6, m.getRingSet().getRingSize(0));
    assertEquals(2, getConnexComponents(m).size());
    assertEquals(6, getConnexComponents(m).get(0).size());
    var seen = new HashSet<>(Set.of(5));
    assertEquals(-1, dfs(m, 0, seen));
    assertEquals(Set.of(5), seen);
    for (boolean whole : List.of(true, false)) {
      for (int depth : new int[] {0, 1, 3, 99}) {
        assertEquals(-1, dfs(m, 0, seen, depth, whole));
        assertEquals(Set.of(5), seen);
      }
    }
    assertEquals(7, m.getAllBonds());
  }

  @Test
  void inactiveLigandSelectors() {
    for (var m : List.of(chain(7, 2), chain(2, 2), chain(7, 7))) {
      m.ensureHelperArrays(cHelperNeighbours);
      assertTrue(markLigand(m));
      for (int n = 0; n <= 2; n++) assertEquals(-1, markLigand(m, n));
      for (int a = 0; a < m.getAllAtoms(); a++) identity(m, a, a + 1, 6, IMPORTANT);
      markLigands(m);
      assertTrue(m.isAtomFlag(0, m.getAllAtoms() == 4 ? RIGID : LIGAND));
    }
  }

  @Test
  void inactiveNeighborhood() {
    for (double distance : new double[] {2.9, 3.25, 4.0}) {
      var m = new Molecule3D();
      int a = add(m, 6, 1, LIGAND | PREOPTIMIZED), b = add(m, 6, 2, RIGID | BACKBONE);
      m.setAtomX(b, 1 + distance);
      m.setAtomY(b, -1);
      m.setAtomZ(b, .25);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(2, getConnexComponents(m).size());
      assertEquals(distance, m.getAtomCoordinates(a).distance(m.getAtomCoordinates(b)), 1e-12);
      assertEquals(4, getImplicitHydrogens(m, a));
      assertNull(getInterMolecularInteractions(m));
      for (double radius : new double[] {1, 5}) {
        assertNull(cropLigand(m, radius));
        assertFalse(addHydrogensAroundLigand(m, radius));
        for (boolean hold : List.of(false, true)) {
          assertEquals(-1, makeProteinFlexible(m, null, radius, hold));
          assertEquals(-1, makeProteinFlexible(m, new Coordinates(1, -1, .25), radius, hold));
        }
      }
      assertEquals(2, m.getAllAtoms());
      assertEquals(0, m.getAllBonds());
      identity(m, a, 1, 6, LIGAND | PREOPTIMIZED);
      assertEquals(BACKBONE | RIGID, m.getAtomFlags(b));
      assertEquals(1 + distance, m.getAtomX(b));
      assertTrue(addHydrogens(m, false));
      assertEquals(6, m.getAllAtoms());
      assertEquals(4, m.getAllBonds());
    }
  }
}
