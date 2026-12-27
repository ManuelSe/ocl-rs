import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;

class StructureGeometryTest {
  // structurecalc-001
  private static final boolean PIN = true;

  private static Coordinates v(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static void check(Coordinates actual, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {actual.x, actual.y, actual.z}, 1e-12);
  }

  private static Molecule3D marked() {
    var m = new Molecule3D();
    m.setCoordinates(m.addAtom(17), v(7, 8, 9));
    m.setCoordinates(m.addAtom(6), v(1, 2, 1));
    m.setCoordinates(m.addAtom(8), v(3, 2, 1));
    m.setCoordinates(m.addAtom(1), v(4, 2, 1));
    m.addBond(1, 2, 1);
    m.addBond(2, 3, 1);
    for (int i = 1; i <= 3; i++) m.setAtomFlag(i, LIGAND, true);
    m.ensureHelperArrays(cHelperNeighbours);
    return m;
  }

  @Test
  void frameAndSelection() {
    assertNotNull(new StructureCalculator());
    var m = new Molecule3D();
    assertNull(getBounds(m));
    assertNull(getLigandBounds(m));
    assertNull(getCenter(m));
    assertNull(getLigandCenter(m));
    m.addAtom(1);
    m.setAtomFlag(0, LIGAND, true);
    assertNull(getLigandCenter(m));
    check(getLigandBounds(m)[1], 0, 0, 0);
    assertTrue(Double.isNaN(getLigandRMSD(m, m)));
    var p = marked();
    check(getCenter(p), 3.75, 3.5, 3);
    check(getLigandCenter(p), 2, 2, 1);
    check(getBounds(p)[0], 1, 2, 1);
    check(getBounds(p)[1], 7, 8, 9);
    check(getLigandBounds(p)[1], 4, 2, 1);
    var center = getLigandCenter(p);
    var before = marked();
    rotateLigand(p, Math.PI / 2, v(0, 0, 1), center);
    check(p.getAtomCoordinates(1), 2, 3, 1);
    check(p.getAtomCoordinates(2), 2, 1, 1);
    check(p.getAtomCoordinates(3), 2, 0, 1);
    check(p.getAtomCoordinates(0), 7, 8, 9);
    assertEquals(Math.sqrt(2), getLigandRMSD(before, p), 1e-12);
    rotateLigand(p, -Math.PI / 2, v(0, 0, 1), center);
    assertEquals(0, getLigandRMSD(before, p), 1e-12);
    assertThrows(IllegalArgumentException.class, () -> rotateLigand(p, 1, v(0, 2, 0), center));
    var shift = v(1, -2, 3);
    translateLigand(p, shift);
    check(getLigandCenter(p), 3, 0, 4);
    check(center, 2, 2, 1);
    check(shift, 1, -2, 3);
    check(p.getAtomCoordinates(0), 7, 8, 9);
    assertEquals(Math.sqrt(14), getLigandRMSD(before, p), 1e-12);
    var snapshot = new Molecule3D(p);
    vibrateLigand(p, 0);
    for (int i = 0; i < 4; i++)
      assertEquals(0, p.getAtomCoordinates(i).distance(snapshot.getAtomCoordinates(i)));
    vibrateLigand(p, .125);
    for (int i = 0; i < 4; i++)
      assertTrue(
          p.getAtomCoordinates(i).distance(snapshot.getAtomCoordinates(i))
              <= (i == 0 ? 0 : .125 + 1e-12));
  }

  @Test
  void matchingAndDistances() {
    var a = marked();
    var b = marked();
    assertEquals(816106, getAtomHashkey(a, 1));
    assertEquals(618108, getAtomHashkey(a, 2));
    b.swapAtoms(1, 2);
    b.getAtomCoordinates(0).set(-30, -50, 19);
    b.getAtomCoordinates(3).set(91, 0, 0);
    b.ensureHelperArrays(cHelperNeighbours);
    assertEquals(0, getLigandRMSD(a, b));
    b.setAtomFlag(1, LIGAND, false);
    assertEquals(-1, getLigandRMSD(a, b));
    var one = new Molecule3D();
    one.setCoordinates(one.addAtom(6), v(1, 5, 5));
    double[][] d = getDistanceMatrix(a, one), transpose = getDistanceMatrix(one, a);
    assertEquals(4, d.length);
    assertEquals(1, transpose.length);
    assertArrayEquals(
        new double[] {Math.sqrt(61), 5, Math.sqrt(29), Math.sqrt(34)}, transpose[0], 1e-12);
    for (int j = 0; j < 4; j++) assertEquals(d[j][0], transpose[0][j]);
    for (double r : new double[] {0, .4, .5, .75, 1, 1.2, 1.4}) {
      var other = new Molecule3D();
      other.setCoordinates(other.addAtom(6), v(1 + r, 5, 5));
      other.setCoordinates(other.addAtom(8), v(1 + r, 5, 5));
      other.setCoordinates(other.addAtom(1), v(1, 5, 5));
      int close = (r < .75 ? 1 : 0) + (r < .45 ? 1 : 0);
      int next = (r < 1.4 ? 1 : 0) + (r < 1.1 ? 1 : 0) - close;
      assertArrayEquals(new int[] {close, next}, getOverlap(one, other));
      assertArrayEquals(
          new int[] {r < .75 ? 1 : 0, r >= .75 && r < 1.4 ? 1 : 0}, getOverlap(other, one));
    }
  }

  private static Molecule3D mol(String smiles) {
    var m = new Molecule3D(new SmilesParser().parseMolecule(smiles));
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  @Test
  void valencePanel() {
    for (int[] row :
        new int[][] {
          {1, 1}, {5, 3}, {6, 4}, {7, 3}, {8, 2}, {9, 1}, {14, 4}, {15, 3}, {16, 2}, {17, 1},
          {35, 1}, {53, 1}, {30, 0}, {171, 2}, {190, 2}
        }) assertEquals(row[1], getMaxValence(row[0]));
    for (var entry :
        Map.of(
                "C", 4, "[CH3+]", 3, "[CH3-]", 3, "N", 3, "[NH4+]", 4, "O", 2, "[OH-]", 1, "[Cl-]",
                0)
            .entrySet()) {
      var m = mol(entry.getKey());
      assertEquals(entry.getValue(), getImplicitHydrogens(m, 0), entry.getKey());
      assertEquals(entry.getValue(), getMaxFreeValence(m, 0));
    }
    var amide = mol("CC(=O)N");
    assertArrayEquals(new int[] {1, 2}, getHDonorsAcceptors(amide));
    assertEquals(2, connected(amide, 1, 8, 2));
    assertEquals(2, connected(amide, 1, -1, 2));
    assertEquals(3, connected(amide, 1, 7, 0));
    assertEquals(-1, connected(amide, 1, 7, 2));
    assertEquals(4, getValence(amide, 1));
    assertEquals(2, getImplicitHydrogens(amide, 3));
    assertTrue(isDonor(amide, 3));
    assertFalse(isDonor(amide, 2));
    assertFalse(isDonor(amide, 0));
    // The legacy isAcceptor method is currently a stub.
    assertFalse(isAcceptor(amide, 2));
    var methanol = marked();
    assertEquals(1, getExplicitHydrogens(methanol, 2));
    assertEquals(0, getImplicitHydrogens(methanol, 2));
    assertEquals(1, getValence(methanol, 2));
    assertEquals(1, getMaxFreeValence(methanol, 2));
    assertTrue(isDonor(methanol, 2));
    var phosphate = mol("P(=O)(O)(O)O");
    assertEquals(0, getImplicitHydrogens(phosphate, 0));
    assertEquals(0, getMaxFreeValence(phosphate, 0));
    assertEquals(0, getImplicitHydrogens(phosphate, 2));
    var sulfide = mol("CSC");
    assertEquals(4, getMaxFreeValence(sulfide, 1));
    var sulfone = mol("CS(=O)(=O)C");
    assertEquals(0, getImplicitHydrogens(sulfone, 1));
    assertEquals(0, getMaxFreeValence(sulfone, 1));
  }

  private static Molecule3D contact(boolean receptorFirst, double r, double angle) {
    var m = new Molecule3D();
    int o = receptorFirst ? 0 : 2, n = 2 - o;
    for (int i = 0; i < 4; i++) {
      m.addAtom(i == o ? 8 : i == n ? 7 : 6);
      m.setAtomFlags(i, (i == o || i == o + 1) ? RIGID : LIGAND);
      m.setAtomMapNo(i, 10 + i, false);
    }
    m.addBond(o, o + 1, cBondTypeDouble);
    m.addBond(n, n + 1, cBondTypeSingle);
    m.setCoordinates(o, v(0, 0, 0));
    m.setCoordinates(
        o + 1, v(1.2 * Math.cos(Math.toRadians(angle)), -1.2 * Math.sin(Math.toRadians(angle)), 0));
    m.setCoordinates(n, v(r, 0, 0));
    m.setCoordinates(n + 1, v(r + 1.4, 0, 0));
    m.ensureHelperArrays(cHelperNeighbours);
    return m;
  }

  @Test
  void angularAndRadialWindows() {
    // The radii are stored and summed as floats before promotion.
    double center = 1.66f + 1.50f;
    for (double angle : new double[] {40, 43, 60, 77, 80, 90, 100, 103, 120, 137, 140, 170}) {
      boolean angular = Math.abs(angle - 60) < 18 || Math.abs(angle - 120) < 18;
      for (double delta : new double[] {-.51, -.5, -.49, 0, .49, .5, .51}) {
        var m = contact(false, center + delta, angle);
        var pairs = getHBonds(m);
        assertEquals(angular && Math.abs(delta) < .5 ? 1 : 0, pairs.size(), angle + " " + delta);
        if (!pairs.isEmpty()) assertArrayEquals(new int[] {0, 2}, pairs.getFirst());
      }
    }
    var m = contact(false, 3.2, 120);
    m.setAtomFlags(0, LIGAND | RIGID);
    m.setAtomFlags(1, LIGAND | RIGID);
    assertTrue(getHBonds(m).isEmpty());
  }

  @Test
  void stableContactIndices() {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP}) {
      var m = contact(true, 3.2, 120);
      m.ensureHelperArrays(level);
      var first = getHBonds(m);
      if (PIN) assertTrue(first.isEmpty());
      else {
        assertEquals(1, first.size());
        assertArrayEquals(new int[] {2, 0}, first.getFirst());
      }
      for (int i = 0; i < 4; i++) assertEquals(10 + (PIN ? 3 - i : i), m.getAtomMapNo(i));
      m.ensureHelperArrays(level);
      var second = getHBonds(m);
      assertEquals(1, second.size());
      assertArrayEquals(PIN ? new int[] {1, 3} : new int[] {2, 0}, second.getFirst());
      int[] contact = second.getFirst();
      assertEquals(12, m.getAtomMapNo(contact[0]));
      assertEquals(10, m.getAtomMapNo(contact[1]));
    }
  }

  @Test
  void hydrogenEdits() {
    var m = mol("CO");
    m.setAllAtomFlag(LIGAND | PREOPTIMIZED, true);
    var methyl = new Coordinates(m.getAtomCoordinates(0));
    var oxygen = new Coordinates(m.getAtomCoordinates(1));
    assertTrue(addHydrogens(m));
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(6, m.getAllAtoms());
    assertEquals(3, getExplicitHydrogens(m, 0));
    assertEquals(1, getExplicitHydrogens(m, 1));
    for (int h = 2; h < 6; h++) {
      assertEquals(1, m.getAtomicNo(h));
      assertEquals(LIGAND, m.getAtomFlags(h));
      int parent = m.getConnAtom(h, 0);
      assertEquals(0, m.getAtomCoordinates(h).distance(parent == 0 ? methyl : oxygen));
      assertNotSame(m.getAtomCoordinates(h), m.getAtomCoordinates(parent));
    }
    assertFalse(addHydrogens(m));
    assertTrue(deleteHydrogens(m));
    assertFalse(deleteHydrogens(m));
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(0, m.getAtomCoordinates(0).distance(methyl));
    assertEquals(0, m.getAtomCoordinates(1).distance(oxygen));
    var region = new Molecule3D();
    region.setAtomFlags(region.addAtom(6), LIGAND);
    region.setAtomFlags(region.addAtom(7), RIGID);
    region.setAtomFlags(region.addAtom(8), RIGID);
    region.setCoordinates(1, v(11, 11, 11));
    region.setCoordinates(2, v(11.01, 0, 0));
    region.ensureHelperArrays(cHelperNeighbours);
    assertTrue(addHydrogens(region, true));
    region.ensureHelperArrays(cHelperNeighbours);
    assertEquals(4, getExplicitHydrogens(region, 0));
    assertEquals(3, getExplicitHydrogens(region, 1));
    assertEquals(0, getExplicitHydrogens(region, 2));
  }

  private static Molecule3D hydratedPropane() {
    var m = new Molecule3D();
    for (int z : new int[] {6, 6, 6, 8, 1, 1}) {
      int i = m.addAtom(z);
      m.setAtomName(i, "site" + i);
      m.setAtomMapNo(i, 10 + i, false);
      m.setCoordinates(i, v(i, -i, 1));
    }
    m.addBond(0, 1, 1);
    m.addBond(1, 2, 1);
    m.addBond(3, 4, 1);
    m.addBond(3, 5, 1);
    m.setAtomMass(2, 13);
    m.setAtomFlag(2, LIGAND, true);
    m.ensureHelperArrays(cHelperNeighbours);
    return m;
  }

  // structurecalc-005
  @Test
  void explicitWater() {
    for (int level : new int[] {cHelperNeighbours, cHelperCIP}) {
      var m = hydratedPropane();
      m.ensureHelperArrays(level);
      removeWater(m);
      assertEquals(3, m.getAllAtoms());
      assertEquals(PIN ? 8 : 6, m.getAtomicNo(2));
      assertEquals(PIN ? 1 : 2, m.getAllBonds());
      assertEquals(PIN ? 0 : 13, m.getAtomMass(2));
      assertEquals(!PIN, m.isAtomFlag(2, LIGAND));
      for (int i = 0; i < 3; i++) {
        int old = PIN && i == 2 ? 3 : i;
        assertEquals(10 + old, m.getAtomMapNo(i));
        assertEquals("site" + old, m.getAtomName(i));
        check(m.getAtomCoordinates(i), old, -old, 1);
      }
    }
  }

  @Test
  void protectedAndImplicitWater() {
    removeWater(null);
    var m = hydratedPropane();
    m.setAtomFlag(3, IMPORTANT, true);
    removeWater(m, false);
    assertEquals(6, m.getAllAtoms());
    assertEquals(4, m.getAllBonds());
    var methanol = mol("CO.O");
    removeWater(methanol);
    assertEquals(2, methanol.getAllAtoms());
    assertEquals(1, methanol.getAllBonds());
    assertEquals(8, methanol.getAtomicNo(1));
    methanol.addAtom(0);
    assertTrue(removeLonePairs(methanol));
    assertFalse(removeLonePairs(methanol));
    assertEquals(2, methanol.getAllAtoms());
    var chain = mol("C".repeat(30) + ".[Cl-].O");
    chain.setAtomFlag(31, LIGAND, true);
    removeWaterSalts(chain);
    assertEquals(31, chain.getAllAtoms());
    assertEquals(8, chain.getAtomicNo(30));
    removeLigand(chain);
    assertEquals(30, chain.getAllAtoms());
    assertEquals(29, chain.getAllBonds());
  }
}
