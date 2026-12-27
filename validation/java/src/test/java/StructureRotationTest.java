import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.rotateBond;
import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StructureRotationTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-12;

  private static Molecule3D chain(int n) {
    Molecule3D m = new Molecule3D(n + 2, n + 2);
    for (int i = 0; i < n; i++) {
      m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, cBondTypeSingle);
      m.getAtomCoordinates(i).set(i - 1, i == 1 || i == 2 ? 0 : 1, 0);
    }
    return m;
  }

  private static Coordinates[] snapshot(Molecule3D m) {
    Coordinates[] p = new Coordinates[m.getAllAtoms()];
    for (int i = 0; i < p.length; i++) p[i] = new Coordinates(m.getAtomCoordinates(i));
    return p;
  }

  private static void expect(Molecule3D m, Coordinates[] points) {
    assertEquals(points.length, m.getAllAtoms());
    for (int i = 0; i < points.length; i++)
      assertEquals(0, points[i].distance(m.getAtomCoordinates(i)), EPS, "atom " + i);
  }

  private static Coordinates place(int axis, double x, double y, double z) {
    return switch (axis) {
      case 0 -> new Coordinates(x, y, z);
      case 1 -> new Coordinates(z, x, y);
      default -> new Coordinates(y, z, x);
    };
  }

  @Test
  void orientedBridge() {
    for (int axis = 0; axis < 3; axis++)
      for (int level : new int[] {0, cHelperNeighbours, cHelperRings, cHelperCIP})
        for (boolean reverse : new boolean[] {false, true})
          for (double angle : new double[] {PI / 2, -PI / 3, PI, 2 * PI}) {
            var m = chain(4);
            Coordinates shift = new Coordinates(3.5, -1, 2);
            for (int i = 0; i < 4; i++)
              m.setCoordinates(
                  i, place(axis, 1.5 * (i - 1), i == 0 || i == 3 ? 1 : 0, 0).add(shift));
            if (level != 0) m.ensureHelperArrays(level);
            var start = snapshot(m);
            int near = reverse ? 2 : 1, far = reverse ? 1 : 2;
            rotateBond(m, near, far, angle);
            var expected = start.clone();
            int tip = reverse ? 0 : 3;
            double delta = PIN ? 0 : reverse ? -angle : angle;
            expected[tip] = place(axis, 1.5 * (tip - 1), cos(delta), -sin(delta)).add(shift);
            expect(m, expected);
            rotateBond(m, near, far, -angle);
            expect(m, start);
          }
  }

  @Test
  void obliqueRingSubstituent() {
    // Axis (1,1,1), translate by (2,-3,4). A signed third turn permutes components.
    var m = chain(5);
    m.addBond(2, 4, cBondTypeSingle);
    double[][] points = {{-1, 1, 0}, {0, 0, 0}, {1, 1, 1}, {2, 1, 1}, {1, 1, 2}};
    for (int i = 0; i < points.length; i++) {
      var p = points[i];
      m.getAtomCoordinates(i).set(2 + p[0], -3 + p[1], 4 + p[2]);
    }
    var start = snapshot(m);
    rotateBond(m, 1, 2, 2 * PI / 3);
    var expected = start.clone();
    if (!PIN)
      for (int i = 3; i <= 4; i++) {
        var p = points[i];
        expected[i] = new Coordinates(2 + p[1], -3 + p[2], 4 + p[0]);
      }
    expect(m, expected);
    rotateBond(m, 1, 2, -2 * PI / 3);
    expect(m, start);
  }

  @Test
  void handednessAndEncoding() {
    var m = new Molecule3D(8, 8);
    int[] elements = {6, 6, 6, 9, 17, 35};
    int[][] points = {{-2, -2, 0}, {-1, -1, -1}, {0, 0, 0}, {1, -1, 1}, {1, 1, -1}, {-1, 1, 1}};
    for (int i = 0; i < elements.length; i++) {
      m.addAtom(elements[i]);
      m.getAtomCoordinates(i).set(points[i][0], points[i][1], points[i][2]);
      if (i > 0) m.addBond(i <= 2 ? i - 1 : 2, i, cBondTypeSingle);
    }
    m.ensureHelperArrays(cHelperCIP);
    String id = m.getIDCode(), encoded = m.getIDCoordinates();
    int parity = m.getAtomCIPParity(2);
    assertTrue(parity == cAtomCIPParityRorM || parity == cAtomCIPParitySorP);
    var start = snapshot(m);
    rotateBond(m, 1, 2, 2 * PI / 3);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(parity, m.getAtomCIPParity(2));
    assertEquals(id, m.getIDCode());
    assertEquals(PIN, encoded.equals(m.getIDCoordinates()));
    assertEquals(new Canonizer(m).getEncodedCoordinates(), m.getIDCoordinates());
    var expected = start.clone();
    if (!PIN) {
      expected[3] = start[5];
      expected[4] = start[3];
      expected[5] = start[4];
    }
    expect(m, expected);
    rotateBond(m, 1, 2, -2 * PI / 3);
    expect(m, start);
  }

  @Test
  void explicitHydrogens() {
    // Roles 0–3 form C–C–C–O. The distal C bears F and H or D. O has an
    // explicit H and a sodium contact. Role 7 is H on the proximal C.
    int[] elements = {6, 6, 6, 8, 9, 1, 1, 1, 11, 17};
    double[][] points = {
      {-1, 1, 0},
      {0, 0, 0},
      {1.5, 0, 0},
      {2, 1, 0},
      {2, -.5, 1},
      {2, -.5, -1},
      {3, 1, .25},
      {-.4, 0, 1},
      {2, 3, 0},
      {4, 3, 1}
    };
    for (boolean isotope : new boolean[] {false, true})
      for (boolean fragment : new boolean[] {false, true})
        for (boolean reverse : new boolean[] {false, true}) {
          var m = new Molecule3D(12, 12);
          int[] slot = new int[10];
          for (int role : new int[] {5, 6, 7, 0, 3, 4, 8, 9, 1, 2}) {
            int i = slot[role] = m.addAtom(elements[role]);
            m.setAtomName(i, "site" + role);
            m.setAtomMapNo(i, role + 1, false);
            m.setAtomFlag(i, Molecule3D.LIGAND, role < 8);
            m.setPartialCharge(i, role / 32.0);
            double[] p = points[role];
            m.getAtomCoordinates(i).set(p[0], p[1], fragment ? 0 : p[2]);
          }
          if (isotope) m.setAtomMass(slot[5], 2);
          m.setAtomCharge(slot[8], 1);
          m.setAtomCharge(slot[9], -1);
          for (var edge : new int[][] {{2, 5}, {1, 7}, {3, 6}, {0, 1}, {1, 2}, {2, 3}, {2, 4}})
            m.addBond(slot[edge[0]], slot[edge[1]], cBondTypeSingle);
          m.addBond(slot[3], slot[8], cBondTypeMetalLigand);
          m.setFragment(fragment);
          int[] map = m.getHandleHydrogenMap();
          assertNotEquals(slot[2], map[slot[2]]);
          var start = snapshot(m);
          var expected = start.clone();
          if (!PIN)
            for (int role : reverse ? new int[] {0, 7} : new int[] {3, 4, 5, 6}) {
              Coordinates p = start[slot[role]];
              expected[slot[role]] =
                  reverse ? new Coordinates(p.x, -p.z, p.y) : new Coordinates(p.x, p.z, -p.y);
            }
          int a = slot[reverse ? 2 : 1], b = slot[reverse ? 1 : 2];
          rotateBond(m, a, b, PI / 2);
          expect(m, expected);
          assertEquals(fragment, m.isFragment());
          assertEquals(8, m.getAllBonds());
          assertEquals(cBondTypeMetalLigand, m.getBondType(7));
          for (int role = 0; role < slot.length; role++) {
            int i = slot[role];
            assertEquals(role + 1, m.getAtomMapNo(i));
            assertEquals(elements[role], m.getAtomicNo(i));
            assertEquals(isotope && role == 5 ? 2 : 0, m.getAtomMass(i));
            assertEquals("site" + role, m.getAtomName(i));
            assertEquals(role < 8, m.isAtomFlag(i, Molecule3D.LIGAND));
            assertEquals(role / 32.0, m.getPartialCharge(i));
          }
          rotateBond(m, a, b, -PI / 2);
          expect(m, start);
        }
  }

  @Test
  void guardCases() {
    var ring = chain(4);
    ring.addBond(0, 3, cBondTypeSingle);
    var alkene = chain(4);
    alkene.setBondType(1, cBondTypeDouble);
    var gap = chain(4);
    gap.deleteBond(1);
    var coincident = chain(4);
    coincident.getAtomCoordinates(2).set(0, 0, 0);
    for (var m : List.of(ring, alkene, gap, coincident, chain(3))) {
      var start = snapshot(m);
      rotateBond(m, 1, 2, PI / 2);
      expect(m, start);
    }
    var m = chain(4);
    var start = snapshot(m);
    rotateBond(m, 1, 2, 0);
    expect(m, start);
  }
}
