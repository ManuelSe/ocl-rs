import static com.actelion.research.chem.io.pdb.calc.GeometryCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.calculator.GeometryCalculator;
import java.util.List;
import org.junit.jupiter.api.Test;

// Unqualified calls use PDB, qualified calls exercise flexophore.
class GeometryCalculatorTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-12;

  private static Molecule3D points(double... xyz) {
    var m = new Molecule3D();
    for (int i = 0; i < xyz.length; i += 3)
      m.getAtomCoordinates(m.addAtom(6)).set(xyz[i], xyz[i + 1], xyz[i + 2]);
    return m;
  }

  private static void check(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, EPS);
  }

  private static void angle(Molecule3D m, double expected) {
    for (int first : new int[] {0, 2}) {
      int last = 2 - first;
      var a = m.getAtomCoordinates(first);
      var b = m.getAtomCoordinates(1);
      var c = m.getAtomCoordinates(last);
      assertEquals(expected, getAngle(m, first, 1, last), EPS);
      assertEquals(expected, getAngle(a, b, c), EPS);
      assertEquals(expected, GeometryCalculator.getAngle(a, b, c), EPS);
      assertEquals(expected, GeometryCalculator.getAngle(m, first, 1, last), EPS);
      assertEquals(expected, GeometryCalculator.getAngle((Molecule) m, first, 1, last), EPS);
    }
  }

  @Test
  void valenceAngles() {
    angle(points(1, 1, 1, 0, 0, 0, 1, -1, -1), Math.acos(-1.0 / 3));
    angle(points(1, 0, 0, 0, 0, 0, -1, Math.sqrt(3), 0), 2 * Math.PI / 3);
    angle(points(-2, 0, 0, 0, 0, 0, 7, 0, 0), Math.PI);
    angle(points(1, 0, 0, 0, 0, 0, 7, 0, 0), 0);
    angle(points(2, 4, -2, 2, 2, -2, 2, 2, 3), Math.PI / 2);
    // Library convention for a zero-length arm, where the angle is undefined.
    angle(points(2, 2, -2, 2, 2, -2, 2, 2, 3), 0);
  }

  private static void torsion(Molecule3D m, double theta) {
    for (double d : new double[] {
        getDihedral(m, 0, 1, 2, 3), getDihedral(m, 3, 2, 1, 0),
        GeometryCalculator.getDihedral(m, 0, 1, 2, 3),
        GeometryCalculator.getDihedral(m, 3, 2, 1, 0)})
      assertEquals(theta, theta == Math.PI ? Math.abs(d) : d, EPS);
  }

  @Test
  void signedDihedrals() {
    // Looking along +z, the rotation from +x towards -y is positive.
    for (int deg : new int[] {0, 30, 60, 90, 120, 150, 180}) {
      double theta = Math.toRadians(deg);
      var m = points(2, 0, -1, 0, 0, 0, 0, 0, 3, Math.cos(theta), -Math.sin(theta), 5);
      torsion(m, theta);
      translate(m, new Coordinates(-6, 8, 3));
      torsion(m, theta);
      for (int i = 0; i < 4; i++) {
        // A cyclic axis permutation preserves handedness.
        var p = m.getAtomCoordinates(i);
        p.set(p.z, p.x, p.y);
      }
      torsion(m, theta);
      for (int i = 0; i < 4; i++) m.setAtomZ(i, -m.getAtomZ(i));
      torsion(m, deg == 180 ? theta : -theta);
    }
  }

  private static Molecule3D sample() {
    var m = points(1, 2, -3, 2, 1, -3, 2, 0, -2, 3, 0, -2);
    m.setAtomicNo(2, 8);
    m.setAtomicNo(3, 1);
    for (int i = 1; i < 4; i++) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(3, m.getAtoms());
    assertEquals(4, m.getAllAtoms());
    return m;
  }

  @Test
  void snapshots() {
    var m = sample();
    for (var p : List.of(getCoordinates(m, 0), GeometryCalculator.getCoordinates(m, 0))) {
      check(p, 1, 2, -3);
      p.set(0, 0, 0);
      check(m.getAtomCoordinates(0), 1, 2, -3);
    }
    for (var c : List.of(getCenterGravity(m), GeometryCalculator.getCenterGravity(m)))
      check(c, 2, 0.75, -2.5);
    m.swapAtoms(0, 2);
    check(getCenterGravity(m), 2, 0.75, -2.5);
    check(GeometryCalculator.getCenterGravity(m), 2, 0.75, -2.5);
  }

  @Test
  void boxes() {
    var m = sample();
    for (var box : List.of(getBounds(m), GeometryCalculator.getBounds(m))) {
      check(box[0], 1, 0, -3);
      check(box[1], 3, 2, -2);
      box[1].set(0, 0, 0);
      check(m.getAtomCoordinates(3), 3, 0, -2);
    }
    var empty = points();
    for (var box : List.of(getBounds(empty), GeometryCalculator.getBounds(empty))) {
      check(box[0], 0, 0, 0);
      check(box[1], 0, 0, 0);
      assertNotSame(box[0], box[1]);
    }
    for (var c : List.of(getCenterGravity(empty), GeometryCalculator.getCenterGravity(empty)))
      assertTrue(Double.isNaN(c.x) && Double.isNaN(c.y) && Double.isNaN(c.z));
    for (int sign : new int[] {-1, 1}) {
      var x = points(sign * 1e33, 3, 4);
      for (var box : List.of(getBounds(x), GeometryCalculator.getBounds(x))) {
        check(box[0], sign * 1e33, 3, 4);
        check(box[1], sign * 1e33, 3, 4);
      }
    }
  }

  @Test
  void doubleBounds() {
    // Floating-point range test only. These are not physical coordinates.
    double big = 1e40, edge = PIN ? Float.MAX_VALUE : big;
    var m = points(big, -big, big, 2 * big, -2 * big, 2 * big);
    for (int i = 0; i < 2; i++) {
      for (var box : List.of(getBounds(m), GeometryCalculator.getBounds(m))) {
        check(box[0], edge, -2 * big, edge);
        check(box[1], 2 * big, -edge, 2 * big);
      }
      m.swapAtoms(0, 1);
    }
  }

  private static void move(boolean flex, Molecule3D m, Coordinates shift) {
    if (flex) GeometryCalculator.translate(m, shift);
    else translate(m, shift);
  }

  @Test
  void rigidMotion() {
    for (boolean flex : new boolean[] {false, true}) {
      var m = sample();
      var shift = new Coordinates(-4, 1, 8);
      var identity = m.getIDCode();
      move(flex, m, shift);
      check(shift, -4, 1, 8);
      check(getCenterGravity(m), -2, 1.75, 5.5);
      check(GeometryCalculator.getBounds(m)[0], -3, 1, 5);
      check(m.getAtomCoordinates(3), -1, 1, 6);
      assertEquals(0, m.getHelperArrayStatus() & Molecule.cHelperBitCIP);
      assertEquals(identity, m.getIDCode());
      move(flex, m, new Coordinates(4, -1, -8));
      var original = sample();
      for (int i = 0; i < 4; i++)
        check(m.getAtomCoordinates(i), original.getAtomX(i), original.getAtomY(i), original.getAtomZ(i));
    }
  }

  @Test
  void liveDisplacement() {
    for (boolean flex : new boolean[] {false, true})
      for (int anchor = 0; anchor < 4; anchor++) {
        var m = sample();
        var original = sample();
        var delta = original.getAtomCoordinates(anchor);
        move(flex, m, m.getAtomCoordinates(anchor));
        for (int i = 0; i < 4; i++) {
          int times = PIN && i > anchor ? 2 : 1;
          check(m.getAtomCoordinates(i), original.getAtomX(i) + times * delta.x,
              original.getAtomY(i) + times * delta.y, original.getAtomZ(i) + times * delta.z);
        }
      }
  }
}
