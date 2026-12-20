import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import java.util.Locale;
import org.junit.jupiter.api.Test;

class CoordinateTest {
  private static final double EPS = 2e-13;

  private static Coordinates v(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertEquals(x, c.x, EPS);
    assertEquals(y, c.y, EPS);
    assertEquals(z, c.z, EPS);
  }

  @Test
  void allocationAndArithmetic() {
    var a = new Coordinates();
    xyz(a, 0, 0, 0);
    a.set(3, -4, 12);
    var b = v(-1, 2, 0);
    var c = new Coordinates(a);
    assertEquals(169, a.distSq());
    assertEquals(13, a.dist());
    assertEquals(13, a.getLength());
    assertEquals(196, a.distanceSquared(b));
    assertEquals(196, b.distSquareTo(a));
    assertEquals(14, a.distance(b));
    assertEquals(-11, a.dot(b));
    xyz(a.cross(b), -24, -12, 2);
    xyz(b.cross(a), 24, 12, -2);
    xyz(a.addC(b), 2, -2, 12);
    xyz(a.subC(b), 4, -6, 12);
    xyz(a.scaleC(-2), -6, 8, -24);
    xyz(a.unitC(), 3.0 / 13, -4.0 / 13, 12.0 / 13);
    xyz(a, 3, -4, 12);
    assertSame(c, c.add(b));
    xyz(c, 2, -2, 12);
    assertSame(c, c.sub(b));
    assertSame(c, c.scale(-2));
    c.negate();
    c.add(-3, 4, -12);
    xyz(c, 3, -4, 12);
    assertSame(c, c.unit());
    xyz(c, 3.0 / 13, -4.0 / 13, 12.0 / 13);
    assertSame(c, c.set(a));
    c.sub(c);
    xyz(c, 0, 0, 0);
    xyz(a, 3, -4, 12);
    xyz(b, -1, 2, 0);
  }

  @Test
  void directions() {
    var o = new Coordinates();
    var z = v(0, 0, 1);
    for (int i = -7; i <= 8; i++) {
      double angle = PI * i / 8;
      var q = v(sin(angle), cos(angle), 0);
      assertEquals(angle, o.getAngleXY(q), EPS);
      assertEquals(angle, z.getAngleXY(q), EPS);
      var y = v(0, 1, 0);
      assertEquals(abs(angle), y.getAngle(q), EPS);
      assertEquals(cos(angle), q.cosAngle(y), EPS);
      assertEquals(PI / 2, q.getAngle(z), EPS);
      assertEquals(0, q.cosAngle(z), EPS);
    }
    assertEquals(PI / 2, o.getAngleXY(v(1, 0, 0)));
    assertEquals(-PI / 2, o.getAngleXY(v(-1, 0, 0)));
    assertEquals(0, z.getAngle(o));
    assertEquals(0, o.cosAngle(z));
    assertEquals(0, z.getAngle(z));
    assertEquals(PI, z.getAngle(v(0, 0, -1)));
  }

  @Test
  void rotations() {
    var axis = v(0, 0, 1);
    var p = v(2, -3, 5);
    double[][] quarter = {{0, -1, 0}, {1, 0, 0}, {0, 0, 1}};
    xyz(p.rotateC(quarter), -3, -2, 5);
    xyz(p.rotateC(axis, PI / 2), -3, -2, 5);
    xyz(p, 2, -3, 5);
    var r = new Coordinates(p);
    assertSame(r, r.rotate(quarter));
    xyz(r, -3, -2, 5);
    assertSame(r, r.rotate(axis, -PI / 2));
    xyz(r, 2, -3, 5);
    double h = 1 / sqrt(3);
    var diagonal = v(h, h, h);
    xyz(p.rotateC(diagonal, 2 * PI / 3), -3, 5, 2);
    for (int i = -16; i <= 16; i++) {
      double angle = i * PI / 8;
      var s = p.rotateC(diagonal, angle);
      assertEquals(38, s.distSq(), EPS);
      assertEquals(4 * h, s.dot(diagonal), EPS);
      xyz(s.rotate(diagonal, -angle), 2, -3, 5);
    }
    assertThrows(IllegalArgumentException.class, () -> p.rotate(v(1, 1, 0), 1));
    assertThrows(IllegalArgumentException.class, () -> p.rotateC(new Coordinates(), 1));
    xyz(p, 2, -3, 5);
  }

  @Test
  void signedTorsionAndReflection() {
    var a = v(0, 1, 0);
    var b = new Coordinates();
    var c = v(1, 0, 0);
    for (int i = -15; i <= 15; i++) {
      double angle = i * PI / 16;
      var d = v(1, cos(angle), sin(angle));
      var e = Coordinates.getMirror(d, a, b, c);
      xyz(e, 1, cos(angle), -sin(angle));
      xyz(Coordinates.getMirror(e, c, b, a), 1, cos(angle), sin(angle));
      assertEquals(-angle, Coordinates.getDihedral(a, b, c, d), EPS);
      assertEquals(-angle, d.getDihedral(c, b, a), EPS);
      assertEquals(angle, a.getDihedral(b, c, e), EPS);
    }
    xyz(
        Coordinates.getMirror(v(2, 3, 4), v(1, 0, 0), v(0, 1, 0), v(0, 0, 1)),
        2 - 16.0 / 3,
        3 - 16.0 / 3,
        4 - 16.0 / 3);
    // The pin leaves the point unchanged for a degenerate plane.
    var point = v(2, 3, 4);
    var result = Coordinates.getMirror(point, c, c, b);
    assertNotSame(point, result);
    xyz(result, 2, 3, 4);
  }

  @Test
  void mirrorThreshold() {
    // A normal of squared length exactly 0.05 is reflected on this pin.
    double y = .125, z = sqrt(.05 - y * y);
    assertEquals(.05, y * y + z * z);
    for (double h : new double[] {Math.nextDown(z), z, Math.nextUp(z)}) {
      var normal = v(0, -h, y);
      var image = Coordinates.getMirror(normal, v(0, 0, 0), v(1, 0, 0), v(0, y, h));
      assertNotSame(normal, image);
      int sign = h < z ? 1 : -1;
      assertEquals(sign * y, image.z, EPS);
      xyz(image, 0, -sign * h, sign * y);
    }
  }

  @Test
  void centersAndExtrema() {
    var a = v(2, -4, 1);
    var b = v(-2, 8, 5);
    var c = v(3, 2, -3);
    var points = new Coordinates[] {a, b, c};
    var lo = Coordinates.min(points);
    var hi = Coordinates.max(points);
    xyz(lo, -2, -4, -3);
    xyz(hi, 3, 8, 5);
    xyz(a.min(b), -2, -4, 1);
    xyz(a.max(b), 2, 8, 5);
    var box = new Coordinates[] {lo, hi};
    for (var p : points) assertTrue(p.insideBounds(box));
    assertFalse(v(4, 0, 0).insideBounds(box));
    assertFalse(v(0, -5, 0).insideBounds(box));
    assertFalse(v(0, 0, 6).insideBounds(box));
    assertFalse(c.insideBounds(null));
    xyz(Coordinates.createBarycenter(points), 1, 2, 1);
    assertThrows(
        IllegalArgumentException.class, () -> Coordinates.createBarycenter((Coordinates[]) null));
    assertTrue(Coordinates.createBarycenter().isNaN());
    xyz(a.centerC(b), 0, 2, 3);
    var q = new Coordinates(a);
    assertSame(q, q.center(b));
    xyz(q, 0, 2, 3);
    q.center(b, c);
    xyz(q, .5, 5, 1);
    for (double f : new double[] {-1, 0, .25, .5, 1, 1.5}) {
      assertSame(q, q.between(a, b, f));
      xyz(q, 2 - 4 * f, -4 + 12 * f, 1 + 4 * f);
    }
    xyz(a, 2, -4, 1);
    xyz(b, -2, 8, 5);
  }

  @Test
  void orderedRmsd() {
    var a = new Coordinates[] {v(1, 0, 0), v(0, 2, 0), v(0, 0, 3)};
    var b = new Coordinates[] {v(4, 0, 0), v(0, -2, 0)};
    assertEquals(sqrt(12.5), Coordinates.getRmsd(a, b));
    assertEquals(sqrt(12.5), Coordinates.getRmsd(b, a));
    assertEquals(3, Coordinates.getRmsd(a, b, 1));
    assertEquals(0, Coordinates.getRmsd(a, b, 0));
    assertEquals(0, Coordinates.getRmsd(a, a));
    assertThrows(IndexOutOfBoundsException.class, () -> Coordinates.getRmsd(a, b, 3));
  }

  @Test
  void comparisonAndFormat() {
    var o = new Coordinates();
    var near = v(0, 0, Math.nextDown(1e-6));
    assertTrue(o.equals(near));
    assertFalse(o.equals(v(0, 0, 1e-6)));
    assertFalse(o.equals(v(0.4e-6, 0.4e-6, 0.4e-6)));
    assertFalse(o.equals(null));
    assertFalse(o.equals("0"));
    assertEquals(-1, o.compareTo(near));
    assertEquals(1, o.compareTo(v(-1, 1, 1)));
    assertEquals(-1, o.compareTo(v(0, 1, -1)));
    assertEquals(0, o.compareTo(new Coordinates()));
    assertFalse(o.isNaN());
    assertTrue(v(Double.NaN, 0, 0).isNaN());
    assertTrue(v(0, Double.NaN, 0).isNaN());
    assertTrue(v(0, 0, Double.NaN).isNaN());
    var p = v(1.25, -2.5, 3);
    assertEquals("1.25 -2.50 3.00", p.toStringSpaceDelimited(Locale.US));
    assertEquals("1,25 -2,50 3,00", p.toStringSpaceDelimited(Locale.GERMANY));
    var formatted = p.toStringSpaceDelimited(Locale.getDefault(Locale.Category.FORMAT));
    assertEquals(formatted, p.toStringSpaceDelimited());
    assertEquals("[" + formatted.replace(" ", ", ") + "]", p.toString());
  }

  @Test
  void randomSupport() {
    for (int i = 0; i < 32; i++) {
      var p = Coordinates.random();
      for (double x : new double[] {p.x, p.y, p.z}) assertTrue(-1 <= x && x < 1);
    }
  }
}
