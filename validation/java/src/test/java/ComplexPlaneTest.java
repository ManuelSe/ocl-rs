import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.math.Complex;
import smile.math.matrix.JMatrix;

class ComplexPlaneTest {
  private static final boolean PIN = true;
  private static final double TOL = 5e-14;

  private static void value(double a, double b, Complex z) {
    assertEquals(a, z.re(), TOL);
    assertEquals(b, z.im(), TOL);
  }

  @Test
  void plane() {
    var z = new Complex(3, -4);
    assertEquals(5, z.abs());
    for (int a = -3; a <= 3; a++)
      for (int b = -3; b <= 3; b++) {
        var t = new Complex(a, b);
        value(a, -b, t.conjugate());
        value(3 + a, -4 + b, z.plus(t));
        value(3 - a, -4 - b, z.minus(t));
        value(3 * a + 4 * b, 3 * b - 4 * a, z.times(t));
        value(-2 * a, -2 * b, t.times(-2));
        if (a != 0 || b != 0) {
          double norm2 = a * a + b * b;
          value((3 * a - 4 * b) / norm2, (-4 * a - 3 * b) / norm2, z.div(t));
          value(a / norm2, -b / norm2, t.reciprocal());
          value(1, 0, t.times(t.reciprocal()));
        }
        value(a, b, t);
        value(3, -4, z);
      }
    for (int sign : new int[] {-1, 1}) {
      assertEquals(sign * Math.PI / 4, new Complex(2, 2 * sign).phase());
      assertEquals(sign * 3 * Math.PI / 4, new Complex(-2, 2 * sign).phase());
      assertEquals(sign * Math.PI, new Complex(-1, sign * 0.).phase());
    }
    assertEquals(String.format("%.4f - %.4fi", 3., 4.), z.toString());
    assertEquals(String.format("%.4f + %.4fi", 3., 4.), z.conjugate().toString());
    assertEquals(String.format("%.4f", 3.), new Complex(3, 0).toString());
    assertEquals(String.format("%.4fi", -4.), new Complex(0, -4).toString());
  }

  @Test
  void functions() {
    double l = Math.log(2);
    // exp(log 2)=2, cosh(log 2)=5/4, sinh(log 2)=3/4.
    value(0, 2, new Complex(l, Math.PI / 2).exp());
    for (int sign : new int[] {-1, 1}) {
      var z = new Complex(0, sign * l);
      value(0, sign * .75, z.sin());
      value(1.25, 0, z.cos());
      value(0, sign * .6, z.tan());
      for (int i = -4; i <= 4; i++) {
        var t = new Complex(i * Math.PI / 6, sign * l);
        value(1, 0, t.sin().times(t.sin()).plus(t.cos().times(t.cos())));
        value(1, 0, t.exp().times(t.times(-1).exp()));
      }
    }
  }

  @Test
  void eigenvectors() {
    // Eigenvalues of the real block triangle are 5 and 2 ± 3i.
    double[][] a = {{5, 4, -1}, {0, 2, -3}, {0, 3, 2}};
    var ev = new JMatrix(Arrays.stream(a).map(double[]::clone).toArray(double[][]::new)).eigen();
    var vectors = ev.getEigenVectors();
    assertArrayEquals(new double[] {5, 2, 2}, ev.getRealEigenValues(), TOL);
    assertArrayEquals(new double[] {0, 3, -3}, ev.getImagEigenValues(), TOL);
    var lambda = new Complex(2, 3);
    Complex[] v = new Complex[3];
    for (int i = 0; i < 3; i++) v[i] = new Complex(vectors.get(i, 1), vectors.get(i, 2));
    assertTrue(v[1].abs() > 0);
    for (int i = 0; i < 3; i++) {
      var entry = new Complex(0, 0);
      for (int j = 0; j < 3; j++) entry = entry.plus(v[j].times(a[i][j]));
      value(entry.re(), entry.im(), lambda.times(v[i]));
    }
  }

  @Test
  void keys() throws Exception {
    for (var z : List.of(new Complex(-1, 0), new Complex(0, 2), new Complex(0, 0))) {
      var other = z.im() == 0 ? z.conjugate() : new Complex(-0., 2);
      assertTrue(z.equals(other));
      assertTrue(other.equals(z));
      assertEquals(!PIN, z.hashCode() == other.hashCode());
      var map = new HashMap<Complex, String>();
      map.put(z, "entry");
      assertEquals(PIN ? null : "entry", map.get(other));
      map.put(other, "same");
      assertEquals(PIN ? 2 : 1, map.size());
      var buf = new ByteArrayOutputStream();
      try (var out = new ObjectOutputStream(buf)) {
        out.writeObject(other);
      }
      try (var in = new ObjectInputStream(new ByteArrayInputStream(buf.toByteArray()))) {
        var copy = (Complex) in.readObject();
        assertEquals(other, copy);
        assertEquals(Double.doubleToRawLongBits(other.im()), Double.doubleToRawLongBits(copy.im()));
        assertEquals(Double.doubleToRawLongBits(other.re()), Double.doubleToRawLongBits(copy.re()));
      }
      assertNotEquals(z, null);
      assertNotEquals(z, 0.);
    }
    var nan = new Complex(Double.NaN, 2);
    assertEquals(!PIN, nan.equals(nan));
    assertFalse(nan.equals(new Complex(Double.NaN, 2)));
  }
}
