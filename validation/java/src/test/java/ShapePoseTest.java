import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.PheSAAlignment.PheSAResult;
import com.actelion.research.chem.phesa.pharmacophore.pp.AcceptorPoint;
import com.actelion.research.chem.phesaflex.MathHelper;
import java.nio.BufferUnderflowException;
import java.util.*;
import org.junit.jupiter.api.Test;

class ShapePoseTest {
  private static final boolean PIN = true;

  private static Coordinates v(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static double[] xyz(Coordinates c) {
    return new double[] {c.x, c.y, c.z};
  }

  private static final double[][] AXES = {
    {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2.0 / 7, -3.0 / 7, 6.0 / 7}
  };

  private static Coordinates vector(double[] a) {
    return v(a[0], a[1], a[2]);
  }

  // Component of the skew matrix for e_k cross x.
  private static int skew(int i, int j, int k) {
    if (i == j || i == k || j == k) return 0;
    return (i + 1) % 3 == j ? -1 : 1;
  }

  private static double[][] matrix(double[] u, double theta) {
    var m = new double[3][3];
    MathHelper.getRotMatrix(vector(u), theta, m);
    return m;
  }

  private static void identity(double[][] r) {
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) assertEquals(i == j ? 1 : 0, r[i][j], 1e-12);
  }

  @Test
  void rotationControls() {
    for (var u : AXES) {
      var a = vector(u);
      identity(matrix(u, 0));
      for (double angle : new double[] {-Math.PI / 2, -.5, 0, .5, Math.PI / 2, Math.PI}) {
        double[][] f = new double[3][3], g = new double[3][3], p = new double[3][3];
        PheSAAlignment.getRotationMatrix(angle, a, f);
        PheSAAlignment.getRotationMatrix(-angle, a, g);
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) assertEquals(f[i][j], g[j][i], 1e-14);
        PheSAAlignment.multiplyMatrix(f, g, p);
        identity(p);
        PheSAAlignment.multiplyInverseMatrix(f, f, p);
        identity(p);
        // Rodrigues applied with a right-handed positive angle to (2,-1,4).
        double c = Math.cos(angle), s = Math.sin(angle), k = (2 * a.x - a.y + 4 * a.z) * (1 - c);
        double[] target = {
          2 * c + k * a.x + s * (4 * a.y + a.z),
          -c + k * a.y + s * (2 * a.z - 4 * a.x),
          4 * c + k * a.z + s * (-a.x - 2 * a.y)
        };
        assertArrayEquals(target, xyz(v(2, -1, 4).rotate(f)), 1e-12);
      }
    }
  }

  // phesamath-001
  @Test
  void rotationAndAxisDerivative() {
    for (var u : AXES)
      for (double theta :
          new double[] {
            -Math.PI,
            -Math.PI / 2,
            -1,
            -Math.PI / 4,
            -.25,
            0,
            .25,
            Math.PI / 4,
            1,
            Math.PI / 2,
            Math.PI,
            2 * Math.PI
          }) {
        var axis = vector(u);
        var m = matrix(u, theta);
        var dm = new Coordinates[3][3];
        MathHelper.getRotMatrixDerivative(axis, theta, dm);
        assertArrayEquals(u, xyz(axis));
        double s = PIN ? Math.asin(theta) : Math.sin(theta), c = Math.cos(theta);
        var reference = new double[3][3];
        PheSAAlignment.getRotationMatrix(theta, axis, reference);
        if (!PIN || theta == 0) {
          double[][] product = new double[3][3];
          PheSAAlignment.multiplyInverseMatrix(m, m, product);
          identity(product);
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) assertEquals(reference[j][i], m[i][j], 1e-14);
          assertArrayEquals(
              xyz(v(2, -1, 4).rotateC(axis, theta)), xyz(v(2, -1, 4).rotate(m)), 1e-12);
        }
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            double expected = c * (i == j ? 1 : 0) + (1 - c) * u[i] * u[j];
            for (int k = 0; k < 3; k++) {
              int sign = skew(i, j, k);
              if (sign != 0) expected += sign * s * u[k];
              double change =
                  (1 - c) * ((i == k ? u[j] : 0) + (j == k ? u[i] : 0))
                      + (sign == 0 ? 0 : sign * s);
              assertEquals(change, xyz(dm[i][j])[k], 1e-14);
            }
            assertEquals(expected, m[i][j], 1e-14);
          }
        // The three raw partials do not normalize the axis. Perturb the same polynomial extension.
        if (!PIN || Math.abs(theta) <= 1)
          for (int k = 0; k < 3; k++)
            for (double h : new double[] {0x1p-14, 0x1p-17}) {
              var hi = u.clone();
              var lo = u.clone();
              hi[k] += h;
              lo[k] -= h;
              var plus = matrix(hi, theta);
              var minus = matrix(lo, theta);
              for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                  assertEquals((plus[i][j] - minus[i][j]) / (2 * h), xyz(dm[i][j])[k], 2e-10);
            }
      }
    // The legacy sp2 Cartesian derivative calls both helpers. Its separate chain rule is
    // unresolved.
    var mol = new StereoMolecule();
    for (int z : new int[] {6, 6, 8}) mol.addAtom(z);
    mol.addBond(0, 1, 1);
    mol.addBond(1, 2, 2);
    mol.getAtomCoordinates(0).set(0, 1, 0);
    mol.getAtomCoordinates(2).set(1, 0, 0);
    for (int id : new int[] {1, 2}) {
      var a = new AcceptorPoint(mol, 2, List.of(1, 0), 0, id);
      var grad = new double[9];
      double angle = id == 1 ? Math.PI / 4 : -Math.PI / 4;
      a.getDirectionalityDerivativeCartesian(
          grad, new double[] {0, 1, 0, 0, 0, 0, 1, 0, 0}, v(1, 0, 0), 3);
      assertEquals(-(PIN ? Math.asin(angle) : Math.sin(angle)), grad[1], 1e-14);
      // Moving the neighbour along y keeps the rotation axis unchanged.
      for (double y : new double[] {1 - 1e-5, 1 + 1e-5, 1}) {
        mol.getAtomCoordinates(0).y = y;
        a.updateCoordinates(mol.getAtomCoordinates());
        assertEquals(Math.cos(angle), a.getDirectionality().x, 1e-14);
      }
      assertArrayEquals(
          new double[] {Math.cos(angle), -Math.sin(angle), 0}, xyz(a.getDirectionality()), 1e-14);
    }
  }

  private static StereoMolecule fragment() {
    var m = new StereoMolecule();
    m.addAtom(8);
    m.addAtom(1);
    m.addBond(0, 1, 1);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    m.getAtomCoordinates(0).set(2, -1, 0);
    m.getAtomCoordinates(1).set(2, -1, 1);
    return m;
  }

  private static double[] components(Quaternion q) {
    return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()};
  }

  private static void rotate(double w, double x, double y, double z, boolean legacy) {
    var q = new Quaternion(0, 0, 0, 0);
    q.setQ0(w);
    q.setQ1(x);
    q.setQ2(y);
    q.setQ3(z);
    var m = fragment();
    var conf = new Conformer(m);
    double[] shift = {1, -3, 5};
    PheSAAlignment.rotateMol(m, q, shift);
    PheSAAlignment.rotateMol(conf, q, shift);
    assertArrayEquals(new double[] {w, x, y, z}, components(q));
    assertArrayEquals(new double[] {1, -3, 5}, shift);
    double norm = w * w + x * x + y * y + z * z;
    for (int atom = 0; atom < 2; atom++) {
      // The rotation of (2,-1,atom) by q p q* / |q|^2.
      double k = 2 * (2 * x - y + atom * z);
      double d = (legacy ? 1 : norm) - 2 * (x * x + y * y + z * z);
      double[] target = {
        1 + (2 * d + x * k + 2 * w * (y * atom + z)) / norm,
        -3 + (-d + y * k + 2 * w * (2 * z - x * atom)) / norm,
        5 + (atom * d + z * k + 2 * w * (-x - 2 * y)) / norm
      };
      assertArrayEquals(target, xyz(m.getAtomCoordinates(atom)), 1e-12);
      assertArrayEquals(target, xyz(conf.getCoordinates(atom)), 1e-12);
    }
  }

  @Test
  void moleculeControls() {
    assertEquals("1.0 2.0 3.0 4.0", new Quaternion(1, 2, 3, 4).toString());
    rotate(1, 0, 0, 0, false);
    rotate(0, 1, 0, 0, false);
    rotate(.5, .5, .5, .5, false);
    var m = fragment();
    var c = new Conformer(m);
    double[][] r = {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}};
    PheSAAlignment.rotateMol(m, r);
    PheSAAlignment.rotateMol(c, r);
    PheSAAlignment.translateMol(m, new double[] {1, -3, 5});
    for (int i = 0; i < 2; i++) {
      assertArrayEquals(new double[] {1, 2, i}, xyz(c.getCoordinates(i)));
      assertArrayEquals(new double[] {2, -1, 5 + i}, xyz(m.getAtomCoordinates(i)));
    }
    for (double w :
        new double[] {0, 1e-240, Double.MAX_VALUE, Double.NaN, Double.POSITIVE_INFINITY}) {
      var q = new Quaternion(w, 0, 0, 0);
      m = fragment();
      c = new Conformer(m);
      PheSAAlignment.rotateMol(m, q, new double[3]);
      PheSAAlignment.rotateMol(c, q, new double[3]);
      double[] expected =
          w == Double.MAX_VALUE
              ? new double[3]
              : Double.isFinite(w)
                  ? new double[] {Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN}
                  : new double[] {Double.NaN, Double.NaN, Double.NaN};
      assertArrayEquals(expected, xyz(m.getAtomCoordinates(0)));
      assertArrayEquals(expected, xyz(c.getCoordinates(0)));
    }
  }

  // phesamath-002
  @Test
  void scaledQuaternions() {
    for (double scale : new double[] {-4, -1, -.125, .125, 1, 4}) {
      rotate(2 * scale, 0, 0, 0, PIN);
      rotate(scale, 0, 0, scale, PIN);
      rotate(2 * scale, -scale, 3 * scale, 4 * scale, PIN);
    }
    var random = new Random(179);
    for (int i = 0; i < 1024; i++) {
      double w = (1 + random.nextInt(16)) / 8.0;
      double x = (random.nextInt(33) - 16) / 8.0;
      double y = (random.nextInt(33) - 16) / 8.0;
      double z = (random.nextInt(33) - 16) / 8.0;
      rotate(w, x, y, z, PIN);
    }
  }

  @Test
  void centeredFit() {
    var ref = fragment();
    ref.translate(-2, 1, 0);
    var alignment = new PheSAAlignment(ref, new StereoMolecule(ref));
    var transform = new TransformationSequence();
    var score = alignment.findAlignment(new double[1][6], transform);
    assertArrayEquals(new double[] {1, 1, 1, 0}, score, 1e-12);
    var p = v(2, 3, 4);
    transform.apply(p);
    assertArrayEquals(new double[] {2, 3, 4}, xyz(p), 1e-12);
  }

  private static byte[] bytes(long... bits) {
    byte[] result = new byte[8 * bits.length];
    for (int i = 0; i < bits.length; i++)
      for (int b = 0; b < 8; b++) result[8 * i + b] = (byte) (bits[i] >>> (56 - 8 * b));
    return result;
  }

  @Test
  void binaryFields() {
    int[] ints = {0, 1, -1, 0x12345678, Integer.MIN_VALUE, Integer.MAX_VALUE};
    byte[] all = new byte[ints.length * 4];
    for (int i = 0; i < ints.length; i++) {
      var data = Arrays.copyOfRange(bytes(ints[i]), 4, 8);
      assertArrayEquals(data, EncodeFunctions.intToByteArray(ints[i]));
      assertEquals(ints[i], EncodeFunctions.byteArrayToInt(data));
      System.arraycopy(data, 0, all, 4 * i, 4);
    }
    assertArrayEquals(all, EncodeFunctions.intArrayToByteArray(ints));
    assertArrayEquals(
        ints, EncodeFunctions.byteArrayToIntArray(Arrays.copyOf(all, all.length + 1)));
    long[] bits = {
      0L, 1L, Long.MIN_VALUE, 0x3ff0000000000000L, 0x7ff0000000000000L, 0x7ff8000000000042L
    };
    double[] values = Arrays.stream(bits).mapToDouble(Double::longBitsToDouble).toArray();
    assertArrayEquals(bytes(bits), EncodeFunctions.doubleArrayToByteArray(values));
    var decoded =
        EncodeFunctions.byteArrayToDoubleArray(Arrays.copyOf(bytes(bits), 8 * bits.length + 1));
    for (int i = 0; i < bits.length; i++) {
      assertArrayEquals(bytes(bits[i]), EncodeFunctions.doubleToByteArray(values[i]));
      assertEquals(bits[i], Double.doubleToRawLongBits(decoded[i]));
      assertEquals(
          bits[i], Double.doubleToRawLongBits(EncodeFunctions.byteArrayToDouble(bytes(bits[i]))));
    }
    assertThrows(BufferUnderflowException.class, () -> EncodeFunctions.byteArrayToInt(new byte[3]));
    assertThrows(
        BufferUnderflowException.class, () -> EncodeFunctions.byteArrayToDouble(new byte[7]));
  }

  private static StereoMolecule tetra(boolean fit) {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 9, 17, 35, 53}) m.addAtom(z);
    for (int i = 1; i < 5; i++) m.addBond(0, i, 1);
    if (fit) m.setAtomMass(0, 13);
    int i = 0;
    for (int[] a : new int[][] {{3, -1, 2}, {4, 0, 3}, {4, -2, 1}, {2, 0, 1}, {2, -2, 3}}) {
      int x = a[0], y = a[1], z = a[2];
      m.getAtomCoordinates(i++).set(fit ? v(y + 2, 1 - x, z - 2) : v(x, y, z));
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void checkPose(StereoMolecule expected, StereoMolecule actual) {
    assertEquals(expected.getIDCode(), actual.getIDCode());
    assertEquals(5, actual.getAllAtoms());
    for (int i = 0; i < 5; i++) {
      int j = 0;
      while (actual.getAtomicNo(j) != expected.getAtomicNo(i)) j++;
      assertEquals(expected.getAtomMass(i), actual.getAtomMass(j));
      assertArrayEquals(
          xyz(expected.getAtomCoordinates(i)), xyz(actual.getAtomCoordinates(j)), .056);
      if (i > 0)
        assertEquals(
            Math.sqrt(3),
            actual
                .getAtomCoordinates(j)
                .distance(actual.getAtomCoordinates(actual.getConnAtom(j, 0))),
            .0004);
    }
  }

  @Test
  void resultRoundTrip() {
    var ref = tetra(false);
    var fit = tetra(true);
    var input = new SmilesParser().parseMolecule("N");
    var r = new PheSAResult(ref, ref, fit, .625);
    assertSame(ref, r.getRefMol());
    assertSame(fit, r.getFitMol());
    assertArrayEquals(new double[4], r.getContributions());
    r.setFitInput(input);
    double[] contributions = {.625, .5, .75, -0.0};
    r.setContributions(contributions);
    String saved = r.encode();
    var parts = saved.split(";", -1);
    assertEquals(7, parts.length);
    assertEquals(input.getIDCode(), parts[6]);
    assertEquals(ref.getIDCode(), parts[0]);
    assertEquals(fit.getIDCode(), parts[2]);
    assertArrayEquals(bytes(0x3fe4000000000000L), Base64.getDecoder().decode(parts[4]));
    assertArrayEquals(
        bytes(0x3fe4000000000000L, 0x3fe0000000000000L, 0x3fe8000000000000L, Long.MIN_VALUE),
        Base64.getDecoder().decode(parts[5]));
    var copy = PheSAResult.decode(saved);
    assertEquals(.625, copy.getSim());
    assertArrayEquals(contributions, copy.getContributions());
    assertEquals(0, r.compareTo(copy));
    assertTrue(r.compareTo(new PheSAResult(ref, ref, fit, .5)) > 0);
    assertEquals(input.getIDCode(), copy.encode().split(";")[6]);
    checkPose(ref, copy.getRefMol());
    checkPose(fit, copy.getFitMol());
    parts[4] = "%";
    assertThrows(IllegalArgumentException.class, () -> PheSAResult.decode(String.join(";", parts)));
  }
}
