import static org.junit.jupiter.api.Assertions.*;

import java.lang.reflect.InvocationHandler;
import java.lang.reflect.Proxy;
import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class MatrixElementTest {
  private static final double[][] A = {{8, -6, 4}, {-2, 12, -16}}, B = {{2, 3, -2}, {-1, -4, 8}};
  // Computed by hand, in ADD, SUBTRACT, MULTIPLY, DIVIDE order.
  private static final double[][][] MATRIX = {
    {{10, -3, 2}, {-3, 8, -8}},
    {{6, -9, 6}, {-1, 16, -24}},
    {{16, -18, -8}, {2, -48, -128}},
    {{4, -2, -2}, {2, -3, -2}}
  };
  private static final double[][][] SCALAR = {
    {{10, -4, 6}, {0, 14, -14}},
    {{6, -8, 2}, {-4, 10, -18}},
    {{16, -12, 8}, {-4, 24, -32}},
    {{4, -3, 2}, {-1, 6, -8}}
  };

  private static void check(double[][] expected, Matrix actual) {
    assertEquals(expected.length, actual.nrows());
    assertEquals(expected[0].length, actual.ncols());
    for (int i = 0; i < expected.length; i++)
      for (int j = 0; j < expected[i].length; j++) assertEquals(expected[i][j], actual.get(i, j));
  }

  // Exercise the public default methods and JMatrix's generic input paths with the same storage.
  private static DenseMatrix defaults(JMatrix m) {
    return (DenseMatrix)
        Proxy.newProxyInstance(
            DenseMatrix.class.getClassLoader(),
            new Class<?>[] {DenseMatrix.class},
            (proxy, method, args) ->
                method.isDefault()
                    ? InvocationHandler.invokeDefault(proxy, method, args)
                    : method.invoke(m, args));
  }

  @Test
  void storage() {
    double[][] input = {{1, 3, 5}, {2, 4, 6}};
    JMatrix j = new JMatrix(input);
    input[1][2] = 90;
    assertEquals(6, j.get(1, 2));
    assertEquals(2, j.nrows());
    assertEquals(3, j.ncols());
    assertEquals(2, j.ld());
    assertArrayEquals(new double[] {1, 2, 3, 4, 5, 6}, j.data());
    DenseMatrix d = new JMatrix(2, 3, j.data());
    assertSame(j.data(), d.data());
    assertEquals(2, d.ld());
    d.array()[0][0] = -1;
    assertEquals(1, d.apply(0, 0));
    assertEquals(10, d.set(1, 2, 10));
    assertEquals(10, j.get(1, 2));
    assertEquals(6, d.set(1, 2, 6));
    assertEquals(9, d.update(0, 1, 9));
    assertEquals(9, j.get(0, 1));
    var copy = j.copy();
    var transposed = j.transpose();
    assertEquals(3, j.set(0, 1, 3));
    assertEquals(9, copy.get(0, 1));
    assertEquals(9, transposed.get(1, 0));
    assertNotSame(j.data(), d.copy().data());
    double[] vector = {-2, 7};
    var col = new JMatrix(vector);
    assertSame(vector, col.data());
    assertEquals(8, col.add(1, 0, 1));
    assertEquals(6, col.sub(1, 0, 2));
    assertEquals(-18, col.mul(1, 0, -3));
    assertEquals(-9, col.div(1, 0, 2));
    assertArrayEquals(new double[] {-2, -9}, vector);
    assertEquals(6, d.add(1, 1, 2));
    assertEquals(4, d.sub(1, 1, 2));
    assertEquals(12, d.mul(1, 1, 3));
    assertEquals(4, d.div(1, 1, 3));
    check(new double[][] {{1, 3, 5}, {2, 4, 6}}, d);
  }

  @Test
  void concreteOperations() {
    for (int op = 0; op < 4; op++) {
      JMatrix a = new JMatrix(A), b = new JMatrix(B), z = new JMatrix(2, 3, 91);
      JMatrix m =
          switch (op) {
            case 0 -> a.add(b, z);
            case 1 -> a.sub(b, z);
            case 2 -> a.mul(b, z);
            default -> a.div(b, z);
          };
      assertSame(z, m);
      check(MATRIX[op], z);
      JMatrix s =
          switch (op) {
            case 0 -> a.add(2, z);
            case 1 -> a.sub(2, z);
            case 2 -> a.mul(2, z);
            default -> a.div(2, z);
          };
      assertSame(z, s);
      check(SCALAR[op], z);
      check(A, a);
      check(B, b);
      var copy = a.copy();
      assertSame(
          copy,
          switch (op) {
            case 0 -> copy.add(b);
            case 1 -> copy.sub(b);
            case 2 -> copy.mul(b);
            default -> copy.div(b);
          });
      check(MATRIX[op], copy);
      assertSame(
          a,
          switch (op) {
            case 0 -> a.add(2);
            case 1 -> a.sub(2);
            case 2 -> a.mul(2);
            default -> a.div(2);
          });
      check(SCALAR[op], a);
      check(B, b);
    }
  }

  private static DenseMatrix binary(int op, DenseMatrix a, DenseMatrix b, DenseMatrix c) {
    return switch (op) {
      case 0 -> a.add(b, c);
      case 1 -> a.sub(b, c);
      case 2 -> a.mul(b, c);
      default -> a.div(b, c);
    };
  }

  private static DenseMatrix unary(int op, DenseMatrix a, DenseMatrix c) {
    return switch (op) {
      case 0 -> a.add(2, c);
      case 1 -> a.sub(2, c);
      case 2 -> a.mul(2, c);
      default -> a.div(2, c);
    };
  }

  private static DenseMatrix operand(double[][] data, boolean generic) {
    JMatrix a = new JMatrix(data);
    return generic ? defaults(a) : a;
  }

  @Test
  void interfaceOperations() {
    for (int mode = 0; mode < 3; mode++)
      for (int op = 0; op < 4; op++) {
        // Native operands, mixed operands and default interface arithmetic.
        DenseMatrix a = operand(A, mode == 2), b = operand(B, mode > 0), z = operand(B, mode > 0);
        assertSame(z, binary(op, a, b, z));
        check(MATRIX[op], z);
        assertSame(z, unary(op, a, z));
        check(SCALAR[op], z);
        check(A, a);
        check(B, b);
        assertSame(
            a,
            switch (op) {
              case 0 -> a.add(b);
              case 1 -> a.sub(b);
              case 2 -> a.mul(b);
              default -> a.div(b);
            });
        check(MATRIX[op], a);
        check(B, b);
        DenseMatrix x = operand(A, mode == 2);
        assertSame(
            x,
            switch (op) {
              case 0 -> x.add(2);
              case 1 -> x.sub(2);
              case 2 -> x.mul(2);
              default -> x.div(2);
            });
        check(SCALAR[op], x);
      }
  }

  @Test
  void destinations() {
    for (int op = 0; op < 4; op++) {
      JMatrix a = new JMatrix(A), b = new JMatrix(B);
      // A distinct destination object can share the right-hand input's backing array.
      var shared = new JMatrix(2, 3, b.data());
      assertSame(shared, binary(op, a, b, shared));
      check(MATRIX[op], b);
      check(A, a);
      assertSame(a, binary(op, a, new JMatrix(B), a));
      check(MATRIX[op], a);
      var x = new JMatrix(A);
      assertSame(x, unary(op, x, x));
      check(SCALAR[op], x);
    }
  }

  @Test
  void rejectedShapes() {
    for (boolean generic : new boolean[] {false, true})
      for (int op = 0; op < 4; op++) {
        final int i = op;
        JMatrix a = new JMatrix(A);
        DenseMatrix b = operand(B, generic),
            bad = operand(new double[][] {{1, 2}, {3, 4}, {5, 6}}, generic);
        assertThrows(IllegalArgumentException.class, () -> binary(i, a, bad, b));
        assertThrows(
            IllegalArgumentException.class,
            () -> {
              switch (i) {
                case 0 -> a.add(bad);
                case 1 -> a.sub(bad);
                case 2 -> a.mul(bad);
                default -> a.div(bad);
              }
            });
        assertThrows(
            IllegalArgumentException.class,
            () -> {
              switch (i) {
                case 0 -> a.add(b, bad);
                case 1 -> a.sub(b, bad);
                case 2 -> a.mul(b, bad);
                default -> a.div(b, bad);
              }
            });
        assertThrows(
            IllegalArgumentException.class,
            () -> {
              switch (i) {
                case 0 -> a.add(2, bad);
                case 1 -> a.sub(2, bad);
                case 2 -> a.mul(2, bad);
                default -> a.div(2, bad);
              }
            });
        check(A, a);
        check(B, b);
        check(new double[][] {{1, 2}, {3, 4}, {5, 6}}, bad);
      }
  }

  @Test
  void ieeeOperations() {
    var v = new JMatrix(new double[] {0, 2, -2, -0.0});
    v.div(new JMatrix(new double[] {0, -0.0, -0.0, 2}));
    assertArrayEquals(
        new double[] {Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, -0.0},
        v.data());
    assertSame(v, v.replaceNaN(17));
    assertEquals(17, v.get(0, 0));
    for (boolean generic : new boolean[] {false, true}) {
      var m = operand(new double[][] {{Double.NaN, -0.0, 4}}, generic);
      assertTrue(Double.isNaN(m.sum()));
      assertSame(m, m.replaceNaN(-1));
      assertEquals(3, m.sum());
      assertEquals(-0.0, m.get(0, 1));
    }
  }

  @Test
  void statistics() {
    JMatrix j = new JMatrix(A);
    DenseMatrix d = j;
    assertArrayEquals(new double[] {6, -6}, d.rowSums());
    assertArrayEquals(new double[] {2, -2}, d.rowMeans());
    assertArrayEquals(new double[] {6, 6, -12}, d.colSums());
    assertArrayEquals(new double[] {3, 3, -6}, d.colMeans());
    assertEquals(0, j.sum());
    assertArrayEquals(new double[] {8, 12}, d.diag());
    assertEquals(20, d.trace());
    assertEquals(20, d.norm1());
    assertEquals(30, d.normInf());
    assertEquals(13, Matrix.newInstance(new double[][] {{3, -4, 0}, {0, 0, 12}}).normFro());
    assertArrayEquals(d.colMeans(), d.transpose().rowMeans());
    assertArrayEquals(d.rowSums(), d.transpose().colSums());
  }
}
