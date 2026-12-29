import static org.junit.jupiter.api.Assertions.*;
import static org.objectweb.asm.Opcodes.*;

import java.lang.reflect.Array;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.objectweb.asm.*;
import smile.sort.QuickSelect;
import smile.sort.QuickSort;

class PairedOrderTest {
  private static final boolean PIN = true;

  private record Tag(int index) {}

  private static void check(int[] source, int n, Object keys, Object labels) {
    int[] expected = source.clone();
    Arrays.sort(expected, 0, n);
    boolean[] used = new boolean[source.length];
    for (int j = 0; j < source.length; j++) {
      Object label = Array.get(labels, j);
      int k = label instanceof Tag tag ? tag.index() : ((Number) label).intValue();
      assertFalse(used[k]);
      used[k] = true;
      if (j >= n) assertEquals(j, k);
      double key = ((Number) Array.get(keys, j)).doubleValue();
      assertEquals(expected[j], key);
      assertEquals(source[k], key);
    }
  }

  @Test
  void pairs() {
    int[] source = {-3, 4, 0, 2, -3, 2, 1, 0, 8, 1, -4, 5, -7, 14, -8, 14, -8, -9, 2};
    for (int n = 0; n <= source.length; n++) {
      int[] order = IntStream.range(0, source.length).toArray();
      double[] doubles = Arrays.stream(source).asDoubleStream().toArray();
      Integer[] boxed = Arrays.stream(source).boxed().toArray(Integer[]::new);
      Tag[] tag = Arrays.stream(order).mapToObj(Tag::new).toArray(Tag[]::new);
      double[] did = Arrays.stream(order).asDoubleStream().toArray();
      float[] fid = new float[source.length], floats = fid.clone();
      for (int i : order) {
        fid[i] = i;
        floats[i] = source[i];
      }
      int[] a = source.clone(), id;
      double[] d = doubles.clone(), ds;
      float[] f = floats.clone(), fs;
      Integer[] b = boxed.clone();
      Tag[] t;
      if (n == source.length) {
        check(source, n, a, QuickSort.sort(a));
        check(source, n, d, QuickSort.sort(d));
        check(source, n, f, QuickSort.sort(f));
        check(source, n, b, QuickSort.sort(b));
        QuickSort.sort(a = source.clone(), id = order.clone());
        check(source, n, a, id);
        QuickSort.sort(a = source.clone(), t = tag.clone());
        check(source, n, a, t);
        QuickSort.sort(d = doubles.clone(), id = order.clone());
        check(source, n, d, id);
        QuickSort.sort(d = doubles.clone(), ds = did.clone());
        check(source, n, d, ds);
        QuickSort.sort(d = doubles.clone(), t = tag.clone());
        check(source, n, d, t);
        QuickSort.sort(f = floats.clone(), id = order.clone());
        check(source, n, f, id);
        QuickSort.sort(f = floats.clone(), fs = fid.clone());
        check(source, n, f, fs);
        QuickSort.sort(f = floats.clone(), t = tag.clone());
        check(source, n, f, t);
        QuickSort.sort(b = boxed.clone(), id = order.clone());
        check(source, n, b, id);
        QuickSort.sort(b = boxed.clone(), t = tag.clone());
        check(source, n, b, t);
      }
      QuickSort.sort(a = source.clone(), id = order.clone(), n);
      check(source, n, a, id);
      QuickSort.sort(a = source.clone(), t = tag.clone(), n);
      check(source, n, a, t);
      QuickSort.sort(d = doubles.clone(), id = order.clone(), n);
      check(source, n, d, id);
      QuickSort.sort(d = doubles.clone(), ds = did.clone(), n);
      check(source, n, d, ds);
      QuickSort.sort(d = doubles.clone(), t = tag.clone(), n);
      check(source, n, d, t);
      QuickSort.sort(f = floats.clone(), id = order.clone(), n);
      check(source, n, f, id);
      QuickSort.sort(f = floats.clone(), fs = fid.clone(), n);
      check(source, n, f, fs);
      QuickSort.sort(f = floats.clone(), t = tag.clone(), n);
      check(source, n, f, t);
      QuickSort.sort(b = boxed.clone(), id = order.clone(), n);
      check(source, n, b, id);
      QuickSort.sort(b = boxed.clone(), t = tag.clone(), n);
      check(source, n, b, t);
      Comparator<Tag> descending = (u, v) -> source[v.index()] - source[u.index()];
      QuickSort.sort(t = tag.clone(), id = order.clone(), n, descending);
      var expected = source.clone();
      Arrays.sort(expected, 0, n);
      boolean[] seen = new boolean[tag.length];
      for (int i : order) {
        assertSame(tag[id[i]], t[i]);
        assertFalse(seen[id[i]]);
        seen[id[i]] = true;
        if (i < n) assertEquals(expected[n - 1 - i], source[id[i]]);
        else assertEquals(i, id[i]);
      }
    }
  }

  @Test
  void ranks() {
    int[] source = {-3, 4, 0, 2, -3, 2, 1, 0, 8, 1, -4, 5, -7, 14, -8, 14, -8, -9, 2};
    for (int len = 1; len <= source.length; len++) {
      int[] a = Arrays.copyOf(source, len);
      double[] d = Arrays.stream(a).asDoubleStream().toArray();
      float[] f = new float[len];
      for (int i = 0; i < len; i++) f[i] = a[i];
      Integer[] b = Arrays.stream(a).boxed().toArray(Integer[]::new);
      int[] sorted = a.clone();
      Arrays.sort(sorted);
      assertEquals(sorted[len / 4], QuickSelect.q1(a));
      assertEquals(sorted[len / 4], QuickSelect.q1(f));
      assertEquals(sorted[len / 4], QuickSelect.q1(d));
      assertEquals(sorted[len / 4], QuickSelect.q1(b));
      assertEquals(sorted[len / 2], QuickSelect.median(a));
      assertEquals(sorted[len / 2], QuickSelect.median(f));
      assertEquals(sorted[len / 2], QuickSelect.median(d));
      assertEquals(sorted[len / 2], QuickSelect.median(b));
      for (int k = 0; k < len; k++) {
        int[] copy = a.clone();
        assertEquals(sorted[k], QuickSelect.select(copy, k));
        assertEquals(sorted[k], copy[k]);
        for (int i = 0; i < len; i++) assertTrue(i < k ? copy[i] <= copy[k] : copy[i] >= copy[k]);
        Arrays.sort(copy);
        assertArrayEquals(sorted, copy);
      }
    }
  }

  @Test
  void columnOrders() {
    double[][] x = {
      {4, -1}, {-2, +0.0}, {4, -0.0}, {0, -4}, {2, 1}, {-8, 3}, {-3, 2}, {1, 2}, {5, -5}
    };
    double[][] original = Arrays.stream(x).map(double[]::clone).toArray(double[][]::new);
    int[][] order = smile.math.Math.sort(x);
    assertArrayEquals(original, x);
    for (int j = 0; j < 2; j++) {
      double[] col = new double[x.length];
      for (int i = 0; i < x.length; i++) col[i] = x[i][j];
      int[] index = QuickSort.sort(col);
      assertEquals(x.length, Arrays.stream(order[j]).distinct().count());
      for (int i = 0; i < x.length; i++) assertTrue(x[order[j][i]][j] == col[i]);
      assertEquals(x.length, Arrays.stream(index).distinct().count());
      for (int i = 0; i < x.length; i++) {
        assertEquals(
            Double.doubleToRawLongBits(x[index[i]][j]), Double.doubleToRawLongBits(col[i]));
        if (i > 0) assertTrue(col[i - 1] <= col[i]);
      }
    }
  }

  // Seed just the lower partition bound and stop at the first pivot swap.
  // The candidate's compiled midpoint expression runs unchanged.
  private static class Probe extends ClassLoader {
    Class<?> load(int lower) throws Exception {
      try (var bytes = QuickSort.class.getResourceAsStream("/smile/sort/QuickSort.class")) {
        var reader = new ClassReader(bytes);
        var writer = new ClassWriter(ClassWriter.COMPUTE_FRAMES);
        reader.accept(
            new ClassVisitor(ASM9, writer) {
              @Override
              public MethodVisitor visitMethod(
                  int access, String name, String desc, String signature, String[] exceptions) {
                int parameters = Type.getArgumentTypes(desc).length;
                if (!name.equals("sort") || parameters < 3) return null;
                var out =
                    super.visitMethod(access, name, desc.replace(")V", ")I"), null, exceptions);
                return new MethodVisitor(ASM9, out) {
                  boolean initial = true;

                  @Override
                  public void visitVarInsn(int op, int slot) {
                    if (initial && op == ISTORE && slot == parameters + 1) {
                      initial = false;
                      super.visitInsn(POP);
                      super.visitLdcInsn(lower);
                    }
                    super.visitVarInsn(op, slot);
                  }

                  @Override
                  public void visitInsn(int op) {
                    if (op == RETURN) {
                      super.visitInsn(ICONST_M1);
                      super.visitInsn(IRETURN);
                    } else super.visitInsn(op);
                  }

                  @Override
                  public void visitMethodInsn(
                      int op, String owner, String call, String type, boolean itf) {
                    if (call.equals("swap")) {
                      super.visitInsn(POP);
                      super.visitInsn(IRETURN);
                    } else super.visitMethodInsn(op, owner, call, type, itf);
                  }
                };
              }
            },
            ClassReader.SKIP_FRAMES);
        byte[] code = writer.toByteArray();
        return defineClass(null, code, 0, code.length);
      }
    }
  }

  @Test
  void pivot() throws Exception {
    // Exercise the unmodified partition on the first bounded interval before probing large indices.
    int[] keys = IntStream.range(0, 19).map(i -> 18 - i).toArray();
    int[] original = keys.clone(), order = IntStream.range(0, keys.length).toArray();
    QuickSort.sort(keys, order, keys.length);
    check(original, keys.length, keys, order);
    for (int[] bounds :
        new int[][] {
          {0, 19},
          {7, 18},
          {750000001, 1500000000},
          {1073741820, 1073741828},
          {1073741821, 1073741829},
          {Integer.MAX_VALUE - 16, Integer.MAX_VALUE - 8}
        }) {
      int lower = bounds[0], n = bounds[1], called = 0;
      int expected = lower + (n - 1 - lower) / 2;
      for (var method : new Probe().load(lower).getDeclaredMethods()) {
        Class<?>[] types = method.getParameterTypes();
        Object[] args = new Object[types.length];
        for (int i = 0; i < 2; i++) args[i] = Array.newInstance(types[i].getComponentType(), 0);
        args[2] = n;
        int mid = (int) method.invoke(null, args);
        assertEquals(
            PIN && (long) lower + n - 1 > Integer.MAX_VALUE
                ? expected + Integer.MIN_VALUE
                : expected,
            mid);
        called++;
      }
      assertEquals(11, called);
    }
  }
}
