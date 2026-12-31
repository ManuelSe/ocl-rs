import static com.actelion.research.calc.SelfOrganizedMap.*;

import com.actelion.research.calc.*;
import java.awt.Point;
import java.io.*;
import java.util.*;
import java.util.concurrent.*;

public class SomScoring {
  static final int SIZE = 25;
  static int total, missing, overrun, restored, exact;

  static String row(boolean binary, int i) {
    if (binary) return "0".repeat(i / 4) + (8 >> (i % 4)) + "0".repeat(127 - i / 4);
    String[] vector = new String[SIZE];
    Arrays.fill(vector, "0");
    vector[i] = "1";
    return String.join("\t", vector);
  }

  static String grid(boolean binary, int w, int h, int mode) {
    StringBuilder s = new StringBuilder();
    s.append("<width=\"" + w + "\">\n<height=\"" + h + "\">\n<creationMode=\"" + mode + "\">\n");
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++)
        s.append("<reference[" + x + "][" + y + "]=\"" + row(binary, y * w + x) + "\">\n");
    if (binary) {
      s.append("<keyFrequency=\"");
      for (int i = 0; i < 512; i++) {
        if (i > 0) s.append('\t');
        s.append(i < w * h ? 1.0 / (w * h) : 0.0);
      }
      s.append("\">\n");
    } else {
      s.append("<meanParameter=\"0" + "\t0".repeat(SIZE - 1) + "\">\n");
      s.append("<standardDeviation=\"1" + "\t1".repeat(SIZE - 1) + "\">\n");
    }
    return s.toString();
  }

  static Object query(boolean binary, int i, boolean same) {
    if (binary) {
      int[] v = new int[16];
      v[0] = Integer.MIN_VALUE >>> i;
      if (!same) v[15] = 1;
      return v;
    }
    double[] v = new double[SIZE];
    v[i] = same ? 1 : 2;
    return v;
  }

  // All nonwinning distances are equal. A nonzero displacement needs a single
  // neighbour on one side, so only a clipped endpoint of a nontrivial axis moves.
  static double expected(int pos, int length, boolean wrap, double offset) {
    return wrap || length == 1 ? pos : pos == 0 ? offset : pos == length - 1 ? pos - offset : pos;
  }

  static void check(boolean condition) {
    if (!condition) throw new AssertionError(total);
  }

  static void score(SelfOrganizedMap m, boolean binary, int w, int h, int mode) throws Exception {
    boolean wrap = (mode & cModeTopologyUnlimited) != 0;
    m.read(new BufferedReader(new StringReader(grid(binary, w, h, mode))));
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++)
        for (boolean same : new boolean[] {false, true}) {
          total++;
          Object q = query(binary, x + w * y, same);
          Point target = new Point(x, y);
          check(target.equals(m.findBestMatchLocation(q)));
          try {
            check(target.equals(m.findBestMatchLocationQuickly(q)));
            restored++;
          } catch (NullPointerException e) {
            missing++;
          }
          double offset = same ? 0 : binary ? Math.sqrt(0.5) / 2 : 0.5 / Math.pow(5, 0.25);
          double score = same ? 0 : Math.sqrt(binary ? 0.5 : 0.2);
          try {
            double[] a = m.findExactMatchLocation(q);
            check(Math.abs(a[0] - expected(x, w, wrap, offset)) < 1e-14);
            check(Math.abs(a[1] - expected(y, h, wrap, offset)) < 1e-14);
            check(Math.abs(a[2] - score) < 1e-14);
            exact++;
          } catch (ArrayIndexOutOfBoundsException e) {
            check(!same && !wrap && (w == 1 || h == 1));
            overrun++;
          }
        }
  }

  static void stop(SelfOrganizedMap m) throws Exception {
    var field = SelfOrganizedMap.class.getDeclaredField("mExecutor");
    check(field.trySetAccessible());
    var pool = (ExecutorService) field.get(m);
    if (pool != null) {
      pool.shutdownNow();
      check(pool.awaitTermination(5, TimeUnit.SECONDS));
    }
  }

  static void grids(String[] args) throws Exception {
    for (boolean binary : new boolean[] {false, true}) {
      SelfOrganizedMap m = binary ? new BinarySOM() : new VectorSOM();
      m.setVerbose(false);
      try {
        for (int width = 1; width <= 5; width++)
          for (int height = 1; height <= 5; height++)
            for (int kernel = 0; kernel < 3; kernel++)
              for (int topology : new int[] {0, 8})
                for (int fast : new int[] {0, 32})
                  score(m, binary, width, height, kernel | topology | fast);
      } finally {
        stop(m);
      }
    }
    check(total == 10800 && missing + restored == total && exact + overrun == total);
    System.out.printf(
        Locale.ROOT,
        "total=%d quick=%d npe=%d exact=%d overrun=%d%n",
        total,
        restored,
        missing,
        exact,
        overrun);
  }

  static final class Seeded extends VectorSOM {
    int seed;

    Seeded(int w, int h, int mode) {
      super(w, h, mode);
      setParameterCount(1);
      setVerbose(false);
      setController(
          new SOMController() {
            public int getInputVectorCount() {
              return 2;
            }

            public Object getInputVector(int row) {
              return new double[] {row == 0 ? -1 : 1};
            }
          });
    }

    protected Object getRandomVector() {
      return new double[] {10 + (++seed)};
    }
  }

  static void training(String[] args) throws Exception {
    int calls = 0, quick = 0, overrun = 0, count = 0, invalid = 0, stuck = 0;
    for (int nx = 1; nx < 4; nx++)
      for (int ny = 1; ny < 4; ny++)
        for (int kernel = 0; kernel <= 2; kernel++)
          for (int topology : new int[] {0, cModeTopologyUnlimited})
            for (int fast : new int[] {0, cModeFastBestMatchFinding}) {
              var map = new Seeded(nx, ny, kernel | topology | fast);
              var restored = new VectorSOM();
              restored.setVerbose(false);
              try {
                map.organize();
                double winner = ((double[]) map.getReferenceVector(0, 0))[0];
                double influence = map.getInfluence()[0][0];
                if (!Double.isFinite(influence)) invalid++;
                if (nx == 1 && ny == 1 && winner == 11) stuck++;
                count++;
                var text = new StringWriter();
                try (var w = new BufferedWriter(text)) {
                  map.write(w);
                }
                restored.read(new BufferedReader(new StringReader(text.toString())));
                for (var m : new VectorSOM[] {map, restored}) {
                  double[] q = {25};
                  calls++;
                  var p = m.findBestMatchLocation(q);
                  if (p.x < 0 || p.x >= nx || p.y < 0 || p.y >= ny) throw new AssertionError(p);
                  try {
                    var result = m.findBestMatchLocationQuickly(q);
                    if ((m == restored || fast == 0) && !result.equals(p))
                      throw new AssertionError();
                  } catch (NullPointerException e) {
                    quick++;
                  }
                  try {
                    var result = m.findExactMatchLocation(q);
                    if ((nx == 1 && result[0] != 0) || (ny == 1 && result[1] != 0))
                      throw new AssertionError();
                  } catch (ArrayIndexOutOfBoundsException e) {
                    overrun++;
                  }
                }
              } finally {
                SomScoring.stop(map);
                SomScoring.stop(restored);
              }
            }
    check(count == 108 && calls == 216);
    System.out.printf(
        Locale.ROOT,
        "saved=%d queries=%d npe=%d overrun=%d nonfinite=%d unchanged=%d%n",
        count,
        calls,
        quick,
        overrun,
        invalid,
        stuck);
  }

  static class Fixed extends VectorSOM {
    Fixed(int mode) {
      super(1, 1, mode);
      setVerbose(false);
      setParameterCount(1);
      setController(
          new SOMController() {
            public int getInputVectorCount() {
              return 2;
            }

            public Object getInputVector(int index) {
              return new double[] {2 * index - 1};
            }
          });
    }

    protected Object getRandomVector() {
      return new double[] {11};
    }
  }

  static void singleton(String[] args) throws Exception {
    for (int kernel = 0; kernel < 3; kernel++) {
      for (int topology : new int[] {0, 8}) {
        for (int quick : new int[] {0, 32}) {
          var m = new Fixed(kernel | topology | quick);
          try {
            m.organize();
            double last = m.getInfluence()[0][0];
            double observed = ((double[]) m.getReferenceVector(0, 0))[0];
            check(m.getCreationMode() == (kernel | topology | quick));
            System.out.printf(Locale.ROOT, "%d %.17g %.17g%n", m.getCreationMode(), last, observed);
          } finally {
            SomScoring.stop(m);
          }
        }
      }
    }
  }

  public static void main(String[] args) throws Exception {
    grids(args);
    training(args);
    singleton(args);
  }
}
