import static com.actelion.research.calc.SelfOrganizedMap.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import java.awt.Point;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class SomTrainingTest {
  private static final boolean PIN = true;
  private static final int GROW = cModeTopologyUnlimited | cModeGrowDuringOptimization;
  private static final String GRID =
      """
<width="2">
<height="2">
<creationMode="2">
<reference[0][0]="0">
<reference[1][0]="4">
<reference[0][1]="9">
<reference[1][1]="13">
<meanParameter="3">
<standardDeviation="2">
""";
  private final List<SelfOrganizedMap> maps = new ArrayList<>();

  private <T extends SelfOrganizedMap> T own(T m) {
    maps.add(m);
    m.setVerbose(false);
    return m;
  }

  @AfterEach
  void stopWorkers() throws Exception {
    // The API exposes no shutdown. Stop only the private pools of this test's own instances.
    var field = SelfOrganizedMap.class.getDeclaredField("mExecutor");
    assertTrue(field.trySetAccessible());
    for (var m : maps) {
      var pool = (ExecutorService) field.get(m);
      if (pool != null) {
        pool.shutdownNow();
        assertTrue(pool.awaitTermination(5, TimeUnit.SECONDS));
      }
    }
  }

  private static BufferedReader reader(String s) {
    return new BufferedReader(new StringReader(s));
  }

  private static String write(SelfOrganizedMap m) throws IOException {
    var s = new StringWriter();
    try (var w = new BufferedWriter(s)) {
      m.write(w);
    }
    return s.toString().replace("\r\n", "\n");
  }

  private static SOMController rows(double... data) {
    return new SOMController() {
      public int getInputVectorCount() {
        return data.length;
      }

      public Object getInputVector(int i) {
        return new double[] {data[i]};
      }
    };
  }

  static class Fixed extends VectorSOM {
    Fixed(int x, int y, int mode) {
      super(x, y, mode);
      setVerbose(false);
      setParameterCount(1);
    }

    protected Object getRandomVector() {
      return new double[] {2};
    }
  }

  @Test
  void scoring() throws Exception {
    var m = own(new Fixed(3, 4, 0));
    m.read(reader(GRID));
    assertEquals(2, m.getWidth());
    assertEquals(2, m.getHeight());
    assertEquals(cModeNeighbourhoodLinear, m.getCreationMode());
    assertEquals(5, m.getChaos(), 1e-14);
    assertEquals(Math.sqrt(2), m.getMatchScore(), 1e-14);
    assertEquals(
        Math.sqrt(12.5), m.getDissimilarity(new double[] {1, 1}, new double[] {4, 5}), 1e-14);
    var q = new double[] {21};
    assertSame(q, m.normalizeVector(q));
    assertArrayEquals(new double[] {9}, q);
    assertEquals(new Point(0, 1), m.findBestMatchLocation(q));
    if (Runtime.getRuntime().availableProcessors() > 1)
      assertEquals(new Point(0, 1), m.findBestMatchLocationSMP(q));
    assertArrayEquals(new double[] {0, 1, 0}, m.findExactMatchLocation(q));
    assertArrayEquals(
        new double[] {0.5 / Math.sqrt(3), 0.5 / Math.sqrt(8), 1},
        m.findExactMatchLocation(new double[] {1}),
        1e-14);
    assertNull(m.findBestMatchLocation(null));
    assertNull(m.findExactMatchLocation(null));
    assertNull(m.findBestMatchLocationQuickly(null));
    assertNull(m.normalizeVector(null));
    assertEquals(GRID, write(m));
  }

  @Test
  void legacyAndText() throws Exception {
    var m = own(new VectorSOM());
    m.read(reader(GRID.replace("standardDeviation=\"2", "variance=\"4")));
    assertArrayEquals(new double[] {-1}, (double[]) m.normalizeVector(new double[] {1}));
    assertEquals(GRID, write(m));
    assertEquals("4", SelfOrganizedMap.extractValue("<reference[1][0]=\"4\">"));
    assertEquals("-2\t0.5\t3", VectorSOM.doubleArrayToString(new double[] {-2, 0.5, 3}));
    assertArrayEquals(new double[] {-2, 0.5, 3}, VectorSOM.stringToDoubleArray("-2\t0.5\t3"));
    assertThrows(NumberFormatException.class, () -> VectorSOM.stringToDoubleArray("1\t?"));
    assertThrows(
        IOException.class,
        () -> m.read(reader(GRID.replace("reference[0][0]", "reference[1][1]"))));
  }

  @Test
  void binary() throws Exception {
    int[] a = new int[16], b = new int[16];
    a[0] = 0x80000000;
    a[15] = 3;
    b[0] = a[0];
    b[15] = 5;
    var m = own(new BinarySOM(2, 2, 0));
    assertEquals(0.5, m.getDissimilarity(a, b));
    assertEquals(0.5, m.getDissimilarity(b, a));
    assertSame(a, m.normalizeVector(a));
    m.setController(
        new SOMController() {
          public int getInputVectorCount() {
            return 1;
          }

          public Object getInputVector(int i) {
            return a.clone();
          }
        });
    m.organize();
    String text = write(m);
    assertTrue(text.contains("<reference[1][1]=\"8" + "0".repeat(126) + "3\">"));
    var n = own(new BinarySOM());
    n.read(reader(text));
    assertArrayEquals(a, (int[]) n.getReferenceVector(0, 1));
    assertEquals(0, n.getChaos());
    assertEquals(text, write(n));
  }

  @Test
  void trainAndQuickSearch() throws Exception {
    var m = own(new Fixed(2, 2, cModeFastBestMatchFinding));
    m.setController(rows(1, 5));
    m.organize();
    assertEquals(1.0 / 128, m.getInfluence()[0][0]);
    assertArrayEquals(new double[] {-1}, (double[]) m.normalizeVector(new double[] {1}));
    assertArrayEquals(new double[] {1}, (double[]) m.normalizeVector(new double[] {5}));
    assertTrue(write(m).contains("<meanParameter=\"3\">\n<standardDeviation=\"2\">"));
    var input = new double[] {-1};
    var best = m.findBestMatchLocation(input);
    var quick = m.findBestMatchLocationQuickly(input);
    assertEquals(
        m.getDissimilarity(input, m.getReferenceVector(best.x, best.y)),
        m.getDissimilarity(input, m.getReferenceVector(quick.x, quick.y)));
  }

  @Test
  void restartTraining() {
    var m = own(new Fixed(4, 2, 0));
    m.setController(rows(1, 2, 3));
    m.organize();
    m.setController(rows(1, 5));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, m::organize);
    else {
      m.organize();
      assertArrayEquals(new double[] {1}, (double[]) m.normalizeVector(new double[] {5}));
    }
  }

  static class Probe extends Fixed {
    Probe(int mode) {
      super(5, 5, mode);
    }

    void update(double time, Point point) {
      for (Object[] column : mReferenceVector) for (Object v : column) ((double[]) v)[0] = 0;
      calculateInfluences(time);
      applyInfluences(new double[] {1}, point);
    }

    double at(int x, int y) {
      return ((double[]) getReferenceVector(x, y))[0];
    }
  }

  @Test
  void influenceWindow() {
    winnerTraining();
    for (int mode : new int[] {0, cModeTopologyUnlimited}) {
      var m = own(new Probe(mode | cModeNeighbourhoodLinear));
      m.setController(rows(1, 5));
      m.organize();
      var p = new Point(mode == 0 ? 2 : 4, 2);
      m.update(0.1, p);
      double radius = Math.sqrt(32) * Math.pow(0.05, Math.pow(0.1, 0.3));
      assertTrue(radius > 1 && radius < 2);
      double side = 0.45 * (1 - 1 / radius);
      assertEquals(side, m.at(p.x - 1, 2), 1e-14);
      assertEquals(PIN ? 0 : side, m.at((p.x + 1) % 5, 2), 1e-14);
      assertEquals(side, m.at(p.x, 1), 1e-14);
      assertEquals(PIN ? 0 : side, m.at(p.x, 3), 1e-14);
      assertEquals(0, m.at(p.x - 1, 1));
      m.update(0.99, p);
      assertEquals(0.005, m.getInfluence()[0][0], 1e-14);
      assertEquals(PIN ? 0 : 0.005, m.at(p.x, 2), 1e-14);
      assertEquals(0, m.at(p.x - 1, 2));
    }
  }

  @Test
  void fullWindow() {
    for (int topology : new int[] {0, cModeTopologyUnlimited})
      for (int kernel :
          new int[] {
            cModeNeighbourhoodGaussean, cModeNeighbourhoodMexicanHat, cModeNeighbourhoodLinear
          }) {
        var m = own(new Probe(topology | kernel));
        m.setController(rows(1, 5));
        m.organize();
        m.update(0, new Point(0, 0));
        for (int x = 0; x < 5; x++)
          for (int y = 0; y < 5; y++) {
            int dx = topology == 0 ? x : Math.min(x, 5 - x);
            int dy = topology == 0 ? y : Math.min(y, 5 - y);
            double d2 = (dx * dx + dy * dy) / 32.0;
            double weight =
                switch (kernel) {
                  case cModeNeighbourhoodLinear -> 1 - Math.sqrt(d2);
                  case cModeNeighbourhoodMexicanHat -> 1 - d2;
                  default -> Math.pow(0.001, d2);
                };
            assertEquals(0.5 * weight, m.at(x, y), 1e-14);
          }
      }
  }

  private void winnerTraining() {
    for (int mode :
        new int[] {cModeNeighbourhoodLinear, cModeNeighbourhoodLinear | cModeTopologyUnlimited}) {
      var m = own(new Fixed(2, 2, mode));
      m.setController(
          new SOMController() {
            public int getInputVectorCount() {
              return -1;
            }

            public Object getInputVector(int i) {
              return new double[] {1};
            }
          });
      m.organize();
      var winner = m.findBestMatchLocation(new double[] {1});
      double residual = 1;
      for (int i = 0; i < 64; i++) residual *= 1 - 0.5 * (1 - i / 64.0);
      assertEquals(
          PIN ? 1.5 : 1 + residual,
          ((double[]) m.getReferenceVector(winner.x, winner.y))[0],
          1e-14);
    }
  }

  public static class Grow {
    public static void main(String[] args) {
      Thread.setDefaultUncaughtExceptionHandler(
          (thread, ex) -> {
            ex.printStackTrace();
            System.exit(3);
          });
      var m = new Fixed(16, 16, GROW);
      m.setController(rows(1, 5));
      m.organize();
      if (m.getWidth() != 16 || m.getHeight() != 16) throw new AssertionError();
      for (int x = 0; x < 16; x++)
        for (int y = 0; y < 16; y++)
          if (!Double.isFinite(((double[]) m.getReferenceVector(x, y))[0]))
            throw new AssertionError();
      System.out.println("complete");
      System.exit(0);
    }
  }

  @TempDir Path tmp;

  private void grow(int cpus, boolean fails) throws Exception {
    // The child must grow back to the full requested dimensions.
    var initial = own(new Fixed(16, 16, GROW));
    assertEquals(16, initial.getWidth());
    assertEquals(16, initial.getHeight());
    assertEquals(GROW, initial.getCreationMode());
    var paths = new LinkedHashSet<String>();
    for (Class<?> cl :
        List.of(Grow.class, SelfOrganizedMap.class, VectorSOM.class, SOMController.class))
      paths.add(Path.of(cl.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    var log = tmp.resolve("growth" + cpus);
    var child =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-XX:ActiveProcessorCount=" + cpus,
                "-Xmx128m",
                "-cp",
                String.join(File.pathSeparator, paths),
                Grow.class.getName())
            .redirectErrorStream(true)
            .redirectOutput(log.toFile())
            .start();
    try {
      assertTrue(child.waitFor(20, TimeUnit.SECONDS));
      String output = Files.readString(log);
      assertEquals(fails ? 3 : 0, child.exitValue(), output);
      if (fails) {
        assertTrue(output.contains("ArrayIndexOutOfBoundsException"), output);
        assertTrue(output.contains("SelfOrganizedMap$SOMWorker.run"), output);
      } else assertTrue(output.contains("complete"), output);
    } finally {
      child.destroyForcibly();
      assertTrue(child.waitFor(5, TimeUnit.SECONDS));
    }
  }

  @Test
  void parallelGrowth() throws Exception {
    grow(2, PIN);
  }

  @Test
  void serialGrowth() throws Exception {
    grow(1, false);
  }
}
