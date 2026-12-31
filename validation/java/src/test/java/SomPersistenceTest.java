import static com.actelion.research.calc.SelfOrganizedMap.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import java.awt.Point;
import java.io.*;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.*;

class SomPersistenceTest {
  private static final String HEADER = "<width=\"2\">\n<height=\"2\">\n<creationMode=\"10\">\n";
  private static final String VECTOR =
      HEADER
          + "<reference[0][0]=\"0\t-1\">\n<reference[1][0]=\"2\t3\">\n"
          + "<reference[0][1]=\"-1\t-3\">\n<reference[1][1]=\"5\t7\">\n"
          + "<meanParameter=\"3\t-2\">\n<standardDeviation=\"2\t4\">\n";
  private static final String BINARY =
      HEADER
          + "<reference[0][0]=\"8"
          + "0".repeat(126)
          + "1\">\n"
          + "<reference[1][0]=\"4"
          + "0".repeat(126)
          + "2\">\n"
          + "<reference[0][1]=\"2"
          + "0".repeat(126)
          + "4\">\n"
          + "<reference[1][1]=\"1"
          + "0".repeat(126)
          + "8\">\n"
          + "<keyFrequency=\""
          + "0.25\t".repeat(4)
          + "0\t".repeat(504)
          + "0.25\t0.25\t0.25\t0.25\">\n";

  private final List<SelfOrganizedMap> owned = new ArrayList<>();

  private <T extends SelfOrganizedMap> T own(T map) {
    owned.add(map);
    map.setVerbose(false);
    return map;
  }

  @AfterEach
  void close() throws Exception {
    // The API doesn't expose shutdown. Limit cleanup to the test's own executors.
    var field = SelfOrganizedMap.class.getDeclaredField("mExecutor");
    assertTrue(field.trySetAccessible());
    for (var m : owned) {
      ExecutorService pool = (ExecutorService) field.get(m);
      if (pool != null) {
        pool.shutdownNow();
        assertTrue(pool.awaitTermination(5, TimeUnit.SECONDS));
      }
    }
  }

  private static BufferedReader text(String source) {
    return new BufferedReader(new StringReader(source));
  }

  // Dispatch via the base type as a format-agnostic caller would.
  private static void load(SelfOrganizedMap map, String input) throws Exception {
    try (var reader = text(input + "end\n")) {
      map.read(reader);
      assertEquals("end", reader.readLine());
    }
    assertEquals(2, map.getWidth());
    assertEquals(2, map.getHeight());
    assertEquals(cModeTopologyUnlimited | cModeNeighbourhoodLinear, map.getCreationMode());
  }

  @Test
  void vectorRows() throws Exception {
    var map = own(new VectorSOM());
    load(map, VECTOR.replace("standardDeviation=\"2\t4", "variance=\"4\t16"));
    var data = new double[][] {{3, -6}, {7, 10}, {1, -14}, {13, 26}};
    SOMController input =
        new SOMController() {
          public int getInputVectorCount() {
            return data.length;
          }

          public Object getInputVector(int row) {
            return data[row].clone();
          }
        };
    SelfOrganizedMap scorer = map;
    for (int i = 0; i < input.getInputVectorCount(); i++) {
      var row = (double[]) input.getInputVector(i);
      var x = i % 2;
      var y = i / 2;
      assertSame(row, scorer.normalizeVector(row));
      assertArrayEquals(new double[] {(data[i][0] - 3) / 2, (data[i][1] + 2) / 4}, row);
      assertArrayEquals(data[i], (double[]) input.getInputVector(i));
      assertEquals(0, scorer.getDissimilarity(row, map.getReferenceVector(x, y)));
      assertEquals(new Point(x, y), map.findBestMatchLocation(row));
    }
    var out = new StringWriter();
    try (var w = new BufferedWriter(out)) {
      map.write(w);
    }
    assertEquals(VECTOR, out.toString().replace("\r\n", "\n"));
    var readBack = own(new VectorSOM());
    load(readBack, out.toString());
    assertArrayEquals(new double[] {-1, -3}, (double[]) readBack.getReferenceVector(0, 1));
    assertThrows(
        IOException.class, () -> map.read(text(VECTOR.replace("standardDeviation", "varianceX"))));
  }

  @Test
  void binaryRows() throws Exception {
    var map = own(new BinarySOM());
    load(map, BINARY);
    SelfOrganizedMap scorer = map;
    int[] pair = new int[16];
    pair[0] = 0xc0000000;
    pair[15] = 3;
    for (int i = 0; i < 4; i++) {
      int[] one = new int[16];
      one[0] = 0x80000000 >>> i;
      one[15] = 1 << i;
      assertSame(one, scorer.normalizeVector(one));
      assertArrayEquals(one, (int[]) map.getReferenceVector(i % 2, i / 2));
      assertEquals(new Point(i % 2, i / 2), scorer.findBestMatchLocation(one));
      // Two shared bits of four in the first row. Six distinct bits in the second.
      assertEquals(i < 2 ? 0.5 : 1, scorer.getDissimilarity(one, pair));
    }
    var out = new StringWriter();
    try (var w = new BufferedWriter(out)) {
      map.write(w);
    }
    assertEquals(BINARY, out.toString().replace("\r\n", "\n"));
    var readBack = own(new BinarySOM());
    load(readBack, out.toString());
    assertEquals(
        1,
        readBack.getDissimilarity(
            readBack.getReferenceVector(0, 0), readBack.getReferenceVector(1, 1)));
    assertThrows(
        IOException.class, () -> map.read(text(BINARY.replace("keyFrequency", "meanParameter"))));
  }

  // A scalar codebook isolates the base grid and text layout from either concrete vector format.
  private static final class Scalar extends SelfOrganizedMap {
    Scalar() {
      super();
    }

    Scalar(int width, int height, int mode) {
      super(width, height, mode);
    }

    protected void setReferenceVector(int x, int y, String s) {
      mReferenceVector[x][y] = Integer.valueOf(s);
    }

    protected String referenceVectorToString(int x, int y) {
      return mReferenceVector[x][y].toString();
    }

    public Object normalizeVector(Object a) {
      return a;
    }

    public double getDissimilarity(Object a, Object b) {
      return Math.abs((int) a - (int) b);
    }

    protected void initializeNormalization() {
      throw new AssertionError("unexpected training");
    }

    protected void updateReference(Object input, Object ref, double weight) {
      throw new AssertionError("unexpected training");
    }

    protected Object getRandomVector() {
      throw new AssertionError("unexpected sampling");
    }

    protected Object getMeanVector(Object a, Object b) {
      throw new AssertionError("unexpected growth");
    }
  }

  @Test
  void replaceGrid() throws Exception {
    var map = own(new Scalar(2, 3, cModeNeighbourhoodLinear));
    map.setReferenceVector(1, 2, "42");
    assertEquals(42, map.getReferenceVector(1, 2));
    map.initializeReferenceVectors(3, 2, cModeNeighbourhoodMexicanHat);
    assertEquals(3, map.getWidth());
    assertEquals(2, map.getHeight());
    assertEquals(cModeNeighbourhoodMexicanHat, map.getCreationMode());
    for (int x = 0; x < 3; x++)
      for (int y = 0; y < 2; y++) {
        assertNull(map.getReferenceVector(x, y));
        map.setReferenceVector(x, y, Integer.toString(3 * y + x));
      }
    assertEquals(new Point(2, 1), map.findBestMatchLocation(5));
    var buffer = new StringWriter();
    try (var w = new BufferedWriter(buffer)) {
      map.write(w);
    }
    var readBack = own(new Scalar());
    readBack.read(text(buffer.toString()));
    for (int i = 0; i < 6; i++)
      assertEquals(new Point(i % 3, i / 3), readBack.findBestMatchLocation(i));
    map.setController(
        new SOMController() {
          public int getInputVectorCount() {
            return 0;
          }

          public Object getInputVector(int row) {
            throw new AssertionError("empty input");
          }
        });
    map.organize();
    assertEquals(5, map.getReferenceVector(2, 1));
  }

  @Test
  void populationScales() {
    // Each column contains equal mass one population standard deviation from its mean.
    class Parameters extends VectorSOM {
      void fit(SOMController rows) {
        setParameterCount(2);
        setController(rows);
        initializeNormalization();
      }
    }
    var map = own(new Parameters());
    var samples = new double[][] {{1, -6}, {1, 2}, {5, -6}, {5, 2}};
    SOMController rows =
        new SOMController() {
          public int getInputVectorCount() {
            return samples.length;
          }

          public Object getInputVector(int i) {
            return samples[i].clone();
          }
        };
    map.fit(rows);
    for (int i = 0; i < rows.getInputVectorCount(); i++) {
      double[] expected = {i < 2 ? -1 : 1, i % 2 == 0 ? -1 : 1};
      double[] normalized = (double[]) map.normalizeVector(rows.getInputVector(i));
      assertArrayEquals(expected, normalized);
    }
    assertArrayEquals(new double[] {0, 0}, (double[]) map.normalizeVector(new double[] {3, -2}));
  }
}
