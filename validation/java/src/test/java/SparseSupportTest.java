import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices;
import com.actelion.research.util.MatrixSparse;
import com.actelion.research.util.datamodel.table.TableModelString;
import com.actelion.research.util.hash.HashSetInt;
import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class SparseSupportTest {
  private static final boolean PIN = true;
  @TempDir Path temp;

  private static void compare(HashSetInt set, Set<Integer> model) {
    assertEquals(model.size(), set.size());
    assertEquals(model, new HashSet<>(set.toList()));
    int[] expected = model.stream().mapToInt(Integer::intValue).sorted().toArray();
    int[] actual = set.getValues();
    Arrays.sort(actual);
    assertArrayEquals(expected, actual);
    for (int v : expected) assertTrue(set.contains(v));
  }

  @Test
  void setOperations() {
    for (var set : List.of(new HashSetInt(), new HashSetInt(1), new HashSetInt(17))) {
      var model = new HashSet<Integer>();
      for (int v : new int[] {0, 1, -1, Integer.MAX_VALUE, Integer.MIN_VALUE, 16, 32, -32})
        assertEquals(model.add(v), set.add(v));
      assertFalse(set.add(new int[] {16, 64, 128, 16}));
      model.addAll(List.of(64, 128));
      assertFalse(set.add(List.of(64, 256, -256)));
      model.addAll(List.of(256, -256));
      assertTrue(set.add(List.of(19, 21, 42)));
      model.addAll(List.of(19, 21, 42));
      assertTrue(set.add(new int[] {20, 22}));
      model.addAll(List.of(20, 22));
      compare(set, model);
      for (int v : new int[] {32, 0, Integer.MAX_VALUE, Integer.MAX_VALUE, 21, 99}) {
        set.remove(v);
        model.remove(v);
        compare(set, model);
      }
      var random = new Random(291);
      for (int i = 0; i < 4096; i++) {
        int v = (random.nextInt(1024) - 512) * 32;
        switch (random.nextInt(4)) {
          case 0 -> {
            set.remove(v);
            model.remove(v);
          }
          case 1 -> assertEquals(model.contains(v), set.contains(v));
          default -> assertEquals(model.add(v), set.add(v));
        }
        if (i % 256 == 255) compare(set, model);
      }
      Arrays.fill(set.getValues(), 0);
      set.toList().clear();
      compare(set, model);
      set.clear();
      model.clear();
      compare(set, model);
      assertTrue(set.add(5));
      assertTrue(set.contains(5));
    }
    compare(new HashSetInt(new int[] {7, 2, 2, 3}), Set.of(2, 3, 7));
    compare(new HashSetInt(List.of(7, 7, 3, 3)), Set.of(3, 7));
  }

  @Test
  void emptySet() {
    for (var set :
        List.of(new HashSetInt(0), new HashSetInt(new int[0]), new HashSetInt(List.of()))) {
      compare(set, Set.of());
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> set.contains(0));
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> set.remove(7));
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> set.add(1));
      } else {
        assertFalse(set.contains(0));
        set.remove(7);
        assertTrue(set.add(1));
        assertFalse(set.add(1));
        for (int i = 0; i < 32; i++) set.add(i);
        set.remove(0);
        assertEquals(31, set.size());
        assertTrue(set.contains(31));
        set.clear();
        assertTrue(set.add(Integer.MIN_VALUE));
      }
    }
    var source = new SubGraphIndices();
    source.addIndex(3);
    source.clear();
    var copy = new SubGraphIndices(source);
    assertEquals(0, copy.getNumIndices());
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> copy.addIndex(0));
    else {
      copy.addIndex(0);
      copy.addIndex(new int[] {2, 1, 0});
      assertEquals(3, copy.getNumIndices());
      assertTrue(copy.contains(0));
    }
    assertEquals(0, source.getNumIndices());
  }

  @Test
  void sparseModel() {
    int rows = 101, cols = 103;
    var sparse = new MatrixSparse(rows, cols);
    double[][] reference = new double[rows][cols];
    for (double[] row : reference) Arrays.fill(row, Double.NaN);
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++)
        if ((i + j) % 40 != 0) sparse.set(i, j, reference[i][j] = (i - j) * 0.125);
    sparse.set(0, 1, reference[0][1] = -0.0);
    sparse.set(1, 1, reference[1][1] = 0.0);
    assertThrows(IndexOutOfBoundsException.class, () -> sparse.set(rows, 0, 42));
    assertThrows(IndexOutOfBoundsException.class, () -> sparse.set(0, cols, 42));
    var dense = sparse.getMatrixK();
    assertEquals(rows, dense.rows());
    assertEquals(cols, dense.cols());
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) {
        assertEquals(reference[i][j], sparse.get(i, j));
        assertEquals(reference[i][j], dense.get(i, j));
      }
    assertEquals(-.125, sparse.getArray()[0]);
    sparse.init();
    assertEquals(rows, sparse.rows());
    assertEquals(cols, sparse.cols());
    assertTrue(Double.isNaN(sparse.get(1, 1)));
    assertEquals("", sparse.toString());
    sparse.set(3, 2, 7);
    assertEquals(7, sparse.get(3, 2));
  }

  private File file(String text) throws IOException {
    return Files.writeString(temp.resolve("coordinates.txt"), text, StandardCharsets.US_ASCII)
        .toFile();
  }

  @Test
  void coordinateRecords() throws Exception {
    var expected = "2 3 0.50\n2 1 -2.00\n0 4 1.25\n";
    var nf = new DecimalFormat("0.00", DecimalFormatSymbols.getInstance(Locale.ROOT));
    for (String eol : List.of("\n", "\r\n")) {
      File input = file(String.join(eol, "2 3 1E-2", "0\t4 1.25", "2 1 -2", "2 3 .50") + eol);
      var m = new MatrixSparse(input);
      assertEquals(3, m.rows());
      assertEquals(5, m.cols());
      assertEquals(expected, m.toString(nf));
      assertEquals("2 3 0.50\n2 1 -2.00\n", m.toStringRow(2, nf));
      assertEquals("", m.toStringRow(1, nf));
      assertEquals(0.5, m.get(2, 3));
      assertEquals(1.25, m.get(0, 4));
      assertTrue(Double.isNaN(m.get(1, 0)));
      var limited = new MatrixSparse(input, 2);
      assertEquals(.01, limited.get(2, 3));
      assertTrue(Double.isNaN(limited.get(2, 1)));
      assertEquals(expected, new MatrixSparse(input, 0).toString(nf));
      assertEquals(expected, new MatrixSparse(file(expected)).toString(nf));
    }
    assertEquals(0, new MatrixSparse(file("")).rows());
  }

  @Test
  void lastCoordinate() throws Exception {
    for (String end : List.of("\n", "\r\n")) {
      File input = file("0 0 1" + end + "2 4 -3.125");
      for (var m :
          List.of(
              new MatrixSparse(input), new MatrixSparse(input, 2), new MatrixSparse(input, 5))) {
        assertEquals(1, m.get(0, 0));
        assertEquals(PIN ? 1 : 3, m.rows());
        assertEquals(PIN ? 1 : 5, m.cols());
        assertEquals(PIN ? Double.NaN : -3.125, m.get(2, 4));
      }
      var first = new MatrixSparse(input, 1);
      assertEquals(1, first.rows());
      assertEquals(1, first.cols());
      assertTrue(Double.isNaN(first.get(2, 4)));
    }
    File single = file("0 1 2.5");
    assertEquals(PIN ? 0 : 1, new MatrixSparse(single).rows());
    assertEquals(PIN ? Double.NaN : 2.5, new MatrixSparse(single, 1).get(0, 1));
    var cr = new MatrixSparse(file("0 0 1\r2 4 -3.125\r"));
    assertEquals(PIN ? 0 : 3, cr.rows());
    assertEquals(PIN ? 0 : 5, cr.cols());
    assertEquals(PIN ? Double.NaN : -3.125, cr.get(2, 4));
  }

  @Test
  void blankRecords() throws Exception {
    for (String gap : List.of("", "  ", "\t")) {
      File input = file("0 0 1\n" + gap + "\n2 4 5\n");
      assertEquals(1, new MatrixSparse(input, 1).get(0, 0));
      assertThrows(NoSuchElementException.class, () -> new MatrixSparse(input));
      assertThrows(NoSuchElementException.class, () -> new MatrixSparse(input, 3));
    }
  }

  @Test
  void namedTable() {
    var blank = new TableModelString();
    assertEquals(0, blank.getRows());
    assertEquals(0, blank.getCols());
    var t = new TableModelString(List.of("A", "BB"), List.of("X", "YY"));
    t.set("A", "X", "1");
    t.set(0, 1, "22");
    t.set(1, 0, "33");
    t.set("BB", "YY", "4");
    assertEquals(2, t.getRows());
    assertEquals(2, t.getCols());
    assertEquals("BB", t.getRowName(1));
    assertEquals("YY", t.getColName(1));
    assertTrue(t.containsColumn("X"));
    assertFalse(t.containsColumn("Q"));
    assertEquals("  \t X\tYY\n A\t 1\t22\nBB\t33\t 4", t.toString());
    var latex = t.toStringLaTex();
    assertTrue(latex.startsWith("\\begin{table}[]\n\\begin{tabular}{lll}\n"));
    assertTrue(latex.endsWith("\\end{tabular}\n\\end{table}"));
    assertTrue(latex.contains("BB &\t33 &\t 4"));
    var old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
      t.set(new Matrix(new double[][] {{0.25, 1}, {0.75, 0.5}}), 2);
      assertEquals(".25", t.get(0, 0));
      assertEquals("1.00", t.get(0, 1));
      assertEquals(".75", t.get(1, 0));
      assertEquals(".50", t.get(1, 1));
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  void tableOutput() throws Exception {
    var t = new TableModelString(List.of("A", "B", "C"), List.of("X", "Y"));
    t.set(0, 0, "12");
    t.set(0, 1, "3");
    t.set(1, 0, "1");
    t.set(1, 1, "23");
    t.set(2, 1, "4");
    Path path = temp.resolve("table.tsv");
    t.write(path.toFile(), "id");
    String expected =
        PIN ? "id\tX\tY\nA\t12\t3\t\nB\t123\nC\t4" : "id\tX\tY\nA\t12\t3\nB\t1\t23\nC\t\t4";
    assertArrayEquals(expected.getBytes(), Files.readAllBytes(path));
    var single = new TableModelString(List.of("A"), List.of("X"));
    single.set(0, 0, "2");
    single.write(path.toFile(), "id");
    assertEquals("id\tX\nA\t2", Files.readString(path, Charset.defaultCharset()));
  }

  @Test
  void rename() {
    var t = new TableModelString(2, 2);
    t.setRowName(0, "A");
    t.setRowName(1, "B");
    t.setColName(0, "X");
    t.setColName(1, "Y");
    t.set("A", "X", "before");
    t.setRowName(0, "C");
    t.setColName(0, "Z");
    assertEquals(PIN, t.containsColumn("X"));
    assertTrue(t.containsColumn("Z"));
    assertEquals("before", t.get(0, 0));
    if (PIN) {
      t.set("A", "X", "stale");
      assertEquals("stale", t.get(0, 0));
    } else {
      assertThrows(NullPointerException.class, () -> t.set("A", "Z", "stale"));
      assertThrows(NullPointerException.class, () -> t.set("C", "X", "stale"));
      assertEquals("before", t.get(0, 0));
    }
    t.set("C", "Z", "after");
    assertEquals("after", t.get(0, 0));
    t.setColName(0, "Y");
    t.setColName(0, "Z");
    t.setRowName(0, "B");
    t.setRowName(0, "C");
    t.set("B", "Y", "other");
    assertEquals("other", t.get(PIN ? 0 : 1, PIN ? 0 : 1));
  }
}
