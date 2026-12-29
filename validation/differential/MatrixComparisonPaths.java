import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.MatrixFunctions;
import com.actelion.research.util.DoubleVec;
import java.io.ByteArrayInputStream;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Public matrix composition checks. Use "observe" to retain earlier outcomes. */
public class MatrixComparisonPaths {
  private static final Map<String, int[]> outcomes = new TreeMap<>();

  private static void check(String name, boolean result) {
    int[] row = outcomes.computeIfAbsent(name, ignored -> new int[2]);
    if (!result) row[0]++;
    row[1]++;
  }

  private static void comparisons() {
    double[] values = {
      -2, -0.0, 0, 2, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN
    };
    for (double a : values)
      for (double b : values)
        for (double c : values)
          for (double d : values) {
            var m = new Matrix(new double[][] {{a, b}, {c, d}});
            var columns = m.getTranspose();
            var x = new Matrix(new double[][] {{a, b}});
            var y = new Matrix(new double[][] {{c, d}});
            boolean same = a == c && b == d;
            boolean aligned = sameOrMissing(a, c) && sameOrMissing(b, d);
            check("exact", x.equal(y) == same);
            check("approximate", x.equal(y, 0) == same && y.equal(x, 0) == same);
            check("rows", m.areRowsEqual(0, 1) == same);
            check("columns", MatrixFunctions.isEqualCol(columns, 0, columns, 1, 0) == aligned);
            check("vector", x.containsRow(new DoubleVec(new double[] {c, d})) == same);
          }
  }

  // Missing in the same position is accepted by the proposed column helper only.
  private static boolean sameOrMissing(double x, double y) {
    return x == y || (Double.isNaN(x) && Double.isNaN(y));
  }

  private static Matrix read(String text, boolean skipHeader) {
    return MatrixFunctions.read(
        new ByteArrayInputStream(text.getBytes(StandardCharsets.US_ASCII)), skipHeader);
  }

  private static void sizes() {
    for (int rows = 1; rows <= 6; rows++)
      for (int cols = 1; cols <= 6; cols++) {
        var m = new Matrix(rows, cols);
        for (int i = 0; i < Math.min(rows, cols); i++) m.set(i, i, 1);
        boolean symmetric = false;
        try {
          symmetric = MatrixFunctions.isSymmetric(m) == (rows == cols);
        } catch (IndexOutOfBoundsException oldTall) {
        }
        check("rectangles", symmetric);
        boolean factor;
        try {
          factor = MatrixFunctions.cholesky(m).equal(m) && rows == cols;
        } catch (RuntimeException e) {
          if (!"Matrix is not square".equals(e.getMessage())) throw e;
          factor = rows != cols;
        }
        check("factor", factor);
        double[] v = new double[rows];
        v[0] = 1;
        boolean width = false;
        try {
          width = m.containsRow(new DoubleVec(v)) == (rows == cols);
        } catch (IndexOutOfBoundsException oldShort) {
        }
        check("membership", width);
        boolean parsed;
        try {
          Matrix a = read("1 ".repeat(rows) + "\n" + "2 ".repeat(cols) + "\n", false);
          parsed = rows == cols && a.cols() == cols && a.rows() == 2;
          for (int j = 0; parsed && j < cols; j++) parsed = a.get(0, j) == 1 && a.get(1, j) == 2;
        } catch (IllegalArgumentException rejected) {
          parsed = rows != cols;
        } catch (IndexOutOfBoundsException oldLong) {
          parsed = false;
        }
        check("readWidth", parsed);
        var tags = new ArrayList<String>();
        for (int i = 0; i < rows; i++) tags.add(Integer.toString(i + 1));
        boolean tagged = false;
        try {
          String table = m.toStringWithRowTags(tags, Matrix.format(0), "\t");
          var copy = read(table, false);
          tagged = copy.rows() == rows && copy.cols() == cols + 1;
          for (int i = 0; tagged && i < rows; i++) {
            tagged = copy.get(i, 0) == i + 1;
            for (int j = 0; j < cols; j++) tagged &= copy.get(i, j + 1) == (i == j ? 1 : 0);
          }
        } catch (IndexOutOfBoundsException oldTags) {
        }
        check("tagged", tagged);
        var header = Collections.nCopies(cols, "x");
        var input = m.toStringWithColTags(header, Matrix.format(0), "\t");
        check("header", read(input, true).equal(m));
        check("tabs", input.chars().filter(ch -> ch == '\t').count() == (cols - 1) * (rows + 1));
      }
  }

  private static void descriptor(int x, int y, int q) {
    var train = new Matrix(new double[][] {{x, 1}, {y, -1}});
    double[] query = {q, 0};
    // The descriptor has query norm 1, with dot products q*x or q*y.
    int first = x * q, second = y * q;
    int denomA = x * x + 2 - first, denomB = y * y + 2 - second;
    // Compare the two rational scores before rounding either one.
    int row = first * denomB >= second * denomA ? 0 : 1;
    int[] answer = row == 0 ? new int[] {x, 1} : new int[] {y, -1};
    double score = row == 0 ? (double) first / denomA : (double) second / denomB;
    var top = MatrixFunctions.calculateMaxSimilarity(train, query);
    var batch = MatrixFunctions.calculateMaxSimilarity(train, new Matrix(new double[][] {query}));
    check(
        "rankedScore",
        MatrixFunctions.calculateMaxSimilarity(train, query, 1)[0].getDouble() == score);
    check("single", top.getInt() == row && top.getDouble() == score);
    check("batch", batch.length == 1 && batch[0] == score);
    check("selectedValues", Arrays.equals(train.row2Matrix(row, 1).getColAsInt(0), answer));
    check(
        "bestValues",
        top.getInt() >= 0
            && Arrays.equals(train.row2Matrix(top.getInt(), 1).getColAsInt(0), answer));
    if (score <= 0 && top.getInt() >= 0)
      check(
          "nonpositiveValues",
          Arrays.equals(train.row2Matrix(top.getInt(), 1).getColAsInt(0), answer));
    boolean signed = false;
    try {
      var bytes = new Matrix(new byte[][] {{(byte) x, 1}, {(byte) y, -1}});
      signed = Arrays.equals(bytes.row2Matrix(row, 1).getColAsInt(0), answer);
    } catch (ArrayStoreException oldBytes) {
    }
    check("byteValues", signed);
  }

  public static void main(String[] args) {
    Locale.setDefault(Locale.US);
    comparisons();
    sizes();
    for (int x = -8; x <= 8; x++)
      for (int y = -8; y <= 8; y++) for (int q : new int[] {1, -1}) descriptor(x, y, q);
    outcomes.forEach((key, row) -> System.out.println(key + " " + row[0] + "/" + row[1]));
    if (!Arrays.equals(args, new String[] {"observe"})
        && outcomes.values().stream().anyMatch(v -> v[0] != 0))
      throw new AssertionError("matrix comparisons");
  }
}
