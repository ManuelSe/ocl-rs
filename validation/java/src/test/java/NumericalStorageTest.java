import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import com.actelion.research.calc.histogram.MatrixBasedHistogram;
import java.nio.file.*;
import java.text.ParseException;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import smile.data.*;
import smile.math.SparseArray;

class NumericalStorageTest {
  // A numeric feature stored in nM and displayed in micromolar.
  private static class Dose extends Attribute {
    Dose() {
      super(Type.NUMERIC, "dose");
    }

    Dose(String description) {
      super(Type.NUMERIC, "dose", description);
    }

    Dose(double weight) {
      super(Type.NUMERIC, "dose", weight);
    }

    Dose(String description, double weight) {
      super(Type.NUMERIC, "dose", description, weight);
    }

    @Override
    public String toString(double x) {
      return Double.toString(x / 1000);
    }

    @Override
    public double valueOf(String s) {
      return 1000 * Double.parseDouble(s);
    }
  }

  @Test
  void schema() throws ParseException {
    Attribute a = new Dose(), b = new Dose(.5), c = new Dose("nM"), d = new Dose("nM", .25);
    assertEquals(Attribute.Type.NUMERIC, a.getType());
    assertEquals("NUMERIC[dose]", a.toString());
    assertEquals(1, a.getWeight());
    assertNull(a.getDescription());
    assertEquals(.5, b.getWeight());
    assertEquals(1, c.getWeight());
    assertEquals(.25, d.getWeight());
    // Attribute identity is based on name, type and description, independent of weight.
    assertTrue(a.equals(b));
    assertEquals(a.hashCode(), b.hashCode());
    assertTrue(c.equals(d));
    assertFalse(a.equals(c));
    assertFalse(a.equals(new NominalAttribute("dose")));
    assertFalse(c.equals(new Dose("uM")));
    assertFalse(c.equals(null));
    assertEquals(2, new HashSet<>(List.of(a, b, c, d)).size());
    assertEquals(125, a.valueOf("0.125"));
    assertEquals("0.125", a.toString(125));
    assertEquals("NaN", a.toString(Double.NaN));
    assertThrows(NumberFormatException.class, () -> a.valueOf("unmeasured"));
  }

  private record Column(AttributeDataset rows, boolean response) implements INumericalDataColumn {
    @Override
    public int getValueCount() {
      return rows.size();
    }

    @Override
    public double getValueAt(int i) {
      var datum = rows.get(i);
      return response ? datum.y : datum.x[0];
    }
  }

  @Test
  void weightedRows() throws ParseException {
    Attribute dose = new Dose("nM");
    var data =
        new AttributeDataset("assay", new Attribute[] {dose}, new NumericAttribute("readout"));
    var blank = data.new Row(new double[] {dose.valueOf("0")});
    var low = data.new Row(new double[] {dose.valueOf(".125")}, 7);
    var high = data.new Row(new double[] {dose.valueOf(".25")}, 5, .5);
    data.add(blank);
    data.add(low);
    data.add(high);
    data.add(new double[] {500}, 1.);
    assertTrue(Double.isNaN(blank.y));
    assertEquals(1, low.weight);
    assertEquals(.5, high.weight);
    assertEquals("0.25", high.string(0));
    assertThrows(IllegalStateException.class, high::label);
    assertThrows(IllegalStateException.class, () -> low.date(0));
    INumericalDataColumn x = new Column(data, false), y = new Column(data, true);
    assertEquals(4, x.getValueCount());
    assertEquals(250, x.getValueAt(2));
    assertEquals(5, y.getValueAt(2));
    // y = 9 - 2*x/125 on the three known responses.
    var calc = new CorrelationCalculator();
    assertEquals(
        -1, calc.calculateCorrelation(x, y, CorrelationCalculator.TYPE_BRAVAIS_PEARSON), 1e-14);
    assertEquals(3, calc.getValueCount());
    var generic = new Dataset<String>("replicates", new NumericAttribute("readout"));
    var run1 = new Datum<>("first", 7.);
    var run2 = new Datum<>("second", 5., .5);
    generic.add(run1);
    generic.add(run2);
    assertEquals(1, run1.weight);
    assertEquals(.5, run2.weight);
    assertArrayEquals(new double[] {7, 5}, generic.y());
  }

  @Test
  void sparseEdits() {
    var reference = new SparseArray();
    reference.append(0, 1);
    reference.append(2, -2);
    reference.append(5, 3);
    int[][] changes = {
      {5, 4}, {1, -3}, {0, 7}, {2, -6}, {1, 0}, {5, -2}, {2, 2}, {0, 0}, {5, 0}, {2, 0}
    };
    for (int shift = 0; shift < changes.length; shift++) {
      var v = new SparseArray();
      double[] dense = new double[6];
      for (int k = 0; k < changes.length; k++) {
        int[] change = changes[(k + shift) % changes.length];
        int j = change[0], value = change[1];
        assertEquals(value != 0 && dense[j] == 0, v.set(j, value));
        dense[j] = value;
        var entries = v.iterator();
        int n = 0;
        for (int i = 0; i < 6; i++) {
          assertEquals(dense[i], v.get(i));
          if (dense[i] != 0) {
            var item = entries.next();
            assertEquals(i, item.i);
            assertEquals(dense[i], item.x);
            n++;
          }
        }
        assertFalse(entries.hasNext());
        assertEquals(n, v.size());
        assertEquals(dense[0] - 2 * dense[2] + 3 * dense[5], smile.math.Math.dot(v, reference));
      }
      for (int i = 5; i >= 0; i--) v.remove(i);
      assertTrue(v.isEmpty());
      assertFalse(v.set(2, -0.));
    }
  }

  @Test
  void logarithmicCounts() {
    for (int bit = 0; bit < 31; bit++) {
      int n = 1 << bit;
      assertEquals(bit, Logarithm.log2(n));
      if (n > 1) assertEquals(bit - 1, Logarithm.log2(n - 1));
      if (n > 1) assertEquals(bit, Logarithm.log2(n + 1));
      assertEquals(bit, Logarithm.get(n, 2), 1e-14);
    }
    assertEquals(30, Logarithm.log2(Integer.MAX_VALUE));
    for (int n : new int[] {0, -1, Integer.MIN_VALUE})
      assertThrows(IllegalArgumentException.class, () -> Logarithm.log2(n));
    assertEquals(3, Logarithm.get(125, 5), 1e-14);
    assertEquals(-3, Logarithm.get(.125, 2), 1e-14);
    assertEquals(0, Logarithm.get(1, Math.E));
  }

  @TempDir Path dir;

  @Test
  void histogramFiles() throws Exception {
    var bounds = MatrixBasedHistogram.getHistogramBins(0, 2, 2);
    var hist =
        MatrixBasedHistogram.getHistogram(
            ArrayUtilsCalc.readDoubleArray("[0, .5, 1, 1.5, 2]"), bounds);
    var before = hist.getArrayCopy();
    var output = dir.resolve("bins.txt");
    Files.writeString(output, "discard");
    String text = MatrixBasedHistogram.histogram2String(hist, 2, 5);
    String[] rows = text.split("\n");
    assertEquals(3, rows.length);
    assertEquals("  .00\t 1.00\t", rows[0]);
    assertEquals(" 1.00\t 2.00\t", rows[1]);
    String[] counts = rows[2].split("\t");
    assertEquals(2, Integer.parseInt(counts[0].trim()));
    assertEquals(3, Integer.parseInt(counts[1].trim()));
    MatrixBasedHistogram.writeHistogram(output.toString(), hist, false, 2, 5);
    assertEquals(text, Files.readString(output));
    MatrixBasedHistogram.writeHistogram(output.toString(), hist, true, 2, 5);
    assertEquals(text + text, Files.readString(output));
    assertArrayEquals(before, hist.getArray());
  }
}
