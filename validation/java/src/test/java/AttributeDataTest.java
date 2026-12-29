import static org.junit.jupiter.api.Assertions.*;

import java.sql.Timestamp;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.data.*;
import smile.regression.RegressionTree;

class AttributeDataTest {
  private static final boolean PIN = true;
  private static final String[] CLASSES = {"low", "high"};
  private static final String[] STATS = {"min", "q1", "median", "mean", "q3", "max"};

  @Test
  void numericRecords() {
    var empty = new Dataset<Integer>();
    assertEquals("Dataset", empty.getName());
    assertNull(empty.responseAttribute());
    assertTrue(Double.isNaN(empty.add(3).y));
    assertThrows(IllegalArgumentException.class, empty::labels);
    assertThrows(IllegalArgumentException.class, empty::y);
    assertThrows(IllegalArgumentException.class, () -> empty.add(3, 1.0));
    var score = new NumericAttribute("score");
    var d = new Dataset<Integer>("samples", score);
    d.setName("panel");
    d.setDescription("assay");
    assertEquals("panel", d.getName());
    assertEquals("assay", d.getDescription());
    var a = d.add(4, 0.75);
    var b = d.add(7, -0.5, 0.25);
    Datum<Integer> c = new Datum<>(8);
    assertSame(c, d.add(c));
    a.name = "a";
    b.name = "b";
    a.timestamp = new Timestamp(1000);
    assertEquals(1, a.weight);
    assertEquals(0.25, b.weight);
    assertEquals(List.of(a, b, c), d.data());
    assertArrayEquals(new Integer[] {4, 7, 8}, d.toArray(new Integer[0]));
    Integer[] padded = {0, 0, 0, 9};
    assertSame(padded, d.toArray(padded));
    assertArrayEquals(new Integer[] {4, 7, 8, null}, padded);
    assertArrayEquals(new String[] {"a", "b", null}, d.toArray(new String[0]));
    assertArrayEquals(
        new Timestamp[] {new Timestamp(1000), null, null}, d.toArray(new Timestamp[0]));
    var stamps = new Timestamp[] {null, null, null, new Timestamp(2000)};
    assertSame(stamps, d.toArray(stamps));
    assertNull(stamps[3]);
    assertArrayEquals(
        new String[] {"a", "b", null, null}, d.toArray(new String[] {"", "", "", "old"}));
    assertArrayEquals(new double[] {.75, -.5, Double.NaN}, d.y());
    assertArrayEquals(d.y(), d.toArray(new double[0]));
    assertArrayEquals(new double[] {.75, -.5, Double.NaN, Double.NaN}, d.toArray(new double[4]));
    assertSame(score, d.response().attribute());
    assertThrows(IllegalArgumentException.class, () -> d.add(11, 0));
    assertThrows(IllegalArgumentException.class, () -> d.add(11, 0, 1));
    assertThrows(IllegalArgumentException.class, d::labels);
    assertSame(b, d.remove(1));
    var it = d.iterator();
    assertSame(a, it.next());
    assertSame(c, it.next());
    assertFalse(it.hasNext());
  }

  @Test
  void nominalRecords() {
    var cls = new NominalAttribute("class", CLASSES);
    var d = new Dataset<Integer>(cls);
    var a = d.add(7, 1);
    var b = d.add(3, 0, 2.5);
    d.add(9);
    assertEquals(1, a.weight);
    assertEquals(2.5, b.weight);
    assertArrayEquals(new int[] {1, 0, Integer.MIN_VALUE}, d.labels());
    assertArrayEquals(d.labels(), d.toArray(new int[0]));
    assertArrayEquals(
        new int[] {1, 0, Integer.MIN_VALUE, Integer.MIN_VALUE}, d.toArray(new int[4]));
    assertArrayEquals(new double[] {1, 0, Double.NaN}, d.response().vector());
    assertThrows(IllegalArgumentException.class, d::y);
    assertThrows(IllegalArgumentException.class, () -> d.add(1, 0.5));
    assertThrows(IllegalArgumentException.class, () -> d.add(1, 0.5, 2));
    var unlabeled = new Dataset<Integer>("plain");
    assertThrows(IllegalArgumentException.class, () -> unlabeled.add(1, 0));
    assertThrows(IllegalArgumentException.class, () -> unlabeled.add(1, 0, 2));
    assertThrows(IllegalArgumentException.class, () -> unlabeled.add(1, 0.5, 2));
  }

  @Test
  void dictionary() throws ParseException {
    for (var n :
        List.of(
            new NominalAttribute("group"),
            new NominalAttribute("group", 1.5),
            new NominalAttribute("group", "series"),
            new NominalAttribute("group", "series", 1.5))) {
      assertTrue(n.isOpen());
      assertEquals(0, n.valueOf("low"));
      assertEquals(1, n.valueOf("high"));
      assertEquals(0, n.valueOf("low"));
      n.setOpen(false);
      assertThrows(ParseException.class, () -> n.valueOf("new"));
      assertArrayEquals(CLASSES, n.values());
    }
    for (var n :
        List.of(
            new NominalAttribute("group", CLASSES),
            new NominalAttribute("group", 1.5, CLASSES),
            new NominalAttribute("group", "series", CLASSES),
            new NominalAttribute("group", "series", 1.5, CLASSES))) {
      assertFalse(n.isOpen());
      assertEquals(2, n.size());
      assertEquals("high", n.toString(1));
      assertEquals(0, n.valueOf("low"));
      assertNull(n.toString(Double.NaN));
      for (double bad : new double[] {-1, 0.5, 2})
        assertThrows(IllegalArgumentException.class, () -> n.toString(bad));
      n.values()[0] = "changed";
      assertEquals("low", n.toString(0));
      n.setOpen(true);
      assertEquals(2, n.valueOf("new"));
      assertEquals(3, n.size());
    }
  }

  @Test
  void metadata() throws ParseException {
    var a = new NumericAttribute("old", 1.25);
    assertEquals(1.25, a.getWeight());
    assertSame(a, a.setName("dose").setDescription("mg").setWeight(2));
    var b = new NumericAttribute("dose", "mg");
    var c = new NumericAttribute("dose", "mg", 2);
    assertEquals(2, a.getWeight());
    assertEquals("mg", a.getDescription());
    assertEquals(a, b);
    assertEquals(a.hashCode(), b.hashCode());
    assertEquals(c, a);
    assertNotEquals(a, new NominalAttribute("dose", "mg"));
    assertNotEquals(a, new NumericAttribute("dose"));
    assertEquals("NUMERIC[dose]", a.toString());
    assertEquals(-0.25, a.valueOf("-2.5E-1"));
    assertEquals("-0.25", a.toString(-0.25));
    assertThrows(NumberFormatException.class, () -> a.valueOf("high"));
    for (var type : Attribute.Type.values()) assertSame(type, Attribute.Type.valueOf(type.name()));
  }

  @Test
  void dates() throws ParseException {
    for (var dt :
        List.of(
            new DateAttribute("day"),
            new DateAttribute("day", 2),
            new DateAttribute("day", "UTC", 2),
            new DateAttribute("day", "UTC", "yyyy"),
            new DateAttribute("day", "UTC", 2, "yyyy"))) {
      dt.setFormat("yyyyMMdd");
      assertEquals("yyyyMMdd", ((SimpleDateFormat) dt.getFormat()).toPattern());
      var format = new SimpleDateFormat("yyyy-MM-dd", Locale.ROOT);
      format.setTimeZone(TimeZone.getTimeZone("UTC"));
      dt.setFormat(format);
      assertSame(format, dt.getFormat());
      double encoded = dt.valueOf("1970-01-02");
      assertEquals(86400000L, Double.doubleToRawLongBits(encoded));
      assertEquals(encoded, dt.valueOf(new Date(86400000L)));
      assertEquals(new Date(86400000L), dt.toDate(encoded));
      assertEquals("1970-01-02", dt.toString(encoded));
      assertEquals("1970-01-01", dt.toString(new Date(0)));
      assertNull(dt.toDate(Double.NaN));
      assertNull(dt.toString(Double.NaN));
      double yesterday = dt.valueOf("1969-12-31");
      assertEquals(-86400000L, Double.doubleToRawLongBits(yesterday));
      assertTrue(Double.isNaN(yesterday));
      assertNull(dt.toDate(yesterday));
      assertNull(dt.toString(yesterday));
      assertNotEquals(-86400000L, Double.doubleToLongBits(yesterday));
      var data = new AttributeDataset("panel", new Attribute[] {dt});
      var row = data.add(new double[] {encoded});
      assertEquals(new Date(86400000L), row.date(0));
      assertEquals("1970-01-02", row.string(0));
      assertTrue(Double.isNaN(row.y));
    }
  }

  private static AttributeDataset panel() {
    var attrs =
        new Attribute[] {
          new NumericAttribute("mass"),
          new NominalAttribute("series", new String[] {"B", "A"}),
          new NumericAttribute("dose")
        };
    var d = new AttributeDataset("panel", attrs, new NominalAttribute("class", CLASSES));
    d.setDescription("measurements");
    var a = d.add(new double[] {44, 1, 3}, 0);
    var b = d.add(new double[] {18, 0, 2}, 1, 0.5);
    var c = d.add(new double[] {16, 1, 4}, 0, 2);
    a.name = "A";
    b.name = "B";
    c.name = "C";
    b.description = "replicate";
    b.timestamp = new Timestamp(100);
    return d;
  }

  @Test
  void slices() {
    var data = panel();
    var row = (AttributeDataset.Row) data.get(1);
    assertEquals("high", row.label());
    assertEquals("B", row.string(1));
    assertThrows(IllegalStateException.class, () -> row.date(0));
    assertTrue(row.toString().contains("B\thigh\t"));
    assertArrayEquals(new int[] {0, 1}, data.head(2).labels());
    assertArrayEquals(new int[] {1, 0}, data.tail(2).labels());
    var slice = data.range(1, 3);
    assertEquals("measurements", slice.getDescription());
    assertEquals(0, data.range(2, 2).size());
    assertSame(row, slice.get(0));
    assertArrayEquals(new String[] {"B", "C"}, slice.toArray(new String[0]));
    assertSame(row, slice.remove(0));
    assertEquals(3, data.size());
    assertArrayEquals(new double[] {44, 18, 16}, data.column("mass").vector());
    assertArrayEquals(new double[] {3, 2, 4}, data.column(2).vector());
    for (var sub : List.of(data.columns("dose", "mass"), data.remove("series"))) {
      assertArrayEquals(new int[] {0, 1, 0}, sub.labels());
      assertSame(data.responseAttribute(), sub.responseAttribute());
      assertNotSame(row.x, sub.get(1).x);
      assertArrayEquals(new String[] {"A", "B", "C"}, sub.toArray(new String[0]));
      assertEquals("replicate", sub.get(1).description);
      assertEquals(0.5, sub.get(1).weight);
      assertEquals(new Timestamp(100), sub.get(1).timestamp);
      assertEquals("high", ((AttributeDataset.Row) sub.get(1)).label());
    }
    assertArrayEquals(new double[] {2, 18}, data.columns("dose", "mass").get(1).x);
    assertArrayEquals(new double[] {18, 2}, data.remove("series").get(1).x);
    assertThrows(IllegalArgumentException.class, () -> data.columns("other"));
    assertThrows(IllegalArgumentException.class, () -> data.column("other"));
    assertThrows(IllegalArgumentException.class, () -> data.column(3));
    assertThrows(IllegalArgumentException.class, () -> data.add(new Datum<>(new double[3])));
  }

  @Test
  void regressionRecords() {
    var attrs = new Attribute[] {new NumericAttribute("mass")};
    var d =
        new AttributeDataset(
            "fit",
            attrs,
            new double[][] {{44}, {18}},
            new NumericAttribute("score"),
            new double[] {2.5, -3});
    var row = d.add(new double[] {16}, 1.5, 0.75);
    assertEquals(.75, row.weight);
    assertThrows(IllegalStateException.class, row::label);
    assertArrayEquals(new double[] {2.5, -3, 1.5}, d.y());
    assertArrayEquals(new double[] {16}, d.x()[2]);
    assertThrows(IllegalArgumentException.class, () -> d.add(new double[] {2}, 1));
    assertThrows(IllegalArgumentException.class, () -> d.add(new double[] {2}, 1, 2));
    assertThrows(
        IllegalArgumentException.class,
        () ->
            new AttributeDataset(
                "bad", attrs, new double[][] {{1}}, new NumericAttribute("score"), new double[0]));
    var plain = new AttributeDataset("plain", attrs);
    for (int i = 0; i < 11; i++) plain.add(new double[] {i});
    assertTrue(plain.toString().endsWith("1 more rows..."));
    assertTrue(plain.toString(1, 2).contains("[2]"));
    assertEquals(11, plain.columns("mass").size());
    assertEquals(0, plain.remove("mass").attributes().length);
    assertThrows(IllegalArgumentException.class, () -> plain.add(new double[] {1}, 0));
    assertThrows(IllegalArgumentException.class, () -> plain.add(new double[] {1}, 0, 2));
    assertThrows(IllegalArgumentException.class, () -> plain.add(new double[] {1}, 0.5));
    assertThrows(IllegalArgumentException.class, () -> plain.add(new double[] {1}, 0.5, 2));
  }

  @Test
  void namedValues() {
    double[] values = {9, 1, 5};
    var names = new String[] {"A", "B", "C"};
    var v = new AttributeVector(new NumericAttribute("score"), values, names);
    assertEquals(3, v.size());
    assertTrue(v.head(1).contains("A\t"));
    assertFalse(v.head(1).contains("B\t"));
    assertTrue(v.tail(1).contains("C\t"));
    assertFalse(v.tail(1).contains("B\t"));
    var stats = v.summary();
    assertArrayEquals(STATS, stats.names());
    assertArrayEquals(new double[] {1, 1, 5, 5, 9, 9}, stats.vector());
    assertArrayEquals(new String[] {"A", "B", "C"}, v.names());
    assertArrayEquals(PIN ? new double[] {1, 5, 9} : new double[] {9, 1, 5}, v.vector());
    assertArrayEquals(v.vector(), values);
    var longVector = new AttributeVector(new NumericAttribute("score"), new double[12]);
    assertTrue(longVector.toString().endsWith("2 more values..."));
  }

  @Test
  void predictionOrder() {
    double[][] x = {{0}, {1}, {2}, {3}, {4}, {5}};
    double[] y = {8, 8, 8, 2, 2, 2};
    var original = new AttributeDataset("training", x, y);
    var response = original.response();
    var before = new RegressionTree(original, 2, 2);
    response.summary();
    assertArrayEquals(new double[] {8, 8, 8, 2, 2, 2}, original.y());
    var fit = new RegressionTree(new AttributeDataset("fit", x, response.vector()), 2, 2);
    for (int i = 0; i < 6; i++) {
      double expected = i < 3 ? 8 : 2;
      assertEquals(expected, before.predict(x[i]));
      assertEquals(PIN ? 10 - expected : expected, fit.predict(x[i]));
    }
  }

  @Test
  void summaryRows() {
    for (int columns : new int[] {1, 6, 7}) {
      double[][] x = new double[3][columns];
      Arrays.fill(x[0], 9);
      Arrays.fill(x[1], 1);
      Arrays.fill(x[2], 5);
      var d = new AttributeDataset("panel", x, new double[] {1, 2, 3});
      d.attributes()[0].setDescription("feature");
      var stats = d.summary();
      assertEquals(columns, stats.size());
      assertNull(stats.responseAttribute());
      assertArrayEquals(
          STATS, Arrays.stream(stats.attributes()).map(Attribute::getName).toArray(String[]::new));
      assertArrayEquals(new double[] {9, 1, 5}, d.column(0).vector());
      var row = (AttributeDataset.Row) stats.get(0);
      assertEquals("Var 1", row.name);
      assertEquals("feature", row.description);
      assertArrayEquals(new double[] {1, 1, 5, 5, 9, 9}, row.x);
      if (PIN && columns > 6) assertThrows(ArrayIndexOutOfBoundsException.class, row::toString);
      else if (PIN) assertTrue(row.toString().startsWith("\tresponse\tVar 1"));
      else {
        assertTrue(row.toString().startsWith("\t\tmin\tq1\tmedian\tmean\tq3\tmax"));
        assertEquals("9.0", row.string(5));
      }
    }
  }

  @Test
  void summaryStats() {
    var data =
        new AttributeDataset(
            "panel", new double[][] {{8, 9}, {2, 7}, {4, 3}, {4, 1}}, new double[4]);
    double[][] expected = {{2, 4, 4, 4.5, 8, 8}, {1, 3, 7, 5, 9, 9}};
    var summary = data.summary();
    for (int i = 0; i < 2; i++) {
      assertArrayEquals(expected[i], summary.get(i).x);
      assertArrayEquals(expected[i], data.column(i).summary().vector());
    }
    assertArrayEquals(new double[] {8, 2, 4, 4}, data.column(0).vector());
  }
}
