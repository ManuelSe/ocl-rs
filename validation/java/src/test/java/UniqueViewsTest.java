import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.util.ErrorHashMap;
import com.actelion.research.util.UniqueList;
import com.actelion.research.util.datamodel.IDCodeCoord;
import com.actelion.research.util.datamodel.IntegerDouble;
import java.io.StringReader;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class UniqueViewsTest {
  private static final boolean PIN = true;

  @Test
  void fieldDiscovery() {
    String[] fields = {"Yield", "Acid", "Batch"};
    var keys = new UniqueStringList();
    assertEquals(0, keys.addString("Yield"));
    assertEquals(1, keys.addString("Acid"));
    assertEquals(-1, keys.addString("Yield"));
    assertEquals(2, keys.addString("Batch"));
    assertArrayEquals(fields, keys.toArray());
    assertArrayEquals(new String[] {"Acid", "Batch", "Yield"}, keys.toSortedArray());
    assertEquals(-1, keys.getListIndex("Base"));
    assertEquals(-1, keys.getSortedListIndex("Base"));
    for (int i = 0; i < 3; i++) {
      assertEquals(fields[i], keys.getStringAt(i));
      assertEquals(i, keys.getListIndex(fields[i]));
      assertEquals(fields[i], keys.getSortedStringAt(keys.getSortedListIndex(fields[i])));
    }
    String carbon =
        """
        methanol
          OCL

          2  1  0  0  0  0            999 V2000
            0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
            1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
          1  2  1  0  0  0  0
        M  END
        """;
    String sd =
        carbon
            + ">  <Yield>\n70\n\n>  <Acid>\nHCl\n\n$$$$\n"
            + carbon
            + ">  <Batch>\n2\n\n>  <Yield>\n30\n\n$$$$\n";
    var parser = new SDFileParser(new StringReader(sd));
    assertArrayEquals(fields, parser.getFieldNames(Integer.MAX_VALUE));
    assertEquals(2, parser.getRowCount());
    var records = new SDFileParser(new StringReader(sd), fields);
    assertTrue(records.next());
    assertEquals(2, records.getMolecule().getAllAtoms());
    assertEquals("70", records.getFieldData(0));
    assertEquals("HCl", records.getFieldData(1));
    assertTrue(records.next());
    assertEquals("30", records.getFieldData(0));
    assertEquals("2", records.getFieldData(2));
    assertFalse(records.next());
  }

  private static IDCodeCoord molecule(String text, int row) {
    var parser = new SmilesParser();
    parser.setRandomSeed(811);
    var canon = new Canonizer(parser.parseMolecule(text));
    return new IDCodeCoord(row, canon.getIDCode(), canon.getEncodedCoordinates());
  }

  @Test
  void chemicalKeys() {
    var keys = new UniqueList<IDCodeCoord>(Comparator.comparing(IDCodeCoord::getIdcode));
    var acid = molecule("CC(=O)O", 37);
    var entries =
        new ArrayList<>(
            List.of(
                acid,
                molecule("[13CH3]C(=O)O", 8),
                molecule("C[C@H](F)Cl", 21),
                molecule("C[C@@H](F)Cl", 22)));
    for (int i = 0; i < entries.size(); i++) {
      assertEquals(i, keys.add(entries.get(i)));
      assertEquals(i, keys.getIndex(entries.get(i)));
    }
    var duplicate = molecule("OC(C)=O", 97);
    assertEquals(0, keys.add(duplicate));
    assertTrue(keys.contains(duplicate));
    assertEquals(37, keys.get(0).getIndex());
    assertSame(acid, keys.get(0));
    assertEquals(-1, keys.getIndex(molecule("C", 0)));
    var unnumbered = new IDCodeCoord(acid.getIdcode(), acid.getCoordinates());
    var keyOnly = new IDCodeCoord(acid.getIdcode());
    assertEquals(-1, unnumbered.getIndex());
    assertEquals(-1, keyOnly.getIndex());
    assertNull(keyOnly.getCoordinates());
    assertEquals(acid.getCoordinates(), unnumbered.getCoordinates());
    assertTrue(keys.contains(keyOnly));
    assertEquals(0, keys.getIndex(unnumbered));
    assertArrayEquals(entries.toArray(), keys.toArray(new IDCodeCoord[0]));
    entries.sort(Comparator.comparing(IDCodeCoord::getIdcode));
    assertArrayEquals(entries.toArray(), keys.toSortedArray(new IDCodeCoord[0]));
    for (int i = 0; i < entries.size(); i++) {
      var e = entries.get(i);
      assertSame(e, keys.getSorted(i));
      assertEquals(i, keys.getSortedIndex(e));
      assertSame(e, keys.get(keys.getIndex(e)));
    }
  }

  @Test
  void editViews() {
    var a = new UniqueList<Integer>();
    a.add(6);
    a.add(8);
    a.add(0, 7);
    assertEquals(1, a.getIndex(6));
    assertEquals(0, a.getSortedIndex(6));
    assertEquals(PIN ? 2 : 1, a.add(2, 6));
    assertEquals(3, a.size());
    assertArrayEquals(
        PIN ? new Integer[] {7, 6, 6, 8} : new Integer[] {7, 6, 8}, a.toArray(new Integer[0]));
    var b = new UniqueList<Integer>();
    b.add(7);
    b.add(6);
    b.add(8);
    assertEquals(2, b.getIndex(8));
    b.remove(0);
    assertArrayEquals(
        PIN ? new Integer[] {7, 6, 8} : new Integer[] {6, 8}, b.toArray(new Integer[0]));
    assertArrayEquals(
        PIN ? new Integer[] {7, 8} : new Integer[] {6, 8}, b.toSortedArray(new Integer[0]));
    b.removeAll();
    b.add(16);
    assertEquals(1, b.size());
    assertEquals(PIN ? 7 : 16, b.get(0));
    var c = new UniqueList<Integer>();
    assertTrue(c.addIfNew(8));
    assertFalse(c.addIfNew(8));
    assertArrayEquals(PIN ? new Integer[0] : new Integer[] {8}, c.toArray(new Integer[0]));
    assertThrows(IndexOutOfBoundsException.class, () -> c.add(4, 6));
    assertEquals(PIN, c.contains(6));
    var f = new UniqueStringList();
    f.addString("Yield");
    f.addString("Acid");
    f.removeAllStrings();
    assertEquals(0, f.getSize());
    assertEquals(PIN ? 2 : 0, f.addString("Batch"));
    assertEquals(PIN ? "Yield" : "Batch", f.getStringAt(0));
    if (!PIN) compareEdits();
  }

  private static void compareEdits() {
    var keys = new UniqueList<String>(String.CASE_INSENSITIVE_ORDER);
    var model = new ArrayList<String>();
    var rng = new Random(811);
    for (int step = 0; step < 1500; step++) {
      String x = (rng.nextBoolean() ? "A" : "a") + rng.nextInt(24);
      int old = -1;
      for (int i = 0; i < model.size(); i++) if (model.get(i).equalsIgnoreCase(x)) old = i;
      int index = rng.nextInt(model.size() + 1);
      switch (rng.nextInt(10)) {
        case 0 -> {
          keys.removeAll();
          model.clear();
        }
        case 1, 2 -> {
          if (!model.isEmpty()) {
            int i = rng.nextInt(model.size());
            keys.remove(i);
            model.remove(i);
          }
        }
        case 3, 4 -> {
          assertEquals(old < 0, keys.addIfNew(x));
          if (old < 0) model.add(x);
        }
        case 5, 6 -> {
          assertEquals(old < 0 ? model.size() : old, keys.add(x));
          if (old < 0) model.add(x);
        }
        default -> {
          assertEquals(old < 0 ? index : old, keys.add(index, x));
          if (old < 0) model.add(index, x);
        }
      }
      var sorted = new ArrayList<>(model);
      sorted.sort(String.CASE_INSENSITIVE_ORDER);
      assertArrayEquals(model.toArray(), keys.toArray(new String[0]));
      assertArrayEquals(sorted.toArray(), keys.toSortedArray(new String[0]));
      assertEquals(model.size(), keys.size());
      for (int i = 0; i < model.size(); i++) {
        assertEquals(i, keys.getIndex(model.get(i)));
        assertEquals(i, keys.getSortedIndex(sorted.get(i)));
      }
    }
  }

  @Test
  void distanceRanks() {
    int[][] chain = {{0, 1, 2, 3}, {1, 0, 1, 2}, {2, 1, 0, 1}, {3, 2, 1, 0}};
    assertEquals(List.of(1, 2), ExtendedMoleculeFunctions.getTopologicalCenter(chain));
    assertEquals(Set.of(0, 3), new HashSet<>(ExtendedMoleculeFunctions.getPeriphericPoints(chain)));
    var row = new IntegerDouble();
    row.setInteger(0);
    row.setDouble(14);
    var rows =
        new ArrayList<>(
            List.of(
                new IntegerDouble(row),
                new IntegerDouble(1, 6),
                new IntegerDouble(2, 6),
                new IntegerDouble(3, 14)));
    row.setDouble(0);
    assertEquals(14, rows.get(0).getDouble());
    rows.sort(IntegerDouble.getComparatorDouble());
    assertEquals(List.of(1, 2, 0, 3), rows.stream().map(IntegerDouble::getInt).toList());
    assertEquals(1, rows.get(0).hashCode());
    assertEquals("1\t6.000", rows.get(0).toString());
    rows.sort(IntegerDouble.getComparatorInt());
    var fmt = new DecimalFormat("0.0", DecimalFormatSymbols.getInstance(Locale.ROOT));
    assertEquals("14.0; 6.0; 6.0; 14.0", IntegerDouble.toStringValues(rows, fmt));
    assertEquals(
        "14.0; 6.0; 6.0; 14.0",
        IntegerDouble.toStringValues(rows.toArray(new IntegerDouble[0]), fmt));
  }

  @Test
  void reports() {
    var a = new ErrorHashMap();
    assertFalse(a.hasErrors());
    var e = new Exception("missing atom");
    e.setStackTrace(
        new StackTraceElement[] {
          new StackTraceElement("Reader", "parse", "Reader.java", 15),
          new StackTraceElement("Batch", "run", "Batch.java", 40)
        });
    a.addAll(List.of(e, e));
    assertTrue(a.hasErrors());
    assertEquals(1, a.getSize());
    assertTrue(a.toString().contains("Was called 2 times."));
    assertTrue(a.toString().contains("Batch.run"));
    assertTrue(a.toStringShortMessage().contains("Reader.parse"));
    assertFalse(a.toStringShortMessage().contains("Batch.run"));
    var b = new ErrorHashMap();
    b.add(a);
    assertTrue(b.toString().contains("Was called 1 times."));
    a.clear();
    assertFalse(a.hasErrors());
    assertEquals("", a.toStringShortMessage());
    assertTrue(b.hasErrors());
  }

  @Test
  void noFrames() {
    var reports = new ErrorHashMap();
    for (String label : List.of("missing atom", "bad bond", "missing atom")) {
      var e = new Exception(label);
      e.setStackTrace(new StackTraceElement[0]);
      reports.add(e);
    }
    assertEquals(2, reports.getSize());
    var full = reports.toString();
    assertTrue(full.contains("Was called 2 times."));
    assertTrue(full.contains("Was called 1 times."));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, reports::toStringShortMessage);
    else {
      var summary = reports.toStringShortMessage();
      assertTrue(summary.contains("bad bond"));
      assertTrue(summary.contains("missing atom"));
      assertEquals(2, summary.lines().filter("The exception:"::equals).count());
    }
  }
}
