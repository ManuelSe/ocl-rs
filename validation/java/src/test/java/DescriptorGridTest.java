import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.SimilarityMulticore;
import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.util.datamodel.*;
import java.awt.Point;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DescriptorGridTest {
  @TempDir Path temporary;

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static double normalized(int common, int union, double exponent) {
    double t = (float) common / (float) union;
    return (float) (1 - Math.pow(1 - Math.pow(t, exponent), 1 / exponent));
  }

  // For a three-atom C-C-X chain the five path labels are known by inspection.
  // Translate a seeded bit position into the compatibility layout of eight longs.
  private static long[] pathWords(String end) {
    long[] result = new long[8];
    for (String label : List.of("C", end, "C-C", "C-" + end, "C-C-" + end)) {
      int bit = new Random(label.hashCode()).nextInt(512);
      int shift = bit / 16 + (bit % 2 == 0 ? 32 : 0);
      result[bit % 16 / 2] |= 1L << shift;
    }
    return result;
  }

  @Test
  void descriptorsAndRows() {
    var paths = DescriptorHandlerLongPFP512.getDefaultInstance();
    var spheres = DescriptorHandlerHashedCFp.getDefaultInstance();
    assertEquals("PathFp", paths.getInfo().shortName);
    assertEquals("SphereFp", spheres.getInfo().shortName);
    assertEquals("1.1", paths.getVersion());
    assertEquals("2.1", spheres.getVersion());
    var feed = List.of("CCO", "CCN", "OCC", "c1ccccc1");
    List<IdentifiedObject<long[]>> x = new ArrayList<>();
    List<int[]> y = new ArrayList<>();
    for (int i = 0; i < feed.size(); i++) {
      var m = mol(feed.get(i));
      long[] p = paths.createDescriptor(m);
      int[] s = spheres.createDescriptor(m);
      assertEquals(8, p.length);
      assertEquals(32, s.length);
      assertArrayEquals(p, paths.getThreadSafeCopy().createDescriptor(m));
      assertArrayEquals(s, spheres.getThreadSafeCopy().createDescriptor(m));
      x.add(new IdentifiedObject<>(p, 100 - 7 * i));
      y.add(s);
    }
    assertArrayEquals(x.get(0).getData(), x.get(2).getData());
    assertArrayEquals(y.get(0), y.get(2));
    assertFalse(Arrays.equals(y.get(0), y.get(1)));
    assertArrayEquals(pathWords("O"), x.get(0).getData());
    assertArrayEquals(pathWords("N"), x.get(1).getData());
    // The three N/O label pairs collide in this particular 512-bit representation.
    assertArrayEquals(x.get(0).getData(), x.get(1).getData());
    assertFalse(Arrays.equals(x.get(0).getData(), x.get(3).getData()));
    // Verify the normalized Tanimoto definition from the set memberships, independent of word
    // packing.
    var engine = new SimilarityMulticore<>(paths, 2);
    engine.run(x, x);
    Map<Point, Double> expected = new HashMap<>();
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) {
        var a = x.get(i);
        var b = x.get(j);
        BitSet common = BitSet.valueOf(a.getData());
        BitSet union = (BitSet) common.clone();
        common.and(BitSet.valueOf(b.getData()));
        union.or(BitSet.valueOf(b.getData()));
        double score = normalized(common.cardinality(), union.cardinality(), 0.85);
        assertEquals(score, paths.getSimilarity(a.getData(), b.getData()));
        double stored = Math.max(0.01, score);
        assertEquals(stored, engine.getSimilarityMatrix().get(i, j));
        expected.put(new Point((int) a.getId(), (int) b.getId()), stored);
        int intersection = 0, either = 0;
        for (int bit = 0; bit < 1024; bit++) {
          boolean left = (y.get(i)[bit / 32] & (1 << (bit % 32))) != 0;
          boolean right = (y.get(j)[bit / 32] & (1 << (bit % 32))) != 0;
          if (left && right) intersection++;
          if (left || right) either++;
        }
        assertEquals(
            normalized(intersection, either, 0.6), spheres.getSimilarity(y.get(i), y.get(j)));
      }
    while (engine.hasMoreResults()) {
      ScorePoint result = engine.getNextResult();
      assertEquals(expected.remove(result), Double.valueOf(result.getScore()));
    }
    assertTrue(expected.isEmpty());
  }

  @Test
  void objectIdentity() {
    IdentifiedObject<String> item = new IdentifiedObject<>();
    IIdentifiedObject<String> view = item;
    assertNull(item.getData());
    item.setData("CO");
    item.setId(41);
    assertEquals("CO", view.getData());
    assertEquals(41, view.getId());
    view.setId(1L << 34);
    view.setData("OC");
    assertEquals(1L << 34, item.getId());
    assertEquals("OC", item.getData());
    assertEquals("17179869184", item.toString());
    var first = new IdentifiedObject<>("C", -1);
    var mid = new IdentifiedObject<>("N", 0);
    var last = new IdentifiedObject<>("O", 1L << 34);
    assertEquals(0, item.compareTo(last));
    assertEquals(0, IdentifiedObject.getComparatorId().compare(item, last));
    assertEquals(
        Map.of(-1L, "C", 0L, "N", 1L << 34, "O"),
        IdentifiedObject.getHashMap(List.of(item, first, mid, last)));
    var rows = new IdentifiedObject<?>[] {last, first, mid};
    IdentifiedObject.shuffleArray(rows);
    assertEquals(Set.of(first, mid, last), Set.of(rows));
    Arrays.sort(rows, IdentifiedObject.getComparatorId());
    assertArrayEquals(new Object[] {first, mid, last}, rows);
  }

  @Test
  void scoreRecords() throws Exception {
    var f = temporary.resolve("scores.tsv");
    Files.writeString(f, "8\t4\t0.625\n3\t9\t1.0\n");
    var rows = ScorePoint.read(f.toFile());
    var blank = new ScorePoint();
    assertEquals(new Point(-1, -1), blank);
    var pair = new Point(8, 4);
    var record = new ScorePoint(pair);
    record.setScore(0.625);
    assertEquals(record, rows.get(0));
    assertEquals(record.getScore(), rows.get(0).getScore());
    assertEquals("x 8 y 4 0.625", record.toString());
    var secondary = new ScorePoint(pair, 1);
    assertEquals(new ScorePoint(8, 4, 1), secondary);
    assertEquals(new ScorePoint(8, 4), secondary);
    assertEquals(1, secondary.getScore());
    assertTrue(ScorePoint.getComparatorScore().compare(record, secondary) < 0);
    assertArrayEquals(new int[] {8, 3}, ScorePoint.extractX(rows));
    rows.sort(ScorePoint.getComparatorX());
    assertArrayEquals(new int[] {3, 8}, ScorePoint.extractX(rows));
    rows.sort(ScorePoint.getComparatorY());
    assertArrayEquals(new int[] {8, 3}, ScorePoint.extractX(rows));
  }
}
