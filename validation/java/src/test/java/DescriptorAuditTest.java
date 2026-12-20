import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class DescriptorAuditTest {
  private static DescriptorHandlerIntVector<int[]> counts() {
    var h = new DescriptorHandlerIntVector<int[]>();
    h.setCorrectionFactor(1.0);
    return h;
  }

  @Test
  void countControl() {
    var h = counts();
    assertEquals("1.0", h.getVersion());
    assertTrue(Float.isNaN(h.getSimilarity(null, new int[] {1})));
    assertEquals(0f, h.getSimilarity(new int[] {0, 1}, new int[] {1, 0}));
    assertEquals(1f, h.getSimilarity(new int[] {3, 4}, new int[] {3, 4}));
    // Two common counts, four in the union. Repeat at increasing scales.
    for (int k = 0; k <= 28; k++) {
      int unit = 1 << k;
      int[] a = {unit, unit};
      int[] b = {unit, 3 * unit};
      assertEquals(0.5f, h.getSimilarity(a, b));
      assertEquals(0.5f, h.getSimilarity(b, a));
      assertEquals(0.5f, h.getSimilarity(a, new int[] {3 * unit, unit}));
    }
  }

  @Test
  void countOverflow() {
    // descriptor-001. Each count fits in a signed int. Their union is 2^31.
    var h = counts();
    int[] a = {1 << 29, 1 << 29};
    int[] b = {1 << 29, 3 << 29};
    assertArrayEquals(b, h.decode(h.encode(b)));
    assertEquals(0f, h.getSimilarity(a, b));
    assertEquals(0f, h.getSimilarity(b, a));
  }

  @Test
  void copyControl() {
    var h = counts();
    var copy = h.getThreadSafeCopy();
    int[] a = {1, 1};
    int[] b = {1, 3};
    assertEquals(0.5f, copy.getSimilarity(a, b));
    assertArrayEquals(b, copy.decode(h.encode(b)));
    assertEquals(h.getVersion(), copy.getVersion());
    var other = counts();
    other.setCorrectionFactor(0.5);
    assertEquals((float) (Math.sqrt(2) - 0.5), other.getSimilarity(a, b));
    assertEquals(0.5f, h.getSimilarity(a, b));
  }

  @Test
  void sharedCorrection() {
    // descriptor-002. A worker receives a copy before the original is reconfigured.
    var h = counts();
    var worker = h.getThreadSafeCopy();
    int[] a = {1, 1};
    int[] b = {1, 3};
    assertEquals(0.5f, worker.getSimilarity(a, b));
    h.setCorrectionFactor(0.5);
    assertEquals((float) (Math.sqrt(2) - 0.5), h.getSimilarity(a, b));
    assertEquals((float) (Math.sqrt(2) - 0.5), worker.getSimilarity(a, b));
  }

  @Test
  void encodingControl() {
    var h = counts();
    int[] a = {1, 2, 3, 63, 64, 127, 128, 65536, Integer.MAX_VALUE};
    String s = h.encode(a);
    assertArrayEquals(a, h.decode(s));
    assertArrayEquals(a, h.decode(s.getBytes(UTF_8)));
    assertNull(h.decode((String) null));
    assertNull(h.decode((byte[]) null));
    assertTrue(h.calculationFailed(new int[0]));
    assertFalse(h.calculationFailed(a));
    var fp = new DescriptorHandlerLongCFP();
    assertTrue(fp.calculationFailed(fp.decode(fp.encode(null))));
    assertTrue(fp.calculationFailed(fp.decode(fp.encode(null).getBytes(UTF_8))));
  }

  @Test
  void failedMarker() {
    // descriptor-003. The handler's own marker is sent through the normal bit decoder.
    var h = counts();
    String marker = h.encode(new int[0]);
    assertEquals(DescriptorHandler.FAILED_STRING, marker);
    assertEquals(marker, h.encode(null));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.decode(marker));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.decode(marker.getBytes(UTF_8)));
    assertArrayEquals(new int[] {1}, h.decode(h.encode(new int[] {1})));
  }

  @Test
  void signedWordsCountsPairsAndRaggedArrays() {
    var codec = new DescriptorEncoder();
    // A long occupies the same bit stream as its high then low 32-bit word.
    for (int bit = 0; bit < 64; bit++) {
      long word = 1L << bit;
      long[] longs = {word, -1L, 0L};
      int[] ints = {(int) (word >>> 32), (int) word, -1, -1, 0, 0};
      byte[] bytes = codec.encodeLong(longs);
      assertArrayEquals(bytes, codec.encode(ints));
      assertArrayEquals(ints, codec.decode(bytes));
      assertArrayEquals(longs, codec.decodeLong(new String(bytes, UTF_8)));
    }
    byte[] bins = new byte[192];
    Arrays.fill(bins, 128, 192, (byte) 63);
    for (int i = 0; i < 64; i++) bins[i + 64] = (byte) i;
    byte[] packed = codec.encodeCounts(bins);
    assertTrue(packed.length < bins.length);
    assertArrayEquals(bins, codec.decodeCounts(packed));
    assertArrayEquals(bins, codec.decodeCounts(new String(packed, UTF_8)));
    int[][] pairs = {{0, 1}, {1, 32767}, {32767, 1}};
    assertArrayEquals(pairs, codec.decodePairs(codec.encodePairs(pairs)));
    int[][] rows = {{1, 2}, {}, {Integer.MAX_VALUE}, {4, 5, 6}};
    assertArrayEquals(rows, codec.decodeIntArray2D(codec.encodeIntArray2D(rows)));
  }

  @Test
  void sphereCountsFromGraphDistances() {
    var h = new DescriptorHandlerSkeletonSpheres();
    assertEquals("1.1", h.getVersion());
    for (int n = 1; n <= 12; n++) {
      var bins = h.createDescriptor(Runner.parse("C".repeat(n)));
      assertEquals(1024, bins.length);
      int observed = 0;
      for (byte count : bins) {
        assertTrue(count >= 0 && count <= 63);
        observed += count;
      }
      int expected = 0;
      for (int i = 0; i < n; i++) {
        int radii = 1 + Math.max(i, n - 1 - i);
        expected += Math.min(radii, 4) + Math.min(radii, 5);
      }
      assertEquals(expected, observed);
      assertArrayEquals(bins, h.decode(h.encode(bins)));
    }
  }

  @Test
  void molecularTraversalAndStereoControls() {
    var fp = new DescriptorHandlerLongCFP();
    var counts = new DescriptorHandlerSkeletonSpheres();
    assertEquals("2.1", fp.getVersion());
    for (var pair : List.of(
        List.of("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1OC(C)=O"),
        List.of("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "OC(=O)C(C)c1ccc(CC(C)C)cc1"),
        List.of("F[C@](Cl)(Br)I", "Cl[C@@](F)(Br)I"))) {
      var a = Runner.parse(pair.get(0));
      var b = Runner.parse(pair.get(1));
      assertEquals(a.getIDCode(), b.getIDCode());
      var words = fp.createDescriptor(a);
      var bins = counts.createDescriptor(a);
      assertEquals(16, words.length);
      assertArrayEquals(words, fp.getThreadSafeCopy().createDescriptor(b));
      assertArrayEquals(bins, counts.getThreadSafeCopy().createDescriptor(b));
      assertArrayEquals(words, fp.decode(fp.encode(words)));
      assertArrayEquals(bins, counts.decode(counts.encode(bins).getBytes(UTF_8)));
      assertEquals(1f, fp.getSimilarity(words, words));
      assertEquals(1f, counts.getSimilarity(bins, bins));
    }
    var s = Runner.parse("F[C@](Cl)(Br)I");
    var r = Runner.parse("F[C@@](Cl)(Br)I");
    assertNotEquals(s.getIDCode(), r.getIDCode());
    // These enantiomers collide in this fingerprint version. Never infer identity.
    assertArrayEquals(fp.createDescriptor(s), fp.createDescriptor(r));
    var left = fp.createDescriptor(Runner.parse("C[C@H](O)C(=O)O"));
    var right = fp.createDescriptor(Runner.parse("C[C@@H](O)C(=O)O"));
    assertFalse(Arrays.equals(left, right));
    assertEquals(fp.getSimilarity(left, right), fp.getSimilarity(right, left));
    assertTrue(fp.getSimilarity(left, right) < 1f);
  }

  @Test
  void cosineGeometry() {
    var c = new SimilarityCalculatorDoubleArray();
    double[] v = {3, 4};
    assertEquals(0.6f, c.getSimilarity(v, new double[] {1, 0}));
    assertEquals(0f, c.getSimilarity(v, new double[] {-4, 3}));
    assertEquals(1f, c.getThreadSafeCopy().getSimilarity(v, new double[] {6, 8}));
    assertEquals(-1f, c.getSimilarity(v, new double[] {-3, -4}));
    assertTrue(Float.isNaN(c.getSimilarity(v, new double[] {0, 0})));
  }
}
