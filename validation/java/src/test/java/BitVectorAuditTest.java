import static com.actelion.research.chem.SSSearcherWithIndex.*;
import static java.nio.charset.StandardCharsets.US_ASCII;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.DescriptorHandlerFFP512;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.util.BitUtils;
import com.actelion.research.util.datamodel.IntVec;
import java.util.*;
import org.junit.jupiter.api.Test;

class BitVectorAuditTest {
  @Test
  void negativeOffset() {
    // bit-index-001. The pinned guards both accept negative indices.
    for (int count : new int[] {1, 2, 16}) {
      var words = new int[count];
      var v = new IntVec(count);
      for (int i : new int[] {-1, -2, -31, -32, -33, -64, Integer.MIN_VALUE}) {
        assertTrue(BitUtils.isValidBitIndex(words, i));
        assertTrue(v.isValidBitIndex(i));
      }
      // What can happen if a caller trusts the guard.
      BitUtils.setBit(words, -1);
      v.setBit(-1);
      assertTrue(BitUtils.isBitSet(words, 31));
      assertTrue(v.isBitSet(31));
      assertThrows(IndexOutOfBoundsException.class, () -> BitUtils.isBitSet(words, -32));
      assertThrows(IndexOutOfBoundsException.class, () -> v.isBitSet(-32));
    }
  }

  @Test
  void boundsControl() {
    for (int count = 0; count <= 32; count++) {
      var words = new int[count];
      var v = new IntVec(count);
      assertEquals(32 * count, v.sizeBits());
      for (int i = 0; i <= 32 * count + 32; i++) {
        boolean expected = i < 32 * count;
        assertEquals(expected, BitUtils.isValidBitIndex(words, i));
        assertEquals(expected, v.isValidBitIndex(i));
      }
      assertFalse(BitUtils.isValidBitIndex(words, Integer.MAX_VALUE));
      assertFalse(v.isValidBitIndex(Integer.MAX_VALUE));
    }
  }

  @Test
  void individualBits() {
    for (int i = 0; i < 512; i++) {
      var words = new int[16];
      var v = new IntVec(16);
      int mask = (int) (1L << (i % 32));
      for (int repeat = 0; repeat < 2; repeat++) {
        BitUtils.setBit(words, i);
        v.setBit(i);
        for (int j = 0; j < 16; j++) {
          assertEquals(j == i / 32 ? mask : 0, words[j]);
          assertEquals(j == 15 - i / 32 ? mask : 0, v.get(j));
        }
        assertTrue(BitUtils.isBitSet(words, i));
        assertTrue(v.isBitSet(i));
        assertEquals(1, v.getBitsSet());
        assertEquals(List.of(i), v.getIndicesBitsSet());
      }
      int[] binary = new int[512];
      binary[i] = 1;
      assertArrayEquals(binary, v.getBitWise());
      var copy = new IntVec(v);
      copy.switchBit(i);
      assertEquals(0, copy.getBitsSet());
      assertEquals(1, v.getBitsSet());
      for (int repeat = 0; repeat < 2; repeat++) {
        BitUtils.unsetBit(words, i);
        v.unsetBit(i);
        assertArrayEquals(new int[16], words);
        assertEquals(0, v.getBitsSet());
      }
    }
  }

  @Test
  void populationCounts() {
    for (int field = 0; field < 65536; field++) {
      int count = 0;
      for (int x = field; x != 0; x /= 2) count += x % 2;
      for (int shift = 0; shift < 64; shift += 16) {
        long word = (long) field << shift;
        assertEquals(count, BitUtils.bitCount(word));
        assertEquals(64 - count, BitUtils.bitCount(~word));
      }
    }
  }

  private record Fingerprint(Set<Integer> keys, int[] words, long[] wide) {}

  private static Fingerprint fingerprint(int pattern) {
    var keys = new TreeSet<Integer>();
    int[] words = new int[16];
    long[] wide = new long[8];
    // Six independent groups with unequal cardinalities and signed bit boundaries.
    int[][] groups = {
      {0},
      {31, 32},
      {63, 64, 127},
      {128, 255, 256, 511},
      {1, 2, 3, 4, 5},
      {321, 353, 385, 417, 449, 481}
    };
    for (int i = 0; i < groups.length; i++)
      if ((pattern & (1 << i)) != 0)
        for (int k : groups[i]) {
          assertTrue(keys.add(k));
          words[k / 32] |= 1 << (31 - k % 32);
          wide[k / 64] |= 1L << (63 - k % 64);
        }
    return new Fingerprint(keys, words, wide);
  }

  @Test
  void encodings() {
    var small = new DescriptorHandlerFFP512();
    var large = new DescriptorHandlerLongFFP512();
    assertEquals("1.2.1", small.getVersion());
    assertEquals(small.getVersion(), large.getVersion());
    for (int pattern = 0; pattern < 64; pattern++) {
      var f = fingerprint(pattern);
      var hex = new StringBuilder();
      for (int w : f.words) hex.append(HexFormat.of().withUpperCase().toHexDigits(w));
      String text = hex.toString();
      byte[] bytes = text.getBytes(US_ASCII);
      assertEquals(text, getHexStringFromIndex(f.words));
      assertArrayEquals(f.words, getIndexFromHexString(text));
      assertArrayEquals(f.words, getIndexFromHexString(bytes));
      assertArrayEquals(f.wide, getLongIndexFromHexString(text));
      assertArrayEquals(f.wide, getLongIndexFromHexString(bytes));
      assertArrayEquals(f.words, small.decode(text));
      assertArrayEquals(f.wide, large.decode(bytes));
      String encoded = small.encode(f.words);
      assertEquals(encoded, large.encode(f.wide));
      assertArrayEquals(f.words, small.decode(encoded.getBytes(US_ASCII)));
      assertArrayEquals(f.wide, large.decode(encoded));
    }
    assertNull(getIndexFromHexString("1234567"));
    assertNull(getLongIndexFromHexString("12345678"));
  }

  @Test
  void setSimilarities() {
    var small = new DescriptorHandlerFFP512();
    var large = new DescriptorHandlerLongFFP512();
    var all = new ArrayList<Fingerprint>();
    for (int pattern = 0; pattern < 64; pattern++) all.add(fingerprint(pattern));
    for (var a : all)
      for (var b : all) {
        var common = new HashSet<>(a.keys);
        common.retainAll(b.keys);
        var union = new HashSet<>(a.keys);
        union.addAll(b.keys);
        int n = common.size();
        float ratio = (float) n / union.size();
        float cosine = n / (float) Math.sqrt(a.keys.size() * b.keys.size());
        assertEquals(ratio, getSimilarityTanimoto(a.words, b.words));
        assertEquals(ratio, getSimilarityTanimoto(a.wide, b.wide));
        assertEquals(ratio, small.getSimilarity(a.words, b.words));
        assertEquals(ratio, large.getSimilarity(a.wide, b.wide));
        assertEquals(cosine, getSimilarityAngleCosine(a.words, b.words));
        assertEquals(n, IntVec.getOverlappingBitCount(a.words, b.words));
        double value = union.isEmpty() ? 0.0 : (double) n / union.size();
        assertEquals(value, IntVec.getTanimotoDistBitWise(a.words, b.words));
        assertEquals(1 - value, IntVec.getTanimotoDistInvBitWise(a.words, b.words));
      }
    for (int pattern = 0; pattern < 64; pattern++) {
      assertArrayEquals(fingerprint(pattern).words, all.get(pattern).words);
      assertArrayEquals(fingerprint(pattern).wide, all.get(pattern).wide);
    }
    assertEquals(0, small.getSimilarity(new int[0], all.get(1).words));
    assertEquals(0, large.getSimilarity(null, all.get(1).wide));
  }
}
