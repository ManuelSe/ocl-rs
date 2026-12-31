import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.ByteArray;
import com.actelion.research.util.ByteArrayComparator;
import org.junit.jupiter.api.Test;

class UnsignedBytesTest {
  @Test
  void unsignedOrderAndPrefixes() {
    var signed = new ByteArrayComparator();
    for (int x = 0; x < 256; x++) {
      byte[] a = {(byte) x};
      for (int y = 0; y < 256; y++) {
        byte[] b = {(byte) y};
        assertEquals(Integer.compare(x, y), ByteArray.compareArrays(a, b));
        assertEquals(Integer.compare(x, y), ByteArray.compareArrays(a, b, 1));
        assertEquals(0, ByteArray.compareArrays(a, b, 0));
        assertEquals(Integer.compare(a[0], b[0]), signed.compare(a, b));
      }
    }
  }

  @Test
  void implicitZeros() {
    byte[] one = {1}, padded = {1, 0, 0}, longer = {1, 0, 1};
    assertEquals(0, ByteArray.compareArrays(one, padded));
    assertEquals(0, ByteArray.compareArrays(padded, one));
    assertEquals(-1, ByteArray.compareArrays(one, longer));
    assertEquals(1, ByteArray.compareArrays(longer, one));
    assertEquals(0, ByteArray.compareArrays(one, longer, 1));
    assertThrowsExactly(RuntimeException.class, () -> ByteArray.compareArrays(one, padded, 2));
    assertThrowsExactly(RuntimeException.class, () -> ByteArray.compareArrays(padded, one, 2));
  }
}
