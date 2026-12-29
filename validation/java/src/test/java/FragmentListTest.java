import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.ListWithIntVecIdCode;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentListTest {
  private static final boolean PIN = true;

  private static ListWithIntVec sample(int... indices) {
    var a = new ListWithIntVec(3,19);
    for (int b : indices) assertTrue(a.addBit(b));
    a.calculateHash();
    return a;
  }

  @Test
  void membership() {
    Random rng = new Random(17);
    for (int k=0; k<64; k++) {
      var bits = sample();
      var expected = new LinkedHashSet<Integer>();
      for (int t=0; t<128; t++) {
        int b = rng.nextInt(96);
        assertEquals(expected.add(b), bits.addBit(b));
      }
      assertEquals(3,bits.getLengthIntVec());
      assertEquals(96,bits.sizeBits());
      assertEquals(expected.size(),bits.size());
      assertEquals(expected.size(),bits.getBitsSet());
      for (int i=0; i<96; i++) assertEquals(expected.contains(i), bits.isBitSet(i));
      int i=0;
      for (int b : expected) assertEquals(b,bits.get(i++));
      var sorted = new TreeSet<>(expected);
      assertEquals(String.join(", ",sorted.stream().map(Object::toString).toList()),bits.toString());
      var copy = new ListWithIntVec(bits);
      bits.calculateHash();
      assertEquals(copy,bits);
      assertEquals(copy.hashCode(),bits.hashCode());
      bits.reset();
      assertEquals(0,bits.size());
      assertEquals(expected.size(),copy.size());
    }
  }

  @Test
  void reuse() {
    var pool = new ContainerListWithIntVec(3,2);
    var a = pool.get();
    a.addBit(95);
    a.addBit(0);
    var b = pool.getWithCopy(a);
    assertNotSame(a,b);
    assertNotEquals(a.getPositionInContainer(),b.getPositionInContainer());
    assertEquals(a,b);
    var c = pool.get();
    assertEquals(0,c.size());
    assertFalse(c.isOverlap(b));
    c.addAllBits(sample(0,1,32));
    assertTrue(c.isOverlap(a));
    b.addAllBits(c);
    assertEquals("95 0 1 32",b.toStringArray());
    assertEquals("95 0",a.toStringArray());
    pool.back(a);
    var d = pool.get();
    assertSame(a,d);
    assertEquals(0,d.getBitsSet());
    pool.reset();
    assertEquals(0,pool.get().size());
  }

  private void selfCopy() {
    var a = sample(3,65);
    a.copyIntoThis(a);
    assertEquals(PIN ? "" : "3 65",a.toStringArray());
    assertEquals(PIN ? 0 : 2,a.getBitsSet());
  }

  @Test
  void differentWidths() {
    selfCopy();
    var a = new ListWithIntVec(1);
    a.addBit(5);
    var b = sample(2);
    if (PIN) {
      a.copyIntoThis(b);
      assertEquals("2",a.toStringArray());
      assertEquals(0,a.getBitsSet());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.copyIntoThis(a));
      assertEquals(0,b.getBitsSet());
    } else {
      assertThrows(IllegalArgumentException.class, () -> a.copyIntoThis(b));
      assertThrows(IllegalArgumentException.class, () -> b.copyIntoThis(a));
      assertTrue(a.isBitSet(5));
      assertTrue(b.isBitSet(2));
    }
  }

  @Test
  void otherObjects() {
    var a = sample(31);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals("31"));
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals("31"));
    }
  }

  @Test
  void order() {
    var a = sample(0,64,31);
    var b = sample(31,0,64);
    assertEquals(a,b);
    assertEquals(a.hashCode(),b.hashCode());
    assertNotEquals(a,sample(31,64));
    var c = new ListWithIntVecIdCode(b);
    assertEquals(a,c);
    assertEquals(c,a);
    assertNotEquals(a.toStringArray(),b.toStringArray());
  }

  private static InputStream input(String text) {
    return new ByteArrayInputStream(text.getBytes(java.nio.charset.StandardCharsets.US_ASCII));
  }

  @Test
  void persistence() throws Exception {
    for (var a : List.of(sample(), sample(31,63,95,0,32,64))) {
      var b = ListWithIntVec.read(input(a.write2String()));
      assertEquals(a,b);
      assertEquals(19,b.getPositionInContainer());
      assertEquals(a.toStringArray(),b.toStringArray());
      assertEquals(a.hashCode(),b.hashCode());
    }
    var c = new ListWithIntVecIdCode(3);
    c.addBit(5);
    c.setIdcode("eM@Hz@");
    c.setFrequency(3);
    var d = ListWithIntVecIdCode.read(input(c.write2String()));
    assertEquals(c,d);
    assertEquals("eM@Hz@",d.getIdCode());
    d.incrementFrequency();
    var f = new ListWithIntVecIdCode(d);
    f.addBit(94);
    d.add(f);
    assertEquals(8,d.getFrequency());
    assertEquals("8 eM@Hz@ 5, 94",d.toString());
  }

  @Test
  void truncatedId() {
    InputStream bounded = new ByteArrayInputStream(new byte[]{65}) {
      boolean eof;
      public int read() {
        if (eof) throw new AssertionError("read after EOF");
        int b = super.read();
        eof = b == -1;
        return b;
      }
    };
    if (PIN) {
      var error = assertThrows(AssertionError.class, () -> ListWithIntVecIdCode.read(bounded));
      assertEquals("read after EOF",error.getMessage());
    } else assertThrows(EOFException.class, () -> ListWithIntVecIdCode.read(bounded));
  }

  @Test
  void equalSelections() {
    // Bit positions on both sides of the 32-bit word boundaries.
    int[] edge = {0, 31, 32, 63, 64, 95};
    var up = new ListWithIntVec[64];
    var down = new ListWithIntVec[64];
    for (int mask = 0; mask < 64; mask++) {
      up[mask] = sample();
      down[mask] = sample();
      for (int i = 0; i < edge.length; i++) {
        int j = edge.length - 1 - i;
        if ((mask & (1 << i)) != 0) up[mask].addBit(edge[i]);
        if ((mask & (1 << j)) != 0) down[mask].addBit(edge[j]);
      }
      up[mask].calculateHash();
      down[mask].calculateHash();
    }
    for (int i = 0; i < 64; i++)
      for (int j = 0; j < 64; j++) {
        assertEquals(i == j, up[i].equals(down[j]));
        assertEquals(i == j, down[j].equals(up[i]));
        if (i == j) assertEquals(up[i].hashCode(), down[j].hashCode());
      }
  }
}
