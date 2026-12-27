import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.datamodel.IntArray;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class IntegerBufferTest {
  private static final boolean PIN = true;

  @Test
  void smallGrowth() throws Exception {
    for (var a : List.of(new IntArray(0),new IntArray(1),new IntArray(new int[]{3}),
                         new IntArray(new int[0]),IntArray.read(bytes("1 0 -1 3 ")))) {
      if (a.length()==0 && a.getCapacity()==1) assertEquals(0,a.add(3));
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.add(8));
      } else {
        int n = a.length();
        for (int k=0;k<65;k++) assertEquals(n+k,a.add(k+8));
        if (n==1) assertEquals(3,a.get(0));
        assertEquals(72,a.get(n+64));
      }
    }
  }

  @Test
  void operations() {
    var a = new IntArray(2);
    var expected = new ArrayList<Integer>();
    Random rng = new Random(514);
    for (int k=0; k<512; k++) {
      int v = rng.nextInt(25)-12;
      if (k%7==0 && !expected.isEmpty()) {
        assertEquals(expected.remove(expected.size()-1).intValue(),a.removeLast());
      } else if (k%5==0) {
        a.removeValue(v);
        expected.removeIf(i -> i==v);
      } else {
        assertEquals(expected.size(),a.add(v));
        expected.add(v);
      }
      assertEquals(expected,a.toList());
      assertEquals(expected.stream().mapToLong(i -> i).sum(),a.sum());
      assertEquals(expected.stream().mapToInt(i -> i).max().orElse(Integer.MIN_VALUE),a.max());
      assertEquals(expected.contains(v),a.contains(v));
    }
    var copy = new IntArray(a);
    a.clear();
    assertEquals(0,a.length());
    assertEquals(expected,copy.toList());
    IntArray.shuffle(copy);
    copy.sort();
    Collections.sort(expected);
    assertEquals(expected,copy.toList());
    copy.reset();
    assertEquals(0,copy.length());
  }

  @Test
  void fullWords() {
    for (int n : new int[]{0,1,3,17}) {
      int[] words = new int[n];
      Arrays.fill(words, Integer.MIN_VALUE);
      IntArray.setAllBits(words);
      for (int w : words) assertEquals(PIN ? 20 : 32,Integer.bitCount(w));
    }
  }

  @Test
  void wordControls() {
    int[] src = {Integer.MAX_VALUE, Integer.MIN_VALUE, -1};
    var a = new IntArray();
    a.add(src);
    a.add(new byte[]{-128,-1,127});
    a.add(List.of(0,Integer.MAX_VALUE));
    assertEquals(2L * Integer.MAX_VALUE + Integer.MIN_VALUE - 1 - 128 - 1 + 127,a.sum());
    assertEquals(Integer.MAX_VALUE,IntArray.max(src));
    assertTrue(IntArray.equals(src,src.clone()));
    assertFalse(IntArray.equals(src,new int[]{0,1,2}));
    assertFalse(IntArray.equals(src,new int[0]));
    assertArrayEquals(src,Arrays.copyOf(a.get(),3));
    assertEquals(List.of(Integer.MAX_VALUE,Integer.MIN_VALUE,-1),IntArray.toList(src));
  }

  @Test
  void sameLength() {
    for (int[] src : List.of(new int[0],new int[]{3,-1})) {
      int[] v = IntArray.resize(src,src.length);
      if (PIN) assertNull(v);
      else assertArrayEquals(src,v);
    }
  }

  @Test
  void resizing() {
    int[] src = {2,-3,4};
    for (int n : new int[]{0,1,2,4,16})
      assertArrayEquals(Arrays.copyOf(src,n), IntArray.resize(src,n));
    assertArrayEquals(new int[]{2,-3,4},src);
  }

  @Test
  void valueIdentity() {
    var a = new IntArray();
    a.add(3);
    var b = new IntArray(new int[]{3});
    assertEquals(a,b);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals(3));
      assertNotEquals(a.hashCode(),b.hashCode());
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals(3));
      assertEquals(a.hashCode(),b.hashCode());
      assertEquals(1, new HashSet<>(List.of(a,b)).size());
    }
    a.calculateHashCode();
    assertEquals(a.hashCode(),b.hashCode());
    for (int i=4; i<=12; i++) {
      if ((i&1)==0) a.set(0,i);
      else a.get()[0]=i;
      var c = new IntArray(new int[]{i});
      assertEquals(c,a);
      assertEquals(!PIN,c.hashCode()==a.hashCode());
    }
  }

  @Test
  void hashControls() {
    var a = new IntArray(8);
    a.add(new int[]{4,3,2});
    a.calculateHashCode();
    var b = new IntArray(a);
    assertEquals(a,b);
    assertEquals(a.hashCode(),b.hashCode());
    a.set(1,9);
    assertNotEquals(b,a);
    assertEquals(3,b.get(1));
    assertNotEquals(a, new IntArray(2));
  }

  private static InputStream bytes(String text) {
    return new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8));
  }

  @Test
  void localeTransfer() throws IOException {
    var saved = Locale.getDefault(Locale.Category.FORMAT);
    var a = new IntArray(new int[]{-5,7,0});
    try {
      Locale.setDefault(Locale.Category.FORMAT,Locale.US);
      String ascii = a.write2String();
      Locale.setDefault(Locale.Category.FORMAT,Locale.forLanguageTag("ar-EG"));
      String local = a.write2String();
      if (PIN) {
        assertNotEquals(ascii,local);
        assertThrows(NumberFormatException.class, () -> IntArray.read(bytes(local)));
      } else {
        assertEquals(ascii,local);
        assertEquals(a,IntArray.read(bytes(local)));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT,saved);
    }
  }

  @Test
  void wireControls() throws IOException {
    var a = IntArray.read("-12;0, 17  17");
    assertEquals("-12:0:17:17",a.toString(":"));
    assertEquals(a,IntArray.read(bytes(a.write2String())));
    assertEquals(-12,IntArray.parseInteger(bytes("-12")));
    assertThrows(NumberFormatException.class, () -> IntArray.parseInteger(bytes("x")));
    assertEquals(a.getCapacity(),new IntArray(a).getCapacity());
  }
}
