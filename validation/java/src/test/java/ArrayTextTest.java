import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.ArrayUtilsCalc;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ArrayTextTest {
  private static final boolean PIN = true;

  @Test void shifts() {
    for (int size=0; size<=32; size++) {
      for (int n=-size; n<=size; n++) rotation(size,n);
    }
  }

  private void rotation(int size, int n) {
    int[] a = new int[size];
    List<Integer> expected = new ArrayList<>();
    for (int i=0; i<size; i++) expected.add(a[i]=100+i);
    if (size>0) Collections.rotate(expected,-(n%size));
    ArrayUtilsCalc.shift(a,n);
    assertEquals(expected,ArrayUtilsCalc.toList(a));
  }

  @Test void distantShifts() {
    for (int n : new int[] {-4,-10,Integer.MIN_VALUE,Integer.MAX_VALUE}) {
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> rotation(3,n));
      else rotation(3,n);
    }
    if (!PIN) for (int s=0; s<=32; s++)
      for (int n : new int[] {Integer.MIN_VALUE, -10001, 10001, Integer.MAX_VALUE}) rotation(s,n);
  }

  @Test void aligned() {
    assertEquals("  1 -22\n 33   4\n",ArrayUtilsCalc.toStringFormatted(new int[]{1,-22},new int[]{33,4}));
    assertEquals("",ArrayUtilsCalc.toStringFormatted(new int[0][0]));
  }

  @Test void signedWidth() {
    String s = ArrayUtilsCalc.toStringFormatted(new int[][]{{Integer.MIN_VALUE,1},{2,-3}});
    assertEquals(PIN ? "-2147483648  1\n 2 -3\n" :
        "-2147483648           1\n          2          -3\n",s);
  }

  @Test void copies() {
    int[] a = {-1,2,3};
    List<Integer> l = ArrayUtilsCalc.toList(a);
    a[0]=0;
    assertEquals(Arrays.asList(-1,2,3),l);
    assertArrayEquals(new int[]{-1,2,3},ArrayUtilsCalc.toIntArray(l));
    String[] b = {"C","Cl"};
    List<String> m = ArrayUtilsCalc.toList(b);
    b[0]="O";
    assertArrayEquals(new String[]{"C","Cl"},ArrayUtilsCalc.toArray(m));
    assertArrayEquals(new String[][]{{"C","Cl"},{"O","Cl"}},
        ArrayUtilsCalc.toArrayStrStr(Arrays.asList(m,Arrays.asList(b))));
    assertNull(ArrayUtilsCalc.toList((String[]) null));
    assertNull(ArrayUtilsCalc.toList((int[]) null));
  }

  @Test void numericConversions() {
    assertArrayEquals(new double[]{1.25,-0.0},ArrayUtilsCalc.toDoubleArray(Arrays.asList(1.25,-0.0)));
    assertArrayEquals(new double[]{-1,0,3},ArrayUtilsCalc.toDoubleArray(new int[]{-1,0,3}));
    assertArrayEquals(new int[]{-1,1,0,Integer.MAX_VALUE,Integer.MIN_VALUE},
        ArrayUtilsCalc.toIntArray(new double[]{-1.9,1.9,Double.NaN,1e20,-1e20}));
  }

  @Test void search() {
    int[] a = {0,-2,4,-2};
    assertEquals(1,ArrayUtilsCalc.indexOf(a,-2));
    assertEquals(3,ArrayUtilsCalc.lastIndexOf(a,-2));
    assertEquals(-1,ArrayUtilsCalc.indexOf(a,5));
    assertEquals(-1,ArrayUtilsCalc.lastIndexOf(a,5));
    assertEquals(0,ArrayUtilsCalc.indexOf(new String[]{"abc"},new String("abc")));
    assertEquals(-1,ArrayUtilsCalc.indexOf(new String[]{"ab"},"abc"));
    assertEquals(1,ArrayUtilsCalc.lastIndexOfNot(new byte[]{-2,-1,-2},-2));
    assertEquals(-1,ArrayUtilsCalc.lastIndexOfNot(new byte[]{-2},-2));
  }

  @Test void extremes() {
    int[] a = {1,-3,4,0};
    assertEquals(-3,ArrayUtilsCalc.min(a));
    assertEquals(4,ArrayUtilsCalc.max(a));
    assertEquals(-1,ArrayUtilsCalc.max(new byte[]{-128,-1}));
    assertEquals(-1,ArrayUtilsCalc.maxInt(Arrays.asList(-2,-1)));
    assertEquals(-1.25,ArrayUtilsCalc.maxDouble(Arrays.asList(-2.0,-1.25)));
    assertEquals(0,ArrayUtilsCalc.max(new double[0]));
    assertEquals(0,ArrayUtilsCalc.min(new int[0]));
    assertEquals(-0.0,ArrayUtilsCalc.min(new double[]{0.0,-0.0}));
    assertEquals(0.0,ArrayUtilsCalc.max(new double[]{-0.0,0.0}));
    assertTrue(Double.isNaN(ArrayUtilsCalc.min(new double[]{0,Double.NaN})));
    double[][] d = {{-9,0},{9,-2},{3,4}};
    float[][] f = {{-9,0},{9,-2},{3,4}};
    assertEquals(-2,ArrayUtilsCalc.min(d,1));
    assertEquals(-2,ArrayUtilsCalc.min(f,1));
    assertEquals(4,ArrayUtilsCalc.max(d,1));
    assertEquals(4,ArrayUtilsCalc.max(f,1));
  }

  @Test void fill() {
    int[] a = {4,5};
    ArrayUtilsCalc.set(a,-3);
    assertArrayEquals(new int[]{-3,-3},a);
    int[][] ints = {{8,9},a};
    short[][] shorts = {{1},{2}};
    double[][] doubles = {{1},{2}};
    float[][] floats = {{1},{2}};
    ArrayUtilsCalc.set(ints,1);
    ArrayUtilsCalc.set(shorts,(short)-1);
    ArrayUtilsCalc.set(doubles,-0.0);
    ArrayUtilsCalc.set(floats,3.25f);
    assertArrayEquals(new int[]{1,1},a);
    assertEquals(-1,shorts[1][0]);
    assertEquals(-0.0,doubles[1][0]);
    assertEquals(3.25f,floats[1][0]);
    ArrayUtilsCalc.set(doubles[1],2.0);
    ArrayUtilsCalc.set(floats[1],0.0f);
    assertEquals(2.0,doubles[1][0]);
    assertEquals(0.0f,floats[1][0]);
  }

  @Test void tokens() {
    int[] a = {1,-2,0};
    assertArrayEquals(a,ArrayUtilsCalc.readIntArray("[1, -2,, 0]"));
    assertArrayEquals(a,ArrayUtilsCalc.readIntArray("1| -2#0","#|"));
    assertArrayEquals(a,ArrayUtilsCalc.readIntArray(ArrayUtilsCalc.toString(a)));
    assertArrayEquals(new double[]{-0.0,0.5,100},ArrayUtilsCalc.readDoubleArray("[-0 .5 1e2]"," "));
    assertEquals(Arrays.asList(1,-2,0),ArrayUtilsCalc.parseInteger("1|-2#0","#|"));
    assertThrows(NumberFormatException.class, () -> ArrayUtilsCalc.parseInteger("1, 2",","));
    assertThrows(NumberFormatException.class, () -> ArrayUtilsCalc.readIntArray("2147483648"));
  }

  @Test void bits() {
    String zeros = String.join(" ",Collections.nCopies(31,"0"));
    assertEquals("1 "+zeros,ArrayUtilsCalc.toStringBinary(Integer.MIN_VALUE));
    assertEquals("[1 "+zeros+" "+zeros+" 1]",
        ArrayUtilsCalc.toStringBinary(new int[]{Integer.MIN_VALUE,1}));
    assertEquals("[128, 255, 0, 127]",ArrayUtilsCalc.toString(new byte[]{-128,-1,0,127}));
  }

  @Test void lists() {
    List<Integer> a = Arrays.asList(1,-2,0);
    assertEquals("[1,-2,0]",ArrayUtilsCalc.toString(a));
    assertEquals("1||-2||0",ArrayUtilsCalc.toStringNoBrackets(a,"||"));
    assertEquals("1 -2\n0\n",ArrayUtilsCalc.toStringIntegerList(a,2));
    assertEquals("1 -2\n4294967296\n",ArrayUtilsCalc.toStringLongList(Arrays.asList(1L,-2L,1L<<32),2));
    assertArrayEquals(new String[]{"1","-2","0"},ArrayUtilsCalc.toStringArray(a));
    assertEquals("1 -2 0",ArrayUtilsCalc.toStringPure(new int[]{1,-2,0}));
    assertEquals("[1,-2]\n[]\n",ArrayUtilsCalc.toStringIntArrays(Arrays.asList(new int[]{1,-2},new int[0])));
    assertEquals("1,-2\n0,3\n",ArrayUtilsCalc.toString(new int[][]{{1,-2},{0,3}}));
    assertEquals("[C,null]",ArrayUtilsCalc.toString(new Object[]{"C",null}));
  }

  @Test void decimalForms() {
    double[] v = {1.25,-0.5};
    assertEquals("[1.25,-0.5]",ArrayUtilsCalc.toString(v));
    assertEquals("1.25\t-0.5",ArrayUtilsCalc.toStringPure(v));
    assertEquals("1.25,-0.5\n",ArrayUtilsCalc.toString(new double[][]{v}));
    DecimalFormat de = new DecimalFormat("0.0",DecimalFormatSymbols.getInstance(Locale.GERMANY));
    assertEquals("[1,2,-0,5]",ArrayUtilsCalc.toString(v,de));
    DecimalFormat fmt = new DecimalFormat("0.00");
    String x = fmt.format(1.25), y = fmt.format(-0.5);
    assertEquals(x+","+y,ArrayUtilsCalc.toString(v,2));
    assertEquals(x+","+y,ArrayUtilsCalc.toString(new float[]{1.25f,-0.5f},2));
    assertEquals(x+" "+y+"\n"+y,ArrayUtilsCalc.toString(new double[][]{v,{-0.5}},2));
    assertEquals(new DecimalFormat("0").format(2),ArrayUtilsCalc.toStringNoDigits(new double[]{2.5}));
  }

  @Test void rowFill() {
    int[][] ints = {{},{2,3}};
    double[][] doubles = {{},{2,3}};
    short[][] shorts = {{},{2,3}};
    float[][] floats = {{},{2,3}};
    ArrayUtilsCalc.set(ints,7);
    ArrayUtilsCalc.set(doubles,7.0);
    ArrayUtilsCalc.set(shorts,(short)7);
    ArrayUtilsCalc.set(floats,7f);
    assertArrayEquals(PIN ? new int[]{2,3} : new int[]{7,7},ints[1]);
    assertArrayEquals(PIN ? new double[]{2,3} : new double[]{7,7},doubles[1]);
    assertArrayEquals(PIN ? new short[]{2,3} : new short[]{7,7},shorts[1]);
    assertArrayEquals(PIN ? new float[]{2,3} : new float[]{7,7},floats[1]);
    int[][] backwards = {{2,3},{}};
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> ArrayUtilsCalc.set(backwards,7));
    else ArrayUtilsCalc.set(backwards,7);
    assertArrayEquals(new int[]{7,7},backwards[0]);
  }

  @Test void rowText() {
    int[][] a = {{2},{3,4}};
    double[][] b = {{2},{3,4}};
    assertEquals(PIN ? "2\n3\n" : "2\n3,4\n",ArrayUtilsCalc.toString(a));
    assertEquals(PIN ? "2.0\n3.0\n" : "2.0\n3.0,4.0\n",ArrayUtilsCalc.toString(b));
    assertEquals(PIN ? " 2\n 3\n" : " 2\n 3  4\n",ArrayUtilsCalc.toStringFormatted(a));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class,
        () -> ArrayUtilsCalc.toStringFormatted(a[1],a[0]));
    else assertEquals(" 3  4\n 2\n",ArrayUtilsCalc.toStringFormatted(a[1],a[0]));
  }

  @Test void stringRows() {
    List<String> a = Arrays.asList("A","B"), b = Collections.singletonList("C");
    String[][] rows = ArrayUtilsCalc.toArrayStrStr(Arrays.asList(a,b));
    assertArrayEquals(PIN ? new String[]{"C",null} : new String[]{"C"},rows[1]);
    if (PIN) {
      assertThrows(IndexOutOfBoundsException.class, () -> ArrayUtilsCalc.toArrayStrStr(Collections.emptyList()));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> ArrayUtilsCalc.toArrayStrStr(Arrays.asList(b,a)));
    } else {
      assertEquals(0,ArrayUtilsCalc.toArrayStrStr(Collections.emptyList()).length);
      assertArrayEquals(new String[]{"A","B"},ArrayUtilsCalc.toArrayStrStr(Arrays.asList(b,a))[1]);
    }
  }

  // Abort a non-progressing traversal without a timeout or heap pressure.
  private static class Stop extends RuntimeException {}
  private static <T> List<T> bounded(T item) {
    return new AbstractList<T>() {
      int calls;
      public int size() {
        if (++calls>12) throw new Stop();
        return 1;
      }
      public T get(int i) { return item; }
    };
  }

  @Test void nonpositiveWidth() {
    Class<? extends RuntimeException> error = PIN ? Stop.class : IllegalArgumentException.class;
    for (int width : new int[]{0,-1}) {
      assertThrows(error, () -> ArrayUtilsCalc.toStringIntegerList(bounded(4),width));
      assertThrows(error, () -> ArrayUtilsCalc.toStringLongList(bounded(4L),width));
    }
    assertEquals("4\n",ArrayUtilsCalc.toStringIntegerList(bounded(4),1));
    assertEquals("4\n",ArrayUtilsCalc.toStringLongList(bounded(4L),1));
  }
}
