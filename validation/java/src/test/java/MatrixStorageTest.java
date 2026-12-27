import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.util.DoubleVec;
import java.util.*;
import org.junit.jupiter.api.Test;

class MatrixStorageTest {
  private static final boolean PIN = true;

  private static Matrix m() {
    return new Matrix(new int[][]{{1,2,3},{4,5,6}});
  }

  private static void check(Matrix a, double... expected) {
    assertEquals(expected.length, a.getNumElements());
    for (int i=0; i<expected.length; i++)
      assertEquals(expected[i], a.get(i/a.cols(),i%a.cols()));
  }

  @Test void byteGrid() {
    for (int n : new int[]{1,2,16,256}) {
      byte[][] a = new byte[n][256/n];
      for (int i=0; i<256; i++) a[i/a[0].length][i%a[0].length] = (byte)i;
      if (PIN) {
        assertThrows(ArrayStoreException.class, () -> new Matrix(a));
      } else {
        Matrix b = new Matrix(a);
        a[0][0] = 42;
        assertEquals(n, b.rows());
        for (int i=0; i<256; i++) assertEquals((byte)i, b.get(i/b.cols(),i%b.cols()));
      }
    }
  }

  @Test void vectors() {
    for (boolean row : new boolean[]{true,false}) {
      for (Matrix a : List.of(new Matrix(row,new byte[]{-128,0,127}),
          new Matrix(row,new int[]{-128,0,127}), new Matrix(row,new double[]{-128,0,127}),
          new Matrix(row,List.of(-128.0,0.0,127.0)))) {
        assertEquals(row ? 1 : 3, a.rows());
        assertEquals(row ? 3 : 1, a.cols());
        check(a,-128,0,127);
      }
    }
    check(new Matrix(new float[][]{{-0.5f,0.5f},{0,2}}),-0.5,0.5,0,2);
    check(new Matrix(List.of(new DoubleVec(new int[]{1,2}),new DoubleVec(new int[]{3,4}))),1,2,3,4);
    check(new Matrix(),0);
  }

  @Test void storage() {
    double[] row = {1,2,3};
    double[][] data = {row};
    Matrix flat = new Matrix(data,true);
    Matrix horizontal = new Matrix(true,row);
    Matrix vertical = new Matrix(false,row);
    Matrix deep = new Matrix(data);
    Matrix copy = new Matrix(flat);
    row[0] = 12;
    assertSame(data, flat.getArray());
    assertSame(row, horizontal.getRow(0));
    assertEquals(12, horizontal.get(0,0));
    flat.getRowCopy(0)[0] = -1;
    flat.getArrayCopy()[0][0] = -2;
    check(flat,12,2,3);
    for (Matrix a : List.of(vertical,deep,copy)) check(a,1,2,3);
    assertThrows(RuntimeException.class, () -> new Matrix(data,false));
    Matrix target = new Matrix();
    target.copy(m());
    target.copy(target);
    check(target,1,2,3,4,5,6);
    Matrix larger = new Matrix(3,3);
    larger.copy(1,target);
    larger.copyColumn(m(),0,2);
    check(larger,0,0,1,1,2,4,4,5,6);
    assertThrows(RuntimeException.class, () -> larger.copy(1,new Matrix(1,2)));
  }

  @Test void integerColumn() {
    Matrix b = new Matrix(false,new double[]{Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY,
        Double.NaN,Math.nextDown(0.5),Math.nextDown(-0.5)});
    assertArrayEquals(new int[]{Integer.MIN_VALUE,Integer.MAX_VALUE,0,PIN ? 1 : 0,PIN ? 0 : -1},
        b.getColAsInt(0));
    for (int k=-128; k<=128; k++) {
      Matrix a = new Matrix(false,new double[]{k,k-.75,k-.5,k+.25,k+.75});
      int[] expected = new int[5];
      for (int i=0; i<5; i++) {
        double x = a.get(i,0);
        expected[i] = PIN ? (int)(x+0.5) : (int)Math.floor(x+0.5);
      }
      assertArrayEquals(expected,a.getColAsInt(0));
    }
  }

  @Test void columns() {
    Matrix a = m();
    check(a.getCol(1),2,5);
    assertArrayEquals(new double[]{3,6},a.getColAsDouble(2));
    assertArrayEquals(new float[]{1,4},a.getColAsFloat(0));
    assertEquals(List.of(2.,5.),a.getColAsList(1));
    assertArrayEquals(new int[]{2,5},a.getColAsInt(1));
    assertArrayEquals(new int[]{1,2,3},a.getArrayAsInt()[0]);
    Matrix huge = new Matrix(true,new double[]{Integer.MAX_VALUE+1.0});
    assertThrows(NumberFormatException.class,huge::getArrayAsInt);
    check(a.getColumns(new int[]{2,0,2}),3,1,3,6,4,6);
    check(a.getColumns(List.of(1,0)),2,1,5,4);
    check(a.removeCol(1),1,3,4,6);
    check(a.getDiagonal(),1,5);
    check(a.getLinedCol(),1,2,3,4,5,6);
    assertEquals(List.of(1.,2.,3.,4.,5.,6.),a.getList());
  }

  @Test void width() {
    Matrix a = m();
    DoubleVec shortRow = new DoubleVec(new int[]{1,2});
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.containsRow(shortRow));
    else assertFalse(a.containsRow(shortRow));
    assertEquals(PIN,a.containsRow(new DoubleVec(new int[]{4,5,6,7})));
  }

  @Test void rows() {
    Matrix a = m();
    assertTrue(a.containsRow(new DoubleVec(new int[]{4,5,6})));
    assertFalse(a.containsRow(new DoubleVec(new int[]{1,2,4})));
    a.addRow(new int[]{7,8,9});
    a.addRow(new double[]{10,11,12});
    a.assignRow(0,new Vector<>(List.of(3.,2.,1.)));
    a.assignRow(1,new int[]{6,5,4});
    a.assignRow(2,new double[]{9,8,7});
    a.assignRow(3,new DoubleVec(new int[]{12,11,10}));
    a.add2Row(3,a,0);
    a.addToElement(3,1,1);
    assertEquals(List.of(15.,14.,11.),a.getRowAsList(3));
    assertArrayEquals(new float[]{9,8,7},a.getRowAsFloat(2));
    a.assignCol(0,a,1);
    a.assignCol(2,a);
    check(a,2,2,2,5,5,5,8,8,8,14,14,14);
    assertThrows(RuntimeException.class, () -> a.assignCol(0,m()));
    assertThrows(RuntimeException.class, () -> a.assignRow(0,new int[]{1}));
    assertThrows(RuntimeException.class, () -> a.addRow(new double[]{1}));
    assertEquals(4,a.getRowDim());
    assertEquals(3,a.getColDim());
  }

  @Test void nanEquality() {
    for (double x : new double[]{0,1,Double.NaN,Double.POSITIVE_INFINITY}) {
      Matrix a = new Matrix(false,new double[]{Double.NaN,x});
      Matrix b = new Matrix(false,new double[]{x,Double.NaN});
      assertFalse(a.equal(b));
      assertFalse(a.hasOnlyFinite());
      assertEquals(PIN,a.areRowsEqual(0,1));
      assertEquals(PIN,a.equal(b,0.0));
      assertEquals(PIN,b.equal(a,1.0));
    }
  }

  @Test void equality() {
    Matrix a = m(), b = new Matrix(a);
    assertTrue(a.equal(b));
    assertTrue(a.equalDimension(b));
    b.addToElement(1,0,0.5);
    assertFalse(a.equal(b));
    assertTrue(a.equal(b,0.5));
    assertFalse(a.equal(b,Math.nextDown(0.5)));
    assertFalse(a.equal(a.getTranspose(),1));
    assertTrue(a.hasOnlyFinite());
    Matrix infinite = new Matrix(false,new double[]{Double.POSITIVE_INFINITY,Double.POSITIVE_INFINITY});
    assertTrue(infinite.equal(new Matrix(infinite),0));
    assertTrue(infinite.areRowsEqual(0,1));
    assertFalse(a.areRowsEqual(0,1));
    assertTrue(a.areRowsEqual(0,0));
    assertEquals(3,a.getNumElementsLarger(3));
    assertEquals(1,a.getNumElementsEqual(4));
  }

  @Test void selections() {
    Matrix a = m();
    check(a.getMatrix(0,1,1,2),2,3,5,6);
    check(a.getMatrix(new int[]{1,0},new int[]{2,0}),6,4,3,1);
    check(a.getMatrix(0,1,new int[]{2,1}),3,2,6,5);
    check(a.getMatrix(new int[]{1,1},0,1),4,5,4,5);
    check(a.getTranspose(),1,4,2,5,3,6);
    check(a.getTranspose().getTranspose(),1,2,3,4,5,6);
    a.resize(3,2);
    check(a,1,2,4,5,0,0);
  }

  @Test void arithmetic() {
    Matrix a = m();
    Matrix r = new Matrix(true,new int[]{1,2,4});
    check(a.add2CompleteCol(r),2,4,7,5,7,10);
    check(a.subtractFromCols(r),0,0,-1,3,3,2);
    check(a.add(2),3,4,5,6,7,8);
    check(a.subtract(2),-1,0,1,2,3,4);
    check(a.subtract(a),0,0,0,0,0,0);
    check(a.multiply(-2).getAbs(),2,4,6,8,10,12);
    check(a.plus(a),2,4,6,8,10,12);
    check(a.multCols(r),1,4,12,4,10,24);
    check(a.devideCols(r),1,1,.75,4,2.5,1.5);
    check(a.devide(2),.5,1,1.5,2,2.5,3);
    check(a.devide(a),1,1,1,1,1,1);
    check(a.devideDivisorBigger(a.multiply(2)),.5,.5,.5,.5,.5,.5);
    check(a.multiplyValByVal(a),1,4,9,16,25,36);
    check(a.multiply(a.getTranspose()),14,32,32,77);
    check(a,1,2,3,4,5,6);
    a.devideRow(0,2);
    check(a,.5,1,1.5,4,5,6);
  }
}
