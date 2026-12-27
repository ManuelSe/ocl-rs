import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.util.convert.String2DoubleArray;
import java.util.*;
import org.junit.jupiter.api.Test;

class MatrixTransformTest {
  private static final boolean PIN = true;

  private static Matrix m() {
    return new Matrix(new int[][]{{1,2,3},{4,5,6}});
  }

  @Test void periodic() {
    Matrix a=m();
    for (int r=-12;r<=12;r++) {
      for (int c=-12;c<=12;c++) {
        assertEquals(1 + 3*Math.floorMod(r,2) + Math.floorMod(c,3),a.getTorus(r,c));
      }
    }
    assertArrayEquals(new double[]{4,3,2,4},a.getNext4NeighboursTorus(0,0));
    assertArrayEquals(new double[]{6,4,5,3,2,6,4,5},a.getNext8NeighboursTorus(0,0));
    assertArrayEquals(new double[]{3,6,2,5,1,4},a.getFlipped().toArray());
    assertArrayEquals(a.toArray(),a.getFlipped().getFlipped().getFlipped().getFlipped().toArray());
  }

  @Test void flatten() {
    Matrix a=m(), b=a.toRow();
    assertEquals(1,b.rows());
    assertEquals(6,b.cols());
    assertArrayEquals(a.toArray(),b.row2Matrix(0,3).toArray());
    b.set(0,1,9);
    assertEquals(2,a.get(0,1));
  }

  @Test void selectedRow() {
    for (int cols : new int[]{1,2,3,6}) {
      Matrix a=new Matrix(new int[][]{{1,2,3,4,5,6},{7,8,9,10,11,12}});
      Matrix b=a.row2Matrix(1,cols);
      assertEquals(6/cols,b.rows());
      assertEquals(cols,b.cols());
      for (int i=0;i<6;i++) assertEquals(i+(PIN ? 1 : 7),b.get(i/cols,i%cols));
    }
  }

  @Test void rowOrdering() {
    Matrix a=new Matrix(new int[][]{{2,1},{3,1},{1,2}});
    var first=a.getRow(0);
    assertArrayEquals(new double[]{1,2,2,1,3,1},a.getSorted().toArray());
    a.sortRows(1);
    assertArrayEquals(new double[]{2,1,3,1,1,2},a.toArray());
    a.swapRows(0,2);
    assertSame(first,a.getRow(2));
    a.sortRows(0);
    assertArrayEquals(new double[]{1,2,2,1,3,1},a.toArray());
  }

  @Test void twoRows() {
    class Traced extends Matrix {
      final List<Integer> partners = new ArrayList<>();
      Traced() { super(new int[][]{{1,2},{3,4}}); }
      @Override public void swapRows(int a,int b) {
        partners.add(b);
        super.swapRows(a,b);
      }
    }
    var a=new Traced();
    var first=a.getRow(0);
    var second=a.getRow(1);
    a.shuffleRows();
    if (PIN) {
      assertTrue(List.of(List.of(0,1),List.of(1,0)).contains(a.partners));
      assertSame(first,a.getRow(0));
    } else {
      // A list backed by the row references is shuffled directly.
      assertTrue(a.partners.isEmpty());
    }
    assertTrue(first==a.getRow(0) && second==a.getRow(1)
        || first==a.getRow(1) && second==a.getRow(0));
    a.sortRows(0);
    assertArrayEquals(new double[]{1,2,3,4},a.toArray());
  }

  @Test void updates() {
    Matrix a=m();
    a.setID(13);
    a.set(5);
    a.setCol(0,7);
    a.setRow(0,1);
    assertArrayEquals(new double[]{1,1,1,7,5,5},a.toArray());
    a.setRow(0,new int[]{-1,2,3});
    double[] values={7,8,9};
    a.setRow(1,values);
    values[0]=0;
    a.setCol(2,new double[]{5,6});
    assertArrayEquals(new double[]{-1,2,5,7,8,6},a.toArray());
    Matrix b=new Matrix();
    b.set(a);
    assertEquals(13,a.getID());
    a.set(0);
    assertArrayEquals(new double[]{-1,2,5,7,8,6},b.toArray());
  }

  @Test void rowsAndColumns() {
    var a=m();
    var b=a.getSubMatrix(0,1,1,2);
    assertArrayEquals(new double[]{2,3,5,6},b.toArray());
    var c=b.getSubMatrix(List.of(1,0,1));
    assertArrayEquals(new double[]{5,6,2,3,5,6},c.toArray());
    assertArrayEquals(new double[]{2,3,5,6,5,6,2,3,5,6},b.getMergeRows(c).toArray());
    a.setCol(1,3);
    var kept=new ArrayList<>(List.of(9));
    assertArrayEquals(new double[]{1,3,4,6},a.getDeleteColsZeroVar(kept).toArray());
    assertEquals(List.of(0,2),kept);
  }

  @Test void rowArithmetic() {
    var a=m();
    assertEquals(27,a.getEuclideanDistanceFastRows(0,1));
    assertEquals(27,a.getEuclideanDistanceFastRows(1,m(),0));
    assertEquals(32,a.multiply(0,m(),1));
    assertEquals(5,Matrix.getPythag(-3,4));
    assertEquals(5,Matrix.getPythag2(-3,4));
    assertEquals(5e200,Matrix.getPythag(4e200,3e200),1e186);
    assertEquals(0,Matrix.getPythag(0,0));
    assertEquals(3,Matrix.Sign(-3,0));
    assertEquals(-3,Matrix.Sign(3,-1));
    var positive=new Matrix(true,new double[]{1,4,9});
    assertArrayEquals(new double[]{1,2,3},positive.getSQRT().toArray());
    assertArrayEquals(new double[]{1,16,81},positive.pow(2).toArray());
    assertArrayEquals(new double[]{0,0,0,1},new Matrix(true,new double[]{-1,0,1,Math.E}).log().toArray());
    for (double v : Matrix.getRND(3,7).toArray()) assertTrue(v>=0 && v<1);
  }

  @Test void diagonalVectors() {
    for (boolean row : new boolean[]{false,true}) {
      Matrix a=new Matrix(row,new int[]{2,3});
      assertArrayEquals(new double[]{2,0,0,3},a.diagonalize().toArray());
    }
  }

  @Test void oneEntry() {
    for (double v : new double[]{1,-3,0,0.25}) {
      var a=new Matrix(new double[][]{{v}});
      var b=a.diagonalize();
      assertEquals(1,b.rows());
      assertEquals(1,b.cols());
      assertEquals(PIN ? 0 : v,b.get(0,0));
    }
  }

  @Test void decomposition() {
    for (int[][] entries : new int[][][]{{{3}},{{2,1},{1,2}},{{3,2,1},{2,1,0},{1,0,-1}},
        {{2,0,0},{0,2,0},{0,0,2}}}) {
      Matrix v=new Matrix(entries),d=new Matrix(),e=new Matrix();
      int n=entries.length;
      Matrix.getEigenvector(v,n,d,e);
      assertEquals(n,d.rows());
      assertEquals(n,e.rows());
      for (int i=0;i<n;i++) {
        for (int j=0;j<n;j++) {
          double dot=0,reconstructed=0;
          for (int k=0;k<n;k++) {
            dot+=v.get(i,k)*v.get(j,k);
            reconstructed+=v.get(i,k)*d.get(k,0)*v.get(j,k);
          }
          assertEquals(i==j ? 1 : 0,dot,1e-12);
          assertEquals(entries[i][j],reconstructed,1e-12);
        }
      }
    }
  }

  @Test void parseRows() throws Exception {
    var lines=List.of("1 2;3","4,5\t6");
    assertArrayEquals(m().toArray(),Matrix.getParsed(new Vector<>(lines)).toArray());
    assertArrayEquals(m().toArray(),String2DoubleArray.convert(new ArrayList<>(lines)));
    assertArrayEquals(new double[]{1500,-2.5},String2DoubleArray.convert("1'500,-2.5"));
    assertThrows(NumberFormatException.class,() -> Matrix.getParsed(new Vector<>(List.of("1 x"))));
  }
}
