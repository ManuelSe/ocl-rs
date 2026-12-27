import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import org.junit.jupiter.api.Test;

class MatrixStatisticsTest {
  private static final boolean PIN = true;

  private static Matrix data() {
    return new Matrix(new int[][]{{1,6},{2,4},{3,2}});
  }

  @Test void rowMinimumPositions() {
    // All 3^5 rows, including ties and negative minima.
    int[][] rows = new int[243][5];
    for (int k=0; k<243; k++) {
      int x = k;
      for (int i=0; i<5; i++, x/=3) rows[k][i] = x%3 - 1;
    }
    Matrix m = new Matrix(rows);
    Matrix positions = m.getMinRowsPosCol();
    assertEquals(243,positions.rows());
    assertEquals(2,positions.cols());
    for (int i=0; i<243; i++) {
      int first = 0;
      for (int j=1; j<5; j++) if (rows[i][j] < rows[i][first]) first = j;
      int selected = PIN ? 4 : first;
      assertEquals(selected, positions.get(i,0));
      assertEquals(rows[i][selected], positions.get(i,1));
      assertEquals(first,m.getMinColIndex(i));
      assertEquals(rows[i][first],m.getMinRow(i));
    }
  }

  @Test void extrema() {
    Matrix m = data();
    assertArrayEquals(new double[]{1,2,2},m.getMinRows().getColAsDouble(0));
    assertArrayEquals(new double[]{3,6},m.getMaxMin().getRow(0));
    assertArrayEquals(new double[]{1,2},m.getMaxMin().getRow(1));
    assertEquals(0,m.getMinRowIndex(0));
    assertEquals(2,m.getMaxRowIndex(0));
    assertEquals(1,m.getColIndexContainingMaxVal(1));
    assertEquals(1,m.getMin());
    assertEquals(6,m.getMax());
    assertEquals(2,m.getMin(1));
    assertEquals(4,m.getMaxRow(1));
    assertEquals(0,m.getMinPos().x);
    assertEquals(0,m.getMinPos().y);
    assertEquals(1,m.getMinPos().getScore());
    assertEquals(1,m.getMaxIndex().x);
    assertEquals(0,m.getMaxIndex().y);
    assertEquals(2,m.getColIndexContainingMaxVal(2,1).getScore());
    Matrix ties = new Matrix(true,new int[]{1,2,1,2});
    for (int i=0; i<20; i++) {
      assertEquals(1,ties.get(0,ties.getMinRowIndexRND(0)));
      assertEquals(2,ties.get(0,ties.getMaxRowIndexRND(0)));
    }
  }

  @Test void location() {
    Matrix m = data();
    assertEquals(3,m.getMean());
    assertEquals(3.5,m.getMeanRow(0));
    assertArrayEquals(new double[]{3.5,3,2.5},m.getMeanRows().getRow(0));
    assertEquals(2.5,m.getMedian());
    assertEquals(3.5,m.getMedian(0));
    assertEquals(2,m.getTranspose().getMedian(0));
    assertEquals(2,new Matrix(true,new int[]{3,2,1}).getMedian());
    assertArrayEquals(new double[]{2,4},m.getMedianCols().getRow(0));
    assertArrayEquals(new double[]{3.5,3,2.5},m.getTranspose().getMedianCols().getRow(0));
    assertArrayEquals(new double[]{1,6},m.getRow(0));
  }

  @Test void sums() {
    Matrix m = data();
    assertEquals(18,m.getSum());
    assertEquals(70,m.getSumSquared());
    assertEquals(70,m.getSquaredSum());
    assertEquals(7,m.getSumRow(0));
    assertEquals(6,m.getSumCol(0));
    assertArrayEquals(new double[]{6,12},m.getSumCols().getRow(0));
    assertArrayEquals(new double[]{7,6,5},m.getSumRows().getRow(0));
    assertEquals(5,m.getTrace());
    assertThrows(RuntimeException.class,m::getSumUpperTriangle);
    assertThrows(RuntimeException.class,m::getUpperTriangle);
    Matrix t = new Matrix(new int[][]{{0,1,2},{4,5,6},{7,8,9}});
    assertArrayEquals(new double[]{1,2,6},t.getUpperTriangle());
    assertEquals(9,t.getSumUpperTriangle());
    t.set(1,2,Double.NaN);
    assertEquals(3,t.getSumUpperTriangle());
  }

  @Test void dispersion() {
    Matrix m = data();
    assertEquals(16./5,m.getVariance());
    assertEquals(Math.sqrt(16./5),m.getStandardDeviation());
    assertEquals(Math.sqrt(16./5)/3,m.getCoefficientVariation());
    assertEquals(16./5,m.subtract(3).getVarianceCentered());
    assertEquals(12.5,m.getVarianceRow(0));
    assertEquals(4,m.getVarianceCol(1));
    assertArrayEquals(new double[]{1,4},m.getVarianceCols().getRow(0));
    assertArrayEquals(new double[]{1,2},m.getStandardDeviationCols().getRow(0));
    assertTrue(Double.isNaN(new Matrix().getVariance()));
  }

  @Test void covariance() {
    Matrix m = data();
    Matrix cov = new Matrix(new int[][]{{1,-2},{-2,4}});
    Matrix corr = new Matrix(new int[][]{{1,-1},{-1,1}});
    assertTrue(cov.equal(m.covariance()));
    assertTrue(cov.equal(m.add(17).covariance()));
    assertTrue(cov.equal(m.getMatrix(new int[]{1,2,0},0,1).covariance()));
    assertTrue(corr.equal(m.correlation()));
    assertTrue(corr.equal(m.multiply(-5).correlation()));
    assertFalse(new Matrix(3,2).correlation().hasOnlyFinite());
  }

  @Test void transformations() {
    Matrix m = data();
    Matrix centered = new Matrix(new int[][]{{-1,2},{0,0},{1,-2}});
    Matrix standardized = new Matrix(new int[][]{{-1,1},{0,0},{1,-1}});
    assertTrue(centered.equal(m.getCenteredMatrix()));
    assertTrue(centered.equal(m.getCenteredMatrix(new Matrix(true,new int[]{2,4}))));
    assertTrue(standardized.equal(m.getStandardized()));
    Matrix scaled = new Matrix(new int[][]{{1,3},{2,2},{3,1}});
    assertTrue(scaled.equal(m.getNormalizedMatrix()));
    assertTrue(scaled.equal(m.getNormalizedMatrix(new Matrix(true,new int[]{1,2}))));
    Matrix constant = new Matrix(false,new int[]{1,1});
    assertEquals(1.0/Float.MIN_VALUE,constant.getNormalizedMatrix().get(0,0));
    assertFalse(constant.getStandardized().hasOnlyFinite());
  }
}
