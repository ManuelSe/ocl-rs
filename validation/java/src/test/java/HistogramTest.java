import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.histogram.Histogram;
import com.actelion.research.calc.histogram.MatrixBasedHistogram;
import java.util.*;
import org.junit.jupiter.api.Test;

class HistogramTest {
  private static final boolean PIN = true;

  private static double total(Matrix m) {
    assertEquals(3,m.rows());
    double sum=0;
    for (int i=0; i<m.cols(); i++) sum += m.get(2,i);
    return sum;
  }

  @Test void positive() {
    var h = new Histogram(List.of(1.0,2.0,2.0,9.0),1,9,4);
    assertEquals(.999999,h.getMinimumX());
    assertEquals(9.000009,h.getMaximumX());
    assertEquals(4,h.getNumBins());
    assertEquals(4,h.getSumY());
    assertEquals(3,h.getMaximumY());
    assertArrayEquals(new int[]{3,0,0,1},h.getFrequencies());
    assertEquals(4,total(h.getHistogram()));
    for (int i=0; i<4; i++) {
      assertEquals(h.getFrequency(i),h.getFrequencies()[i]);
      assertEquals(h.getBins()[i],h.getBin(i));
      assertEquals(i,h.getBinIndex(2*i+2));
    }
    assertThrows(RuntimeException.class,() -> new Histogram(new double[]{1},0));
  }

  @Test void endpoints() {
    double[] negative = {-9,-2,-2,-1};
    var h = new Histogram(negative,4);
    assertArrayEquals(PIN ? new int[]{0,0,0,2} : new int[]{1,0,0,3},h.getFrequencies());
    assertEquals(PIN ? 2 : 4,h.getSumY());
    var m = new Matrix(new double[][]{negative});
    assertEquals(PIN ? 3 : 4,total(MatrixBasedHistogram.getHistogram(m,4)));
    assertEquals(PIN ? 0 : 3,new Histogram(new double[]{-1,-1,-1},4).getSumY());
    assertEquals(PIN ? 0 : 3,new Histogram(new double[]{0,0,0},4).getSumY());
    assertEquals(PIN ? 1 : 3,new Histogram(new double[]{-4,-2,0},4).getSumY());
    assertEquals(PIN ? 2 : 3,new Histogram(new double[]{-4,0,4},4).getSumY());
    if (!PIN) for(int bins=1; bins<=16; bins++) for (int lo=-5; lo<=5; lo++) {
      for (int hi=lo; hi<=5; hi++) {
        double[] data = {lo,(lo+hi)*.5,hi};
        assertEquals(3,new Histogram(data,bins).getSumY());
        assertEquals(3,total(MatrixBasedHistogram.getHistogram(new Matrix(new double[][]{data}),bins)));
      }
    }
  }

  @Test void reset() {
    var h = new Histogram(new double[]{1,1,2,3},0,4,2);
    h.initialize(new double[]{9,10,11,12},10,11,3);
    assertEquals(PIN ? 6 : 2,h.getSumY());
    assertEquals(1,h.getMaximumY());
    assertArrayEquals(new int[]{1,0,1},h.getFrequencies());
    h.initialize(new double[0],5,10,2);
    assertEquals(0,h.getMaximumY());
    assertEquals(PIN ? 6 : 0,h.getSumY());
  }

  @Test void partialRange() {
    var h = new Histogram(new double[]{0,.2,1.9,2.1,3.8},0,4,4);
    assertEquals(2,h.getSumFromRange(-10,.3));
    assertEquals(3,h.getSumFromRange(1.5,10));
    assertEquals(5,h.getSumFromRange(-10,10));
    assertEquals(0,h.getSumFromRange(4.1,5));
    assertEquals(1,h.getSumFromRange(1.2,1.3)); // whole intersecting bin
  }

  @Test void outsideRange() {
    var h = new Histogram(new double[]{0,.2,1.9,2.1,3.8},0,4,4);
    assertEquals(PIN ? 2 : 0,h.getSumFromRange(-.5,-.1));
    assertEquals(PIN ? 2 : 0,h.getSumFromRange(-10,-Double.MIN_VALUE));
    assertEquals(0,h.getSumFromRange(-10,-2));
  }

  @Test void width() {
    var h = new Histogram(new double[]{0,8},0,8,4);
    assertEquals(PIN ? 4/8.000008 : 2.000002,h.getBinWidth(),1e-14);
    if (!PIN) for (int bins=1; bins<=50; bins++) {
      var sample = new Histogram(new double[]{1,5},1,5,bins);
      assertEquals(sample.getMaximumX()-sample.getMinimumX(),bins*sample.getBinWidth(),1e-14);
    }
  }

  @Test void matrixView() {
    // 4.00005 is outside the stored upper limit 4.000004.
    double[] data = {0,1.5,4,4.00005};
    var h = new Histogram(data,0,4,4);
    assertEquals(3,h.getSumY());
    assertEquals(PIN ? 4 : 3,total(h.getHistogram()));
    assertEquals(PIN ? 2 : 1,h.getHistogram().get(2,3));
    data[0]=10;
    assertEquals(1,h.getFrequency(0));
    assertEquals(PIN ? 0 : 1,h.getHistogram().get(2,0));
  }

  @Test void upperEdge() {
    var bins = new Matrix(new double[][]{{0,1},{1,2}});
    float[] single = {0,1,2};
    assertEquals(2,total(MatrixBasedHistogram.getHistogram(single,bins)));
    if (PIN) {
      assertThrows(RuntimeException.class, () -> MatrixBasedHistogram.getHistogram(new double[]{0,1,2},bins));
      assertThrows(RuntimeException.class, () -> MatrixBasedHistogram.getHistogram(new Matrix(new double[][]{{0,1,2}}),bins));
    } else {
      assertEquals(2,total(MatrixBasedHistogram.getHistogram(new double[]{0,1,2},bins)));
      assertEquals(2,total(MatrixBasedHistogram.getHistogram(new Matrix(new double[][]{{0,1,2}}),bins)));
    }
  }

  @Test void nearLast() {
    var h = new Histogram(new double[]{0,7},0,7,9);
    double edge = Math.nextDown(h.getMaximumX());
    assertEquals(PIN ? 9 : 8,h.getBinIndex(edge));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class,() -> new Histogram(new double[]{edge},0,7,9));
    else assertEquals(1,new Histogram(new double[]{edge},0,7,9).getFrequency(8));
  }

  @Test void matrixCells() {
    var bounds = MatrixBasedHistogram.getHistogramBins(0,4,4);
    assertEquals(0,bounds.get(0,0));
    assertEquals(4.0001,bounds.get(1,3));
    double[] raw = {-1,0,1,1.5,2,2,2,3,4,5,Double.NaN};
    var h = MatrixBasedHistogram.getHistogram(raw,bounds);
    assertEquals(8,total(h));
    assertEquals(0,MatrixBasedHistogram.getMinOccBin(h));
    assertEquals(4.0001,MatrixBasedHistogram.getMaxOccBin(h));
    assertArrayEquals(new double[]{2,3},MatrixBasedHistogram.getBordersMostFreqOccBin(h,0));
    assertEquals(0,total(MatrixBasedHistogram.getHistogram(bounds)));
    float[][] data = {{100,-1},{100,1},{100,2},{100,4}};
    assertEquals(3,total(MatrixBasedHistogram.getHistogram(data,1,bounds)));
    var distances = new Matrix(new double[][]{{99,1,3},{1,99,1},{3,1,99}});
    var upper = MatrixBasedHistogram.getFromQuadraticMatrix(distances,0,4,2);
    assertArrayEquals(new int[]{2,1},upper.getFrequencies());
  }

  @Test void formatted() {
    var h = new Histogram(new double[]{0,.5,1.5,3},0,2,2);
    h.setDigits(2);
    String[] lines = h.toString().split("\n");
    assertEquals(3,lines.length);
    assertEquals("0.00 1.00",lines[0].trim());
    assertArrayEquals(new String[]{"2","1"},lines[1].trim().split(" +"));
    assertEquals("0.50 0.75",lines[2].trim());
    assertTrue(h.toStringWithTabs().contains("0.50\t0.75"));
  }
}
